// The streamed threshold and the streamed decompression, against the whole
// frame's: dext_stream() must give dext()'s signal pixels in every field, the
// background's float bits included, and decompress::Rows must give
// decompress::image()'s bytes, row by row, whatever the block size and however
// blocks and rows fall against each other.

#include <bitshuffle.h>
#include <lz4.h>

#include <array>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

#include "../check.hh"
#include "decompress.hh"
#include "decompress_rows.hh"
#include "dext.hh"
#include "dext_stream.hh"

namespace {

// A frame of Poisson background with spots, some on the edges and corners;
// masked and tile-join pixels scattered, a module gap's row and column, and a
// patch of zeroes -- test_dext_fused's frame. `scale` multiplies the counts,
// for windows whose sum of squares wraps.
template <typename T>
std::vector<T> make(std::size_t h, std::size_t w, std::uint32_t seed,
                    double mean, double scale = 1.0) {
  std::mt19937 rng(seed);
  std::poisson_distribution<std::int32_t> background(mean);
  std::uniform_real_distribution<double> u(0.0, 1.0);
  std::vector<T> f(h * w);
  for (auto &p : f)
    p = static_cast<T>(scale * background(rng));
  const std::int32_t spots = static_cast<std::int32_t>(h * w / 400) + 3;
  for (std::int32_t s = 0; s < spots; ++s) {
    const double ci = s == 0   ? 0.0
                      : s == 1 ? static_cast<double>(h - 1)
                               : u(rng) * static_cast<double>(h);
    const double cj = s == 0   ? 0.0
                      : s == 1 ? static_cast<double>(w - 1)
                               : u(rng) * static_cast<double>(w);
    const double peak = scale * (20.0 + 500.0 * u(rng));
    for (std::int32_t di = -4; di <= 4; ++di)
      for (std::int32_t dj = -4; dj <= 4; ++dj) {
        const std::int64_t i = static_cast<std::int64_t>(ci) + di,
                           j = static_cast<std::int64_t>(cj) + dj;
        if (i < 0 || j < 0 || i >= static_cast<std::int64_t>(h) ||
            j >= static_cast<std::int64_t>(w))
          continue;
        const double v = peak * std::exp(-(di * di + dj * dj) / 3.0);
        T &p = f[static_cast<std::size_t>(i) * w + static_cast<std::size_t>(j)];
        const double sum = static_cast<double>(p) + v;
        const double top = static_cast<double>(static_cast<T>(~T(0) - 2));
        p = static_cast<T>(sum < top ? sum : top);
      }
  }
  const T masked = static_cast<T>(~T(0) - 1), join = static_cast<T>(~T(0));
  for (auto &p : f) {
    const double x = u(rng);
    if (x < 0.005)
      p = masked;
    else if (x < 0.007)
      p = join;
  }
  if (h > 20)
    for (std::size_t j = 0; j < w; ++j)
      f[(h / 2) * w + j] = masked;
  if (w > 20)
    for (std::size_t i = 0; i < h; ++i)
      f[i * w + w / 3] = masked;
  for (std::size_t i = 0; i < std::min<std::size_t>(h, 6); ++i)
    for (std::size_t j = 0; j < std::min<std::size_t>(w, 9); ++j)
      f[i * w + j] = 0;
  return f;
}

std::string describe(std::size_t h, std::size_t w, std::size_t bits,
                     const std::string &more) {
  return std::to_string(h) + " x " + std::to_string(w) + ", " +
         std::to_string(bits) + "-bit" + (more.empty() ? "" : ", " + more);
}

void same_signal(const std::vector<SignalPixel> &a,
                 const std::vector<SignalPixel> &b, const std::string &what) {
  check::equal(static_cast<std::int64_t>(b.size()),
               static_cast<std::int64_t>(a.size()),
               what + ": signal pixels, streamed against dext");
  for (std::size_t k = 0; k < a.size(); ++k)
    if (std::memcmp(&a[k], &b[k], sizeof(SignalPixel)) != 0) {
      char text[512];
      std::snprintf(text, sizeof text,
                    "%s: pixel %zu: index %u/%u value %u/%u background "
                    "%.9g/%.9g population %u/%u",
                    what.c_str(), k, a[k].index, b[k].index, a[k].value,
                    b[k].value, static_cast<double>(a[k].background),
                    static_cast<double>(b[k].background), a[k].population,
                    b[k].population);
      check::fail(text);
    }
}

// dext_stream() over a frame in memory, a row at a time.
template <typename T>
std::vector<SignalPixel> streamed(const std::vector<T> &f, std::size_t h,
                                  std::size_t w,
                                  dext_stream_scratch<T> &scratch) {
  std::size_t expected = 0;
  const DextRows<T> rows = [&](std::size_t y, T *row) {
    check::equal(static_cast<std::int64_t>(y),
                 static_cast<std::int64_t>(expected++), "rows asked in order");
    std::memcpy(row, f.data() + y * w, w * sizeof(T));
  };
  std::vector<SignalPixel> out;
  check::equal(dext_stream<T>(rows, out, h, w, scratch), 0, "dext_stream");
  check::equal(static_cast<std::int64_t>(expected),
               static_cast<std::int64_t>(h), "every row asked for once");
  return out;
}

template <typename T>
void compare(std::size_t h, std::size_t w, std::uint32_t seed, double mean,
             double scale, dext_stream_scratch<T> &scratch) {
  const std::vector<T> f = make<T>(h, w, seed, mean, scale);
  std::vector<SignalPixel> a;
  check::equal(dext<T>(f.data(), a, h, w), 0, "dext");
  same_signal(a, streamed<T>(f, h, w, scratch),
              describe(h, w, 8 * sizeof(T),
                       "seed " + std::to_string(seed) + ", mean " +
                           std::to_string(mean)));
}

// A frame as the HDF5 bitshuffle filter stores it: the 12-byte header, the
// uncompressed size and the block size in bytes, big-endian, then
// bitshuffle's blocks. `block` in elements, 0 for bitshuffle's default.
std::vector<std::uint8_t> bslz4_chunk(const void *pixels, std::size_t n,
                                      std::size_t element, std::size_t block) {
  std::vector<std::uint8_t> out(12 +
                                bshuf_compress_lz4_bound(n, element, block));
  const std::uint64_t bytes = n * element;
  const std::uint32_t block_bytes =
      static_cast<std::uint32_t>(block * element);
  for (std::int32_t i = 0; i < 8; ++i)
    out[static_cast<std::size_t>(i)] =
        static_cast<std::uint8_t>(bytes >> (56 - 8 * i));
  for (std::int32_t i = 0; i < 4; ++i)
    out[static_cast<std::size_t>(8 + i)] =
        static_cast<std::uint8_t>(block_bytes >> (24 - 8 * i));
  const std::int64_t written =
      bshuf_compress_lz4(pixels, out.data() + 12, n, element, block);
  check::is_true(written > 0, "bshuf_compress_lz4");
  out.resize(12 + static_cast<std::size_t>(written));
  return out;
}

// As the HDF5 LZ4 filter: the same header, then blocks of `block` bytes,
// each a big-endian length and its LZ4.
std::vector<std::uint8_t> lz4_chunk(const std::uint8_t *bytes, std::size_t n,
                                    std::size_t block) {
  std::vector<std::uint8_t> out(12);
  for (std::int32_t i = 0; i < 8; ++i)
    out[static_cast<std::size_t>(i)] =
        static_cast<std::uint8_t>(static_cast<std::uint64_t>(n) >> (56 - 8 * i));
  for (std::int32_t i = 0; i < 4; ++i)
    out[static_cast<std::size_t>(8 + i)] =
        static_cast<std::uint8_t>(block >> (24 - 8 * i));
  for (std::size_t at = 0; at < n; at += block) {
    const std::size_t len = std::min(block, n - at);
    std::vector<char> c(static_cast<std::size_t>(
        LZ4_compressBound(static_cast<std::int32_t>(len))));
    const std::int32_t got = LZ4_compress_default(
        reinterpret_cast<const char *>(bytes + at), c.data(),
        static_cast<std::int32_t>(len), static_cast<std::int32_t>(c.size()));
    check::is_true(got > 0, "LZ4_compress_default");
    for (std::int32_t i = 0; i < 4; ++i)
      out.push_back(static_cast<std::uint8_t>(
          static_cast<std::uint32_t>(got) >> (24 - 8 * i)));
    out.insert(out.end(), c.begin(), c.begin() + got);
  }
  return out;
}

// The chunk through Rows, row by row, against image(); then dext_stream()
// over those rows against dext() over image()'s frame.
template <typename T>
void through_rows(const std::vector<std::uint8_t> &chunk, const char *algorithm,
                  std::size_t h, std::size_t w, const std::string &what) {
  const std::uint32_t bits = 8 * sizeof(T);
  std::vector<std::uint8_t> whole(h * w * sizeof(T));
  mxi::decompress::image(chunk, algorithm, bits, h, w, whole);

  mxi::decompress::Rows rows;
  rows.open(chunk, algorithm, bits, h, w);
  std::vector<std::uint8_t> row(w * sizeof(T));
  for (std::size_t y = 0; y < h; ++y) {
    rows.next(row.data());
    if (std::memcmp(row.data(), whole.data() + y * row.size(), row.size()))
      check::fail(what + ": row " + std::to_string(y) + " differs");
  }
  bool past = false;
  try {
    rows.next(row.data());
  } catch (const std::runtime_error &) {
    past = true;
  }
  check::is_true(past, what + ": a row past the frame is refused");

  std::vector<SignalPixel> a, b;
  check::equal(
      dext<T>(reinterpret_cast<const T *>(whole.data()), a, h, w), 0, "dext");
  rows.open(chunk, algorithm, bits, h, w);
  dext_stream_scratch<T> scratch;
  const DextRows<T> source = [&](std::size_t, T *out) {
    rows.next(reinterpret_cast<std::uint8_t *>(out));
  };
  check::equal(dext_stream<T>(source, b, h, w, scratch), 0, "dext_stream");
  same_signal(a, b, what);
}

template <typename T> void every_chunk(std::size_t h, std::size_t w) {
  const std::vector<T> f = make<T>(h, w, 7 + static_cast<std::uint32_t>(w), 2.0);
  const std::size_t n = h * w;
  // Blocks smaller than a row, about a row, larger, the default, and one
  // holding the whole frame; with n not a multiple of eight, a raw tail.
  for (std::size_t block : {std::size_t{8}, std::size_t{64}, std::size_t{1000},
                            std::size_t{0}, (n + 7) / 8 * 8})
    through_rows<T>(bslz4_chunk(f.data(), n, sizeof(T), block), "bslz4", h, w,
                    describe(h, w, 8 * sizeof(T),
                             "bslz4 block " + std::to_string(block)));
  const auto *bytes = reinterpret_cast<const std::uint8_t *>(f.data());
  for (std::size_t block : {std::size_t{100}, std::size_t{8192}, n * sizeof(T)})
    through_rows<T>(lz4_chunk(bytes, n * sizeof(T), block), "lz4", h, w,
                    describe(h, w, 8 * sizeof(T),
                             "lz4 block " + std::to_string(block)));
  through_rows<T>(std::vector<std::uint8_t>(bytes, bytes + n * sizeof(T)), "",
                  h, w, describe(h, w, 8 * sizeof(T), "uncompressed"));
}

template <typename T> void sizes_and_counts() {
  const std::size_t sizes[][2] = {{1, 1},   {1, 40},    {40, 1},   {5, 7},
                                  {11, 3},  {12, 12},   {21, 22},  {33, 65},
                                  {100, 37}, {67, 300}, {257, 511}};
  dext_stream_scratch<T> scratch; // reused across sizes, as a worker's is
  std::uint32_t seed = 1;
  for (const auto &s : sizes)
    for (double mean : {0.3, 2.0, 12.0})
      compare<T>(s[0], s[1], seed++, mean, 1.0, scratch);
}

} // namespace

TEST(spots_dext_stream_16) { sizes_and_counts<std::uint16_t>(); }
TEST(spots_dext_stream_32) { sizes_and_counts<std::uint32_t>(); }

// Counts high enough that a 16-bit frame's 7 x 7 sum of squares passes 2^32
// and wraps, as dext()'s tables do; the window values must still agree.
TEST(spots_dext_stream_wrapping) {
  dext_stream_scratch<std::uint16_t> s16;
  dext_stream_scratch<std::uint32_t> s32;
  for (std::uint32_t seed = 1; seed <= 3; ++seed) {
    compare<std::uint16_t>(64, 96, seed, 12.0, 800.0, s16);
    compare<std::uint32_t>(64, 96, seed, 12.0, 100000.0, s32);
  }
}

// A detector's size, in 16 bits, the case that matters.
TEST(spots_dext_stream_detector) {
  dext_stream_scratch<std::uint16_t> scratch;
  compare<std::uint16_t>(3262, 3108, 99, 1.5, 1.0, scratch);
}

TEST(spots_decompress_rows) {
  for (const auto &s : std::vector<std::array<std::size_t, 2>>{
           {1, 1}, {3, 5}, {17, 33}, {64, 96}, {101, 203}}) {
    every_chunk<std::uint16_t>(s[0], s[1]);
    every_chunk<std::uint32_t>(s[0], s[1]);
  }
}

// A chunk that does not describe the frame is refused at open, in image()'s
// words; a damaged one when its block is reached; and what dext_stream() had
// emitted is not left behind.
TEST(spots_decompress_rows_refusals) {
  const std::size_t h = 40, w = 50;
  const std::vector<std::uint16_t> f = make<std::uint16_t>(h, w, 5, 2.0);
  const std::vector<std::uint8_t> chunk =
      bslz4_chunk(f.data(), h * w, 2, 64);
  mxi::decompress::Rows rows;

  const auto message = [&](auto &&call) -> std::string {
    try {
      call();
    } catch (const std::runtime_error &e) {
      return e.what();
    }
    return "";
  };
  std::vector<std::uint8_t> out(h * w * 4);
  // The wrong bit depth: the header says otherwise, for both readers alike.
  const std::string a = message([&] {
    mxi::decompress::image(chunk, "bslz4", 32, h, w, out);
  });
  const std::string b =
      message([&] { rows.open(chunk, "bslz4", 32, h, w); });
  check::is_true(!a.empty() && a == b, "header refused alike: '" + a +
                                           "' and '" + b + "'");
  check::is_true(!message([&] { rows.open(chunk, "zstd", 16, h, w); }).empty(),
                 "an unknown algorithm refused");

  // Cut short: open is content, a row past the cut is not.
  const std::vector<std::uint8_t> cut(chunk.begin(),
                                      chunk.begin() +
                                          static_cast<std::ptrdiff_t>(
                                              chunk.size() / 2));
  rows.open(cut, "bslz4", 16, h, w);
  std::vector<std::uint8_t> row(w * 2);
  const std::string broken = message([&] {
    for (std::size_t y = 0; y < h; ++y)
      rows.next(row.data());
  });
  check::is_true(!broken.empty(), "a truncated chunk refused");

  rows.open(cut, "bslz4", 16, h, w);
  std::vector<SignalPixel> signal(3);
  dext_stream_scratch<std::uint16_t> scratch;
  const DextRows<std::uint16_t> source = [&](std::size_t, std::uint16_t *r) {
    rows.next(reinterpret_cast<std::uint8_t *>(r));
  };
  const std::string thrown = message(
      [&] { dext_stream<std::uint16_t>(source, signal, h, w, scratch); });
  check::is_true(!thrown.empty(), "dext_stream passes the error on");
  check::equal(static_cast<std::int64_t>(signal.size()), 0,
               "and leaves no signal behind");

  std::vector<SignalPixel> none;
  check::equal(dext_stream<std::uint16_t>(source, none, 0, w, scratch), -1,
               "an empty frame refused, as dext");
}
