#include "dext_stream.hh"

#include <algorithm>
#include <cstdint>
#include <cstring>
#include <cmath>
#include <limits>

// region: DISPERSION EXTENDED, STREAMED
//
// Every pass below is over one row, a function of its own taking restrict
// pointers and not inlined, written so that the compiler sees no aliasing it
// need fear and no branch, and vectorises it. quickening measured its row
// passes at half the speed inlined into one loop; GCC here would vectorise
// none of the window or test loops written as lambdas over captured pointers.

#if defined(_MSC_VER)
#define MXI_NOINLINE __declspec(noinline)
#else
#define MXI_NOINLINE __attribute__((noinline))
#endif

namespace {

// dext.cc's two tests, written as it writes them, operand for operand: stage
// 0's dispersion test over a window of m valid pixels summing to s with
// squares summing to s2 (the caller has m >= 2), and stage 2's Poisson test of
// a count against its background's mean. dext.cc is given code and keeps its
// own copies (docs/spots_notes.md); the GPU kernels and dext_fused.hh write
// theirs the same way. Where a compiler fuses a multiply and an add -- arm64,
// not the x86 builds -- the same expression is expected to be fused alike,
// and the tests here are what says so on such a machine.
template <typename R> inline bool dispersion_test(R m, R s, R s2) {
  const R sigma_b = R(6.0);
  return (m * s2 - s * s - s * (m - R(1))) >
         (s * sigma_b * std::sqrt(R(2) * (m - R(1))));
}

template <typename R> inline bool poisson_test(R p, R mean) {
  const R sigma_s = R(3.0);
  return p >= (mean + sigma_s * std::sqrt(mean));
}

// An accumulator's value in R, correctly rounded, as static_cast<R> gives it.
// For 32 bits to float, in two exact halves added once: the one rounding is
// the conversion's, so the float is static_cast<float>'s to the bit, and
// unlike it -- which x86 has no instruction for below AVX-512, and which GCC
// therefore compiles to a branch -- it vectorises.
template <typename R, typename W> inline R to_real(W w) {
  if constexpr (sizeof(W) == 4 && sizeof(R) == 4) {
    const R high = static_cast<R>(static_cast<std::int32_t>(w >> 16));
    const R low = static_cast<R>(static_cast<std::int32_t>(w & 0xffffu));
    return high * R(65536) + low;
  } else {
    return static_cast<R>(w);
  }
}

// Running sums along a row: out[0] = 0, out[x + 1] = out[x] + in[x], in W,
// wrapping as dext()'s tables wrap. A window [lo, hi) is out[hi] - out[lo].
template <typename W>
MXI_NOINLINE void prefix(const W *__restrict in, W *__restrict out,
                         std::size_t n) {
  W sum = 0;
  out[0] = 0;
  for (std::size_t x = 0; x < n; ++x) {
    sum += in[x];
    out[x + 1] = sum;
  }
}

// Stage 0's sums down the columns, a row in or out. A masked pixel adds
// nothing, as in dext()'s first table.
template <typename T, typename W>
MXI_NOINLINE void columns0(const T *__restrict row, W *__restrict m,
                           W *__restrict i, W *__restrict i2, std::size_t n,
                           T masked, bool add) {
  if (add) {
    for (std::size_t x = 0; x < n; ++x) {
      const W valid = row[x] < masked ? W(1) : W(0);
      const W p = valid * static_cast<W>(row[x]);
      m[x] += valid;
      i[x] += p;
      i2[x] += p * p;
    }
  } else {
    for (std::size_t x = 0; x < n; ++x) {
      const W valid = row[x] < masked ? W(1) : W(0);
      const W p = valid * static_cast<W>(row[x]);
      m[x] -= valid;
      i[x] -= p;
      i2[x] -= p * p;
    }
  }
}

// Stage 2's: the background, valid and not eroded, as dext()'s second
// tables.
template <typename T, typename W>
MXI_NOINLINE void columns2(const T *__restrict row,
                           const std::uint8_t *__restrict eroded,
                           W *__restrict m, W *__restrict i, std::size_t n,
                           T masked, bool add) {
  if (add) {
    for (std::size_t x = 0; x < n; ++x) {
      const W valid = ((row[x] < masked) & (eroded[x] == 0)) ? W(1) : W(0);
      m[x] += valid;
      i[x] += valid * static_cast<W>(row[x]);
    }
  } else {
    for (std::size_t x = 0; x < n; ++x) {
      const W valid = ((row[x] < masked) & (eroded[x] == 0)) ? W(1) : W(0);
      m[x] -= valid;
      i[x] -= valid * static_cast<W>(row[x]);
    }
  }
}

// Windows of half-width k along a row from its prefix sums: clipped at the
// two ends, and between them a difference of two loads k + 1 and k from x.
template <typename W>
MXI_NOINLINE void windows(const W *__restrict pre, W *__restrict out,
                          std::size_t n, std::size_t k) {
  const std::size_t inner_end = n > k + 1 ? n - k - 1 : 0;
  const std::size_t inner_begin = std::min(k, inner_end);
  const auto edge = [&](std::size_t x) {
    const std::size_t lo = x >= k ? x - k : 0;
    const std::size_t hi = x + k + 1 < n ? x + k + 1 : n;
    out[x] = pre[hi] - pre[lo];
  };
  for (std::size_t x = 0; x < inner_begin; ++x)
    edge(x);
  const W *__restrict ahead = pre + k + 1;
  for (std::size_t x = inner_begin; x < inner_end; ++x)
    out[x] = ahead[x] - pre[x - k];
  for (std::size_t x = std::max(inner_begin, inner_end); x < n; ++x)
    edge(x);
}

// Stage 0's test on every pixel of a row, without a branch: where a window
// holds fewer than two pixels the test is evaluated (on a square root of a
// negative, perhaps) and its answer discarded, where dext() does not evaluate
// it at all. The same expression in the same type, element by element: the
// same answer where it is kept.
template <typename T, typename W, typename R>
MXI_NOINLINE void dispersion_row(const W *__restrict m, const W *__restrict i,
                                 const W *__restrict i2,
                                 const T *__restrict row,
                                 std::uint8_t *__restrict out, std::size_t n,
                                 T masked) {
  for (std::size_t x = 0; x < n; ++x) {
    const bool signal = dispersion_test(
        to_real<R>(m[x]), to_real<R>(i[x]), to_real<R>(i2[x]));
    out[x] = static_cast<std::uint8_t>((static_cast<int>(m[x] >= 2) &
                                        static_cast<int>(signal)) |
                                       static_cast<int>(row[x] >= masked));
  }
}

// The erosion along a row: whether x - r .. x + r, clipped to the row, is all
// non-background, from a prefix count of the background pixels.
MXI_NOINLINE void erode_along(const std::uint8_t *__restrict signal0,
                              std::uint32_t *__restrict zeros,
                              std::uint8_t *__restrict out, std::size_t n,
                              std::size_t r) {
  zeros[0] = 0;
  std::uint32_t count = 0;
  for (std::size_t x = 0; x < n; ++x) {
    count += signal0[x] == 0 ? 1u : 0u;
    zeros[x + 1] = count;
  }
  const std::size_t inner_end = n > r + 1 ? n - r - 1 : 0;
  const std::size_t inner_begin = std::min(r, inner_end);
  const auto edge = [&](std::size_t x) {
    const std::size_t lo = x >= r ? x - r : 0;
    const std::size_t hi = x + r + 1 < n ? x + r + 1 : n;
    out[x] = zeros[hi] == zeros[lo] ? 1 : 0;
  };
  for (std::size_t x = 0; x < inner_begin; ++x)
    edge(x);
  const std::uint32_t *__restrict ahead = zeros + r + 1;
  for (std::size_t x = inner_begin; x < inner_end; ++x)
    out[x] = ahead[x] == zeros[x - r] ? 1 : 0;
  for (std::size_t x = std::max(inner_begin, inner_end); x < n; ++x)
    edge(x);
}

MXI_NOINLINE void and_into(std::uint8_t *__restrict into,
                           const std::uint8_t *__restrict row, std::size_t n) {
  for (std::size_t x = 0; x < n; ++x)
    into[x] &= row[x];
}

// A masked pixel is eroded, as in dext(); any other is where the 5 x 5 box is
// all non-background.
template <typename T>
MXI_NOINLINE void eroded_row(const T *__restrict row,
                             const std::uint8_t *__restrict down,
                             std::uint8_t *__restrict out, std::size_t n,
                             T masked) {
  for (std::size_t x = 0; x < n; ++x)
    out[x] = row[x] >= masked ? 1 : down[x];
}

// Where stage 2's test can pass: a counting pixel, neither masked nor zero,
// that survived the erosion. One byte a pixel, so that the scan after it
// passes over eight at a time where there are none, which is nearly
// everywhere.
template <typename T>
MXI_NOINLINE void candidates(const T *__restrict row,
                             const std::uint8_t *__restrict eroded,
                             std::uint8_t *__restrict out, std::size_t n,
                             T masked) {
  for (std::size_t x = 0; x < n; ++x)
    out[x] = static_cast<std::uint8_t>(static_cast<int>(row[x] < masked) &
                                       static_cast<int>(row[x] > 0) &
                                       static_cast<int>(eroded[x] != 0));
}

} // namespace

template <typename T>
std::int32_t dext_stream(const DextRows<T> &rows,
                         std::vector<SignalPixel> &signal_out,
                         std::size_t height, std::size_t width,
                         dext_stream_scratch<T> &scratch) {
  using W = accumulator_t<T>;
  using R = real_t<T>;
  namespace rings = dext_stream_rings;

  signal_out.clear();
  if (!rows || height == 0 || width == 0)
    return -1;
  // As dext(): every index fits std::int32_t.
  const std::size_t i32max =
      static_cast<std::size_t>(std::numeric_limits<std::int32_t>::max());
  if (height > i32max / width || height * width > i32max)
    return -1;

  const std::size_t ny = height, nx = width;
  const T masked = static_cast<T>(std::numeric_limits<T>::max() - 1);

  // The windows' half-widths, as dext() has them: 3 for stage 0, the erosion
  // 3 - 1, stage 0's plus 2 for stage 2.
  constexpr std::size_t k0 = 3, er = 2, k2 = 5;
  // How far each stage runs behind the newest row.
  constexpr std::size_t lag0 = k0, lag1 = lag0 + er, lag2 = lag1 + k2;

  dext_stream_scratch<T> &s = scratch;
  s.values.resize(rings::kValues * nx);
  s.signal0.resize(rings::kSignal0 * nx);
  s.across.resize(rings::kSignal0 * nx);
  s.eroded.resize(rings::kEroded * nx);
  s.down.resize(nx);
  s.zeros.resize(nx + 1);
  for (auto *v : {&s.col_m, &s.col_i, &s.col_i2, &s.bg_m, &s.bg_i})
    v->assign(nx, W(0));
  for (auto *v : {&s.pre_m, &s.pre_i, &s.pre_i2, &s.bgp_m, &s.bgp_i})
    v->resize(nx + 1);
  for (auto *v : {&s.win_m, &s.win_i, &s.win_i2})
    v->resize(nx);

  const auto value_row = [&](std::size_t y) {
    return s.values.data() + (y % rings::kValues) * nx;
  };
  const auto signal0_row = [&](std::size_t y) {
    return s.signal0.data() + (y % rings::kSignal0) * nx;
  };
  const auto across_row = [&](std::size_t y) {
    return s.across.data() + (y % rings::kSignal0) * nx;
  };
  const auto erosion_row = [&](std::size_t y) {
    return s.eroded.data() + (y % rings::kEroded) * nx;
  };

  try {
    for (std::size_t t = 0; t < ny + lag2; ++t) {
      // The newest row, into the ring and stage 0's columns.
      if (t < ny) {
        T *const row = value_row(t);
        rows(t, row);
        columns0<T, W>(row, s.col_m.data(), s.col_i.data(), s.col_i2.data(),
                       nx, masked, true);
      }

      // Stage 0 at row a: rows a - 3 to a + 3 in the columns, the last of
      // them added above (or past the frame); the one before the window
      // leaves now.
      if (t >= lag0 && t - lag0 < ny) {
        const std::size_t a = t - lag0;
        if (a >= k0 + 1)
          columns0<T, W>(value_row(a - k0 - 1), s.col_m.data(),
                         s.col_i.data(), s.col_i2.data(), nx, masked, false);
        prefix(s.col_m.data(), s.pre_m.data(), nx);
        prefix(s.col_i.data(), s.pre_i.data(), nx);
        prefix(s.col_i2.data(), s.pre_i2.data(), nx);
        windows(s.pre_m.data(), s.win_m.data(), nx, k0);
        windows(s.pre_i.data(), s.win_i.data(), nx, k0);
        windows(s.pre_i2.data(), s.win_i2.data(), nx, k0);
        std::uint8_t *const out = signal0_row(a);
        dispersion_row<T, W, R>(s.win_m.data(), s.win_i.data(),
                                s.win_i2.data(), value_row(a), out, nx,
                                masked);
        erode_along(out, s.zeros.data(), across_row(a), nx, er);
      }

      // Stage 1 at row b: the erosion over rows b - 2 to b + 2, clipped to
      // the frame.
      if (t >= lag1 && t - lag1 < ny) {
        const std::size_t b = t - lag1;
        const std::size_t first = b >= er ? b - er : 0;
        const std::size_t last = std::min(b + er, ny - 1);
        std::copy_n(across_row(first), nx, s.down.data());
        for (std::size_t y = first + 1; y <= last; ++y)
          and_into(s.down.data(), across_row(y), nx);
        const T *const row = value_row(b);
        std::uint8_t *const out = erosion_row(b);
        eroded_row(row, s.down.data(), out, nx, masked);
        columns2<T, W>(row, out, s.bg_m.data(), s.bg_i.data(), nx, masked,
                       true);
      }

      // Stage 2 at row c: the background over rows c - 5 to c + 5, the last
      // added by stage 1 above; the one before the window leaves now. The
      // test only where it can pass -- a counting pixel that survived the
      // erosion, a few in a frame -- so the windows are taken there alone,
      // and the mean, as dext() computes it only there too.
      if (t >= lag2 && t - lag2 < ny) {
        const std::size_t c = t - lag2;
        if (c >= k2 + 1)
          columns2<T, W>(value_row(c - k2 - 1), erosion_row(c - k2 - 1),
                         s.bg_m.data(), s.bg_i.data(), nx, masked, false);
        const W *const bg_m = s.bgp_m.data();
        const W *const bg_i = s.bgp_i.data();
        prefix(s.bg_m.data(), s.bgp_m.data(), nx);
        prefix(s.bg_i.data(), s.bgp_i.data(), nx);
        const T *const row = value_row(c);
        std::uint8_t *const candidate = s.down.data(); // stage 1's, done with
        candidates(row, erosion_row(c), candidate, nx, masked);
        const std::size_t base = c * nx;
        for (std::size_t x = 0; x < nx; ++x) {
          if (x + 8 <= nx && x % 8 == 0) {
            std::uint64_t eight = 0;
            std::memcpy(&eight, candidate + x, 8);
            if (eight == 0) {
              x += 7;
              continue;
            }
          }
          if (!candidate[x])
            continue;
          const T p = row[x];
          const std::size_t lo = x >= k2 ? x - k2 : 0;
          const std::size_t hi = x + k2 + 1 < nx ? x + k2 + 1 : nx;
          const W m_sum = bg_m[hi] - bg_m[lo];
          const W i_sum = bg_i[hi] - bg_i[lo];
          const R mean =
              m_sum >= 2 ? static_cast<R>(i_sum) / static_cast<R>(m_sum) : R(0);
          if (poisson_test(static_cast<R>(p), mean)) {
            SignalPixel pixel;
            pixel.index = static_cast<std::uint32_t>(base + x);
            pixel.value = static_cast<std::uint32_t>(p);
            pixel.background = static_cast<float>(mean);
            pixel.population = static_cast<std::uint16_t>(m_sum);
            pixel.reserved = 0;
            signal_out.push_back(pixel);
          }
        }
      }
    }
  } catch (...) {
    signal_out.clear();
    throw;
  }
  return 0;
}

template std::int32_t
dext_stream<std::uint16_t>(const DextRows<std::uint16_t> &,
                           std::vector<SignalPixel> &, std::size_t, std::size_t,
                           dext_stream_scratch<std::uint16_t> &);
template std::int32_t
dext_stream<std::uint32_t>(const DextRows<std::uint32_t> &,
                           std::vector<SignalPixel> &, std::size_t, std::size_t,
                           dext_stream_scratch<std::uint32_t> &);
