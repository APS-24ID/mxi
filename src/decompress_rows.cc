#include "decompress_rows.hh"

#include <bitshuffle_core.h>
#include <bitshuffle_internals.h>
#include <lz4.h>

#include <cstring>
#include <stdexcept>
#include <string>

#include "decompress.hh"

namespace mxi::decompress {
namespace {

// The filter header, as decompress.cc reads it: eight bytes of uncompressed
// size and four of block size, big-endian, both in bytes.
constexpr std::size_t kFilterHeader = 12;
// bitshuffle's blocks are multiples of eight elements; the last fewer than
// eight of a chunk are stored as they are.
constexpr std::size_t kBlockedMult = BSHUF_BLOCKED_MULT;

std::uint32_t big_endian_32(const std::uint8_t *p) {
  return (std::uint32_t{p[0]} << 24) | (std::uint32_t{p[1]} << 16) |
         (std::uint32_t{p[2]} << 8) | std::uint32_t{p[3]};
}

std::string fail(const char *what, std::int64_t code) {
  return std::string(what) + " failed with code " + std::to_string(code);
}

} // namespace

void Rows::open(std::span<const std::uint8_t> data, std::string_view algorithm,
                std::uint32_t bit_depth, std::size_t height, std::size_t width) {
  data_ = data;
  element_ = bit_depth / 8;
  row_bytes_ = width * element_;
  total_ = frame_bytes(height, width, bit_depth);
  decoded_ = read_ = have_ = at_ = blocks_ = 0;
  if (element_ == 0)
    throw std::runtime_error("output buffer too small for the frame");

  if (algorithm.empty()) {
    if (data.size() != total_)
      throw std::runtime_error("uncompressed frame is " +
                               std::to_string(data.size()) +
                               " bytes, expected " + std::to_string(total_));
    kind_ = Kind::raw;
    return;
  }

  // As image(): the header first, the cheapest check that the pointer, the
  // dimensions and the bit depth agree.
  if (data.size() < kFilterHeader)
    throw std::runtime_error("too short for a filter header");
  std::uint64_t size = 0;
  for (std::size_t i = 0; i < 8; ++i)
    size = (size << 8) | data[i];
  const std::uint32_t block = big_endian_32(data.data() + 8);
  if (size != total_)
    throw std::runtime_error(
        "filter header says " + std::to_string(size) +
        " bytes uncompressed, expected " + std::to_string(total_));
  read_ = kFilterHeader;

  if (algorithm == "bslz4") {
    kind_ = Kind::bslz4;
    // As bshuf_decompress_lz4 called by image(): the header's block size in
    // elements, bitshuffle's default for none, a multiple of eight.
    block_ = block / element_;
    if (block_ == 0)
      block_ = bshuf_default_block_size(element_);
    if (block_ % kBlockedMult != 0)
      throw std::runtime_error(fail("bitshuffle decompression", -81));
  } else if (algorithm == "lz4") {
    kind_ = Kind::lz4;
    block_ = block > 0 ? block : total_;
  } else {
    throw std::runtime_error("unknown compression algorithm " +
                             std::string(algorithm));
  }
  const std::size_t bytes = kind_ == Kind::bslz4 ? block_ * element_ : block_;
  if (buffer_.size() < bytes)
    buffer_.resize(bytes);
  if (kind_ == Kind::bslz4 && lz4_.size() < bytes)
    lz4_.resize(bytes);
}

void Rows::refill() {
  const std::size_t remaining = total_ - decoded_;
  if (remaining == 0)
    throw std::runtime_error("the chunk has no more rows");
  const std::uint8_t *in = data_.data();
  have_ = at_ = 0;

  if (kind_ == Kind::bslz4) {
    const std::size_t left = remaining / element_;
    // A full block, or the last one cut to a multiple of eight, or the raw
    // tail: bshuf_blocked_wrap_fun's order.
    std::size_t elements = left >= block_ ? block_ : left / kBlockedMult *
                                                         kBlockedMult;
    if (elements == 0) {
      if (read_ + remaining > data_.size())
        throw std::runtime_error("bitshuffle data truncated in its last " +
                                 std::to_string(left) + " pixels");
      std::memcpy(buffer_.data(), in + read_, remaining);
      read_ += remaining;
      have_ = remaining;
      decoded_ += remaining;
      return;
    }
    const std::size_t bytes = elements * element_;
    if (read_ + 4 > data_.size())
      throw std::runtime_error("bitshuffle data truncated at block " +
                               std::to_string(blocks_));
    const std::uint32_t compressed = big_endian_32(in + read_);
    read_ += 4;
    if (compressed > data_.size() - read_ || compressed > 0x7fffffffu)
      throw std::runtime_error("bitshuffle block " + std::to_string(blocks_) +
                               " runs past the end of the chunk");
    const std::int32_t produced = LZ4_decompress_safe(
        reinterpret_cast<const char *>(in + read_),
        reinterpret_cast<char *>(lz4_.data()),
        static_cast<std::int32_t>(compressed),
        static_cast<std::int32_t>(bytes));
    if (produced < 0)
      throw std::runtime_error(fail("bitshuffle decompression", produced));
    if (static_cast<std::size_t>(produced) != bytes)
      throw std::runtime_error(fail("bitshuffle decompression", -91));
    const std::int64_t transposed =
        bshuf_untrans_bit_elem(lz4_.data(), buffer_.data(), elements, element_);
    if (transposed < 0)
      throw std::runtime_error(fail("bitshuffle decompression", transposed));
    read_ += compressed;
    have_ = bytes;
    decoded_ += bytes;
    ++blocks_;
    return;
  }

  // Plain LZ4, as decompress.cc's lz4_blocks: a block a prefix, each at most
  // the header's block size.
  if (read_ + 4 > data_.size())
    throw std::runtime_error("lz4 data truncated");
  const std::uint32_t compressed = big_endian_32(in + read_);
  read_ += 4;
  if (compressed == 0 || compressed > data_.size() - read_ ||
      compressed > 0x7fffffffu)
    throw std::runtime_error("lz4 block size out of range");
  const std::size_t expected = remaining < block_ ? remaining : block_;
  const std::int32_t produced = LZ4_decompress_safe(
      reinterpret_cast<const char *>(in + read_),
      reinterpret_cast<char *>(buffer_.data()),
      static_cast<std::int32_t>(compressed),
      static_cast<std::int32_t>(expected));
  if (produced < 0)
    throw std::runtime_error(fail("lz4 decompression", produced));
  if (produced == 0)
    throw std::runtime_error("lz4 block " + std::to_string(blocks_) +
                             " decompressed to nothing");
  read_ += compressed;
  have_ = static_cast<std::size_t>(produced);
  decoded_ += have_;
  ++blocks_;
}

void Rows::next(std::uint8_t *out) {
  if (kind_ == Kind::raw) {
    if (decoded_ + row_bytes_ > total_)
      throw std::runtime_error("the chunk has no more rows");
    std::memcpy(out, data_.data() + decoded_, row_bytes_);
    decoded_ += row_bytes_;
    return;
  }
  std::size_t wanted = row_bytes_;
  while (wanted > 0) {
    if (at_ == have_)
      refill();
    const std::size_t take = have_ - at_ < wanted ? have_ - at_ : wanted;
    std::memcpy(out, buffer_.data() + at_, take);
    out += take;
    at_ += take;
    wanted -= take;
  }
}

} // namespace mxi::decompress
