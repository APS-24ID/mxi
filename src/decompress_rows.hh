// One image's rows, in order, from its compressed chunk: the frame
// decompressed a block at a time rather than all at once.
//
// decompress::image() writes the whole frame -- 36 MB at 16 bits on a 16M
// detector, 72 at 32 -- and the threshold then reads it back, so every pixel
// goes out to memory and in again. A bitshuffle chunk is a header and a run
// of blocks, each compressed on its own (8 KB of pixels by default: 4096 at
// 16 bits, 2048 at 32), so the frame can be handed over a row at a time with
// one block's worth decoded at once, all of it in cache. dext_stream() takes
// rows this way. The idea, and the format's walk, are those of quickening's
// streamed decode (github.com/ndevenish/quickening, docs/ingest.md section 2,
// crates/codecs/src/bslz4.rs), written again here against bitshuffle's own C.
//
// Blocks and rows do not line up, so a row may come from the end of one block
// and the start of the next. The bytes are image()'s exactly: the same LZ4,
// the same bit transpose, the same raw tail of fewer than eight elements, and
// the same checks of the filter header, made before any row is given out.
//
// bitshuffle+LZ4 ("bslz4"), plain LZ4 ("lz4") and uncompressed chunks (""),
// as image() takes them.

#ifndef MXI_DECOMPRESS_ROWS_HH
#define MXI_DECOMPRESS_ROWS_HH

#include <cstddef>
#include <cstdint>
#include <span>
#include <string_view>
#include <vector>

namespace mxi::decompress {

class Rows {
public:
  // A frame's chunk, as image() takes it. Throws std::runtime_error, with
  // image()'s words, if the chunk does not describe the frame. `data` must
  // outlive the rows read from it. A Rows may be opened again for the next
  // frame and keeps its buffers.
  void open(std::span<const std::uint8_t> data, std::string_view algorithm,
            std::uint32_t bit_depth, std::size_t height, std::size_t width);

  // The next row's bytes, width * bit_depth / 8 of them, into `out`. Throws
  // std::runtime_error if the chunk runs out or a block does not decode -- a
  // damaged chunk is found when its block is reached, not before.
  void next(std::uint8_t *out);

  std::size_t row_bytes() const { return row_bytes_; }

private:
  enum class Kind { raw, bslz4, lz4 };

  // The next block of the chunk into block_; or, for a raw chunk, nothing.
  void refill();

  Kind kind_ = Kind::raw;
  std::span<const std::uint8_t> data_;
  std::size_t element_ = 0;   // bytes a pixel
  std::size_t row_bytes_ = 0; // bytes a row
  std::size_t total_ = 0;     // bytes in the frame
  std::size_t decoded_ = 0;   // bytes of the frame decoded into block_ so far
  std::size_t read_ = 0;      // offset in data_ of the next block's prefix
  std::size_t block_ = 0;     // bslz4: elements a block; lz4: bytes a block
  std::size_t blocks_ = 0;    // blocks decoded, for the messages

  std::vector<std::uint8_t> buffer_, lz4_; // a block decoded, and before the
                                           // bit transpose
  std::size_t have_ = 0;                   // bytes of buffer_ that are a block
  std::size_t at_ = 0;                     // of which handed out
};

} // namespace mxi::decompress

#endif // MXI_DECOMPRESS_ROWS_HH
