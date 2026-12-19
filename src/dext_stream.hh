// The extended dispersion threshold, row by row: dext() without the frame.
//
// dext() builds three summed-area tables the size of the frame, a mask, an
// eroded mask, and two of the tables again: at 16 bits 14 bytes a pixel of
// scratch, 26 at 32, which on a 16M detector is 253 or 470 MB a thread, all
// of it through memory several times a frame. Here the frame arrives a row at
// a time -- from decompress::Rows, a block of the chunk at a time -- and each
// of the three windows is a running sum down the columns over a ring of the
// rows it needs, then along the row: O(width x rows), some 30 rows, which on a
// 4148-pixel-wide detector stays in cache. The structure is quickening's
// (github.com/ndevenish/quickening, crates/spotfinder/src/cpu/dispersion.rs);
// the arithmetic is dext()'s.
//
// The three stages run a fixed number of rows behind the newest:
//
//   stage 0, at row a = t - 3: count, sum and sum of squares over the 7 x 7
//     window, the dispersion test -> non-background, or masked
//   stage 1, at row b = a - 2: the erosion, the 5 x 5 box all non-background
//   stage 2, at row c = b - 5: the background's count and sum over 11 x 11,
//     the Poisson test where it can pass, and the pixel emitted
//
// The sums are in dext()'s accumulator type and wrap as its tables do: the
// summed-area identity holds modulo 2^32 or 2^64 and so does a running sum,
// so a window is the same value either way, the wrapped sum of squares
// included. The tests are written as dext() writes them. The signal pixels
// therefore agree with dext()'s in every field, the background's bits too,
// and come out in raster order as they do.

#ifndef MXI_DEXT_STREAM_HH
#define MXI_DEXT_STREAM_HH

#include <cstddef>
#include <cstdint>
#include <functional>
#include <vector>

#include "dext.hh"
#include "signal_pixel.hh"

// Rows of a frame, asked for once each and in order, 0 to height - 1: fill
// `row`, `width` pixels, with row `y`. May throw; the exception reaches the
// caller of dext_stream(), with what it had emitted cleared.
template <typename T>
using DextRows = std::function<void(std::size_t y, T *row)>;

// Rings of rows and a row's worth of sums. Kept per thread and reused: after
// the first frame of a width nothing is allocated.
template <typename T> struct dext_stream_scratch {
  using W = accumulator_t<T>;
  std::vector<T> values;                // the frame's last rows
  std::vector<std::uint8_t> signal0;    // stage 0: non-background or masked
  std::vector<std::uint8_t> across;     // signal0 ANDed along the row
  std::vector<std::uint8_t> eroded;     // stage 1's output
  std::vector<W> col_m, col_i, col_i2;  // stage 0's sums down the columns
  std::vector<W> pre_m, pre_i, pre_i2;  // and along the row, prefixed
  std::vector<W> win_m, win_i, win_i2;  // stage 0's windows, a row of them
  std::vector<W> bg_m, bg_i;            // stage 2's down the columns
  std::vector<W> bgp_m, bgp_i;          // and along the row
  std::vector<std::uint8_t> down;       // stage 1's AND down the columns
  std::vector<std::uint32_t> zeros;     // background pixels along the row,
                                        // prefixed, for the erosion's AND
};

// Bytes a scratch occupies for a frame `width` wide, for logging.
template <typename T>
constexpr std::size_t dext_stream_scratch_bytes(std::size_t width);

// dext(), the frame given as rows. The same return values: 0, or -1 if the
// frame is empty or too large for 32-bit indices. `signal_out` is cleared,
// then filled ascending by index.
template <typename T>
std::int32_t dext_stream(const DextRows<T> &rows,
                         std::vector<SignalPixel> &signal_out,
                         std::size_t height, std::size_t width,
                         dext_stream_scratch<T> &scratch);

// The ring depths, in rows: what each stage holds behind the newest row.
namespace dext_stream_rings {
constexpr std::size_t kValues = 17; // a stage 2 row is 10 behind, its window
                                    // 6 further back to leave
constexpr std::size_t kSignal0 = 5; // the erosion's 5 rows
constexpr std::size_t kEroded = 12; // stage 2's 11 rows and the one leaving
} // namespace dext_stream_rings

template <typename T>
constexpr std::size_t dext_stream_scratch_bytes(std::size_t width) {
  using W = accumulator_t<T>;
  namespace r = dext_stream_rings;
  return width * (r::kValues * sizeof(T) + (2 * r::kSignal0 + r::kEroded + 1) +
                  13 * sizeof(W) + sizeof(std::uint32_t));
}

extern template std::int32_t
dext_stream<std::uint16_t>(const DextRows<std::uint16_t> &,
                           std::vector<SignalPixel> &, std::size_t, std::size_t,
                           dext_stream_scratch<std::uint16_t> &);
extern template std::int32_t
dext_stream<std::uint32_t>(const DextRows<std::uint32_t> &,
                           std::vector<SignalPixel> &, std::size_t, std::size_t,
                           dext_stream_scratch<std::uint32_t> &);

#endif // MXI_DEXT_STREAM_HH
