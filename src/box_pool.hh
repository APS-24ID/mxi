// Shoeboxes' arrays, kept from the boxes that are done for the ones to come.
//
// A run opens and lets go a million boxes, a few tens of kB each, some twenty
// thousand a chunk of frames. Freed one after another on one thread it was
// slow; freed on 36 at once they queued on one lock in macOS's allocator, which
// returns blocks of that size to a list all threads share: a third of
// profile fitting's wall and more again in holding the boxes, by a sample of
// Graeme's M5 Ultra (29 December). Not freed at all, neither matters, nor does
// the system clear the pages again for the next chunk's.
//
// Kept by size, eight sizes to a doubling, and every array made with its size's
// whole room, so any one kept under a size serves any box of it: a small box
// never holds a large one's array, and room is some 6 per cent over what is
// asked, 12.5 at most.

#pragma once

#include <algorithm>
#include <array>
#include <atomic>
#include <bit>
#include <cstddef>
#include <cstdint>
#include <utility>
#include <vector>

#include "shoebox.hh"

namespace mxi {

class BoxPool {
public:
  //: The smallest size with room for `voxels`.
  static std::size_t size_for(std::size_t voxels) {
    if (voxels <= 8)
      return 0;
    std::size_t shift = 0;
    const std::size_t bits =
        static_cast<std::size_t>(std::bit_width(voxels - 1));
    if (bits > 4)
      shift = bits - 4;
    // 8 to 16 of 2^shift, and 16 of them is the next shift's 8.
    const std::size_t steps =
        (voxels + (static_cast<std::size_t>(1) << shift) - 1) >> shift;
    return shift * 8 + (steps - 8);
  }
  //: What a size holds, in voxels.
  static std::size_t room_of(std::size_t size) {
    return (8 + size % 8) << (size / 8);
  }

  //: Arrays with room for `voxels` put in `box`, empty, from those kept or
  //: new. From any threads at once, but not at once with give(); done() before
  //: the next give().
  void take(std::size_t voxels, Shoebox *box) {
    const std::size_t size = size_for(voxels);
    values_.take(size, &box->data);
    values_.take(size, &box->background);
    masks_.take(size, &box->mask);
  }

  //: After the takes, on one thread: what was taken struck off.
  void done() {
    values_.done();
    masks_.done();
  }

  //: A box that is done with, its arrays kept and the box left empty, as one
  //: never built is; one thread at a time. An array never made, or moved from,
  //: is nothing to keep.
  void give(Shoebox *box) {
    values_.give(&box->data);
    give_background(box);
    masks_.give(&box->mask);
  }

  //: Its background alone: a box waiting for its fit has no use for it. It may
  //: be the next box's values: both are floats, a voxel each. (Kept apart, a
  //: chunk's backgrounds lay idle while its boxes waited: 635 MB to 880 on
  //: ins10.)
  void give_background(Shoebox *box) { values_.give(&box->background); }

  //: What is kept, in bytes.
  double bytes() const { return values_.bytes() + masks_.bytes(); }

private:
  //: Up to 2^34 voxels; an array beyond is made and freed as any is.
  static constexpr std::size_t kSizes = 256;

  template <typename Array> class Kept {
  public:
    void take(std::size_t size, Array *into) {
      if (size < kSizes) {
        const std::size_t n = taken_[size].fetch_add(1);
        std::vector<Array> &kept = kept_[size];
        if (n < kept.size())
          *into = std::move(kept[kept.size() - 1 - n]);
      }
      into->reserve(room_of(size));
    }
    void done() {
      for (std::size_t s = 0; s < kSizes; ++s)
        kept_[s].resize(kept_[s].size() -
                        std::min(kept_[s].size(), taken_[s].exchange(0)));
    }
    void give(Array *from) {
      Array array;
      array.swap(*from);
      if (array.capacity() < room_of(0))
        return;
      // The largest size it has all the room of.
      std::size_t size = size_for(array.capacity());
      if (room_of(size) > array.capacity())
        --size;
      if (size >= kSizes)
        return;
      array.clear();
      kept_[size].push_back(std::move(array));
    }
    double bytes() const {
      double sum = 0.0;
      for (const std::vector<Array> &kept : kept_)
        for (const Array &a : kept)
          sum += static_cast<double>(a.capacity() *
                                     sizeof(typename Array::value_type));
      return sum;
    }

  private:
    std::array<std::vector<Array>, kSizes> kept_;
    std::array<std::atomic<std::size_t>, kSizes> taken_{};
  };

  Kept<Voxels> values_; // data and backgrounds
  Kept<std::vector<std::uint8_t>> masks_;
};

} // namespace mxi
