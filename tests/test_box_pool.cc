// The arrays of finished shoeboxes kept for the next (box_pool.hh).

#include <atomic>
#include <cstdint>
#include <set>
#include <utility>
#include <vector>

#include "box_pool.hh"
#include "check.hh"
#include "parallel.hh"

using namespace mxi;

namespace {

Shoebox filled(BoxPool *pool, std::int32_t nx, std::int32_t ny,
               std::int32_t nz) {
  Shoebox box;
  const std::size_t n = static_cast<std::size_t>(nx) *
                        static_cast<std::size_t>(ny) *
                        static_cast<std::size_t>(nz);
  pool->take(n, &box);
  box.panel = 3;
  box.flag = 2;
  box.bbox[1] = nx;
  box.bbox[3] = ny;
  box.bbox[5] = nz;
  box.data.assign(n, 7.0f);
  box.mask.assign(n, 5);
  box.background.assign(n, 2.0f);
  return box;
}

} // namespace

TEST(a_box_pools_sizes_hold_what_they_say) {
  std::size_t wrong = 0;
  for (std::size_t n = 1; n < 200000; n += n < 5000 ? 1 : 97) {
    const std::size_t size = BoxPool::size_for(n);
    const std::size_t room = BoxPool::room_of(size);
    // Enough, no more than an eighth over, and the smallest that is enough.
    if (room < n || (n > 8 && 8 * (room - n) > n) ||
        (size > 0 && BoxPool::room_of(size - 1) >= n))
      ++wrong;
  }
  check::equal(static_cast<std::int64_t>(wrong), 0, "sizes that do not fit");
}

TEST(a_box_taken_from_the_pool_is_as_a_new_one) {
  BoxPool pool;
  Shoebox first = filled(&pool, 11, 12, 9);
  const float *data = first.data.data();
  const std::uint8_t *mask = first.mask.data();
  const float *background = first.background.data();
  pool.done();
  pool.give(&first);
  // Slightly smaller, so of the same size: 1155 for 1188.
  Shoebox second;
  pool.take(11 * 15 * 7, &second);
  pool.done();
  check::is_true(second.data.empty() && second.mask.empty() &&
                     second.background.empty(),
                 "its arrays are empty");
  check::equal(static_cast<std::int64_t>(second.panel), 0, "no panel");
  check::equal(static_cast<std::int64_t>(second.bbox[5]), 0, "no frames");
  second.data.resize(1155);
  second.mask.assign(1155, 1);
  second.background.assign(1155, 0.0f);
  const std::set<const void *> before = {data, background};
  const std::set<const void *> after = {second.data.data(),
                                        second.background.data()};
  check::is_true(second.mask.data() == mask && before == after,
                 "and the same memory, not new");
  check::is_true(pool.bytes() == 0.0, "nothing left behind");
}

TEST(a_small_box_does_not_take_a_large_ones_arrays) {
  BoxPool pool;
  Shoebox large = filled(&pool, 40, 40, 40);
  pool.done();
  pool.give(&large);
  Shoebox small;
  pool.take(1000, &small);
  pool.done();
  check::is_true(small.data.capacity() < 1200, "its own size");
  check::is_true(pool.bytes() > 64000.0 * 9.0, "the large one still kept");
}

TEST(boxes_taken_on_many_threads_share_nothing) {
  set_parallel_threads(4);
  BoxPool pool;
  for (std::int32_t round = 0; round < 5; ++round) {
    // More than are kept, of several sizes.
    std::vector<Shoebox> boxes(static_cast<std::size_t>(300 + 100 * round));
    for_each_index(boxes.size(), [&](std::size_t i) {
      boxes[i] = filled(&pool, 5 + static_cast<std::int32_t>(i % 7), 6, 4);
    });
    pool.done();
    std::set<const void *> seen;
    for (const Shoebox &box : boxes) {
      seen.insert(box.data.data());
      seen.insert(box.mask.data());
      seen.insert(box.background.data());
    }
    check::equal(static_cast<std::int64_t>(seen.size()),
                 static_cast<std::int64_t>(3 * boxes.size()),
                 "every array one box's alone");
    for (Shoebox &box : boxes)
      pool.give(&box);
  }
  set_parallel_threads(0);
}

TEST(a_box_never_built_or_moved_from_is_not_kept) {
  BoxPool pool;
  Shoebox box;
  pool.give(&box);
  Shoebox from = filled(&pool, 9, 9, 9);
  const Shoebox to = std::move(from);
  pool.done();
  pool.give(&from);
  check::is_true(pool.bytes() == 0.0, "nothing to keep");
}
