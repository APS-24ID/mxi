#pragma once

// Work in parallel that gives the same answer on any number of threads: the
// work is cut into a fixed number of blocks, whatever the thread count, each
// block's partial result is kept apart, and they are combined in block order.
// Which thread ran a block cannot change a sum, because no sum crosses a block
// boundary except in that fixed order.

#include <cstddef>
#include <functional>

namespace mxi {

//: The cores this process may run on: its CPU affinity on Linux (a batch
//: system's allocation, taskset, a cpuset), else the machine's.
std::size_t available_cores();

//: How many threads every parallel part of a command uses -- set by -j N or
//: --threads N, which every command takes (args.cc); 0, the default, every
//: core this process may run on.
void set_parallel_threads(std::size_t threads);
std::size_t parallel_threads();

//: The fixed number of blocks work is cut into.
constexpr std::size_t kParallelBlocks = 64;

//: [begin, end) of block b of n items in `blocks` blocks.
inline std::size_t block_begin(std::size_t n, std::size_t blocks,
                               std::size_t b) {
  return n * b / blocks;
}

//: body(b) for every block b in [0, blocks), across the threads.
void for_each_block(std::size_t blocks,
                    const std::function<void(std::size_t)> &body);

//: body(i) for every i in [0, n), across the threads: for work whose items are
//: independent, each writing only its own result.
void for_each_index(std::size_t n,
                    const std::function<void(std::size_t)> &body);

//: body(i, worker) for every i in [0, n), one at a time as each thread comes
//: free -- for work whose items cost much and unequally, or whose threads are
//: not alike -- and which thread: 0 the caller, 1 to parallel_threads() - 1 the
//: others, no two at once with the same number. It is for what a thread keeps
//: to itself within the call, a reader or a buffer, and must not reach a
//: result: which thread takes which i is the scheduler's.
void for_each_index_by_worker(
    std::size_t n, const std::function<void(std::size_t, std::size_t)> &body);

} // namespace mxi
