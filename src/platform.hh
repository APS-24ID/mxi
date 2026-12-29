#pragma once

// What mxi needs of the system that C++ does not give, in one place: each a
// POSIX half (Linux, macOS) and a Windows half (docs/windows.md, the platform
// layer). Header-only, as progress.hh and timing.hh are, for the spot
// finder, which does not link the pipeline's library.
//
//   prepare_terminal                   -- UTF-8 out, on Windows (mxi's main)
//   stderr_is_terminal, stderr_columns -- progress bars (progress.hh)
//   peak_memory_mb                     -- --timing (timing.hh)
//   open_for_reading, read_at          -- chunks read outside HDF5's lock,
//                                         from many threads (nxmx_reader.cc)

#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <string>

#if defined(_WIN32)
#ifndef NOMINMAX
#define NOMINMAX
#endif
#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN
#endif
#include <intrin.h>
#include <io.h>
#include <windows.h>
// K32GetProcessMemoryInfo is kernel32's own: no psapi library to link.
#include <psapi.h>
#else
#include <fcntl.h>
#if defined(__APPLE__)
#include <mach/mach.h>
#include <malloc/malloc.h>
#include <sys/sysctl.h>
#endif
#include <sys/ioctl.h>
#include <sys/resource.h>
#include <unistd.h>
#endif

namespace mxi::platform {

//: The terminal made ready for what mxi writes, which is UTF-8 -- the progress
//: bars' blocks among it. On Windows the console takes a code page, 437 or
//: 850 by default, in which each block's three bytes showed as three other
//: characters, and the bar, three times as wide as reckoned, wrapped at each
//: redraw (Graeme, 12 November): UTF-8 for the run, the console's own put
//: back as mxi exits -- the code page is the window's, not the process's.
//: Linux and macOS: nothing to do.
inline void prepare_terminal() {
#if defined(_WIN32)
  static UINT before = 0;
  const UINT now = GetConsoleOutputCP();
  if (now == 0 || now == CP_UTF8)
    return; // no console, or UTF-8 already
  if (SetConsoleOutputCP(CP_UTF8) == 0)
    return;
  before = now;
  std::atexit([] { SetConsoleOutputCP(before); });
#endif
}

//: The system and the processor's architecture, as built for.
#if defined(_WIN32)
inline constexpr const char *kSystem = "Windows";
#elif defined(__APPLE__)
inline constexpr const char *kSystem = "macOS";
#else
inline constexpr const char *kSystem = "Linux";
#endif
#if defined(__aarch64__) || defined(_M_ARM64)
inline constexpr const char *kArchitecture = "arm64";
#else
inline constexpr const char *kArchitecture = "x86_64";
#endif

//: The machine's name, its first part; empty where it cannot say.
inline std::string host_name() {
#if defined(_WIN32)
  char name[256] = {};
  DWORD size = sizeof(name);
  if (!GetComputerNameA(name, &size))
    return {};
  return std::string(name, size);
#else
  char name[256] = {};
  if (gethostname(name, sizeof(name) - 1) != 0)
    return {};
  const std::string whole(name);
  return whole.substr(0, whole.find('.'));
#endif
}

//: The processor's name, as it gives it -- "Intel(R) Xeon(R) W-2275 CPU @
//: 3.30GHz", "Apple M4 Max" -- its runs of spaces made one; empty where it
//: cannot say (Linux on ARM, whose /proc/cpuinfo names no model).
inline std::string cpu_name() {
  std::string name;
#if defined(_WIN32)
  // The brand string, from CPUID: no library, every x86-64 processor.
  std::int32_t regs[12] = {};
  __cpuid(regs, 0x80000002);
  __cpuid(regs + 4, 0x80000003);
  __cpuid(regs + 8, 0x80000004);
  name.assign(reinterpret_cast<const char *>(regs), sizeof(regs));
  name = name.c_str();
#elif defined(__APPLE__)
  char buffer[256] = {};
  std::size_t size = sizeof(buffer) - 1;
  if (sysctlbyname("machdep.cpu.brand_string", buffer, &size, nullptr, 0) == 0)
    name = buffer;
#else
  if (std::FILE *f = std::fopen("/proc/cpuinfo", "r")) {
    char line[512];
    while (std::fgets(line, sizeof(line), f) != nullptr) {
      const std::string text(line);
      if (text.rfind("model name", 0) == 0) {
        const std::size_t colon = text.find(':');
        if (colon != std::string::npos)
          name = text.substr(colon + 1);
        break;
      }
    }
    std::fclose(f);
  }
#endif
  std::string out;
  for (const char c : name) {
    const bool space = c == ' ' || c == '\t' || c == '\n' || c == '\r';
    if (space) {
      if (!out.empty() && out.back() != ' ')
        out.push_back(' ');
    } else {
      out.push_back(c);
    }
  }
  while (!out.empty() && out.back() == ' ')
    out.pop_back();
  return out;
}

//: Whether standard error is a terminal (not a file or a pipe).
inline bool stderr_is_terminal() {
#if defined(_WIN32)
  return _isatty(_fileno(stderr)) != 0;
#else
  return ::isatty(STDERR_FILENO) != 0;
#endif
}

//: The width of standard error's terminal in columns; 0 where it cannot say.
inline std::int32_t stderr_columns() {
#if defined(_WIN32)
  CONSOLE_SCREEN_BUFFER_INFO info;
  if (GetConsoleScreenBufferInfo(GetStdHandle(STD_ERROR_HANDLE), &info) != 0)
    return static_cast<std::int32_t>(info.srWindow.Right - info.srWindow.Left +
                                     1);
  return 0;
#else
  struct winsize w {};
  if (::ioctl(STDERR_FILENO, TIOCGWINSZ, &w) == 0 && w.ws_col > 0)
    return static_cast<std::int32_t>(w.ws_col);
  return 0;
#endif
}

//: The process's peak resident memory so far, in MB; 0 where it cannot say.
//: Only ever rises, so the phase after which it jumps is the one that asked
//: for the memory (Graeme: symmetry 22 GB, scaling 26, on 36000 images).
inline double peak_memory_mb() {
#if defined(_WIN32)
  PROCESS_MEMORY_COUNTERS counters{};
  if (K32GetProcessMemoryInfo(GetCurrentProcess(), &counters,
                              sizeof counters) == 0)
    return 0.0;
  return static_cast<double>(counters.PeakWorkingSetSize) / (1024.0 * 1024.0);
#else
  struct rusage u {};
  if (getrusage(RUSAGE_SELF, &u) != 0)
    return 0.0;
#if defined(__APPLE__)
  return static_cast<double>(u.ru_maxrss) / (1024.0 * 1024.0); // bytes
#else
  return static_cast<double>(u.ru_maxrss) / 1024.0; // kB
#endif
#endif
}

#if !defined(_WIN32) && !defined(__APPLE__)
// mimalloc's, where it is linked in (MXI_MIMALLOC, Linux's default): found
// when the program runs, so a build without it reads no allocator figure.
extern "C" void
mi_process_info(std::size_t *elapsed_msecs, std::size_t *user_msecs,
                std::size_t *system_msecs, std::size_t *current_rss,
                std::size_t *peak_rss, std::size_t *current_commit,
                std::size_t *peak_commit, std::size_t *page_faults)
    __attribute__((weak));
#endif

//: The process's memory now, in MB, and what the allocator says of it; a
//: figure below 0 where it cannot say. For --timing's memory by what holds
//: it (mxi integrate): a crowded 900 images peaked at 25 GB, its boxes 10 of
//: it (Graeme, 22 November).
struct MemoryNow {
  double resident = 0.0;
  double heap_in_use = -1.0; //: macOS: the allocator's blocks in use
  double heap_free = -1.0;   //: macOS: what it holds, not in use
  double committed = -1.0;   //: Linux with mimalloc: what it has committed
};

//: The allocator's part only if `allocator`: on macOS it is counted block by
//: block under the allocator's locks, 4 ms with 4 GB of shoeboxes held.
inline MemoryNow memory_now([[maybe_unused]] bool allocator = true) {
  constexpr double kMB = 1024.0 * 1024.0;
  MemoryNow m;
#if defined(_WIN32)
  PROCESS_MEMORY_COUNTERS counters{};
  if (K32GetProcessMemoryInfo(GetCurrentProcess(), &counters,
                              sizeof counters) != 0)
    m.resident = static_cast<double>(counters.WorkingSetSize) / kMB;
#elif defined(__APPLE__)
  mach_task_basic_info_data_t info{};
  mach_msg_type_number_t count = MACH_TASK_BASIC_INFO_COUNT;
  if (task_info(mach_task_self(), MACH_TASK_BASIC_INFO,
                reinterpret_cast<task_info_t>(&info), &count) == KERN_SUCCESS)
    m.resident = static_cast<double>(info.resident_size) / kMB;
  if (!allocator)
    return m;
  malloc_statistics_t stats{};
  malloc_zone_statistics(nullptr, &stats); // every zone
  m.heap_in_use = static_cast<double>(stats.size_in_use) / kMB;
  m.heap_free =
      static_cast<double>(stats.size_allocated - stats.size_in_use) / kMB;
#else
  if (std::FILE *f = std::fopen("/proc/self/statm", "r")) {
    unsigned long size = 0, pages = 0;
    if (std::fscanf(f, "%lu %lu", &size, &pages) == 2)
      m.resident = static_cast<double>(pages) *
                   static_cast<double>(sysconf(_SC_PAGESIZE)) / kMB;
    std::fclose(f);
  }
  if (allocator && mi_process_info != nullptr) {
    std::size_t e = 0, u = 0, sy = 0, rss = 0, prss = 0, commit = 0,
                pcommit = 0, faults = 0;
    mi_process_info(&e, &u, &sy, &rss, &prss, &commit, &pcommit, &faults);
    m.committed = static_cast<double>(commit) / kMB;
  }
#endif
  return m;
}

//: The memory the process may use, in MB; 0 where it cannot say. The
//: machine's physical memory -- or, on Linux, a container's or job's limit
//: if smaller (cgroup v2 memory.max, v1 memory.limit_in_bytes), as on a
//: cluster's shared node. For mxi integrate's choice of one pass or two.
inline double physical_memory_mb() {
  constexpr double kMB = 1024.0 * 1024.0;
#if defined(_WIN32)
  MEMORYSTATUSEX status{};
  status.dwLength = sizeof status;
  if (GlobalMemoryStatusEx(&status) == 0)
    return 0.0;
  return static_cast<double>(status.ullTotalPhys) / kMB;
#elif defined(__APPLE__)
  std::uint64_t bytes = 0;
  std::size_t size = sizeof bytes;
  if (sysctlbyname("hw.memsize", &bytes, &size, nullptr, 0) != 0)
    return 0.0;
  return static_cast<double>(bytes) / kMB;
#else
  const long pages = sysconf(_SC_PHYS_PAGES), page = sysconf(_SC_PAGESIZE);
  double mb = pages > 0 && page > 0
                  ? static_cast<double>(pages) * static_cast<double>(page) / kMB
                  : 0.0;
  for (const char *path : {"/sys/fs/cgroup/memory.max",
                           "/sys/fs/cgroup/memory/memory.limit_in_bytes"})
    if (std::FILE *f = std::fopen(path, "r")) {
      unsigned long long limit = 0;
      // "max" (no limit) does not scan; v1's no-limit is a huge number.
      if (std::fscanf(f, "%llu", &limit) == 1 && limit > 0) {
        const double limit_mb = static_cast<double>(limit) / kMB;
        if (mb <= 0.0 || limit_mb < mb)
          mb = limit_mb;
      }
      std::fclose(f);
    }
  return mb;
#endif
}

//: A file opened for reading at offsets, by any number of threads at once:
//: a descriptor on POSIX, a handle on Windows; kNoFile where it would not
//: open.
using File = std::intptr_t;
inline constexpr File kNoFile = -1;

//: `path`, UTF-8, opened to be read with read_at.
inline File open_for_reading(const std::string &path) {
#if defined(_WIN32)
  const std::int32_t n =
      MultiByteToWideChar(CP_UTF8, 0, path.c_str(), -1, nullptr, 0);
  if (n <= 0)
    return kNoFile;
  std::wstring wide(static_cast<std::size_t>(n), L'\0');
  MultiByteToWideChar(CP_UTF8, 0, path.c_str(), -1, wide.data(), n);
  const HANDLE h = CreateFileW(
      wide.c_str(), GENERIC_READ, FILE_SHARE_READ | FILE_SHARE_WRITE, nullptr,
      OPEN_EXISTING, FILE_ATTRIBUTE_NORMAL | FILE_FLAG_RANDOM_ACCESS, nullptr);
  return h == INVALID_HANDLE_VALUE ? kNoFile : reinterpret_cast<File>(h);
#else
  const std::int32_t fd = ::open(path.c_str(), O_RDONLY);
  return fd < 0 ? kNoFile : static_cast<File>(fd);
#endif
}

//: Up to `size` bytes of `file` at `offset` read into `into`, as POSIX's
//: pread: how many were read, 0 at the end of the file, -1 on an error. Safe
//: from many threads at once on one file, each naming its own offset.
inline std::int64_t read_at(File file, void *into, std::size_t size,
                            std::uint64_t offset) {
#if defined(_WIN32)
  // At most what a DWORD counts in one call; the caller loops for the rest.
  const DWORD ask = static_cast<DWORD>(size > 0x40000000u ? 0x40000000u : size);
  OVERLAPPED at{};
  at.Offset = static_cast<DWORD>(offset & 0xffffffffu);
  at.OffsetHigh = static_cast<DWORD>(offset >> 32);
  DWORD got = 0;
  if (ReadFile(reinterpret_cast<HANDLE>(file), into, ask, &got, &at) == 0)
    return GetLastError() == ERROR_HANDLE_EOF ? 0 : -1;
  return static_cast<std::int64_t>(got);
#else
  return static_cast<std::int64_t>(::pread(
      static_cast<std::int32_t>(file), into, size, static_cast<off_t>(offset)));
#endif
}

} // namespace mxi::platform
