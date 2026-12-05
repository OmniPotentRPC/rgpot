// MIT License
// Copyright 2023--present rgpot developers

#include "rgpot/Slices.hpp"

#include <cstdlib>

namespace rgpot {
namespace {

thread_local int t_team_cap = 0;
thread_local std::uint64_t t_teams_opened = 0;
thread_local bool t_threshold_set = false;
thread_local std::size_t t_threshold = 0;

} // namespace

int threadsRequested() {
#if defined(_OPENMP)
  const char *env = std::getenv("OMP_NUM_THREADS");
  if (env == nullptr || env[0] == '\0') {
    return 1;
  }
  char *end = nullptr;
  const long parsed = std::strtol(env, &end, 10);
  if (end == env || parsed < 1) {
    return 1;
  }
  if (parsed > 0x7fffffffL) {
    return 0x7fffffff;
  }
  return static_cast<int>(parsed);
#else
  return 1;
#endif
}

std::size_t teamThreshold(std::size_t own) noexcept {
  return t_threshold_set ? t_threshold : own;
}

bool teamThresholdActive() noexcept { return t_threshold_set; }

int teamSize(std::size_t n, std::size_t from, TeamFrom team) {
  const int nt = threadsRequested();
  // A threshold of zero admits every n, and a call with no atoms or one
  // atom still runs on one slice, never on none.
  if (n < 2 || n < from || nt <= 1 || (!t_threshold_set && n < team.of(nt))) {
    return 1;
  }
  if (static_cast<std::size_t>(nt) > n) {
    return static_cast<int>(n);
  }
  return nt;
}

int teamSize(std::size_t n) { return teamSize(n, kTeamMinAtoms, {}); }

std::uint64_t teamsOpened() noexcept { return t_teams_opened; }

int poolThreads() noexcept {
#if defined(_OPENMP)
  const int n = omp_get_max_threads();
  return n > 0 ? n : 1;
#else
  return 1;
#endif
}

void resizePool(int threads) noexcept {
#if defined(_OPENMP)
  if (threads < 1) {
    threads = 1;
  }
  omp_set_dynamic(0);
  const int current = poolThreads();
  if (current > threads) {
    // MSVC's OpenMP 2.0 runtime has no pause. GCC reports 4.5 and has one.
#if _OPENMP >= 201511
    omp_pause_resource_all(omp_pause_soft);
#endif
    omp_set_num_threads(threads);
  } else if (current < threads) {
    omp_set_num_threads(threads);
  }
#else
  (void)threads;
#endif
}

TeamCap::TeamCap(int threads) noexcept : previous_(t_team_cap) {
  t_team_cap = threads > 0 ? threads : 0;
}

TeamCap::~TeamCap() { t_team_cap = previous_; }

TeamThreshold::TeamThreshold(std::size_t atoms) noexcept
    : previous_(t_threshold), had_previous_(t_threshold_set) {
  t_threshold = atoms;
  t_threshold_set = true;
}

TeamThreshold::~TeamThreshold() {
  t_threshold = previous_;
  t_threshold_set = had_previous_;
}

namespace detail {

int teamFor(int wanted) noexcept {
  const int cap = t_team_cap;
  return cap > 0 && cap < wanted ? cap : wanted;
}

void countTeam() noexcept { ++t_teams_opened; }

} // namespace detail

} // namespace rgpot

#if defined(__MINGW32__) && defined(_OPENMP) && _OPENMP >= 201511
#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN
#endif
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>

namespace {

struct TrackedWorker {
  HANDLE handle;
  DWORD tid;
};

const wchar_t kModuleAnchor = L'\0';
SRWLOCK g_worker_lock = SRWLOCK_INIT;
TrackedWorker *g_workers = nullptr;
std::size_t g_worker_count = 0;
std::size_t g_worker_capacity = 0;
bool g_exiting = false;
DWORD g_worker_tls = TLS_OUT_OF_INDEXES;

// libgomp keeps idle workers on a dock between regions and releases that
// dock from gomp_free_thread, a pthread key destructor, without joining
// them. It also detaches workers leaving a shrunk or nested team with
// pthread_detach. mingw-w64 11.0.1 runs winpthreads teardown under
// mtx_pthr_locked; if ExitProcess terminates a worker holding that lock,
// libstdc++'s DLL_PROCESS_DETACH pthread_key_delete waits forever on the
// abandoned lock and a passed test stays until it is killed.
//
// Joining from atexit runs while emulated TLS still holds the pool, after
// static destructors, and before ExitProcess. The earliest constructor
// registers the handler so static destructors run first.
// omp_pause_resource_all joins the calling thread's docked pool, and
// waiting on duplicated handles of tracked rgpot workers also waits for
// detached workers from shrunk or nested teams to finish teardown.
//
// Both the exit handler and worker tracking are armed only when rgpot is
// linked into the executable. mingw-w64 11.0.1 runs a DLL atexit table at
// detach, under the loader lock, where joining workers would deadlock.
void releaseDockedWorkers() noexcept {
  if (omp_in_parallel() != 0) {
    return;
  }
  const int paused = omp_pause_resource_all(omp_pause_soft);
  (void)paused;

  TrackedWorker *workers = nullptr;
  std::size_t count = 0;
  AcquireSRWLockExclusive(&g_worker_lock);
  g_exiting = true;
  workers = g_workers;
  count = g_worker_count;
  g_workers = nullptr;
  g_worker_count = 0;
  g_worker_capacity = 0;
  ReleaseSRWLockExclusive(&g_worker_lock);

  const DWORD self_tid = GetCurrentThreadId();
  const ULONGLONG deadline = GetTickCount64() + 5000ULL;
  for (std::size_t i = 0; i < count; ++i) {
    if (workers[i].tid != self_tid) {
      const ULONGLONG now = GetTickCount64();
      const DWORD wait_ms =
          now < deadline ? static_cast<DWORD>(deadline - now) : 0;
      (void)WaitForSingleObject(workers[i].handle, wait_ms);
    }
    CloseHandle(workers[i].handle);
  }
  std::free(workers);
}

__attribute__((constructor(101))) void armReleaseDockedWorkers() noexcept {
  HMODULE image = nullptr;
  const HMODULE executable = GetModuleHandleW(nullptr);
  if (executable == nullptr ||
      GetModuleHandleExW(GET_MODULE_HANDLE_EX_FLAG_FROM_ADDRESS |
                             GET_MODULE_HANDLE_EX_FLAG_UNCHANGED_REFCOUNT,
                         &kModuleAnchor, &image) == 0 ||
      image != executable) {
    return;
  }
  if (std::atexit(releaseDockedWorkers) == 0) {
    g_worker_tls = TlsAlloc();
    if (g_worker_tls != TLS_OUT_OF_INDEXES) {
      TlsSetValue(g_worker_tls, &g_worker_tls);
    }
  }
}

} // namespace

namespace rgpot {
namespace detail {

void trackOpenmpWorker() noexcept {
  if (g_worker_tls == TLS_OUT_OF_INDEXES) {
    return;
  }
  if (TlsGetValue(g_worker_tls) != nullptr) {
    return;
  }
  TlsSetValue(g_worker_tls, &g_worker_tls);
  HANDLE dup = nullptr;
  const HANDLE process = GetCurrentProcess();
  if (DuplicateHandle(process, GetCurrentThread(), process, &dup, SYNCHRONIZE,
                      FALSE, 0) == 0 ||
      dup == nullptr) {
    return;
  }
  const DWORD tid = GetCurrentThreadId();
  AcquireSRWLockExclusive(&g_worker_lock);
  if (g_exiting) {
    ReleaseSRWLockExclusive(&g_worker_lock);
    CloseHandle(dup);
    return;
  }
  std::size_t write = 0;
  for (std::size_t i = 0; i < g_worker_count; ++i) {
    if (WaitForSingleObject(g_workers[i].handle, 0) == WAIT_OBJECT_0) {
      CloseHandle(g_workers[i].handle);
    } else {
      g_workers[write++] = g_workers[i];
    }
  }
  g_worker_count = write;
  if (g_worker_count == g_worker_capacity) {
    const std::size_t next_capacity =
        g_worker_capacity == 0 ? 16 : g_worker_capacity * 2;
    auto *grown = static_cast<TrackedWorker *>(
        std::realloc(g_workers, next_capacity * sizeof(TrackedWorker)));
    if (grown == nullptr) {
      ReleaseSRWLockExclusive(&g_worker_lock);
      CloseHandle(dup);
      return;
    }
    g_workers = grown;
    g_worker_capacity = next_capacity;
  }
  g_workers[g_worker_count++] = TrackedWorker{dup, tid};
  ReleaseSRWLockExclusive(&g_worker_lock);
}

} // namespace detail
} // namespace rgpot
#endif
