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

// libgomp keeps idle workers on a dock between regions. It releases
// that dock from gomp_free_thread, a pthread key destructor, and that
// path does not join the workers. mingw-w64 11.0.1 runs the destructor
// during thread detach, while it holds the key lock. After a team that
// shrank or nested, that wake can fail to finish under wine: the test
// has passed, and the process stays until it is killed. Joining from
// atexit runs while emulated TLS still holds the pool, after static
// destructors, and before the key destructors. The earliest
// constructor registers the handler so those destructors run first.
// The pool is joined only when rgpot is linked into the executable.
// mingw-w64 11.0.1 runs a DLL atexit table at detach, under the loader
// lock. The join waits for the workers there, and the process hangs.
void releaseDockedWorkers() noexcept {
  const int paused = omp_pause_resource_all(omp_pause_soft);
  (void)paused;
}

__attribute__((constructor(101))) void armReleaseDockedWorkers() noexcept {
  HMODULE image = nullptr;
  const HMODULE executable = GetModuleHandleW(nullptr);
  if (executable == nullptr ||
      GetModuleHandleExW(GET_MODULE_HANDLE_EX_FLAG_FROM_ADDRESS |
                             GET_MODULE_HANDLE_EX_FLAG_UNCHANGED_REFCOUNT,
                         reinterpret_cast<LPCWSTR>(&releaseDockedWorkers),
                         &image) == 0 ||
      image != executable) {
    return;
  }
  (void)std::atexit(releaseDockedWorkers);
}

} // namespace
#endif
