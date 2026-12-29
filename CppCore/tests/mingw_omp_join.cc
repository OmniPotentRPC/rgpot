// MIT License
// Copyright 2023--present rgpot developers
//
// The wine tests link this into the test executable, not into librgpot.
// A MinGW team shrink drops the extra pool threads and does not wait for
// them. gomp_thread_start calls pthread_detach and returns.
// pthread_create_wrapper then locks the thread-list mutex and holds it
// until _endthreadex (mingw-w64 winpthreads thread.c). ExitProcess can
// end the thread in that window. libgomp-1.dll's destructor runs from
// DLL_PROCESS_DETACH and blocks in pthread_key_delete on that mutex
// (libgomp team.c team_destructor).
//
// gomp_pause_host joins only the threads still in the pool, and it does
// that with pthread_join before it returns (team.c). Threads a shrink
// already released are not in the pool. This file keeps their detach
// from running, then joins every worker libgomp created, so none of them
// is still exiting when main returns.
//
// A released worker can still be inside pthread_create_wrapper holding
// the winpthreads thread-list mutex. The pause first waits on the pool
// barrier and then calls pthread_join on each pool thread, which locks
// that mutex to look the thread up. So this waits until those workers
// have left the wrapper, or a short bound has passed. libomp is not this
// runtime.

#include <atomic>
#include <cstdio>

#include <omp.h>
#include <pthread.h>

#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN
#endif
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
// minwindef.h defines far and near as empty legacy macros.
#undef far
#undef near

#if defined(KMP_VERSION_MAJOR) || !defined(__MINGW32__) || defined(__clang__)
#error "mingw omp join is only for the mingw libgomp wine tests"
#endif

namespace {
constexpr long kMaxWorkers = 16384;

pthread_t g_workers[kMaxWorkers];
HANDLE g_handles[kMaxWorkers];
std::atomic<int> g_ready[kMaxWorkers];
std::atomic<long> g_nworkers{0};
std::atomic<int> g_overflow{0};

// Pool threads stay alive until the pause, so their handles stay
// unsignaled. A quiet stretch with the same running count means the
// workers a shrink released have had time to leave the wrapper.
constexpr DWORD kDrainBoundMs = 2000;
constexpr DWORD kDrainQuietMs = 250;

void yield_timeslice() {
  SwitchToThread();
  Sleep(1);
}

void wait_recorded(long index) {
  while (g_ready[index].load(std::memory_order_acquire) == 0) {
    yield_timeslice();
  }
}

// _pthread_tryjoin is the winpthreads form of pthread_tryjoin_np.
// 0 means this call joined the thread. ESRCH means it is already gone.
// It locks the thread-list mutex, so call it only after the worker has
// left pthread_create_wrapper.
bool collected_by_tryjoin(pthread_t thread) {
  const int rc = _pthread_tryjoin(thread, nullptr);
  if (rc == 0 || rc == ESRCH) {
    return true;
  }
  if (rc != EBUSY) {
    std::fprintf(stderr, "mingw omp join: pthread_tryjoin returned %d\n", rc);
    return true;
  }
  return false;
}

void close_handle(long index) {
  if (g_handles[index] != nullptr) {
    CloseHandle(g_handles[index]);
    g_handles[index] = nullptr;
  }
}

// The duplicated handle is signaled from _endthreadex, which runs after
// the wrapper drops the thread-list mutex. Waiting on it does not lock
// that mutex, so the wrapper can finish.
bool worker_has_exited(long index) {
  const HANDLE handle = g_handles[index];
  if (handle == nullptr) {
    return false;
  }
  return WaitForSingleObject(handle, 0) == WAIT_OBJECT_0;
}

void join_workers() {
  const long n = g_nworkers.load(std::memory_order_acquire);
  const long limit = n < kMaxWorkers ? n : kMaxWorkers;
  bool collected[kMaxWorkers];
  for (long i = 0; i < limit; ++i) {
    collected[i] = false;
  }

  const DWORD start = GetTickCount();
  DWORD quiet_at = start;
  long last_running = -1;
  while (static_cast<DWORD>(GetTickCount() - start) < kDrainBoundMs) {
    long running = 0;
    for (long i = 0; i < limit; ++i) {
      if (collected[i]) {
        continue;
      }
      wait_recorded(i);
      if (!worker_has_exited(i)) {
        ++running;
        continue;
      }
      if (collected_by_tryjoin(g_workers[i])) {
        collected[i] = true;
        close_handle(i);
      } else {
        ++running;
      }
    }
    if (running == 0) {
      break;
    }
    if (running != last_running) {
      last_running = running;
      quiet_at = GetTickCount();
    } else if (static_cast<DWORD>(GetTickCount() - quiet_at) >=
               kDrainQuietMs) {
      break;
    }
    yield_timeslice();
  }

  // Pool threads exit here. pthread_join inside gomp_pause_host returns
  // only after each of those threads has terminated.
  omp_pause_resource_all(omp_pause_hard);
  for (long i = 0; i < limit; ++i) {
    if (collected[i]) {
      continue;
    }
    wait_recorded(i);
    const int rc = pthread_join(g_workers[i], nullptr);
    // ESRCH: the pause above already joined this pool thread, or the
    // drain already collected it.
    if (rc != 0 && rc != ESRCH) {
      std::fprintf(stderr, "mingw omp join: pthread_join returned %d\n", rc);
    }
    close_handle(i);
  }
  if (g_overflow.load(std::memory_order_relaxed) != 0) {
    std::fprintf(stderr, "mingw omp join: worker table overflow\n");
  }
}

} // namespace

extern "C" int __real_pthread_create(pthread_t *thread,
                                     const pthread_attr_t *attr,
                                     void *(*start)(void *), void *arg);

extern "C" int __wrap_pthread_create(pthread_t *thread,
                                     const pthread_attr_t *attr,
                                     void *(*start)(void *), void *arg) {
  const int rc = __real_pthread_create(thread, attr, start, arg);
  if (rc != 0 || thread == nullptr) {
    return rc;
  }
  const long index = g_nworkers.fetch_add(1, std::memory_order_relaxed);
  if (index < kMaxWorkers) {
    g_workers[index] = *thread;
    HANDLE duplicate = nullptr;
    void *raw = pthread_gethandle(*thread);
    if (raw != nullptr && raw != INVALID_HANDLE_VALUE &&
        !DuplicateHandle(GetCurrentProcess(), static_cast<HANDLE>(raw),
                         GetCurrentProcess(), &duplicate, 0, FALSE,
                         DUPLICATE_SAME_ACCESS)) {
      duplicate = nullptr;
    }
    g_handles[index] = duplicate;
    g_ready[index].store(1, std::memory_order_release);
  } else {
    g_overflow.store(1, std::memory_order_relaxed);
  }
  return rc;
}

// gomp_thread_start detaches itself and then returns. A joinable thread
// stays in the table above until join_workers waits for that return.
extern "C" int __wrap_pthread_detach(pthread_t thread) {
  (void)thread;
  return 0;
}

extern "C" int __real_main(int argc, char **argv);

extern "C" int __wrap_main(int argc, char **argv) {
  const int status = __real_main(argc, argv);
  join_workers();
  return status;
}
