#pragma once
// MIT License
// Copyright 2023--present rgpot developers

/**
 * @file ThreadLocal.hpp
 * @brief Thread-local objects that survive MinGW thread exit.
 *
 * MinGW keeps a thread_local object in libgcc emulated TLS.
 * With mingw-w64 11.0.1 winpthreads, key destructors run from index
 * 0 upward. When the emutls key was created first, thread exit runs
 * that destructor before the libstdc++ thread-atexit key, and the
 * heap destructor runs after that free. When the atexit key was
 * created first, the block is still live. The object stays intact
 * either way, because __cxa_thread_atexit keeps its own pointer.
 * Upstream mingw-w64 8e06daa (2024-12-05) runs key destructors in
 * reverse.
 * A wine fault from deleting a stale pointer is the suspected result
 * when the freed block is reused.
 * The slot here is only a pointer. The object is on the heap.
 * __cxa_thread_atexit stores its own pointer, so the destructor can
 * still reach the object. After delete, the slot is cleared. A later
 * thread-exit destructor that asks for the same Tag gets a new object.
 * Tag keeps two objects of one T in different slots.
 * Other platforms keep the thread_local already at the call site.
 * Define RGPOT_THREAD_LOCAL_FORCE_HEAP to build this path in a test.
 * The library build does not define that macro.
 * The helper itself is noexcept and terminates on allocation failure,
 * so bad_alloc never leaves it. libgcc emutls aborts when its block
 * cannot be allocated.
 */

#include <exception>
#include <new>

#if defined(__MINGW32__) || defined(RGPOT_THREAD_LOCAL_FORCE_HEAP)

// cxxabi.h has `namespace abi = __cxxabiv1`. CxxLayoutTest.cc has
// `namespace abi = rgpot::abi`, and on MinGW it reaches this header
// through CxxLayout.hpp, SuttonChenPot.hpp and KeptPotential.hpp.
// Including cxxabi.h here would put both aliases in that translation
// unit and stop the MinGW build. This header declares the one
// function it calls.
#ifndef _GLIBCXX_CDTOR_CALLABI
#define RGPOT_TLS_DTOR_ABI
#else
#define RGPOT_TLS_DTOR_ABI _GLIBCXX_CDTOR_CALLABI
#endif

// libstdc++ marks the function _GLIBCXX_NOTHROW. That macro expands
// to noexcept when __cplusplus is at least 201103L. libc++ leaves
// it undefined, so the fallback below is noexcept. libc++ 18
// cxxabi.h spells throw(), and only under __linux__ or __Fuchsia__.
// Upstream libc++abi declares it with _LIBCXXABI_NOEXCEPT. In C++17
// and later, throw() and noexcept are the same specification.
namespace __cxxabiv1 {
extern "C" int
#ifdef _GLIBCXX_CDTOR_CALLABI
__cxa_thread_atexit(void (_GLIBCXX_CDTOR_CALLABI *)(void *), void *,
                    void *)
#else
__cxa_thread_atexit(void (*)(void *), void *, void *)
#endif
#ifdef _GLIBCXX_NOTHROW
    _GLIBCXX_NOTHROW
#else
    noexcept
#endif
    ;
} // namespace __cxxabiv1

namespace rgpot {

extern "C" void *__dso_handle __attribute__((visibility("hidden")));

// One slot per Tag and T. The destructor names this function so the
// store goes through the thread_local access, not a pointer saved
// from an earlier call.
template <class Tag, class T>
T *&thread_local_slot() noexcept {
  thread_local T *slot = nullptr;
  return slot;
}

// The destructor runs from __cxa_thread_atexit. Ubuntu packages
// g++-mingw-w64-x86-64-posix and g++-mingw-w64-i686-posix
// 13.2.0-6ubuntu1+26.1 each ship a c++config.h that leaves both
// _GLIBCXX_HAVE___CXA_THREAD_ATEXIT and
// _GLIBCXX_HAVE___CXA_THREAD_ATEXIT_IMPL undefined. GCC 13.2.0
// libsupc++/atexit_thread.cc then keeps the
// list on its own pthread key. run() calls the destructor. A new
// element is pushed at the head, so a later registration runs first.
//
// mingw-w64 11.0.1 winpthreads _pthread_cleanup_dest, in
// mingw-w64-libraries/winpthreads/src/thread.c, walks keys from
// index 0 upward. It stores NULL in keyval and clears keyval_set
// before it calls the destructor. pthread_key_create assigns the
// lowest free index.
// GCC 13.2.0 libgcc/emutls.c creates the emutls key in emutls_init,
// on the first __emutls_get_address, with emutls_destroy. That
// destructor frees the block. __emutls_get_address allocates a new
// block when the key value is null.
// thread_local_slot() runs before __cxa_thread_atexit. When those
// are the first two keys, the emutls key has the lower index, so
// 11.0.1 runs emutls_destroy before run(). The key value is already
// null, and the clear writes the new block.
//
// mingw-w64 commit 8e06daa (2024-12-05) changes that walk to
// keymax - 1 downward. Its message says emutls registers first and
// libsupc++ second, so the reverse walk calls the libsupc++
// destructor while the emutls block is still live. The same live
// block is what 11.0.1 still has when the atexit key was created
// at a lower index than the emutls key. The clear then writes the
// original slot. A later destructor on that list must not be
// handed the object delete just freed.
template <class Tag, class T>
void RGPOT_TLS_DTOR_ABI destroy_thread_local(void *object) {
  delete static_cast<T *>(object);
  thread_local_slot<Tag, T>() = nullptr;
}

// i686 MinGW passes this callback with _GLIBCXX_CDTOR_CALLABI. That
// macro is __thiscall there and empty on x86_64. The declaration has
// to match __cxa_thread_atexit or the pointer types disagree.
template <class Tag, class T>
T &thread_local_value() noexcept {
  static_assert(sizeof(Tag) > 0, "Tag must be a complete type");
  T *&slot = thread_local_slot<Tag, T>();
  if (slot == nullptr) {
    T *created = nullptr;
    try {
      created = new T;
    } catch (const std::bad_alloc &) {
      std::terminate();
    }
    if (::__cxxabiv1::__cxa_thread_atexit(&destroy_thread_local<Tag, T>,
                                          created, &__dso_handle) != 0) {
      delete created;
      std::terminate();
    }
    slot = created;
  }
  return *slot;
}

} // namespace rgpot

#undef RGPOT_TLS_DTOR_ABI

#endif
