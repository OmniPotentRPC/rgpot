// MIT License
// Copyright 2023--present rgpot developers
//
// Compiles the heap path with _GLIBCXX_NOTHROW undefined. libstdc++
// defines that macro from <exception>. Undefining it after the include
// selects the noexcept declaration, which is what libc++ sees.

#include <exception>
#include <new>

#undef _GLIBCXX_NOTHROW

#ifndef __MINGW32__
#define RGPOT_THREAD_LOCAL_FORCE_HEAP 1
#endif
#include "rgpot/ThreadLocal.hpp"

struct RgpotNothrowTag {};

struct RgpotNothrowEmpty {};

void rgpot_thread_local_nothrow_touch() {
  (void)rgpot::thread_local_value<RgpotNothrowTag, RgpotNothrowEmpty>();
}
