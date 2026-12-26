#pragma once
// MIT License
// Copyright 2023--present rgpot developers
//
// Integer powers of the Sutton-Chen terms, for the stored pair walk and for
// the walk over every image. Private to those two sources, so not installed.

#include <cmath>

// A debug build keeps an inline function as a weak symbol. Hidden, it stays
// out of the dynamic table of the library.
#if (defined(__GNUC__) || defined(__clang__)) && !defined(_WIN32) &&           \
    !defined(__CYGWIN__)
#define RGPOT_SC_TERM __attribute__((visibility("hidden")))
#else
#define RGPOT_SC_TERM
#endif

namespace rgpot::detail {

RGPOT_SC_TERM inline double ipow(double base, int exp) {
  double result = 1.0;
  while (exp > 0) {
    if ((exp & 1) != 0) {
      result *= base;
    }
    base *= base;
    exp >>= 1;
  }
  return result;
}

/// (a/r)^exp from ar2 = (a/r)^2.
RGPOT_SC_TERM inline double pow_ar(double ar2, int exp) {
  double p = ipow(ar2, exp / 2);
  if ((exp % 2) != 0) {
    p *= std::sqrt(ar2);
  }
  return p;
}

} // namespace rgpot::detail

#undef RGPOT_SC_TERM
