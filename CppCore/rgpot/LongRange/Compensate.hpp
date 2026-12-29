#pragma once
// MIT License
// Copyright 2023--present rgpot developers

// Neumaier compensated sum. Pair and reciprocal totals run through this
// when many terms of very different magnitude are added.
// Guarded with a zero-instruction rounding barrier (matching rgsafemath.hpp)
// so -ffp-contract=fast cannot destroy the compensation term while preserving
// full -O3 inlining in pair and reciprocal loops.

#include <cmath>

namespace rgpot::lr {

namespace detail {
[[nodiscard]] inline double round_barrier(double x) noexcept {
#if defined(__GNUC__) && (defined(__x86_64__) || defined(__i386__)) && defined(__SSE2__)
  __asm__ volatile("" : "+x"(x));
  return x;
#elif defined(__GNUC__) && defined(__aarch64__)
  __asm__ volatile("" : "+w"(x));
  return x;
#elif defined(__GNUC__)
  volatile double v = x;
  return v;
#else
  return x;
#endif
}
} // namespace detail

struct Neumaier {
  double sum = 0.0;
  double c = 0.0;

  void add(double x) noexcept {
#if defined(__clang__)
#pragma clang fp contract(off)
#endif
    const double t = detail::round_barrier(sum + x);
    if (std::abs(sum) >= std::abs(x)) {
      c += detail::round_barrier(sum - t) + x;
    } else {
      c += detail::round_barrier(x - t) + sum;
    }
    sum = t;
  }

  void add(const Neumaier &o) noexcept {
    add(o.sum);
    add(o.c);
  }

  [[nodiscard]] double total() const noexcept { return sum + c; }
};

} // namespace rgpot::lr
