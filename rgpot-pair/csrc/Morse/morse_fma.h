#ifndef RGPOT_MORSE_FMA_H
#define RGPOT_MORSE_FMA_H

#include <math.h>
#include <stdint.h>
#include <string.h>

/* An x86-64 build without FMA calls the C library for each fma, which on a
 * CPU without the instruction takes hundreds of nanoseconds in glibc. Those
 * CPUs run rgpot_morse_fma. Where the CPU has the instruction, the library
 * uses it and is the faster one. */
#if defined(__GNUC__) && defined(__x86_64__) && !defined(__FMA__) &&           \
    !defined(_WIN32)
#define RGPOT_MORSE_SOFT_FMA 1

static inline uint64_t rgpot_morse_bits(double value) {
  uint64_t word;
  memcpy(&word, &value, sizeof(word));
  return word;
}

/* Zero, or a biased exponent from lo to hi. */
static inline int rgpot_morse_exponent_in(double value, uint64_t lo,
                                          uint64_t hi) {
  const uint64_t word = rgpot_morse_bits(value);
  return (word << 1) == 0 || ((word >> 52) & 0x7ff) - lo <= hi - lo;
}

/* The bits of fma(a, b, c): Boldo and Melquiond, IEEE Trans. Comput. 57, 462
 * (2008), Algorithm 5.4. The error terms are exact while the exponents stay
 * in the ranges below; other arguments go to the C library. */
static inline double rgpot_morse_fma(double a, double b, double c) {
  if (rgpot_morse_exponent_in(a, 1023 - 479, 1023 + 479) &&
      rgpot_morse_exponent_in(b, 1023 - 479, 1023 + 479) &&
      rgpot_morse_exponent_in(c, 1023 - 899, 1023 + 899)) {
    const double split = 134217729.0; /* 2^27 + 1 */
    const double p = a * b;
    const double sa = split * a;
    const double sb = split * b;
    const double ah = sa - (sa - a);
    const double al = a - ah;
    const double bh = sb - (sb - b);
    const double bl = b - bh;
    const double pe = ((ah * bh - p) + ah * bl + al * bh) + al * bl;
    const double s = c + p;
    const double sc = s - c;
    const double t = (c - (s - sc)) + (p - sc);
    const double v = t + pe;
    const double vt = v - t;
    const double ve = (t - (v - vt)) + (pe - vt);
    double odd;
    double y;
    uint64_t word = rgpot_morse_bits(v);
    if (ve != 0.0 && (word & 1) == 0) {
      word += ((word ^ rgpot_morse_bits(ve)) >> 63) ? UINT64_MAX : 1;
    }
    memcpy(&odd, &word, sizeof(odd));
    y = s + odd;
    if (y == 0.0) {
      return p + c;
    }
    if (((rgpot_morse_bits(y) >> 52) & 0x7ff) != 0) {
      return y;
    }
  }
  return fma(a, b, c);
}

#else
#define rgpot_morse_fma fma
#endif

#endif
