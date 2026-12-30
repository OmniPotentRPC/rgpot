#include "cambridge_morse.h"

#include <math.h>

#include "../cpu_features.h"
#include "morse_fma.h"

#define RGPOT_MORSE_BLOCK 32

/* A crate build already links the Rust core. A native-only consumer
 * gets the matching inline implementation from the pinned header. */
#ifdef RGPOT_PAIR_CRATE
RGPOT_HIDDEN void rgpot_pair_morse_exp(double *, size_t);
#else
#include <rgsafemath_exp.h>
/* A macro, because the flatten of Clang reaches direct calls alone. */
#define rgpot_pair_morse_exp(values, count)                                    \
  do {                                                                         \
    size_t at;                                                                 \
    for (at = 0; at < (count); at++) {                                         \
      (values)[at] = rgsafemath_exp_scalar((values)[at]);                      \
    }                                                                          \
  } while (0)
#endif

// The AVX2 clones and their CPU probe are x86 only. Other targets build the
// scalar kernels alone.
// The clones stay static and reached only behind rgpot_have_avx2_fma(): the ISA
// audit accepts their AVX only after proving that from the library.

#define RGPOT_MORSE_FMA rgpot_morse_fma
static void morse_scalar(const double *x, size_t n, double rho, double *energy,
                         double *gradient) {
#include "cambridge_morse_body.inc"
}
#undef RGPOT_MORSE_FMA

#ifdef RGPOT_MORSE_SOFT_FMA
#define RGPOT_MORSE_FMA fma
static void morse_library_fma(const double *x, size_t n, double rho,
                              double *energy, double *gradient) {
#include "cambridge_morse_body.inc"
}
#undef RGPOT_MORSE_FMA
#endif

static void lj_scalar(const double *x, size_t n, double *energy,
                      double *gradient) {
#include "cluster_lj_body.inc"
}

#ifdef RGPOT_AVX2_CLONE
// Without flatten the exponential stays a function of the generic target, where
// each fma is a call into the C library.
#define RGPOT_MORSE_FMA fma
RGPOT_TARGET_AVX2 __attribute__((flatten))
static void morse_avx2(const double *x, size_t n, double rho, double *energy,
                       double *gradient) {
#include "cambridge_morse_body.inc"
}
#undef RGPOT_MORSE_FMA

RGPOT_TARGET_AVX2
static void lj_avx2(const double *x, size_t n, double *energy,
                    double *gradient) {
#include "cluster_lj_body.inc"
}
#endif

void rgpot_cambridge_morse(const double *x, size_t n, double rho,
                           double *energy, double *gradient) {
#ifdef RGPOT_AVX2_CLONE
  if (rgpot_have_avx2_fma()) {
    morse_avx2(x, n, rho, energy, gradient);
    return;
  }
#endif
#ifdef RGPOT_MORSE_SOFT_FMA
  if (__builtin_cpu_supports("fma")) {
    morse_library_fma(x, n, rho, energy, gradient);
    return;
  }
#endif
  morse_scalar(x, n, rho, energy, gradient);
}

void rgpot_cluster_lj(const double *x, size_t n, double *energy,
                      double *gradient) {
#ifdef RGPOT_AVX2_CLONE
  if (rgpot_have_avx2_fma()) {
    lj_avx2(x, n, energy, gradient);
    return;
  }
#endif
  lj_scalar(x, n, energy, gradient);
}

RGPOT_HIDDEN int rgpot_pair_test_have_avx2_fma(void) {
  return rgpot_have_avx2_fma();
}

RGPOT_HIDDEN void rgpot_pair_test_morse_scalar(const double *x, size_t n,
                                               double rho, double *energy,
                                               double *gradient) {
  morse_scalar(x, n, rho, energy, gradient);
}

RGPOT_HIDDEN void rgpot_pair_test_morse_library_fma(const double *x, size_t n,
                                                    double rho, double *energy,
                                                    double *gradient) {
#ifdef RGPOT_MORSE_SOFT_FMA
  morse_library_fma(x, n, rho, energy, gradient);
#else
  morse_scalar(x, n, rho, energy, gradient);
#endif
}

RGPOT_HIDDEN void rgpot_pair_test_morse_avx2(const double *x, size_t n,
                                             double rho, double *energy,
                                             double *gradient) {
#ifdef RGPOT_AVX2_CLONE
  if (rgpot_have_avx2_fma()) {
    morse_avx2(x, n, rho, energy, gradient);
    return;
  }
#endif
  morse_scalar(x, n, rho, energy, gradient);
}

RGPOT_HIDDEN void rgpot_pair_test_lj_scalar(const double *x, size_t n,
                                            double *energy, double *gradient) {
  lj_scalar(x, n, energy, gradient);
}

RGPOT_HIDDEN void rgpot_pair_test_lj_avx2(const double *x, size_t n,
                                          double *energy, double *gradient) {
#ifdef RGPOT_AVX2_CLONE
  if (rgpot_have_avx2_fma()) {
    lj_avx2(x, n, energy, gradient);
    return;
  }
#endif
  lj_scalar(x, n, energy, gradient);
}
