/* MIT License
 * Copyright 2023--present rgpot developers
 *
 * An engine that reports success with a number that is not finite: a NaN
 * energy for one atom, and an infinite force on the last atom for more.
 */

#include "rgpot/engine_c_abi.h"

#include <math.h>

static int instance;

RGPOT_ENGINE_API int rgpot_engine_abi_version(void) {
  return RGPOT_ENGINE_ABI_VERSION;
}

RGPOT_ENGINE_API int rgpot_engine_available(void) { return 1; }

RGPOT_ENGINE_API RgpotEnginePot *rgpot_engine_create(const void *config,
                                                     size_t config_len,
                                                     char *errbuf,
                                                     size_t errlen) {
  (void)config;
  (void)config_len;
  (void)errbuf;
  (void)errlen;
  return (RgpotEnginePot *)&instance;
}

RGPOT_ENGINE_API void rgpot_engine_destroy(RgpotEnginePot *pot) { (void)pot; }

RGPOT_ENGINE_API const char *rgpot_engine_name(void) { return "not-finite"; }

static int answer(long n_atoms, double *forces, double *energy,
                  double *variance) {
  for (long i = 0; i < 3 * n_atoms; ++i) {
    forces[i] = 0.0;
  }
  *energy = 0.0;
  if (variance != NULL) {
    *variance = 0.0;
  }
  if (n_atoms == 1) {
    *energy = NAN;
  } else {
    forces[3 * n_atoms - 1] = INFINITY;
  }
  return 0;
}

RGPOT_ENGINE_API int
rgpot_engine_force(RgpotEnginePot *pot, long n_atoms, const double *positions,
                   const int *atomic_numbers, double *forces, double *energy,
                   double *variance, const double *box,
                   rgpot_engine_coord_transform transform, void *user) {
  (void)pot;
  (void)positions;
  (void)atomic_numbers;
  (void)box;
  (void)transform;
  (void)user;
  return answer(n_atoms, forces, energy, variance);
}

RGPOT_ENGINE_API int
rgpot_md_native_force(void *pot, long n_atoms, const double *positions,
                      const int *atomic_numbers, double *forces, double *energy,
                      double *variance, const double *box) {
  (void)pot;
  (void)positions;
  (void)atomic_numbers;
  (void)box;
  return answer(n_atoms, forces, energy, variance);
}
