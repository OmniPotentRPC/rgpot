/* MIT License
 * Copyright 2023--present rgpot developers
 *
 * Engine plugin that answers every force call with RELINK_ENERGY and zero
 * forces, so the energy names the library that answered.
 */

#include "rgpot/engine_c_abi.h"

#include <stdlib.h>

RgpotEnginePot *rgpot_engine_create(const void *config, size_t config_len,
                                    char *errbuf, size_t errlen) {
  (void)config;
  (void)config_len;
  (void)errbuf;
  (void)errlen;
  return (RgpotEnginePot *)calloc(1, sizeof(int));
}

void rgpot_engine_destroy(RgpotEnginePot *pot) { free(pot); }

static int answer(long n, double *forces, double *energy, double *variance) {
  for (long i = 0; i < 3 * n; ++i) {
    forces[i] = 0.0;
  }
  *energy = RELINK_ENERGY;
  if (variance != NULL) {
    *variance = 0.0;
  }
  return 0;
}

int rgpot_engine_force(RgpotEnginePot *pot, long nAtoms, const double *positions,
                       const int *atomicNrs, double *forces, double *energy,
                       double *variance, const double *box,
                       rgpot_engine_coord_transform transform,
                       void *transform_user) {
  (void)pot;
  (void)positions;
  (void)atomicNrs;
  (void)box;
  (void)transform;
  (void)transform_user;
  return answer(nAtoms, forces, energy, variance);
}

RGPOT_ENGINE_API int rgpot_md_native_force(void *pot, long nAtoms,
                                           const double *positions,
                                           const int *atomicNrs, double *forces,
                                           double *energy, double *variance,
                                           const double *box) {
  (void)pot;
  (void)positions;
  (void)atomicNrs;
  (void)box;
  return answer(nAtoms, forces, energy, variance);
}
