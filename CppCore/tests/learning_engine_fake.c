/* MIT License
 * Copyright 2023--present rgpot developers
 *
 * A learning engine of the generic engine ABI.
 *
 * The truth is E = 1/4 sum (r^2 - 1)^2 over the pairs of atoms, in eV and
 * Angstrom. A call asks for it, with variance 0, until a boundary has put the
 * points of earlier calls into the model. From then on the model answers,
 * 1 meV above the truth with a variance of 0.25 eV^2.
 */

#include "rgpot/engine_c_abi.h"

#include <stdlib.h>
#include <string.h>

struct RgpotEnginePot {
  int known;   /* Points in the model. */
  int waiting; /* Points that wait for a boundary. */
};

int rgpot_engine_abi_version(void) { return RGPOT_ENGINE_ABI_VERSION; }

int rgpot_engine_available(void) { return 1; }

RgpotEnginePot *rgpot_engine_create(const void *config, size_t config_len,
                                    char *errbuf, size_t errlen) {
  (void)config;
  (void)config_len;
  (void)errbuf;
  (void)errlen;
  return (RgpotEnginePot *)calloc(1, sizeof(RgpotEnginePot));
}

void rgpot_engine_destroy(RgpotEnginePot *pot) { free(pot); }

static double truth(const double *x, long atoms, double *forces) {
  double energy = 0.0;
  memset(forces, 0, 3 * (size_t)atoms * sizeof(double));
  for (long i = 0; i < atoms; ++i) {
    for (long j = i + 1; j < atoms; ++j) {
      double gap[3];
      double excess = -1.0;
      for (int axis = 0; axis < 3; ++axis) {
        gap[axis] = x[3 * i + axis] - x[3 * j + axis];
        excess += gap[axis] * gap[axis];
      }
      energy += 0.25 * excess * excess;
      for (int axis = 0; axis < 3; ++axis) {
        forces[3 * i + axis] -= excess * gap[axis];
        forces[3 * j + axis] += excess * gap[axis];
      }
    }
  }
  return energy;
}

static int boundary(RgpotEnginePot *pot) {
  pot->known += pot->waiting;
  pot->waiting = 0;
  return RGPOT_ENGINE_OK;
}

int rgpot_engine_force(RgpotEnginePot *pot, long nAtoms,
                       const double *positions, const int *atomicNrs,
                       double *forces, double *energy, double *variance,
                       const double *box, rgpot_engine_coord_transform transform,
                       void *transform_user) {
  const int model = pot->known != 0;
  (void)atomicNrs;
  (void)box;
  (void)transform;
  (void)transform_user;
  *energy = truth(positions, nAtoms, forces) + (model ? 1e-3 : 0.0);
  if (variance != NULL) {
    *variance = model ? 0.25 : 0.0;
  }
  pot->waiting += !model;
  return RGPOT_ENGINE_OK;
}

int rgpot_engine_force_batch(RgpotEnginePot *pot, long nSystems, long nAtoms,
                             const double *positions, const int *atomicNrs,
                             double *forces, double *energies,
                             double *variances, const double *boxes,
                             rgpot_engine_coord_transform transform,
                             void *transform_user) {
  for (long i = 0; i < nSystems; ++i) {
    rgpot_engine_force(pot, nAtoms, positions + 3 * nAtoms * i, atomicNrs,
                       forces + 3 * nAtoms * i, energies + i,
                       variances != NULL ? variances + i : NULL, boxes + 9 * i,
                       transform, transform_user);
  }
  return boundary(pot);
}

unsigned long long rgpot_engine_model_state(const RgpotEnginePot *pot) {
  return (unsigned long long)pot->known;
}

int rgpot_engine_hint(RgpotEnginePot *pot, const void *msg, size_t msg_len,
                      char *errbuf, size_t errlen) {
  (void)msg;
  (void)msg_len;
  (void)errbuf;
  (void)errlen;
  return boundary(pot);
}
