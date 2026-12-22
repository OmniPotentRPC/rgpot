/* MIT License
 * Copyright 2023--present rgpot developers
 *
 * A learning engine of the generic engine ABI, for the hosts that load one.
 *
 * The truth is E = 1/4 sum (r^2 - 1)^2 over the pairs of atoms, in eV and
 * Angstrom. A geometry the model has no row near gets the truth with variance
 * 0 and leaves a row, which joins the model at the next boundary. A geometry
 * within 0.1 Angstrom of a row of the model gets an answer 1 meV above the
 * truth with a variance of 0.25 eV^2. A host that declares no boundary gets
 * the truth from every call, so the library also serves as an oracle.
 *
 * As gpridge's engine does, it compares neither the atoms nor the cell of a
 * call with those of its rows.
 *
 * LEARNING_ENGINE_FAKE_REFIT=fail in the environment makes a boundary fail
 * that has a row to take up.
 */

#include "rgpot/engine_c_abi.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

enum { kRows = 32, kCoordinates = 48 };

struct RgpotEnginePot {
  double rows[kRows][kCoordinates];
  int known;   /* Rows of the model. */
  int waiting; /* Rows behind them that wait for a boundary. */
};

static void *last_config;
static size_t last_config_len;
static long evaluations;

/** The message of the last rgpot_engine_create, for a test of its host. */
RGPOT_ENGINE_API const void *learning_engine_fake_config(size_t *len) {
  *len = last_config_len;
  return last_config;
}

/** How many geometries the library has evaluated. */
RGPOT_ENGINE_API long learning_engine_fake_evaluations(void) {
  return evaluations;
}

int rgpot_engine_abi_version(void) { return RGPOT_ENGINE_ABI_VERSION; }

int rgpot_engine_available(void) { return 1; }

RgpotEnginePot *rgpot_engine_create(const void *config, size_t config_len,
                                    char *errbuf, size_t errlen) {
  (void)errbuf;
  (void)errlen;
  free(last_config);
  last_config = NULL;
  last_config_len = config_len;
  if (config_len != 0) {
    last_config = malloc(config_len);
    memcpy(last_config, config, config_len);
  }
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

static int near_a_row(const RgpotEnginePot *pot, const double *positions,
                      long coordinates) {
  for (int row = 0; row < pot->known; ++row) {
    int near = 1;
    for (long i = 0; i < coordinates; ++i) {
      const double gap = positions[i] - pot->rows[row][i];
      near = near && gap > -0.1 && gap < 0.1;
    }
    if (near) {
      return 1;
    }
  }
  return 0;
}

int rgpot_engine_force(RgpotEnginePot *pot, long nAtoms,
                       const double *positions, const int *atomicNrs,
                       double *forces, double *energy, double *variance,
                       const double *box, rgpot_engine_coord_transform transform,
                       void *transform_user) {
  const long coordinates = 3 * nAtoms;
  (void)atomicNrs;
  (void)box;
  (void)transform;
  (void)transform_user;
  if (coordinates > kCoordinates) {
    return RGPOT_ENGINE_ERR_INVALID;
  }
  ++evaluations;
  *energy = truth(positions, nAtoms, forces);
  const int answered = near_a_row(pot, positions, coordinates);
  if (answered) {
    *energy += 1e-3;
  } else if (pot->known + pot->waiting < kRows) {
    memcpy(pot->rows[pot->known + pot->waiting++], positions,
           (size_t)coordinates * sizeof(double));
  }
  if (variance != NULL) {
    *variance = answered ? 0.25 : 0.0;
  }
  return RGPOT_ENGINE_OK;
}

unsigned long long rgpot_engine_model_state(const RgpotEnginePot *pot) {
  return (unsigned long long)pot->known;
}

int rgpot_engine_hint(RgpotEnginePot *pot, const void *msg, size_t msg_len,
                      char *errbuf, size_t errlen) {
  if (msg != NULL || msg_len != 0) {
    snprintf(errbuf, errlen, "this engine has no settings");
    return RGPOT_ENGINE_ERR_INVALID;
  }
  const char *refit = getenv("LEARNING_ENGINE_FAKE_REFIT");
  if (pot->waiting != 0 && refit != NULL && strcmp(refit, "fail") == 0) {
    snprintf(errbuf, errlen, "the refit failed");
    return RGPOT_ENGINE_ERR_EVAL;
  }
  pot->known += pot->waiting;
  pot->waiting = 0;
  return RGPOT_ENGINE_OK;
}
