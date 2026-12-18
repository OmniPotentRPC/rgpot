/* MIT License
 * Copyright 2023--present rgpot developers
 *
 * C entry for one MEAM energy and force call. A C translation unit
 * includes this header. MEAMPot.hpp is C++ and is not that declaration.
 */
#ifndef RGPOT_MEAM_H
#define RGPOT_MEAM_H

#include <stdint.h>

#include "rgpot/rgpot_api.h"

#ifdef __cplusplus
extern "C" {
#endif

/* File and species selection for rgpot_meam_energy_forces.
 * A zeroed block is not a usable call: library is required, and
 * periodic and stress are read as written (zero means off).
 * The typedef name is what a C caller writes. A struct tag alone
 * is not a type name in C. */
typedef struct rgpot_meam_config {
  const char *library;
  const char *parameters;
  const char *const *elements;
  int32_t nelements;
  const int32_t *element_numbers;
  int32_t periodic;
  int32_t stress;
} rgpot_meam_config;

/* Energy, forces and optional stress of one MEAM configuration.
 * Returns 0 on success and 1, with no message, on a bad argument
 * or a rejected model. A missing library file and a rejected
 * geometry are that same status. A missing file leaves errno at 2.
 * A singular cell does not change errno, so a cleared errno stays 0.
 * On failure the energy, forces, stress and has_stress pointers are
 * left as the caller set them.
 * Positions are Angstrom, energy eV, forces eV/Angstrom and
 * stress eV/Angstrom^3, row major. */
RGPOT_API int rgpot_meam_energy_forces(const rgpot_meam_config *cfg,
                                       int32_t natoms,
                                       const int32_t *atomic_numbers,
                                       const double *positions,
                                       const double *box, double *energy,
                                       double *forces, double *stress,
                                       int32_t *has_stress);

#ifdef __cplusplus
}
#endif

#endif
