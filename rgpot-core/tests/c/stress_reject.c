/* MIT License
 * Copyright 2023--present rgpot developers
 *
 * A periodic Lennard-Jones potential through the C API. A null cell and a
 * null species tensor must fail the stress entry with the same status and
 * the same message as the force entry.
 */
/* rgpot.h names eindir_objective_t; the first header defines it for C hosts. */
/* clang-format off */
#include "rgpot/eindir_abi.hpp"
#include "rgpot.h"
/* clang-format on */

#include <stdio.h>
#include <string.h>

extern rgpot_potential_t *rgpot_test_periodic_lj(void);

static int failures = 0;

static rgpot_force_input_t make_input(void) {
  static double pos[6] = {0.0, 0.0, 0.0, 2.0, 0.0, 0.0};
  static int z[2] = {1, 1};
  static double box[9] = {10.0, 0.0, 0.0, 0.0, 10.0, 0.0, 0.0, 0.0, 10.0};
  return rgpot_force_input_create(2, pos, z, box);
}

static void expect_same_rejection(rgpot_potential_t *pot,
                                  rgpot_force_input_t *input,
                                  const char *expect) {
  rgpot_force_out_t force_out = rgpot_force_out_create();
  rgpot_status_t force_status = rgpot_potential_calculate(pot, input, &force_out);
  const char *force_message = rgpot_last_error();
  char saved[512];
  snprintf(saved, sizeof saved, "%s", force_message != NULL ? force_message : "");
  if (force_out.forces != NULL) {
    rgpot_tensor_free(force_out.forces);
  }

  rgpot_force_out_t stress_out = rgpot_force_out_create();
  rgpot_stress_out_t stress = rgpot_stress_out_create();
  rgpot_status_t stress_status =
      rgpot_potential_calculate_stress(pot, input, &stress_out, &stress);
  const char *stress_message = rgpot_last_error();
  const char *got = stress_message != NULL ? stress_message : "";
  if (force_status != RGPOT_INVALID_PARAMETER ||
      stress_status != RGPOT_INVALID_PARAMETER || strcmp(saved, got) != 0 ||
      strcmp(saved, expect) != 0) {
    fprintf(stderr, "rejection [%s]\n  force  status %d message [%s]\n  stress status %d message [%s]\n",
            expect, (int)force_status, saved, (int)stress_status, got);
    ++failures;
  }
  if (stress_out.forces != NULL) {
    rgpot_tensor_free(stress_out.forces);
  }
}

int main(void) {
  rgpot_potential_t *pot = rgpot_test_periodic_lj();
  if (pot == NULL) {
    fprintf(stderr, "periodic LJ handle was not created\n");
    return 1;
  }

  rgpot_force_input_t cell = make_input();
  rgpot_tensor_free(cell.box_matrix);
  cell.box_matrix = NULL;
  expect_same_rejection(pot, &cell, "invalid parameter: box is null");
  rgpot_force_input_free(&cell);

  rgpot_force_input_t species = make_input();
  rgpot_tensor_free(species.atomic_numbers);
  species.atomic_numbers = NULL;
  expect_same_rejection(pot, &species, "invalid parameter: atomic numbers are null");
  rgpot_force_input_free(&species);

  if (failures != 0) {
    fprintf(stderr, "%d stress rejection check(s) failed\n", failures);
    return 1;
  }
  printf("stress rejection: all checks passed\n");
  return 0;
}
