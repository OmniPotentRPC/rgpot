/* MIT License
 * Copyright 2023--present rgpot developers
 *
 * A C program as a user of an installed rgpot writes it: headers and link
 * line come from rgpot.pc alone. It calls a kernel of librgpot and the C ABI
 * of the Rust core. check_installed_c_consumer.py builds and runs it, and
 * builds it again with RUST_CORE_ONLY, which calls nothing of librgpot: the
 * linker then sees no use of a C++ runtime before it reads the core.
 */
#include <rgpot/c_api.hpp>
#ifndef RUST_CORE_ONLY
#include <rgpot/Gupta/gupta.h>
#endif

#include <stdio.h>

static rgpot_status_t evaluate(void *user_data,
                               const rgpot_force_input_t *input,
                               rgpot_force_out_t *output) {
  const double forces[6] = {0.5, 0.0, 0.0, -0.5, 0.0, 0.0};
  (void)user_data;
  (void)input;
  output->energy = -1.75;
  output->forces = rgpot_tensor_owned_cpu_f64_2d(forces, 2, 3);
  return RGPOT_SUCCESS;
}

int main(void) {
  double positions[6] = {0.0, 0.0, 0.0, 2.5, 0.0, 0.0};
  double cell[9] = {9.0, 0.0, 0.0, 0.0, 9.0, 0.0, 0.0, 0.0, 9.0};
  int numbers[2] = {29, 29};
  rgpot_force_input_t input =
      rgpot_force_input_create(2, positions, numbers, cell);
  rgpot_force_out_t output = {0};
  rgpot_potential_t *potential = rgpot_potential_new(evaluate, NULL, NULL);
  rgpot_status_t status = rgpot_potential_calculate(potential, &input, &output);
  if (status != RGPOT_SUCCESS || output.energy != -1.75) {
    fprintf(stderr, "status %d: %s\n", (int)status, rgpot_last_error());
    return 1;
  }
  printf("rgpot %s: core energy %.2f eV\n", rgpot_version(), output.energy);
  rgpot_tensor_free(output.forces);
  rgpot_force_input_free(&input);
  rgpot_potential_free(potential);

#ifndef RUST_CORE_ONLY
  {
    const unsigned char slot[2] = {0, 0};
    const double a = 0.1, xi = 1.2, p = 10.0, q = 2.5, r0 = 2.5;
    double energy = 0.0, gradient[6];
    rgpot_gupta(positions, 2, slot, 1, &a, &xi, &p, &q, &r0, &energy, gradient);
    printf("Gupta energy %.2f eV\n", energy);
    if (energy > -2.19 || energy < -2.21) {
      return 1;
    }
  }
#endif
  return 0;
}
