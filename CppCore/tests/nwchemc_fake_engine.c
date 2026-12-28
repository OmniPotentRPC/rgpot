#if defined(_WIN32) || defined(_WIN64)
#define RGPOT_NWCHEMC_BUILD
#endif
#include "nwchem_c_abi.h"

#include <stddef.h>
#include <stdio.h>
#include <stdlib.h>

/* A second engine with another energy is this file with another value. */
#ifndef FAKE_ENERGY_H
#define FAKE_ENERGY_H 0.25
#endif

static int reject_params = 0;
static int set_params_count = 0;
static int hessian_count = 0;
static int refuse_hessian = 0;

static int has_flat_message(const void *params_capnp,
                            size_t params_capnp_size_bytes) {
  return params_capnp != NULL && params_capnp_size_bytes >= 8 &&
         (params_capnp_size_bytes % 8) == 0;
}

int nwchemc_set_params(const void *params_capnp,
                       size_t params_capnp_size_bytes) {
  ++set_params_count;
  if (reject_params)
    return -1;
  return has_flat_message(params_capnp, params_capnp_size_bytes) ? 0 : -1;
}

RGPOT_NWCHEMC_API void nwchemc_fake_reject_params(int reject);
RGPOT_NWCHEMC_API int nwchemc_fake_set_params_count(void);

RGPOT_NWCHEMC_API int nwchemc_fake_hessian_count(void);
RGPOT_NWCHEMC_API void nwchemc_fake_refuse_hessian(int refuse);

RGPOT_NWCHEMC_API int nwchemc_fake_hessian_count(void) {
  return hessian_count;
}

RGPOT_NWCHEMC_API void nwchemc_fake_refuse_hessian(int refuse) {
  refuse_hessian = refuse;
}

RGPOT_NWCHEMC_API void nwchemc_fake_reject_params(int reject) {
  reject_params = reject;
}

RGPOT_NWCHEMC_API int nwchemc_fake_set_params_count(void) {
  return set_params_count;
}

NWChemCResult nwchemc_energy_gradient(
    int n_atoms, const double *positions_ang, const int *atomic_numbers,
    const void *params_capnp, size_t params_capnp_size_bytes,
    double *grad_h_bohr) {
  NWChemCResult r;
  r.ok = 0;
  r.energy_h = 0.0;
  r.message[0] = '\0';

  if (n_atoms <= 0 || positions_ang == NULL || atomic_numbers == NULL ||
      grad_h_bohr == NULL ||
      !has_flat_message(params_capnp, params_capnp_size_bytes)) {
    snprintf(r.message, sizeof(r.message), "invalid fake-engine arguments");
    return r;
  }

  for (int i = 0; i < n_atoms * 3; ++i) {
    grad_h_bohr[i] = 0.001 * (double)(i + 1);
  }
  r.ok = 1;
  r.energy_h = FAKE_ENERGY_H;
  const char *note = getenv("RGPOT_FAKE_ENGINE_NOTE");
  snprintf(r.message, sizeof(r.message), "%s", note != NULL ? note : "ok");
  return r;
}

/* Row r and column c hold 0.01 (r + 2 c + 1): the matrix is not symmetric, so
 * a caller that swaps rows and columns gets other numbers. */
NWChemCResult nwchemc_analytic_hessian(
    int n_atoms, const double *positions_ang, const int *atomic_numbers,
    const void *params_capnp, size_t params_capnp_size_bytes,
    double *hessian_h_bohr2) {
  NWChemCResult r;
  r.ok = 0;
  r.energy_h = 0.0;
  r.message[0] = '\0';
  ++hessian_count;
  if (refuse_hessian) {
    snprintf(r.message, sizeof(r.message),
             "no analytic Hessian: the fake engine was told to refuse");
    return r;
  }
  if (n_atoms <= 0 || positions_ang == NULL || atomic_numbers == NULL ||
      hessian_h_bohr2 == NULL ||
      !has_flat_message(params_capnp, params_capnp_size_bytes)) {
    snprintf(r.message, sizeof(r.message), "invalid fake-engine arguments");
    return r;
  }
  for (int row = 0; row < 3 * n_atoms; ++row)
    for (int col = 0; col < 3 * n_atoms; ++col)
      hessian_h_bohr2[row * 3 * n_atoms + col] =
          0.01 * (double)(row + 2 * col + 1);
  r.ok = 1;
  r.energy_h = FAKE_ENERGY_H;
  const char *note = getenv("RGPOT_FAKE_ENGINE_NOTE");
  snprintf(r.message, sizeof(r.message), "%s", note != NULL ? note : "ok");
  return r;
}

const char *nwchemc_version(void) { return "nwchemc-fake/0.1"; }

int nwchemc_available(void) { return 1; }
