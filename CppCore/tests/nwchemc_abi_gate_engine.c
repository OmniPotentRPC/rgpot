// MIT License
// Copyright 2023--present rgpot developers

/*
 * One source, three fake libnwchemc builds for the NWChemPot generation
 * gate.
 *
 *   GATE_ABI_MATCH      nwchemc_abi_version returns NWCHEMC_ABI_VERSION
 *   GATE_ABI_MISMATCH   nwchemc_abi_version returns one generation later
 *   GATE_ABI_ABSENT     the version symbol is not exported
 *
 * nwchemc_gate_calls counts set_params and energy_gradient only, so a
 * refusal that never reaches them stays at zero while the library stays
 * mapped.
 */

#if defined(_WIN32) || defined(_WIN64)
#define RGPOT_NWCHEMC_BUILD
#define GATE_API __declspec(dllexport)
#else
#define GATE_API
#endif

#include "nwchem_c_abi.h"

#include <string.h>

#if defined(GATE_ABI_MATCH)
#define GATE_ABI_MODE 1
#elif defined(GATE_ABI_MISMATCH)
#define GATE_ABI_MODE 2
#elif defined(GATE_ABI_ABSENT)
#define GATE_ABI_MODE 0
#else
#error "define GATE_ABI_MATCH, GATE_ABI_MISMATCH or GATE_ABI_ABSENT"
#endif

static int g_calls = 0;

/* Hartree value energy_gradient reports. The test reads it back. */
static const double g_energy_h = -2.0;

GATE_API int nwchemc_gate_calls(void) { return g_calls; }

GATE_API double nwchemc_gate_energy_h(void) { return g_energy_h; }

#if GATE_ABI_MODE == 1
GATE_API int nwchemc_abi_version(void) { return NWCHEMC_ABI_VERSION; }
#elif GATE_ABI_MODE == 2
GATE_API int nwchemc_abi_version(void) { return NWCHEMC_ABI_VERSION + 1; }
#endif

int nwchemc_set_params(const void *params_capnp,
                       size_t params_capnp_size_bytes) {
  ++g_calls;
  if (params_capnp == NULL || params_capnp_size_bytes == 0)
    return -1;
  return 0;
}

NWChemCResult nwchemc_energy_gradient(int n_atoms, const double *positions_ang,
                                      const int *atomic_numbers,
                                      const void *params_capnp,
                                      size_t params_capnp_size_bytes,
                                      double *grad_h_bohr) {
  ++g_calls;
  NWChemCResult result;
  memset(&result, 0, sizeof(result));
  (void)positions_ang;
  (void)atomic_numbers;
  if (n_atoms <= 0 || params_capnp == NULL || params_capnp_size_bytes == 0 ||
      grad_h_bohr == NULL) {
    return result;
  }
  for (int i = 0; i < n_atoms * 3; ++i)
    grad_h_bohr[i] = 0.0;
  result.ok = 1;
  result.energy_h = g_energy_h;
  return result;
}
