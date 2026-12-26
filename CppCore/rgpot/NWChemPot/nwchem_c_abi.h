/**
 * @file nwchem_c_abi.h
 * @brief C ABI between NWChemPot frontend and libnwchemc.so.
 *
 * Method options cross the ABI as an unpacked flat Cap'n Proto message whose
 * root is `NWChemParams` from Potentials.capnp. The buffer can come from
 * pycapnp, mmap, or another language binding that writes the standard flat
 * Cap'n Proto stream format.
 *
 * Units at ABI: geometry Angstrom, energy Hartree, gradient Hartree/Bohr,
 * Hessian Hartree/Bohr^2.
 */
#pragma once

#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

#if defined(RGPOT_NWCHEMC_BUILD) && (defined(_WIN32) || defined(_WIN64))
#define RGPOT_NWCHEMC_API __declspec(dllexport)
#else
#define RGPOT_NWCHEMC_API
#endif

/* Generation named by the nwchemc header. The loader compares
 * nwchemc_abi_version() with this. This package does not include that
 * header, so the number is mirrored here and a test compares the two. */
#define NWCHEMC_ABI_VERSION 1

/* Generation of a nwchemc library that does not export
 * nwchemc_abi_version. The loader accepts that library while this
 * equals NWCHEMC_ABI_VERSION. */
#define NWCHEMC_PRE_SYMBOL_GENERATION 1

/** Result of energy+gradient (atomic units). */
typedef struct NWChemCResult {
  int ok;            /**< 1 success, 0 failure */
  double energy_h;   /**< total energy Hartree */
  char message[512]; /**< status / error, NUL-terminated */
} NWChemCResult;

/**
 * Apply sticky method options from an unpacked flat `NWChemParams` message.
 *
 * @return 0 on success, non-zero if embed unavailable or params are invalid
 */
RGPOT_NWCHEMC_API int nwchemc_set_params(const void *params_capnp,
                       size_t params_capnp_size_bytes);

/**
 * Energy + nuclear gradient.
 *
 * @param n_atoms                 atom count
 * @param positions_ang           n_atoms*3 Angstrom, row-major xyz
 * @param atomic_numbers          n_atoms Z values
 * @param params_capnp            unpacked flat `NWChemParams` message
 * @param params_capnp_size_bytes size of params_capnp in bytes
 * @param grad_h_bohr             out n_atoms*3 Hartree/Bohr, row-major
 */
RGPOT_NWCHEMC_API NWChemCResult nwchemc_energy_gradient(
    int n_atoms, const double *positions_ang, const int *atomic_numbers,
    const void *params_capnp, size_t params_capnp_size_bytes,
    double *grad_h_bohr);

/**
 * Analytic energy Hessian, or a failure whose message names the reason.
 *
 * A library without this symbol still loads. It has no function that
 * returns only analytic second derivatives, so NWChemPot then reports none.
 *
 * @param hessian_h_bohr2 out (n_atoms*3)^2 Hartree/Bohr^2, row-major, in the
 *                        atom order of positions_ang
 */
RGPOT_NWCHEMC_API NWChemCResult nwchemc_analytic_hessian(
    int n_atoms, const double *positions_ang, const int *atomic_numbers,
    const void *params_capnp, size_t params_capnp_size_bytes,
    double *hessian_h_bohr2);

/** Engine version string (static buffer). */
RGPOT_NWCHEMC_API const char *nwchemc_version(void);

/** 1 if real embed (RGPOT_HAS_NWCHEM), 0 if stub. */
RGPOT_NWCHEMC_API int nwchemc_available(void);

#ifdef __cplusplus
}
#endif
