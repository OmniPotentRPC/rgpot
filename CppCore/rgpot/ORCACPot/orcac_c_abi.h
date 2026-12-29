#pragma once
// MIT License
// Copyright 2023--present rgpot developers

/**
 * @file orcac_c_abi.h
 * @brief Function pointers for the released liborcac session calls that
 * ORCACPot resolves with dlsym.
 *
 * The declarations come from the vendored orcac.h, pinned by orcac.h.pin.
 * CppCore/tests/orcac_abi1_exports.txt lists every dynamic symbol of that
 * library. ORCACPot resolves the session calls it uses, not the helpers
 * a host can call on its own.
 */

#include "rgpot/ORCACPot/orcac.h"

#ifdef __cplusplus
extern "C" {
#endif

typedef const char *(*orcac_version_fn)(void);
typedef int (*orcac_c_abi_version_fn)(void);
typedef int (*orcac_abi_version_fn)(void);
typedef const char *(*orcac_last_error_fn)(void);
typedef OrcaCSession *(*orcac_session_create_fn)(const void *, size_t);
typedef OrcaCSession *(*orcac_session_create_from_config_fn)(const void *, size_t);
typedef void (*orcac_session_destroy_fn)(OrcaCSession *);
typedef OrcaCResult (*orcac_session_energy_gradient_fn)(OrcaCSession *, int, const double *,
                                                       const int *, double *);
typedef const char *(*orcac_session_last_error_fn)(const OrcaCSession *);

#ifdef __cplusplus
}
#endif
