/* MIT License
 * Copyright 2023--present rgpot developers
 *
 * A stand-in for a liborcac that still exports the older struct calls.
 * orcac_c_abi_version returns 1, the same number the released library
 * returns, and orcac_session_create is absent. ORCACPot has to refuse it
 * by the missing symbol and name both versions.
 */

#include "rgpot/ORCACPot/orcac.h"

RGPOT_ORCAC_API const char *orcac_version(void) { return "0.0.0-frozen"; }

RGPOT_ORCAC_API int orcac_c_abi_version(void) { return 1; }

RGPOT_ORCAC_API int orcac_abi_version(void) { return 1; }

/* The older public entry points. Present so a symbol scan can see them,
 * and not the session calls. */
RGPOT_ORCAC_API int orcac_config_init(void) { return 0; }

RGPOT_ORCAC_API int orcac_create(void) { return 0; }
