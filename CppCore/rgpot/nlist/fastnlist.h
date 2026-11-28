#pragma once
// MIT License
// Copyright 2023--present rgpot developers
//
// C ABI of the minimage static library. rgpot_fast_wrap_axes needs an
// orthorhombic cell; rgpot_fast_wrap takes a general cell.

#include <stddef.h>
#include <stdint.h>

#include "rgpot/rgpot_api.h"

#ifdef __cplusplus
extern "C" {
#endif

/// Minimum-image wrap of `n` packed difference vectors. `cell9` is nine
/// doubles, lattice vectors a, b, c packed as ax, ay, az, bx, by, bz, cx,
/// cy, cz. Every axis folds. Success returns 0; a failure returns a
/// negative code, and `rgpot_fast_last_error` then points at a
/// thread-local message. A singular cell
/// returns -1. On a sheared cell this is the fractional wrap, which is the
/// minimum image only for vectors shorter than half the smallest face
/// width.
RGPOT_API int rgpot_fast_wrap(const double *cell9, const double *diffs, size_t n,
                              double *out);

/// Same wrap, but an axis with `periodic[k] == 0` is left unchanged.
/// `periodic` is three ints.
/// The cell must be orthorhombic. Periodic widths must be positive.
RGPOT_API int rgpot_fast_wrap_axes(const double *cell9, const int32_t *periodic,
                                   const double *diffs, size_t n, double *out);

/// Thread-local message for the most recent negative return on this
/// thread, or NULL when the last call returned 0. Do not free it.
RGPOT_API const char *rgpot_fast_last_error(void);

#ifdef __cplusplus
}
#endif
