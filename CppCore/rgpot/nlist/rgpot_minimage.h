#pragma once
// MIT License
// Copyright 2023--present rgpot developers
//
// The minimum-image wrap librgpot exports. It calls the minimage library,
// which librgpot loads at run time; see rgpot/nlist/Minimage.hpp for where
// it looks.

#include <stddef.h>
#include <stdint.h>

#include "rgpot/rgpot_api.h"

#ifdef __cplusplus
extern "C" {
#endif

/// Minimum-image wrap of `n` packed difference vectors into `out`, which
/// may be `diffs`. `cell9` is the lattice vectors a, b, c packed as ax,
/// ay, az, bx, by, bz, cx, cy, cz; `periodic` is three ints, nonzero for
/// an axis that folds. A diagonal cell, and a sheared cell periodic on
/// every axis, take minimage's wrap: the fractional fold, which on a
/// sheared cell is the minimum image only for a vector shorter than half
/// the smallest face width. A sheared cell with an open axis, which the
/// wrap does not serve, takes minimage's nearest image. Returns 0 on
/// success; a positive minimage status for a cell minimage refuses; or a
/// negative value, -1 when no minimage library can be loaded. `out` is
/// not written on a nonzero return.
RGPOT_API int32_t rgpot_minimage_wrap(const double *cell9, const int32_t *periodic,
                                      const double *diffs, size_t n, double *out);

#ifdef __cplusplus
}
#endif
