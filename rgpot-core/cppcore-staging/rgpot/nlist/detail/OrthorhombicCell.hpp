#pragma once
// MIT License
// Copyright 2023--present rgpot developers
//
// Shared orthorhombic test. The neighbour list and the external potentials
// both use it. The header is not part of the public surface.

namespace rgpot::nlist::detail {

// Zero off-diagonals and a non-negative diagonal.
inline bool orthorhombicCell(const double box[9]) {
  return box[1] == 0.0 && box[2] == 0.0 && box[3] == 0.0 && box[5] == 0.0 &&
         box[6] == 0.0 && box[7] == 0.0 && box[0] >= 0.0 && box[4] >= 0.0 &&
         box[8] >= 0.0;
}

} // namespace rgpot::nlist::detail
