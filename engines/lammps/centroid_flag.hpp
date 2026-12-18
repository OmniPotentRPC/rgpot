#pragma once
// MIT License
// Copyright 2023--present rgpot developers

namespace rgpot {

/// The centroid stress equals the per-atom virial for every potential
/// that publishes one, except a three-body angle term. @c angle is
/// Locality::full, the full neighbour list of pair_sw and pair_tersoff.
inline bool centroidStressMatchesVirial(bool per_atom, bool angle) noexcept {
  return per_atom && !angle;
}

} // namespace rgpot
