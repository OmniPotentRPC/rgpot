#pragma once
// MIT License
// Copyright 2023--present rgpot developers

#include <algorithm>
#include <cmath>
#include <cstddef>

namespace rgpot::spec {

/// What of an evaluation is not finite, or null. A NaN compares false with
/// every threshold, so an MD code goes on with it.
inline const char *notFinite(double energy, const double *forces, std::size_t atoms) {
  if (!std::isfinite(energy)) {
    return "the energy is not finite";
  }
  const bool finite =
      std::all_of(forces, forces + 3 * atoms, [](double f) { return std::isfinite(f); });
  return finite ? nullptr : "the forces are not finite";
}

} // namespace rgpot::spec
