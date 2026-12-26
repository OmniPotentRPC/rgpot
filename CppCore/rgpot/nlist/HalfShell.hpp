#pragma once
// MIT License
// Copyright 2023--present rgpot developers

/**
 * @file HalfShell.hpp
 * @brief What a three-body potential records of the Verlet list it holds.
 */

#include <cstddef>
#include <vector>

namespace rgpot::nlist {

/// The skin a caller asks a Stillinger-Weber or Tersoff kernel for, and the
/// coordinates of the build that serves it. The pairs are in the Neighbours
/// of the kernel.
///
/// `skin` is the extra search distance in Angstrom. A positive skin is used
/// in place of the kernel's own, and the kernel then fills the members after
/// `clear`. With a skin of 0 it leaves them alone.
struct NeighborList {
  double skin = 0;
  /// Marks the record as empty. The next call with a positive skin fills it
  /// from its own coordinates, also when it reuses the pairs.
  void clear() { built = false; }

  /// Row-major positions and cell, Angstrom.
  std::vector<double> ref;
  double box[9]{};
  std::size_t n = 0;
  double cutoff = 0;
  double skin_used = 0;
  bool built = false;
};

} // namespace rgpot::nlist
