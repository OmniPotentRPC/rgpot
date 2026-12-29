#pragma once
// MIT License
// Copyright 2023--present rgpot developers
//
// Shared singular-skew decision. The Lennard-Jones one-atom image walk
// and the external potentials both use it. The header is not part of
// the public surface.

#include "rgpot/nlist/detail/OrthorhombicCell.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace rgpot::nlist::detail {

enum class SkewCellGate { Accept, NonFinite, Singular };

// Bound on |det| after each row is scaled to unit Euclidean length.
//
// The unnormalized expansion is bounded by 32 * eps * n0 * n1 * n2, where
// n0, n1, n2 are the Euclidean row norms and eps is
// numeric_limits<double>::epsilon(). Each of the six triple products is at
// most that product N, so their absolute sum is at most 6N. One product is
// rounded five times. With unit roundoff u = eps/2 the forward error is at
// most gamma_5 * 6N, and gamma_5 * 6 is less than 16 * eps. A rank-1 row
// stored as a rounded scalar multiple, or a rank-2 row stored as a rounded
// combination of the other two, perturbs at most nine entries. One entry
// moves the determinant by at most 2*u*N, and nine entries are 9 * eps * N.
// The expansion and the perturbations together are under 25 * eps * N. The
// factor 32 leaves margin over that sum. Dividing each row by its norm
// makes N equal to 1, so the bound on the normalized determinant is
// 32 * eps. The same residual that the unnormalized test meant to catch is
// then independent of a uniform scale.
//
// Each row is divided by its largest absolute entry before the hypotenuse,
// so a finite row of size 1e200 does not overflow the norm. A zero row, or
// a scale that is not finite, returns a quiet NaN.
inline constexpr double kSkewNormalizedBound =
    32.0 * std::numeric_limits<double>::epsilon();

inline double skewCellDeterminant(const double box[9]) noexcept {
  return box[0] * (box[4] * box[8] - box[5] * box[7]) -
         box[1] * (box[3] * box[8] - box[5] * box[6]) +
         box[2] * (box[3] * box[7] - box[4] * box[6]);
}

inline double skewRowNormalizedDet(const double box[9]) noexcept {
  double rows[9];
  for (int row = 0; row < 3; ++row) {
    const int b = 3 * row;
    const double maxabs =
        std::max(std::abs(box[b]),
                 std::max(std::abs(box[b + 1]), std::abs(box[b + 2])));
    if (!(maxabs > 0.0) || !std::isfinite(maxabs)) {
      return std::numeric_limits<double>::quiet_NaN();
    }
    const double x = box[b] / maxabs;
    const double y = box[b + 1] / maxabs;
    const double z = box[b + 2] / maxabs;
    const double norm = std::hypot(x, y, z);
    if (!(norm > 0.0) || !std::isfinite(norm)) {
      return std::numeric_limits<double>::quiet_NaN();
    }
    rows[b] = x / norm;
    rows[b + 1] = y / norm;
    rows[b + 2] = z / norm;
  }
  return skewCellDeterminant(rows);
}

inline double skewCellInfNorm(const double box[9]) noexcept {
  double norm = 0.0;
  for (int row = 0; row < 3; ++row) {
    const int b = 3 * row;
    const double sum =
        (std::abs(box[b]) + std::abs(box[b + 1])) + std::abs(box[b + 2]);
    if (sum > norm) {
      norm = sum;
    }
  }
  return norm;
}

inline bool skewZeroRow(const double box[9]) noexcept {
  for (int row = 0; row < 3; ++row) {
    const int b = 3 * row;
    if (std::hypot(box[b], box[b + 1], box[b + 2]) == 0.0) {
      return true;
    }
  }
  return false;
}

// Accept, a non-finite entry, or a singular skew cell. A null box is the
// caller's check. An orthorhombic cell is accepted here, including a zero
// diagonal.
inline SkewCellGate singularSkewGate(const double *box) noexcept {
  for (int i = 0; i < 9; ++i) {
    if (!std::isfinite(box[i])) {
      return SkewCellGate::NonFinite;
    }
  }
  if (orthorhombicCell(box)) {
    return SkewCellGate::Accept;
  }
  if (skewZeroRow(box)) {
    return SkewCellGate::Singular;
  }
  if (!std::isfinite(skewCellInfNorm(box))) {
    return SkewCellGate::Singular;
  }
  const double scaled = skewRowNormalizedDet(box);
  if (std::isfinite(scaled) && std::abs(scaled) <= kSkewNormalizedBound) {
    return SkewCellGate::Singular;
  }
  return SkewCellGate::Accept;
}

} // namespace rgpot::nlist::detail
