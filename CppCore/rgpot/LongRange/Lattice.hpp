#pragma once
// MIT License
// Copyright 2023--present rgpot developers

// Row-major cell. Rows of H are the lattice vectors, matching ForceInput.

#include "rgpot/nlist/ReducedCell.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <numeric>
#include <stdexcept>
#include <string>

namespace rgpot::lr {

struct CellGeom {
  double H[3][3]{};
  double inv[3][3]{};
  double recip[3][3]{}; // b_i · a_j = delta_ij, no 2 pi. Rows are b_i.
  double volume = 0.0;

  // s = r * H^{-1}. k_phys = 2 pi * sum_i m_i recip[i].
  void fractional(const double r[3], double s[3]) const noexcept {
    for (int d = 0; d < 3; ++d) {
      s[d] = r[0] * inv[0][d] + r[1] * inv[1][d] + r[2] * inv[2][d];
    }
  }
};

inline CellGeom cell_from_box(const double *box) {
  if (box == nullptr) {
    throw std::invalid_argument("periodic electrostatics need a cell");
  }
  CellGeom g;
  for (int r = 0; r < 3; ++r) {
    for (int c = 0; c < 3; ++c) {
      g.H[r][c] = box[3 * r + c];
    }
  }
  const double *a0 = g.H[0];
  const double *a1 = g.H[1];
  const double *a2 = g.H[2];
  const double c0 = a1[1] * a2[2] - a1[2] * a2[1];
  const double c1 = a1[2] * a2[0] - a1[0] * a2[2];
  const double c2 = a1[0] * a2[1] - a1[1] * a2[0];
  const double det = a0[0] * c0 + a0[1] * c1 + a0[2] * c2;
  if (!(std::abs(det) > 0.0) || !std::isfinite(det)) {
    throw std::invalid_argument("cell is singular");
  }
  g.volume = std::abs(det);
  const double invdet = 1.0 / det;
  // Inverse of a row-vector matrix: columns of the cofactor over det.
  g.inv[0][0] = c0 * invdet;
  g.inv[1][0] = c1 * invdet;
  g.inv[2][0] = c2 * invdet;
  g.inv[0][1] = (a2[1] * a0[2] - a2[2] * a0[1]) * invdet;
  g.inv[1][1] = (a2[2] * a0[0] - a2[0] * a0[2]) * invdet;
  g.inv[2][1] = (a2[0] * a0[1] - a2[1] * a0[0]) * invdet;
  g.inv[0][2] = (a0[1] * a1[2] - a0[2] * a1[1]) * invdet;
  g.inv[1][2] = (a0[2] * a1[0] - a0[0] * a1[2]) * invdet;
  g.inv[2][2] = (a0[0] * a1[1] - a0[1] * a1[0]) * invdet;

  auto cross = [](const double *u, const double *v, double *o) {
    o[0] = u[1] * v[2] - u[2] * v[1];
    o[1] = u[2] * v[0] - u[0] * v[2];
    o[2] = u[0] * v[1] - u[1] * v[0];
  };
  cross(a1, a2, g.recip[0]);
  cross(a2, a0, g.recip[1]);
  cross(a0, a1, g.recip[2]);
  for (int i = 0; i < 3; ++i) {
    for (int c = 0; c < 3; ++c) {
      g.recip[i][c] *= invdet;
    }
  }
  return g;
}

/// The cell a reciprocal sum works in.
///
/// Wave vectors up to a fixed index, or a mesh with a fixed number of points,
/// resolve less the longer the lattice vectors are. The slanted vector
/// `b + 17 a` is much longer than `b` and spans the same lattice.
struct ShortCell {
  std::array<double, 9> box{};
  /// The caller's vector of the same rank in length: a mesh count given for
  /// the longest vector goes to the longest vector.
  std::array<int, 3> partner{0, 1, 2};
};

/// The shorter vectors of the lattice. The caller's own ones are kept, bit
/// for bit, unless the sorted lengths of the new ones are all at most
/// theirs, so no axis is resolved less than the caller asked for.
inline ShortCell short_cell(const double *box) {
  if (box == nullptr) {
    throw std::invalid_argument("periodic electrostatics need a cell");
  }
  ShortCell out;
  std::copy(box, box + 9, out.box.begin());
  const nlist::ReducedCell reduced =
      nlist::reduceCell(box, {true, true, true});
  if (reduced.refused) {
    throw std::invalid_argument(std::string("long range: ") +
                                nlist::kRefusedCell);
  }
  if (!reduced.changed) {
    return out;
  }
  const auto ranked = [](const double *h, std::array<double, 3> *length) {
    std::array<double, 3> by_row{};
    for (std::size_t r = 0; r < 3; ++r) {
      by_row[r] = std::hypot(h[3 * r], h[3 * r + 1], h[3 * r + 2]);
    }
    std::array<int, 3> order{};
    std::iota(order.begin(), order.end(), 0);
    std::stable_sort(order.begin(), order.end(), [&](int a, int b) {
      return by_row[static_cast<std::size_t>(a)] <
             by_row[static_cast<std::size_t>(b)];
    });
    for (std::size_t k = 0; k < 3; ++k) {
      (*length)[k] = by_row[static_cast<std::size_t>(order[k])];
    }
    return order;
  };
  std::array<double, 3> given{};
  std::array<double, 3> found{};
  const std::array<int, 3> given_order = ranked(box, &given);
  const std::array<int, 3> found_order = ranked(reduced.box.data(), &found);
  for (std::size_t k = 0; k < 3; ++k) {
    if (found[k] > given[k]) {
      return out;
    }
  }
  out.box = reduced.box;
  for (std::size_t k = 0; k < 3; ++k) {
    out.partner[static_cast<std::size_t>(found_order[k])] = given_order[k];
  }
  return out;
}

} // namespace rgpot::lr
