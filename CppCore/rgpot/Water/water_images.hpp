#pragma once
// MIT License
// Copyright 2023--present rgpot developers

/**
 * @brief Whole molecules and their periodic images for the water kernels.
 *
 * The pair functions of the water kernels take the sites of two molecules and
 * switch the interaction off with the distance of the centres. Both read
 * distances as they are, so the sites of a molecule must not be split by a
 * face of the cell, and each image of a molecule is handed over at its own
 * place. This header puts the molecules together and walks their images.
 */

#include "rgpot/nlist/MinimumImage.hpp"
#include "rgpot/nlist/MultiImage.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <initializer_list>
#include <limits>
#include <vector>

namespace forcefields {

/// The three cell vectors, one after the other. An edge of length zero in a
/// cell at right angles is an open direction.
using Cell = std::array<double, 9>;

/// Periods for PotentialBase::setPeriodicity() that leave a distance alone.
inline constexpr double kOpen[3] = {std::numeric_limits<double>::infinity(),
                                    std::numeric_limits<double>::infinity(),
                                    std::numeric_limits<double>::infinity()};

/// The sites of one molecule.
struct Molecule {
  double h1[3];
  double h2[3];
  double o[3];
  double n[3]; ///< Site of the negative charge.
  double c[3]; ///< Centre of the three charges.

  /// The molecule moved by `shift`.
  [[nodiscard]] Molecule moved(const double shift[3]) const {
    Molecule m = *this;
    for (double *site : {m.h1, m.h2, m.o, m.n, m.c}) {
      for (int a = 0; a < 3; ++a) {
        site[a] += shift[a];
      }
    }
    return m;
  }

  /// The mirror image in the plane z = 0.
  [[nodiscard]] Molecule mirrored() const {
    Molecule m = *this;
    for (double *site : {m.h1, m.h2, m.o, m.n, m.c}) {
      site[2] = -site[2];
    }
    return m;
  }
};

/// The molecules in `r`, which holds `count` pairs of hydrogens and then
/// `count` oxygens. Each hydrogen is taken at the image nearest to its oxygen.
/// The negative charge is the mean of the atoms with weight `wh` on each
/// hydrogen and the rest on the oxygen.
inline std::vector<Molecule> wholeMolecules(int count, const double *r,
                                            const Cell &cell, double wh) {
  const auto n = static_cast<std::size_t>(count);
  std::vector<Molecule> molecules(n);
  if (n == 0) {
    return molecules;
  }
  const Cell closed = rgpot::nlist::closedCell(r, 3 * n, cell.data(), 1.0);
  const rgpot::nlist::MinimumImage nearest(closed.data(), {true, true, true});
  for (std::size_t i = 0; i < n; ++i) {
    const double *h1 = r + 6 * i;
    const double *h2 = h1 + 3;
    const double *o = r + 6 * n + 3 * i;
    double d1[3] = {h1[0] - o[0], h1[1] - o[1], h1[2] - o[2]};
    double d2[3] = {h2[0] - o[0], h2[1] - o[1], h2[2] - o[2]};
    nearest.fold(d1[0], d1[1], d1[2]);
    nearest.fold(d2[0], d2[1], d2[2]);
    Molecule &m = molecules[i];
    for (int a = 0; a < 3; ++a) {
      m.h1[a] = o[a] + d1[a];
      m.h2[a] = o[a] + d2[a];
      m.o[a] = o[a];
      m.n[a] = o[a] + wh * (d1[a] + d2[a]);
      m.c[a] = (m.h1[a] + m.h2[a] + m.n[a]) / 3.0;
    }
  }
  return molecules;
}

/// True when `fixed` marks the three atoms of molecule `i` of `count`.
inline bool allFixed(const bool *fixed, int count, int i) {
  return fixed != nullptr && fixed[2 * i] && fixed[2 * i + 1] &&
         fixed[2 * count + i];
}

/// Calls `fn(i, j, d)` for each image of a pair of points within `cutoff`,
/// with `d = r_i - r_j` at that image and `j >= i`. A point meets its own
/// images too, one of each opposite two. The errors are those of
/// rgpot::nlist::visitInclusiveHalfImages.
template <typename Fn>
void walkImages(const double *points, int count, const Cell &cell,
                double cutoff, const char *kernel, const char *coincident,
                Fn &&fn) {
  // The pair functions apply the cutoff to a distance they work out
  // themselves. The walk reaches a hair further than its rounding.
  const double reach = cutoff * (1.0 + 1.0e-8);
  const auto n = static_cast<std::size_t>(count);
  const Cell closed = rgpot::nlist::closedCell(points, n, cell.data(), reach);
  rgpot::nlist::visitInclusiveHalfImages(
      points, n, closed.data(), reach, kernel, coincident,
      [&](std::int32_t i, std::int32_t j, double dx, double dy, double dz,
          double) {
        const double d[3] = {dx, dy, dz};
        fn(static_cast<int>(i), static_cast<int>(j), d);
      });
}

/// Calls `fn(i, j, partner)` for each image of a pair of molecules whose
/// oxygens or whose centres are within `cutoff`. `partner` is molecule `j` at
/// that image. The order and the errors are those of walkImages().
template <typename Fn>
void walkMolecules(const std::vector<Molecule> &molecules, const Cell &cell,
                   double cutoff, const char *kernel, const char *coincident,
                   Fn &&fn) {
  std::vector<double> oxygens;
  oxygens.reserve(3 * molecules.size());
  double offset = 0.0;
  for (const Molecule &m : molecules) {
    oxygens.insert(oxygens.end(), m.o, m.o + 3);
    offset = std::max(
        offset, std::hypot(m.c[0] - m.o[0], m.c[1] - m.o[1], m.c[2] - m.o[2]));
  }
  // Two centres are closer than their oxygens by at most both offsets.
  walkImages(oxygens.data(), static_cast<int>(molecules.size()), cell,
             cutoff + 2.0 * offset, kernel, coincident,
             [&](int i, int j, const double d[3]) {
               const Molecule &one = molecules[static_cast<std::size_t>(i)];
               const Molecule &other = molecules[static_cast<std::size_t>(j)];
               double shift[3];
               for (int a = 0; a < 3; ++a) {
                 shift[a] = one.o[a] - other.o[a] - d[a];
               }
               fn(i, j, other.moved(shift));
             });
}

} // namespace forcefields
