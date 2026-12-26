#pragma once
// MIT License
// Copyright 2023--present rgpot developers

// Cell geometry shared by the D2 kernels: rows of h are the lattice
// vectors, in the kernel's length unit.

#include "rgpot/nlist/ReducedCell.hpp"

#include <array>
#include <cmath>
#include <stdexcept>
#include <string>

namespace rgpot::d2::detail {

/// Most lattice images the cutoff may reach along one lattice vector. A
/// sum over more has no practical cost, and the count would not stay a
/// small integer.
inline constexpr int kMaxImagesPerAxis = 256;

struct Cell {
  bool periodic = false;
  std::array<double, 9> h{};    // row k is lattice vector k
  std::array<double, 9> hinv{}; // h^{-1}: fractional s = r h^{-1}
  double volume = 0.0;

  /// @p box in Angstrom, row-major; @p bohr_to_ang converts it to bohr.
  static Cell from_box(const double *box, double bohr_to_ang) {
    Cell c;
    if (box == nullptr) {
      return c;
    }
    bool zero = true;
    for (int k = 0; k < 9; ++k) {
      c.h[k] = box[k] / bohr_to_ang;
      zero = zero && box[k] == 0.0;
    }
    if (zero) {
      return c;
    }
    const auto &h = c.h;
    const double det = h[0] * (h[4] * h[8] - h[5] * h[7]) - h[1] * (h[3] * h[8] - h[5] * h[6]) +
                       h[2] * (h[3] * h[7] - h[4] * h[6]);
    if (!(std::abs(det) > 0.0) || !std::isfinite(det)) {
      throw std::invalid_argument("the cell is singular; pass an all-zero box for no periodicity");
    }
    c.periodic = true;
    c.volume = std::abs(det);
    const double id = 1.0 / det;
    c.hinv = {(h[4] * h[8] - h[5] * h[7]) * id, (h[2] * h[7] - h[1] * h[8]) * id,
              (h[1] * h[5] - h[2] * h[4]) * id, (h[5] * h[6] - h[3] * h[8]) * id,
              (h[0] * h[8] - h[2] * h[6]) * id, (h[2] * h[3] - h[0] * h[5]) * id,
              (h[3] * h[7] - h[4] * h[6]) * id, (h[1] * h[6] - h[0] * h[7]) * id,
              (h[0] * h[4] - h[1] * h[3]) * id};
    return c;
  }

  /// Fractional coordinates of @p r: s_k = sum_a r_a hinv[a][k].
  void fractional(const double *r, double *s) const {
    for (int k = 0; k < 3; ++k) {
      s[k] = r[0] * hinv[k] + r[1] * hinv[3 + k] + r[2] * hinv[6 + k];
    }
  }

  void cartesian(const double *s, double *r) const {
    for (int a = 0; a < 3; ++a) {
      r[a] = s[0] * h[a] + s[1] * h[3 + a] + s[2] * h[6 + a];
    }
  }

  /// Throws std::invalid_argument when a cutoff of @p rc reaches more than
  /// kMaxImagesPerAxis images along a lattice vector. The count is taken
  /// in double and compared before any integer conversion, so a cell too
  /// thin for the cutoff is refused instead of overflowing it.
  void require_bounded_images(double rc) const {
    // The pair search counts images along the shortest lattice vectors, so
    // the slant of these ones does not matter.
    const nlist::ReducedCell reduced = nlist::reduceCell(h.data(), {true, true, true});
    if (reduced.refused) {
      throw std::invalid_argument(std::string("D2: ") + nlist::kRefusedCell);
    }
    for (int k = 0; k < 3; ++k) {
      const double spacing = reduced.height[static_cast<std::size_t>(k)];
      const double images = std::ceil(rc / spacing + 0.5);
      if (!(images <= static_cast<double>(kMaxImagesPerAxis))) {
        throw std::invalid_argument(
            "the D2 cutoff reaches more than " + std::to_string(kMaxImagesPerAxis) +
            " lattice images along vector " + std::to_string(k) +
            " of the reduced cell; use a smaller cutoff or a larger cell");
      }
    }
  }
};

} // namespace rgpot::d2::detail
