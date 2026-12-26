#pragma once
// MIT License
// Copyright 2023--present rgpot developers

#include "rgpot/rgpot_api.h"

#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>

namespace rgpot::nlist {

/// The same lattice in the vectors a neighbour search wants.
///
/// A lattice has many cells. `b` and `b + 17 a` span the same one with `a`,
/// but the second cell is thin between its faces, and a search that counts
/// images by the face spacings of the cell as written then visits thousands
/// of times more of them. reduceCell() picks the cell with the widest face
/// spacings. Those spacings belong to the lattice, so the cost of a search
/// and the point where it is refused do not depend on how a caller writes
/// the cell.
///
/// The row `r` of `box` is `sum_k change[3 r + k] * (row k of the caller)`,
/// with integer coefficients of determinant 1 or -1. An image `S` of the
/// reduced cell is the image `S * change` of the caller's cell, which
/// callerShift() works out. Volume and pair vectors are those of the
/// lattice, so energies, forces and a Cartesian stress need no mapping.
///
/// Only periodic vectors are combined. The row of an open axis is the part
/// of the caller's vector at right angles to the periodic ones: no image is
/// taken along it, so its component along them has no meaning.
///
/// A cell whose spacings are already the widest comes back with the
/// caller's own vectors on its periodic axes, bit for bit.
struct ReducedCell {
  /// Row-major lattice vectors.
  std::array<double, 9> box{};
  /// Fractional coordinates are `f_k = sum_c r_c * inverse[3 c + k]`.
  std::array<double, 9> inverse{};
  /// Distance between the two faces each vector joins.
  std::array<double, 3> height{};
  std::array<std::int64_t, 9> change{1, 0, 0, 0, 1, 0, 0, 0, 1};
  /// Bound on the rounding of one caller-side step along each reduced
  /// vector, a length. Zero while `changed` is false.
  std::array<double, 3> rounding{};
  std::array<bool, 3> periodic{};
  /// `change` is not the identity.
  bool changed = false;
  /// The vectors span no volume, or they are so slanted that rounding hides
  /// the short vectors between them. Nothing else is set then.
  bool refused = false;

  /// Lattice shifts within `reach` of a point: the product over the
  /// periodic axes of `2 * ceil(reach / height) + 1`.
  [[nodiscard]] double images(double reach) const noexcept {
    double count = 1.0;
    for (std::size_t k = 0; k < 3; ++k) {
      if (periodic[k]) {
        count *= 2.0 * std::ceil(reach / height[k]) + 1.0;
      }
    }
    return count;
  }

  /// Rewrites an image of the reduced cell as the image of the caller's
  /// cell. False when it does not fit in an `int`.
  [[nodiscard]] bool callerShift(int &h, int &k, int &l) const noexcept {
    if (!changed) {
      return true;
    }
    // reduceCell() keeps every entry of `change` below 2^30, so the sum of
    // three products with an int fits in 64 bits.
    const std::int64_t s[3] = {h, k, l};
    int out[3];
    for (std::size_t c = 0; c < 3; ++c) {
      const std::int64_t sum =
          s[0] * change[c] + s[1] * change[3 + c] + s[2] * change[6 + c];
      if (sum < std::numeric_limits<int>::min() ||
          sum > std::numeric_limits<int>::max()) {
        return false;
      }
      out[c] = static_cast<int>(sum);
    }
    h = out[0];
    k = out[1];
    l = out[2];
    return true;
  }
};

/// What a refused cell is told, after the name of the kernel.
inline constexpr const char *kRefusedCell =
    "the periodic cell has no volume, or its vectors are so slanted that "
    "rounding hides the short vectors of the lattice; write the cell with "
    "shorter vectors";

/// The cell of the lattice of `box` with the widest face spacings. `refused`
/// is set when the vectors are not finite, span no volume, or are longer
/// than those spacings by a factor near 1e7. A cell at right angles comes
/// back as it is, and an edge of length zero then has the height zero.
[[nodiscard]] RGPOT_API ReducedCell
reduceCell(const double *box, const std::array<bool, 3> &periodic);

/// The cell that `change` makes of `box`, with the same fields. A list that
/// is kept while its cell deforms stays in one set of vectors this way.
[[nodiscard]] RGPOT_API ReducedCell
changeCell(const double *box, const std::array<bool, 3> &periodic,
           const std::array<std::int64_t, 9> &change);

} // namespace rgpot::nlist
