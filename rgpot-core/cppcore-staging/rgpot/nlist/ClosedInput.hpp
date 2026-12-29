#pragma once
// MIT License
// Copyright 2023--present rgpot developers

/**
 * @file ClosedInput.hpp
 * @brief The call a short-ranged kernel gets for a slab or a wire.
 */

#include "rgpot/ForceStructs.hpp"
#include "rgpot/nlist/MultiImage.hpp"

#include <array>
#include <cmath>
#include <cstddef>

namespace rgpot::nlist {

/**
 * @brief @a in with every open cell vector closed.
 *
 * A cell vector of length zero is an open direction. A cell with one or two of
 * them has no volume, so no face spacing says which images a kernel has to
 * sum. closedCell() puts a vector in place of each that no interaction
 * crosses, and the kernel sums the images along the others as in any cell.
 *
 * A cell with three nonzero vectors stays as it is, and so does a cell of
 * zeros, for which each kernel has its own answer. A slab and a wire have no
 * volume to divide a virial by, so their call asks for no stress. A kernel that
 * writes a stress without being asked clears it when changed() is true.
 *
 * One atom in a cell whose vectors overflow or are not finite stays with the
 * kernel too: the pair kernels answer it, and refuse two atoms there.
 */
class ClosedInput {
public:
  /// @a range is the distance beyond which two atoms do not interact, in
  /// Angstrom.
  ClosedInput(const ForceInput &in, double range) : in_(in) {
    if (in.box == nullptr || in.pos == nullptr || !(range >= 0.0) ||
        !std::isfinite(range) || !partlyOpen(in.box) ||
        (in.nAtoms < 2 && !measurable(in.box))) {
      return;
    }
    cell_ = closedCell(in.pos, in.nAtoms, in.box, range);
    in_.box = cell_.data();
    in_.compute_stress = false;
  }

  ClosedInput(const ClosedInput &) = delete;
  ClosedInput &operator=(const ClosedInput &) = delete;

  [[nodiscard]] const ForceInput &get() const noexcept { return in_; }

  /// True for a slab or a wire, whose cell get() has closed.
  [[nodiscard]] bool changed() const noexcept {
    return in_.box == cell_.data();
  }

private:
  static bool measurable(const double *box) noexcept {
    double product = 1.0;
    for (std::size_t k = 0; k < 9; k += 3) {
      const double *row = box + k;
      if (row[0] != 0.0 || row[1] != 0.0 || row[2] != 0.0) {
        product *= row[0] * row[0] + row[1] * row[1] + row[2] * row[2];
      }
    }
    return product > 0.0 && std::isfinite(product);
  }

  std::array<double, 9> cell_{};
  ForceInput in_;
};

} // namespace rgpot::nlist
