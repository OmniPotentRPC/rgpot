#pragma once
// MIT License
// Copyright 2023--present rgpot developers

/**
 * @brief Shared neighbour-update, bond-collection, and slice-reduction
 * helpers for three-body potentials (Stillinger-Weber and Tersoff).
 */

#include "rgpot/Staged.hpp"
#include "rgpot/nlist/HalfShell.hpp"
#include "rgpot/nlist/MultiImage.hpp"
#include "rgpot/nlist/NeighbourList.hpp"
#include "rgpot/stress.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <numeric>
#include <vector>

namespace rgpot::nlist {

/// Update @p cells for a three-body cutoff and synchronize @p cache when it
/// carries a positive skin and the cell list rebuilt.
inline void updateThreeBodyCells(Neighbours &cells, const double *positions,
                                 std::size_t n_atoms, const double *box,
                                 double cutoff, Mode mode,
                                 NeighborList *cache) {
  const double skin = (cache != nullptr && cache->skin > 0.0)
                          ? cache->skin
                          : (mode == Mode::Stream ? 0.0 : cutoff / 5.0);
  const auto before = cells.builds();
  updateCells(cells, positions, n_atoms, box, cutoff, skin, Image::Round, mode,
              {true, true, true});
  if (cache != nullptr && cache->skin > 0.0 &&
      (cells.builds() != before || !cache->built)) {
    cache->ref.assign(positions, positions + 3 * n_atoms);
    std::memcpy(cache->box, box, 9 * sizeof(double));
    cache->n = n_atoms;
    cache->cutoff = cutoff;
    cache->skin_used = cache->skin;
    cache->built = true;
  }
}

/// Collect and sort by partner index all neighbour bonds of atom @p i.
template <typename Bond, typename AcceptFn>
inline void collectAtomBonds(const Neighbours &cells, int i,
                             std::vector<Bond> &nb, AcceptFn &&accept) {
  nb.clear();
  if (cells.streaming()) {
    cells.forAtom(static_cast<std::int32_t>(i), accept);
  } else {
    visitDirected(cells, i, static_cast<std::int64_t>(i) + 1, accept);
  }
  std::sort(nb.begin(), nb.end(),
            [](const Bond &a, const Bond &b) { return a.j < b.j; });
}

/// True when the pair term of atom `i` and its bond `(x, y, z)` to atom `j`
/// is counted from `i`. Of two atoms the lower index counts it. An atom has
/// a bond to each of two opposite images of itself, and one of them counts.
inline bool countsPair(int i, int j, double x, double y, double z) noexcept {
  return j > i || (j == i && fullPairFromHere(0.0, 0.0, 0.0, z, y, x));
}

/// The bonds of each atom in one call of a three-body potential.
///
/// `cells` keeps one image of each partner. That is the whole shell while
/// twice the cutoff is below every face spacing of the cell. In a shorter
/// cell every image inside the cutoff is a bond, images of the atom itself
/// among them. Those bonds are kept for this call, and `cells` is left
/// without a list. An edge of length zero in a cell at right angles is an
/// open direction, as it is for `cells`.
class ThreeBodyNeighbours {
public:
  /// `kernel` names the potential in an error about a short cell.
  ThreeBodyNeighbours(Neighbours &cells, const double *positions,
                      std::size_t n_atoms, const double *box, double cutoff,
                      Mode mode, NeighborList *cache, const char *kernel) {
    const std::array<double, 9> cell =
        closedCell(positions, n_atoms, box, cutoff);
    if (!(cellVolume(cell.data()) > 0.0) ||
        !cutoffExceedsHalfFace(cell.data(), cutoff, {true, true, true})) {
      updateThreeBodyCells(cells, positions, n_atoms, box, cutoff, mode, cache);
      cells_ = &cells;
      return;
    }
    cells = Neighbours{};
    if (cache != nullptr) {
      cache->clear();
    }
    gather(positions, n_atoms, cell.data(), cutoff, kernel);
  }

  /// Calls `accept(i, j, dx, dy, dz, r2)` with `d = r_i - r_j` for each bond
  /// of atom `i`. The bonds it appends to `nb` are in the order of `j`.
  template <typename Bond, typename AcceptFn>
  void collect(int i, std::vector<Bond> &nb, AcceptFn &&accept) const {
    if (cells_ != nullptr) {
      collectAtomBonds(*cells_, i, nb, accept);
      return;
    }
    nb.clear();
    const auto atom = static_cast<std::size_t>(i);
    for (std::size_t p = begin_[atom]; p < begin_[atom + 1]; ++p) {
      const Image &m = images_[ends_[p] / 2];
      if (ends_[p] % 2 == 0) {
        accept(m.i, m.j, m.dx, m.dy, m.dz, m.r2);
      } else {
        accept(m.j, m.i, -m.dx, -m.dy, -m.dz, m.r2);
      }
    }
  }

private:
  struct Image {
    std::int32_t i;
    std::int32_t j;
    double dx;
    double dy;
    double dz;
    double r2;
  };

  /// `box`, with each open direction given an edge no image can cross.
  static std::array<double, 9> closedCell(const double *positions,
                                          std::size_t n_atoms,
                                          const double *box, double cutoff) {
    std::array<double, 9> cell{};
    std::copy_n(box, 9, cell.begin());
    for (std::size_t k = 0; k < 9; ++k) {
      if (k % 4 != 0 && cell[k] != 0.0) {
        return cell;
      }
    }
    for (std::size_t axis = 0; axis < 3; ++axis) {
      if (cell[4 * axis] != 0.0 || n_atoms == 0) {
        continue;
      }
      double low = positions[axis];
      double high = low;
      for (std::size_t a = 1; a < n_atoms; ++a) {
        low = std::min(low, positions[3 * a + axis]);
        high = std::max(high, positions[3 * a + axis]);
      }
      cell[4 * axis] = (high - low) + 3.0 * cutoff;
    }
    return cell;
  }

  /// Every image inside the cutoff once, and for each atom the images it is
  /// an end of. An image of the atom itself has that atom at both ends.
  void gather(const double *positions, std::size_t n_atoms, const double *cell,
              double cutoff, const char *kernel) {
    visitInclusiveHalfImages(
        positions, n_atoms, cell, cutoff, kernel, nullptr,
        [&](std::int32_t i, std::int32_t j, double dx, double dy, double dz,
            double r2) { images_.push_back({i, j, dx, dy, dz, r2}); });
    begin_.assign(n_atoms + 1, 0);
    for (const Image &m : images_) {
      ++begin_[static_cast<std::size_t>(m.i) + 1];
      ++begin_[static_cast<std::size_t>(m.j) + 1];
    }
    std::partial_sum(begin_.begin(), begin_.end(), begin_.begin());
    // The walk goes up in i and then in j, so each atom meets its partners
    // in ascending order.
    std::vector<std::size_t> next(begin_.begin(), begin_.end() - 1);
    ends_.resize(2 * images_.size());
    for (std::size_t k = 0; k < images_.size(); ++k) {
      ends_[next[static_cast<std::size_t>(images_[k].i)]++] = 2 * k;
      ends_[next[static_cast<std::size_t>(images_[k].j)]++] = 2 * k + 1;
    }
  }

  const Neighbours *cells_ = nullptr;
  std::vector<Image> images_;
  std::vector<std::size_t> begin_;
  /// Twice the index in `images_`, plus one at its second end.
  std::vector<std::size_t> ends_;
};

/// Clamp cosine of two bond vectors to [-1, 1].
inline double clampCosine(double c) noexcept {
  if (c > 1.0) {
    return 1.0;
  }
  if (c < -1.0) {
    return -1.0;
  }
  return c;
}

} // namespace rgpot::nlist
