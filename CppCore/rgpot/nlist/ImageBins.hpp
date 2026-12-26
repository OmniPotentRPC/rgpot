#pragma once
// MIT License
// Copyright 2023--present rgpot developers

/**
 * @brief Orthogonal image sums with bins at least as wide as the cutoff.
 *
 * visitHalfImages and visitInclusiveHalfImages use this when the cell is
 * orthogonal and this thread may still build a neighbour grid. Bins are at
 * least the cutoff wide, so a short face is one bin and a long face is
 * several. Each atom is paired once with the atoms of the neighbouring
 * bins, and the lattice shifts of that pair are the ones inside the same
 * window HalfImageWalk would use whose separation is inside the cutoff.
 * The kept images are the same set. A sheared cell, a released neighbour
 * library, or a bin grid this walk will not build returns false, and the
 * caller uses HalfImageWalk.
 *
 * A pair of atoms is visited once for all of its images. That pays when the
 * cutoff is several cell edges long and a row of HalfImageWalk holds
 * thousands of images. Where a pair has less than half an image inside the
 * cutoff on average, HalfImageWalk is the faster one, and rowGridPays picks it.
 * pair_loop_bench times the two walks.
 */

#include "rgpot/nlist/Coincident.hpp"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <unordered_map>
#include <utility>
#include <vector>

namespace rgpot::nlist {

/// Defined in MultiImage.hpp. Declared here so the bin walk can use it.
inline double faceSpacing(const double *box, int axis) noexcept;

namespace detail {

/// One of a self-image pair `±S`, the half list rule. The opposite
/// shift is the same image, so the walk keeps this one.
inline bool keepSelfShift(int h, int k, int l) noexcept {
  const long long sum = static_cast<long long>(h) + k + l;
  if (sum < 0) {
    return false;
  }
  if (sum == 0 && (l < 0 || (l == 0 && k < 0))) {
    return false;
  }
  return h != 0 || k != 0 || l != 0;
}

using ImageRetireHook = bool (*)() noexcept;

/// Set from exiting threads while others read it, so it is atomic.
/// Hidden so ELF does not export its local static as STB_GNU_UNIQUE.
#if (defined(__GNUC__) || defined(__clang__)) && !defined(_WIN32) && !defined(__CYGWIN__)
__attribute__((visibility("hidden")))
#endif
inline std::atomic<ImageRetireHook> &imageRetireHook() noexcept {
  static std::atomic<ImageRetireHook> hook{nullptr};
  return hook;
}

inline void setImageLibraryRetireHook(ImageRetireHook hook) noexcept {
  imageRetireHook().store(hook, std::memory_order_relaxed);
}

/// True after this thread has released the neighbour library. The image
/// sum must not call it. Off Apple the hook is never set.
inline bool imageLibraryRetired() noexcept {
  const ImageRetireHook hook =
      imageRetireHook().load(std::memory_order_relaxed);
  return hook != nullptr && hook();
}

struct ImageBinKey {
  int x = 0;
  int y = 0;
  int z = 0;
  bool operator==(const ImageBinKey &other) const noexcept {
    return x == other.x && y == other.y && z == other.z;
  }
};

struct ImageBinHash {
  std::size_t operator()(ImageBinKey key) const noexcept {
    std::size_t h = static_cast<std::size_t>(key.x) * 0x9E3779B1u;
    h ^= static_cast<std::size_t>(key.y) * 0x85EBCA77u;
    h ^= static_cast<std::size_t>(key.z) * 0xC2B2AE3Du;
    return h;
  }
};

inline int wrapBin(int index, int count) noexcept {
  int wrapped = index % count;
  if (wrapped < 0) {
    wrapped += count;
  }
  return wrapped;
}

/// Shrink `[window_lo, window_hi]` to the shifts whose component can lie
/// inside the cutoff. The window is the one HalfImageWalk uses. The bound
/// is widened by one ulp, then the exact distance test drops the rest.
inline void tightenShift(double delta, double edge, double cutoff, int &lo,
                         int &hi) noexcept {
  const double left = (delta - cutoff) / edge;
  const double right = (delta + cutoff) / edge;
  double lo_d = std::min(left, right);
  double hi_d = std::max(left, right);
  lo_d = std::nextafter(lo_d, -std::numeric_limits<double>::infinity());
  hi_d = std::nextafter(hi_d, std::numeric_limits<double>::infinity());
  if (std::isfinite(lo_d) && lo_d > static_cast<double>(lo)) {
    if (lo_d >= static_cast<double>(hi) + 1.0) {
      lo = 1;
      hi = 0;
      return;
    }
    lo = static_cast<int>(std::floor(lo_d));
  }
  if (std::isfinite(hi_d) && hi_d < static_cast<double>(hi)) {
    if (hi_d <= static_cast<double>(lo) - 1.0) {
      lo = 1;
      hi = 0;
      return;
    }
    hi = static_cast<int>(std::ceil(hi_d));
  }
}

/// True when HalfImageWalk is expected to beat the bins of
/// tryOrthogonalImages. This decides speed only: both keep the same images.
///
/// The bins cost the same for every pair of atoms in reach, and the row grid
/// costs the same for every image inside the cutoff. So the measure is the
/// images a pair has on average: the volume of the cutoff sphere over the
/// volume the atoms are spread through. The atoms' own span bounds that
/// volume, not the cell alone, because a dense cluster in a wide box has most
/// of its pairs inside the cutoff. Half a cutoff is added to the span for the
/// part of a sphere that reaches past the outer atoms.
///
/// The row grid also has one bin for each cube of the cutoff in the cell, full
/// or empty, so a nearly empty cell stays with the bins.
inline bool rowGridPays(const double *pos, std::size_t n, const double *box,
                        const int extent[3], double cutoff) noexcept {
  constexpr std::size_t kMinAtoms = 8;
  constexpr double kMaxImagesPerPair = 0.5;
  constexpr double kMaxBinsPerAtom = 256.0;
  if (n < kMinAtoms) {
    return false;
  }
  // Both in units of the cutoff.
  double spread = 1.0;
  double grid = 1.0;
  for (int axis = 0; axis < 3; ++axis) {
    double low = pos[axis];
    double high = low;
    for (std::size_t a = 1; a < n; ++a) {
      low = std::min(low, pos[3 * a + static_cast<std::size_t>(axis)]);
      high = std::max(high, pos[3 * a + static_cast<std::size_t>(axis)]);
    }
    const double span = (high - low) / cutoff;
    double width = std::max(1.0, span + 0.5);
    double length = span;
    if (extent[axis] > 0) {
      length = std::abs(box[4 * axis]) / cutoff;
      width = std::min(width, length);
    }
    spread *= width;
    grid *= std::max(1.0, length);
  }
  constexpr double kSphere = 4.18879020478639;
  return kSphere < kMaxImagesPerPair * spread &&
         grid <= kMaxBinsPerAtom * static_cast<double>(n);
}

/// Enumerate the kept images of an orthogonal cell. `extent` is the
/// per-axis window half-width already validated by the caller, zero on an
/// axis that is not periodic. `inverse` is the column inverse of the cell.
/// Returns false when this walk does not apply.
template <bool Inclusive, typename Fn>
bool tryOrthogonalImages(const double *pos, std::size_t n, const double *box,
                         const int extent[3], const double inverse[9],
                         double cutoff, const char *coincident, Fn &&fn) {
  if (imageLibraryRetired()) {
    return false;
  }
  if (n > static_cast<std::size_t>(std::numeric_limits<std::int32_t>::max())) {
    return false;
  }
  const double off[6] = {box[1], box[2], box[3], box[5], box[6], box[7]};
  for (double value : off) {
    if (value != 0.0) {
      return false;
    }
  }
  const double edges[3] = {box[0], box[4], box[8]};
  for (int axis = 0; axis < 3; ++axis) {
    if (extent[axis] > 0 &&
        (!(edges[axis] != 0.0) || !std::isfinite(edges[axis]))) {
      return false;
    }
  }

  const double cut2 = cutoff * cutoff;
  auto emit = [&](std::size_t i, std::size_t j) {
    int lo[3];
    int hi[3];
    const double delta[3] = {pos[3 * i] - pos[3 * j],
                             pos[3 * i + 1] - pos[3 * j + 1],
                             pos[3 * i + 2] - pos[3 * j + 2]};
    for (int axis = 0; axis < 3; ++axis) {
      const int ext = extent[axis];
      if (ext <= 0) {
        lo[axis] = 0;
        hi[axis] = 0;
        continue;
      }
      int centre = 0;
      if (i != j) {
        centre = static_cast<int>(std::llround(delta[axis] / edges[axis]));
      }
      lo[axis] = centre - ext;
      hi[axis] = centre + ext;
      tightenShift(delta[axis], edges[axis], cutoff, lo[axis], hi[axis]);
    }
    if (lo[0] > hi[0] || lo[1] > hi[1] || lo[2] > hi[2]) {
      return;
    }
    const auto ii = static_cast<std::int32_t>(i);
    const auto jj = static_cast<std::int32_t>(j);
    // The window may end on the largest int.
    // An int index cannot advance past that value, so the walk
    // counts in a wider integer and stays inside the cutoff.
    for (std::int64_t h = lo[0]; h <= hi[0]; ++h) {
      const double dx = delta[0] - static_cast<double>(h) * edges[0];
      const double x2 = dx * dx;
      if (x2 > cut2) {
        continue;
      }
      for (std::int64_t k = lo[1]; k <= hi[1]; ++k) {
        const double dy = delta[1] - static_cast<double>(k) * edges[1];
        const double xy2 = x2 + dy * dy;
        if (xy2 > cut2) {
          continue;
        }
        for (std::int64_t l = lo[2]; l <= hi[2]; ++l) {
          if (i == j && !keepSelfShift(static_cast<int>(h), static_cast<int>(k),
                                       static_cast<int>(l))) {
            continue;
          }
          const double dz = delta[2] - static_cast<double>(l) * edges[2];
          const double r2 = xy2 + dz * dz;
          if (!(r2 > kSamePoint2)) {
            if (i != j && coincident != nullptr && onePoint(r2)) {
              throwCoincident(coincident, ii, jj);
            }
            if (!(r2 > 0.0)) {
              continue;
            }
          }
          if (Inclusive) {
            if (r2 > cut2) {
              continue;
            }
          } else if (!(r2 < cut2)) {
            continue;
          }
          fn(ii, jj, dx, dy, dz, r2);
        }
      }
    }
  };

  int nbin[3] = {1, 1, 1};
  double spacing[3] = {0.0, 0.0, 0.0};
  for (int axis = 0; axis < 3; ++axis) {
    if (extent[axis] <= 0) {
      continue;
    }
    spacing[axis] = faceSpacing(box, axis);
    if (!(spacing[axis] > cutoff)) {
      continue;
    }
    const double bins = std::floor(spacing[axis] / cutoff);
    if (!(bins >= 1.0) ||
        bins > static_cast<double>(std::numeric_limits<int>::max())) {
      return false;
    }
    nbin[axis] = std::max(1, static_cast<int>(bins));
  }
  const bool single =
      nbin[0] == 1 && nbin[1] == 1 && nbin[2] == 1;
  if (single) {
    for (std::size_t i = 0; i < n; ++i) {
      for (std::size_t j = i; j < n; ++j) {
        emit(i, j);
      }
    }
    return true;
  }

  // Folding a coordinate past this magnitude is not exact. The direct
  // walk still is, because it uses separations.
  for (std::size_t a = 0; a < 3 * n; ++a) {
    if (!std::isfinite(pos[a]) || std::abs(pos[a]) > 1.0e15) {
      return false;
    }
  }

  int reach[3] = {0, 0, 0};
  for (int axis = 0; axis < 3; ++axis) {
    if (nbin[axis] <= 1) {
      continue;
    }
    const double width = spacing[axis] / static_cast<double>(nbin[axis]);
    if (!(width > 0.0) || !std::isfinite(width)) {
      return false;
    }
    const double shells = std::ceil(cutoff / width);
    if (!(shells >= 0.0) || shells > 4.0) {
      return false;
    }
    reach[axis] = static_cast<int>(shells) + 1;
    if (reach[axis] > nbin[axis]) {
      reach[axis] = nbin[axis];
    }
    // 2 * 5 + 1 = 11. A wider stencil is the direct walk.
    if (reach[axis] > 5) {
      return false;
    }
  }

  auto fractional = [&](int axis, std::size_t atom) {
    return inverse[axis] * pos[3 * atom] +
           inverse[3 + axis] * pos[3 * atom + 1] +
           inverse[6 + axis] * pos[3 * atom + 2];
  };
  auto binOf = [&](int axis, std::size_t atom) {
    if (nbin[axis] <= 1) {
      return 0;
    }
    const double f = fractional(axis, atom);
    double folded = f - std::floor(f);
    if (!(folded >= 0.0) || folded >= 1.0) {
      folded = 0.0;
    }
    int bin = static_cast<int>(folded * static_cast<double>(nbin[axis]));
    if (bin >= nbin[axis]) {
      bin = nbin[axis] - 1;
    }
    if (bin < 0) {
      bin = 0;
    }
    return bin;
  };

  std::vector<std::int32_t> partners;
  partners.reserve(64);
  auto finish = [&](std::size_t i) {
    std::sort(partners.begin(), partners.end());
    partners.erase(std::unique(partners.begin(), partners.end()),
                   partners.end());
    for (std::int32_t j : partners) {
      emit(i, static_cast<std::size_t>(j));
    }
  };

  std::int64_t prod = 1;
  bool dense = true;
  for (int axis = 0; axis < 3; ++axis) {
    if (!dense || nbin[axis] <= 0 || prod > 262144 / nbin[axis]) {
      dense = false;
    } else {
      prod *= nbin[axis];
    }
  }

  auto originOf = [&](std::size_t atom) {
    return ImageBinKey{binOf(0, atom), binOf(1, atom), binOf(2, atom)};
  };

  // Reach is at most 5, so the stencil fits in this list. A repeated bin
  // from the periodic wrap is visited once.
  auto gather = [&](std::size_t i, const ImageBinKey &origin, auto &&visit) {
    partners.clear();
    ImageBinKey seen[11 * 11 * 11];
    int nseen = 0;
    for (int ox = -reach[0]; ox <= reach[0]; ++ox) {
      const int bx = wrapBin(origin.x + ox, nbin[0]);
      for (int oy = -reach[1]; oy <= reach[1]; ++oy) {
        const int by = wrapBin(origin.y + oy, nbin[1]);
        for (int oz = -reach[2]; oz <= reach[2]; ++oz) {
          const int bz = wrapBin(origin.z + oz, nbin[2]);
          const ImageBinKey key{bx, by, bz};
          bool known = false;
          for (int s = 0; s < nseen; ++s) {
            if (seen[s] == key) {
              known = true;
              break;
            }
          }
          if (known) {
            continue;
          }
          seen[nseen++] = key;
          visit(bx, by, bz);
        }
      }
    }
    finish(i);
  };

  if (dense) {
    std::vector<std::int32_t> head(static_cast<std::size_t>(prod), -1);
    std::vector<std::int32_t> link(n, -1);
    for (std::size_t a = n; a-- > 0;) {
      const int bx = binOf(0, a);
      const int by = binOf(1, a);
      const int bz = binOf(2, a);
      const int id = bx + nbin[0] * (by + nbin[1] * bz);
      link[a] = head[static_cast<std::size_t>(id)];
      head[static_cast<std::size_t>(id)] = static_cast<std::int32_t>(a);
    }
    for (std::size_t i = 0; i < n; ++i) {
      const ImageBinKey origin = originOf(i);
      const auto ii = static_cast<std::int32_t>(i);
      gather(i, origin, [&](int bx, int by, int bz) {
        const int id = bx + nbin[0] * (by + nbin[1] * bz);
        for (std::int32_t j = head[static_cast<std::size_t>(id)]; j >= 0;
             j = link[static_cast<std::size_t>(j)]) {
          if (j >= ii) {
            partners.push_back(j);
          }
        }
      });
    }
    return true;
  }

  std::unordered_map<ImageBinKey, std::vector<std::int32_t>, ImageBinHash> occupied;
  occupied.reserve(std::min(n, static_cast<std::size_t>(1024)));
  for (std::size_t a = 0; a < n; ++a) {
    occupied[originOf(a)].push_back(static_cast<std::int32_t>(a));
  }
  for (std::size_t i = 0; i < n; ++i) {
    const ImageBinKey origin = originOf(i);
    const auto ii = static_cast<std::int32_t>(i);
    gather(i, origin, [&](int bx, int by, int bz) {
      const auto found = occupied.find(ImageBinKey{bx, by, bz});
      if (found == occupied.end()) {
        return;
      }
      for (std::int32_t j : found->second) {
        if (j >= ii) {
          partners.push_back(j);
        }
      }
    });
  }
  return true;
}

} // namespace detail
} // namespace rgpot::nlist
