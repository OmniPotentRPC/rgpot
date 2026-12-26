#pragma once
// MIT License
// Copyright 2023--present rgpot developers

/**
 * @brief Every periodic image inside a cutoff.
 *
 * A stored pair list keeps one image (the minimum image) of each partner.
 * That spans the full cutoff sphere only while 2 * cutoff is below every
 * periodic face spacing. Past that, a pair can have multiple periodic images
 * inside the cutoff, and an atom can see translations of itself.
 *
 * This header walks those images. An orthogonal cell in which most pairs
 * have an image inside the cutoff bins the atoms, each bin at least as wide
 * as the cutoff, and enumerates the lattice shifts of each neighbour-bin
 * pair. A larger orthogonal cell, a sheared cell, a thread whose neighbour
 * library has already been released, and a cell those bins will not cover use
 * HalfImageWalk. That walk reads the linkcell row grid, or every pair when
 * the grid cannot bin. Each image is measured from the positions as given
 * and kept by that distance. Shift counts are taken in the cell reduceCell()
 * returns, so they are the same for every way to write a lattice, and the
 * shifts themselves are those of the caller's cell. The product of the per-axis shift counts is
 * bounded, so three thin faces are refused. A fractional coordinate that is
 * not finite, or whose nearest integer plus the extent does not fit in an
 * `int` index, is refused the same way.
 *
 * visitHalfImages keeps a separation strictly inside the cutoff.
 * visitInclusiveHalfImages keeps a pair that lands on the cutoff.
 * Its invalid_argument text starts with the kernel name it is given.
 */

#include "rgpot/engine/OpenAxes.hpp"
#include "rgpot/nlist/Coincident.hpp"
#include "rgpot/nlist/ImageRows.hpp"
#include "rgpot/nlist/ImageBins.hpp"
#include "rgpot/nlist/ReducedCell.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <exception>
#include <limits>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

namespace rgpot::nlist {

/// The rows of `box` the system repeats along. A row of zeros is an open
/// direction.
inline std::array<bool, 3> periodicRows(const double *box) noexcept {
  std::array<bool, 3> periodic{};
  for (std::size_t k = 0; k < 3; ++k) {
    const double *row = box + 3 * k;
    periodic[k] = row[0] != 0.0 || row[1] != 0.0 || row[2] != 0.0;
  }
  return periodic;
}

/// True for a slab and a wire: one or two rows of `box` are open. A cluster has
/// three, and each kernel has its own answer to a box of zeros.
inline bool partlyOpen(const double *box) noexcept {
  const std::array<bool, 3> periodic = periodicRows(box);
  const int count = periodic[0] + periodic[1] + periodic[2];
  return count == 1 || count == 2;
}

/// `box` with every open direction closed. A row of zeros is open, so a box
/// of zeros is a cluster. It becomes the vector that engine::openAxes() gives
/// an axis a host names as open: no image within `reach` of the points
/// crosses it, and the separation of two of the points stays its own nearest
/// image. A box without such a row comes back as it is. Throws
/// `std::invalid_argument` when the other two rows are parallel.
inline std::array<double, 9> closedCell(const double *pos, std::size_t n,
                                        const double *box, double reach) {
  std::array<double, 9> cell{};
  std::copy_n(box, 9, cell.begin());
  const std::array<bool, 3> periodic = periodicRows(box);
  if (!(periodic[0] && periodic[1] && periodic[2])) {
    engine::openAxes(n, pos, periodic, reach, false, cell.data());
  }
  return cell;
}

/// Perpendicular spacing of the face opposite lattice axis `axis`.
inline double faceSpacing(const double *box, int axis) noexcept {
  const double *u = box + 3 * ((axis + 1) % 3);
  const double *v = box + 3 * ((axis + 2) % 3);
  const double cx = u[1] * v[2] - u[2] * v[1];
  const double cy = u[2] * v[0] - u[0] * v[2];
  const double cz = u[0] * v[1] - u[1] * v[0];
  const double area = std::sqrt(cx * cx + cy * cy + cz * cz);
  const double vol = std::abs(box[0] * (box[4] * box[8] - box[5] * box[7]) -
                              box[1] * (box[3] * box[8] - box[5] * box[6]) +
                              box[2] * (box[3] * box[7] - box[4] * box[6]));
  if (!(area > 0.0) || !(vol > 0.0) || !std::isfinite(area) ||
      !std::isfinite(vol)) {
    return 0.0;
  }
  return vol / area;
}

/// True when one minimum image is not the whole shell on a periodic side.
inline bool
cutoffExceedsHalfFace(const double *box, double cutoff,
                      const std::array<bool, 3> &periodic) noexcept {
  for (int axis = 0; axis < 3; ++axis) {
    if (!periodic[static_cast<std::size_t>(axis)]) {
      continue;
    }
    const double spacing = faceSpacing(box, axis);
    if (!(2.0 * cutoff < spacing)) {
      return true;
    }
  }
  return false;
}

namespace detail {

inline bool invertColumns(const double m[9], double inv[9]) noexcept {
  const double det = m[0] * (m[4] * m[8] - m[5] * m[7]) -
                     m[3] * (m[1] * m[8] - m[2] * m[7]) +
                     m[6] * (m[1] * m[5] - m[2] * m[4]);
  if (!(std::abs(det) > 0.0) || !std::isfinite(det)) {
    return false;
  }
  const double id = 1.0 / det;
  inv[0] = (m[4] * m[8] - m[5] * m[7]) * id;
  inv[1] = (m[2] * m[7] - m[1] * m[8]) * id;
  inv[2] = (m[1] * m[5] - m[2] * m[4]) * id;
  inv[3] = (m[5] * m[6] - m[3] * m[8]) * id;
  inv[4] = (m[0] * m[8] - m[2] * m[6]) * id;
  inv[5] = (m[2] * m[3] - m[0] * m[5]) * id;
  inv[6] = (m[3] * m[7] - m[4] * m[6]) * id;
  inv[7] = (m[1] * m[6] - m[0] * m[7]) * id;
  inv[8] = (m[0] * m[4] - m[1] * m[3]) * id;
  return true;
}

constexpr int kMaxImageExtent = 1024;

/// Lattice shifts one pair may visit: the product over the three axes of
/// `2 * extent + 1`. One thin face may still reach the per-axis cap when the
/// other faces are wide. Three thin faces are refused here. 64 cubed.
constexpr std::int64_t kMaxImageCount = 64 * 64 * 64;

/// Image loops index with `int`. A centre is usable only when `centre ±
/// extent` stays inside these limits.
constexpr long long kMinImageIndex = std::numeric_limits<int>::min();
constexpr long long kMaxImageIndex = std::numeric_limits<int>::max();

/// `std::llround` is specified only inside the range of `long long`.
constexpr double kMinRoundableShift =
    static_cast<double>(std::numeric_limits<long long>::min());
constexpr double kMaxRoundableShift =
    static_cast<double>(std::numeric_limits<long long>::max());

/// Nearest lattice index of a fractional separation. Throws the same
/// `std::invalid_argument` as a bad cell when the value is not finite, when
/// `std::llround` cannot represent it, or when the image window around the
/// rounded centre does not fit in `int`.
inline int imageCenter(double fractional, int extent) {
  if (!std::isfinite(fractional)) {
    throw std::invalid_argument("EAM table: non-finite fractional separation");
  }
  if (!(fractional > kMinRoundableShift) ||
      !(fractional < kMaxRoundableShift)) {
    throw std::invalid_argument(
        "EAM table: fractional separation exceeds lattice index range");
  }
  const long long shift = std::llround(fractional);
  const long long span = static_cast<long long>(extent);
  if (shift < kMinImageIndex + span || shift > kMaxImageIndex - span) {
    throw std::invalid_argument(
        "EAM table: fractional separation exceeds lattice index range");
  }
  return static_cast<int>(shift);
}

inline int extentForAxis(double cutoff, double spacing, int axis) {
  if (!(spacing > 0.0) || !std::isfinite(spacing)) {
    throw std::invalid_argument(
        "EAM table: non-positive periodic face spacing");
  }
  const double shells = std::ceil(cutoff / spacing);
  if (!(shells >= 0.0) || !std::isfinite(shells)) {
    throw std::invalid_argument("EAM table: invalid image-extent shell count");
  }
  if (shells > static_cast<double>(kMaxImageExtent)) {
    throw std::invalid_argument("EAM table: image extent on axis " +
                                std::to_string(axis) + " exceeds cap " +
                                std::to_string(kMaxImageExtent) +
                                " (cutoff=" + std::to_string(cutoff) +
                                ", spacing=" + std::to_string(spacing) + ")");
  }
  // An image inside the cutoff has |h - f| < cutoff / spacing along the
  // axis, where f is the fractional separation and h the lattice shift,
  // because the face normal component of a vector is at most its length.
  // The walk is centred on lround(f), so |h - lround(f)| is below
  // cutoff / spacing + 1/2, which is at most ceil(cutoff / spacing).
  return static_cast<int>(shells);
}

/// Same window as imageCenter. `kernel` is the message prefix, so a pair
/// kernel does not report an EAM table error.
inline int inclusiveImageCenter(double fractional, int extent,
                                const char *kernel) {
  if (!std::isfinite(fractional)) {
    throw std::invalid_argument(std::string(kernel) +
                                ": non-finite fractional separation");
  }
  if (!(fractional > kMinRoundableShift) ||
      !(fractional < kMaxRoundableShift)) {
    throw std::invalid_argument(
        std::string(kernel) +
        ": fractional separation exceeds lattice index range");
  }
  const long long shift = std::llround(fractional);
  const long long span = static_cast<long long>(extent);
  if (shift < kMinImageIndex + span || shift > kMaxImageIndex - span) {
    throw std::invalid_argument(
        std::string(kernel) +
        ": fractional separation exceeds lattice index range");
  }
  return static_cast<int>(shift);
}

/// Same shell count as extentForAxis. A non-positive spacing is refused
/// with `kernel` in the message.
inline int inclusiveExtent(double cutoff, double spacing, int axis,
                           const char *kernel) {
  if (!(spacing > 0.0) || !std::isfinite(spacing)) {
    throw std::invalid_argument(std::string(kernel) +
                                ": non-positive periodic face spacing");
  }
  const double shells = std::ceil(cutoff / spacing);
  if (!(shells >= 0.0) || !std::isfinite(shells)) {
    throw std::invalid_argument(std::string(kernel) +
                                ": invalid image-extent shell count");
  }
  if (shells > static_cast<double>(kMaxImageExtent)) {
    throw std::invalid_argument(
        std::string(kernel) + ": image extent on axis " + std::to_string(axis) +
        " exceeds cap " + std::to_string(kMaxImageExtent) +
        " (cutoff=" + std::to_string(cutoff) +
        ", spacing=" + std::to_string(spacing) + ")");
  }
  return static_cast<int>(shells);
}

/// Hands `fn` each image inside the cutoff, from the bins of ImageBins.hpp or
/// from the linkcell row grid. The caller has validated the cell, `extent`,
/// the image count and the fractional coordinates.
template <bool Inclusive, typename Fn>
void sumImages(const double *pos, std::size_t n, const double *box,
               const std::array<bool, 3> &periodic, const int extent[3],
               const double inverse[9], double cutoff, const char *coincident,
               Fn &&fn) {
  auto bins = [&]() {
    return tryOrthogonalImages<Inclusive>(pos, n, box, extent, inverse, cutoff,
                                          coincident, fn);
  };
  std::optional<HalfImageWalk> walk;
  if (rowGridPays(pos, n, box, extent, cutoff)) {
    // The bins need no library, so an orthogonal cell keeps working when the
    // grid cannot be built. If the bins refuse too, the second try below
    // reports the reason.
    try {
      walk.emplace(pos, n, box, periodic, cutoff);
    } catch (const std::exception &) {
    }
  }
  if (!walk || !walk->binned()) {
    if (bins()) {
      return;
    }
    if (!walk) {
      walk.emplace(pos, n, box, periodic, cutoff);
    }
  }
  const double cut2 = cutoff * cutoff;
  std::vector<ImageRow> rows;
  while (walk->next(rows)) {
    for (const ImageRow &row : rows) {
      const auto i = static_cast<std::size_t>(row.i);
      const auto j = static_cast<std::size_t>(row.j);
      const double dx0 = pos[3 * i] - pos[3 * j];
      const double dy0 = pos[3 * i + 1] - pos[3 * j + 1];
      const double dz0 = pos[3 * i + 2] - pos[3 * j + 2];
      const long long h = row.h;
      const long long k = row.k;
      const long long l = row.l;
      const double sx = h * box[0] + k * box[3] + l * box[6];
      const double sy = h * box[1] + k * box[4] + l * box[7];
      const double sz = h * box[2] + k * box[5] + l * box[8];
      const double dx = dx0 - sx;
      const double dy = dy0 - sy;
      const double dz = dz0 - sz;
      const double r2 = dx * dx + dy * dy + dz * dz;
      if (!(r2 > kSamePoint2)) {
        if (row.i != row.j && coincident != nullptr && onePoint(r2)) {
          throwCoincident(coincident, row.i, row.j);
        }
        if (!(r2 > 0.0)) {
          continue;
        }
      }
      if (Inclusive ? r2 > cut2 : !(r2 < cut2)) {
        continue;
      }
      fn(row.i, row.j, dx, dy, dz, r2);
    }
  }
}

} // namespace detail

/// Unordered pairs `(i, j)` with `j >= i`, one call per image inside the
/// cutoff. `fn` is `fn(i, j, dx, dy, dz, r2)`, with `dx = r_i - r_j` less
/// the lattice shift of the image. The calls come in ascending `i`, then
/// ascending `j`, then ascending shift, and an atom meets its own images
/// in the positive half space of the shift.
/// A distinct pair on one point throws `std::domain_error` with both atoms.
/// Throws `std::invalid_argument` for a singular cell, an image extent or
/// image count past the cap, a non-finite fractional coordinate, or one
/// whose nearest integer plus the extent does not fit in `int`. A
/// short orthogonal cell is binned. Anything else is HalfImageWalk, which
/// walks every pair when the row grid cannot bin. Throws `std::runtime_error`
/// when that walk needs a library and none loads.
template <typename Fn>
void visitHalfImages(const double *pos, std::size_t n, const double *box,
                     const std::array<bool, 3> &periodic, double cutoff,
                     Fn &&fn) {
  if (n < 1 || !(cutoff > 0.0) || !std::isfinite(cutoff)) {
    return;
  }
  // Columns of `columns` are the lattice vectors, so r = columns * fractional.
  const double columns[9] = {box[0], box[1], box[2], box[3], box[4],
                             box[5], box[6], box[7], box[8]};
  double inverse[9];
  if (!detail::invertColumns(columns, inverse)) {
    throw std::invalid_argument("EAM table: periodic cell is singular");
  }
  // The window is counted in the shortest vectors of the lattice, so it does
  // not grow with the slant of the vectors the cell is given in.
  const ReducedCell reduced = reduceCell(box, periodic);
  if (reduced.refused) {
    throw std::invalid_argument(std::string("EAM table: ") + kRefusedCell);
  }
  if (reduced.changed) {
    std::copy_n(reduced.inverse.begin(), 9, inverse);
  }
  int extent[3];
  for (int axis = 0; axis < 3; ++axis) {
    if (!periodic[static_cast<std::size_t>(axis)]) {
      extent[axis] = 0;
      continue;
    }
    extent[axis] = detail::extentForAxis(
        cutoff,
        reduced.changed ? reduced.height[static_cast<std::size_t>(axis)]
                        : faceSpacing(box, axis),
        axis);
  }
  std::int64_t image_count = 1;
  for (int axis = 0; axis < 3; ++axis) {
    const std::int64_t span = 2 * static_cast<std::int64_t>(extent[axis]) + 1;
    if (span < 1 || image_count > detail::kMaxImageCount / span) {
      throw std::invalid_argument("EAM table: image count exceeds cap " +
                                  std::to_string(detail::kMaxImageCount) +
                                  " (extents " + std::to_string(extent[0]) +
                                  " " + std::to_string(extent[1]) + " " +
                                  std::to_string(extent[2]) + ")");
    }
    image_count *= span;
  }
  // The coordinates are checked as the pair scan checked its separations:
  // each atom's fractional offset from the first must be finite and leave
  // room for the image window in an `int`.
  for (std::size_t a = 0; a < n; ++a) {
    const double dx0 = pos[3 * a] - pos[0];
    const double dy0 = pos[3 * a + 1] - pos[1];
    const double dz0 = pos[3 * a + 2] - pos[2];
    (void)detail::imageCenter(inverse[0] * dx0 + inverse[3] * dy0 + inverse[6] * dz0, extent[0]);
    (void)detail::imageCenter(inverse[1] * dx0 + inverse[4] * dy0 + inverse[7] * dz0, extent[1]);
    (void)detail::imageCenter(inverse[2] * dx0 + inverse[5] * dy0 + inverse[8] * dz0, extent[2]);
  }
  constexpr const char *kCoincident =
      "EAM table: the force is undefined for coincident atoms";
  detail::sumImages<false>(pos, n, box, periodic, extent, inverse, cutoff,
                           kCoincident, fn);
}

/// Every image with `0 < r2 <= cutoff^2` on a fully periodic cell.
/// A distinct pair on one point throws `std::domain_error` with
/// `coincident`, a sentence, and both atoms. An atom's own zero shift is
/// skipped. The half list keeps one of each self-image pair `±S`.
/// Throws the same cell, extent, count and fractional-coordinate errors as
/// visitHalfImages, with `kernel` in place of the EAM table prefix.
template <typename Fn>
void visitInclusiveHalfImages(const double *pos, std::size_t n,
                              const double *box, double cutoff,
                              const char *kernel, const char *coincident,
                              Fn &&fn) {
  if (n < 1 || !(cutoff > 0.0) || !std::isfinite(cutoff)) {
    return;
  }
  const double columns[9] = {box[0], box[1], box[2], box[3], box[4],
                             box[5], box[6], box[7], box[8]};
  double inverse[9];
  if (!detail::invertColumns(columns, inverse)) {
    throw std::invalid_argument(std::string(kernel) +
                                ": periodic cell is singular");
  }
  const std::array<bool, 3> periodic{true, true, true};
  const ReducedCell reduced = reduceCell(box, periodic);
  if (reduced.refused) {
    throw std::invalid_argument(std::string(kernel) + ": " + kRefusedCell);
  }
  if (reduced.changed) {
    std::copy_n(reduced.inverse.begin(), 9, inverse);
  }
  int extent[3];
  for (int axis = 0; axis < 3; ++axis) {
    extent[axis] = detail::inclusiveExtent(
        cutoff,
        reduced.changed ? reduced.height[static_cast<std::size_t>(axis)]
                        : faceSpacing(box, axis),
        axis, kernel);
  }
  std::int64_t image_count = 1;
  for (int axis = 0; axis < 3; ++axis) {
    const std::int64_t span = 2 * static_cast<std::int64_t>(extent[axis]) + 1;
    if (span < 1 || image_count > detail::kMaxImageCount / span) {
      throw std::invalid_argument(
          std::string(kernel) + ": image count exceeds cap " +
          std::to_string(detail::kMaxImageCount) + " (extents " +
          std::to_string(extent[0]) + " " + std::to_string(extent[1]) + " " +
          std::to_string(extent[2]) + ")");
    }
    image_count *= span;
  }
  for (std::size_t a = 0; a < n; ++a) {
    const double dx0 = pos[3 * a] - pos[0];
    const double dy0 = pos[3 * a + 1] - pos[1];
    const double dz0 = pos[3 * a + 2] - pos[2];
    (void)detail::inclusiveImageCenter(
        inverse[0] * dx0 + inverse[3] * dy0 + inverse[6] * dz0, extent[0],
        kernel);
    (void)detail::inclusiveImageCenter(
        inverse[1] * dx0 + inverse[4] * dy0 + inverse[7] * dz0, extent[1],
        kernel);
    (void)detail::inclusiveImageCenter(
        inverse[2] * dx0 + inverse[5] * dy0 + inverse[8] * dz0, extent[2],
        kernel);
  }
  detail::sumImages<true>(pos, n, box, periodic, extent, inverse, cutoff,
                          coincident, fn);
}

} // namespace rgpot::nlist
