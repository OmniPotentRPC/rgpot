#pragma once
// MIT License
// Copyright 2023--present rgpot developers

/**
 * @file OpenAxes.hpp
 * @brief Cell of a slab, a wire or a cluster for a kernel that is periodic
 * along all three cell vectors.
 */

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>

namespace rgpot::engine {

namespace detail {

using Axis = std::array<double, 3>;

inline double dot(const Axis &a, const Axis &b) noexcept {
  return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

inline Axis cross(const Axis &a, const Axis &b) noexcept {
  return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2],
          a[0] * b[1] - a[1] * b[0]};
}

inline Axis scaled(const Axis &a, double factor) noexcept {
  return {a[0] * factor, a[1] * factor, a[2] * factor};
}

} // namespace detail

/// Step of the length of an open axis, in Angstrom.
inline constexpr double kOpenStep = 16.0;

/**
 * @brief Replaces the open vectors of @a box, in place.
 *
 * A periodic vector keeps its value. An open vector is not read. It becomes
 * orthogonal to the periodic ones and long enough that no atom comes within
 * @a range of an image across it, and that the nearest image along it is the
 * atom itself. The atoms are not wrapped along an open axis, so the positions
 * decide the length. It is rounded up to a multiple of @c kOpenStep, because a
 * cell that follows every move of the atoms makes a kernel rebuild its
 * neighbour list at every call.
 *
 * @param n        Number of atoms.
 * @param pos      @c 3*n coordinates.
 * @param periodic One flag for each row of @a box.
 * @param range    Distance beyond which two atoms do not interact, in the
 *                 length unit of @a pos.
 * @param mirror   The kernel reflects the atoms in a plane through the
 *                 origin, so their distance from it counts as well.
 * @param box      Row-major cell, one lattice vector to a row.
 * @throws std::invalid_argument for a periodic vector of zero length, for
 *         parallel periodic vectors, and for a coordinate that is not finite.
 */
inline void openAxes(std::size_t n, const double *pos,
                     const std::array<bool, 3> &periodic, double range,
                     bool mirror, double *box) {
  using detail::Axis;
  std::array<Axis, 3> rows{};
  std::array<std::size_t, 3> kept{};
  std::array<std::size_t, 3> open{};
  std::size_t n_kept = 0;
  std::size_t n_open = 0;
  for (std::size_t k = 0; k < 3; ++k) {
    if (!periodic[k]) {
      open[n_open++] = k;
      continue;
    }
    rows[k] = {box[3 * k], box[3 * k + 1], box[3 * k + 2]};
    const double length = std::sqrt(detail::dot(rows[k], rows[k]));
    if (!(length > 0.0) || !std::isfinite(length)) {
      throw std::invalid_argument(
          "a periodic cell vector is zero or not finite");
    }
    kept[n_kept++] = k;
  }
  if (n_open == 0) {
    return;
  }

  std::array<Axis, 3> direction{{{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}};
  if (n_kept == 2) {
    const Axis &a = rows[kept[0]];
    const Axis &b = rows[kept[1]];
    const Axis normal = detail::cross(a, b);
    const double area = std::sqrt(detail::dot(normal, normal));
    if (!(area > 1e-12 * std::sqrt(detail::dot(a, a) * detail::dot(b, b)))) {
      throw std::invalid_argument("the periodic cell vectors are parallel");
    }
    direction[0] = detail::scaled(normal, 1.0 / area);
  } else if (n_kept == 1) {
    const Axis &a = rows[kept[0]];
    const Axis along = detail::scaled(a, 1.0 / std::sqrt(detail::dot(a, a)));
    // The Cartesian axis farthest from the wire is never parallel to it.
    std::size_t farthest = 0;
    for (std::size_t k = 1; k < 3; ++k) {
      if (std::abs(along[k]) < std::abs(along[farthest])) {
        farthest = k;
      }
    }
    Axis seed{};
    seed[farthest] = 1.0;
    Axis first{};
    for (std::size_t k = 0; k < 3; ++k) {
      first[k] = seed[k] - along[farthest] * along[k];
    }
    first = detail::scaled(first, 1.0 / std::sqrt(detail::dot(first, first)));
    direction[0] = first;
    direction[1] = detail::cross(along, first);
  }

  for (std::size_t m = 0; m < n_open; ++m) {
    double lo = mirror ? 0.0 : std::numeric_limits<double>::infinity();
    double hi = -lo;
    for (std::size_t i = 0; i < n; ++i) {
      const double s = detail::dot({pos[3 * i], pos[3 * i + 1], pos[3 * i + 2]},
                                   direction[m]);
      if (!std::isfinite(s)) {
        throw std::invalid_argument("a position is not finite");
      }
      lo = std::min(lo, s);
      hi = std::max(hi, s);
    }
    // Twice the extent keeps the nearest image of every pair inside the
    // cell, and keeps reflected atoms clear of the next cell. Twice the
    // range lets a kernel that stores one image of a pair do so.
    const double extent = hi > lo ? hi - lo : 0.0;
    const double length =
        kOpenStep * (std::floor(2.0 * (extent + range) / kOpenStep) + 1.0);
    rows[open[m]] = detail::scaled(direction[m], length);
  }
  if (detail::dot(rows[0], detail::cross(rows[1], rows[2])) < 0.0) {
    rows[open[n_open - 1]] = detail::scaled(rows[open[n_open - 1]], -1.0);
  }
  for (std::size_t m = 0; m < n_open; ++m) {
    const Axis &row = rows[open[m]];
    std::copy(row.begin(), row.end(), box + 3 * open[m]);
  }
}

} // namespace rgpot::engine
