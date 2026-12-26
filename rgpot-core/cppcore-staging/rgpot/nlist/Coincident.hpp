#pragma once
// MIT License
// Copyright 2023--present rgpot developers

/**
 * @brief The error for two atoms on one point.
 *
 * A pair at zero separation has no direction, so no kernel has a force for
 * it. A kernel that leaves the pair out returns the energy of the other
 * pairs, which looks like a result. Every kernel refuses the geometry
 * instead and names both atoms.
 */

#include <atomic>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

#if defined(__GNUC__) || defined(__clang__)
#define RGPOT_COINCIDENT_COLD __attribute__((cold, noinline))
#elif defined(_MSC_VER)
#define RGPOT_COINCIDENT_COLD __declspec(noinline)
#else
#define RGPOT_COINCIDENT_COLD
#endif

namespace rgpot::nlist {

/// Square of 1e-10 Angstrom. An atom and the lattice image of another on its
/// point differ by the rounding of the coordinates, and not by zero, so two
/// atoms this close are on one point.
inline constexpr double kSamePoint2 = 1.0e-20;

/// Square of 1e-20 Angstrom, far below the rounding of a coordinate. A
/// smaller separation that is not zero was given as such, next to the
/// origin, and has a direction.
inline constexpr double kGivenApart2 = 1.0e-40;

/// True when @p r2, a squared separation, puts two atoms on one point.
/// False for NaN.
[[nodiscard]] inline bool onePoint(double r2) noexcept {
  return r2 <= kSamePoint2 && !(r2 > 0.0 && r2 < kGivenApart2);
}

/// Throw @c std::domain_error with @p what and the two atoms, counted from
/// zero.
[[noreturn]] RGPOT_COINCIDENT_COLD inline void
throwCoincident(const char *what, std::int64_t i, std::int64_t j) {
  const std::int64_t low = i < j ? i : j;
  const std::int64_t high = i < j ? j : i;
  throw std::domain_error(std::string(what) + " (" + std::to_string(low) +
                          " and " + std::to_string(high) + ")");
}

/**
 * @brief The first pair of coincident atoms that a walk met.
 *
 * A walk may run on a team, where a body must not throw, so it notes the
 * pair and the caller asks once the walk is over. The lowest pair stays,
 * and the error does not depend on the number of threads.
 */
class Coincident {
public:
  /// True when atoms @p i and @p j are on one point, or when their squared
  /// separation @p r2 is NaN. Such a pair has no term.
  bool pair(std::int32_t i, std::int32_t j, double r2) noexcept {
    if (r2 > kSamePoint2) {
      return false;
    }
    return note(i, j, r2);
  }

  /// Throw @c std::domain_error with @p what when a pair was noted.
  void require(const char *what) const {
    const std::uint64_t pair = pair_.load(std::memory_order_relaxed);
    if (pair != kNone) {
      throwCoincident(what, static_cast<std::int64_t>(pair >> 32),
                      static_cast<std::int64_t>(pair & 0xffffffffU));
    }
  }

private:
  RGPOT_COINCIDENT_COLD bool note(std::int32_t i, std::int32_t j,
                                  double r2) noexcept {
    if (!onePoint(r2)) {
      // NaN belongs to a coordinate that is not finite.
      return std::isnan(r2);
    }
    const auto low = static_cast<std::uint32_t>(i < j ? i : j);
    const auto high = static_cast<std::uint32_t>(i < j ? j : i);
    const std::uint64_t pair = (static_cast<std::uint64_t>(low) << 32) | high;
    std::uint64_t seen = pair_.load(std::memory_order_relaxed);
    while (pair < seen && !pair_.compare_exchange_weak(
                              seen, pair, std::memory_order_relaxed)) {
    }
    return true;
  }

  static constexpr std::uint64_t kNone =
      std::numeric_limits<std::uint64_t>::max();
  std::atomic<std::uint64_t> pair_{kNone};
};

namespace detail {

/// The cell of requireSeparateAtoms. A lattice vector of length zero is an
/// open direction, and a singular cell is open in every direction.
class PointLattice {
public:
  explicit PointLattice(const double *box) noexcept {
    double rows[9] = {1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0};
    bool closed[3] = {false, false, false};
    int open = 0;
    for (int a = 0; a < 3; ++a) {
      closed[a] = box != nullptr && (box[3 * a] != 0.0 || box[3 * a + 1] != 0.0 ||
                                     box[3 * a + 2] != 0.0);
      open += closed[a] ? 0 : 1;
      for (int k = 0; closed[a] && k < 3; ++k) {
        rows[3 * a + k] = box[3 * a + k];
      }
    }
    // An open direction is normal to the lattice vectors, so a coordinate
    // along it does not change the others.
    for (int a = 0; open == 1 && a < 3; ++a) {
      if (!closed[a]) {
        cross(rows + 3 * ((a + 1) % 3), rows + 3 * ((a + 2) % 3), rows + 3 * a);
        normalise(rows + 3 * a);
      }
    }
    for (int a = 0; open == 2 && a < 3; ++a) {
      if (closed[a]) {
        const double *v = rows + 3 * a;
        int least = 0;
        for (int k = 1; k < 3; ++k) {
          least = std::abs(v[k]) < std::abs(v[least]) ? k : least;
        }
        double axis[3] = {0.0, 0.0, 0.0};
        axis[least] = 1.0;
        double *u = rows + 3 * ((a + 1) % 3);
        double *w = rows + 3 * ((a + 2) % 3);
        cross(v, axis, u);
        normalise(u);
        cross(v, u, w);
        normalise(w);
      }
    }
    double columns[9];
    cross(rows + 3, rows + 6, columns);
    cross(rows + 6, rows, columns + 3);
    cross(rows, rows + 3, columns + 6);
    const double volume =
        rows[0] * columns[0] + rows[1] * columns[1] + rows[2] * columns[2];
    const bool usable = std::isfinite(volume) && volume != 0.0;
    for (int a = 0; a < 3; ++a) {
      periodic_[a] = usable && closed[a];
      for (int k = 0; k < 3; ++k) {
        rows_[3 * a + k] = periodic_[a] ? rows[3 * a + k] : 0.0;
        dual_[3 * a + k] = usable ? columns[3 * a + k] / volume
                                  : (a == k ? 1.0 : 0.0);
      }
    }
  }

  [[nodiscard]] bool periodic(int a) const noexcept { return periodic_[a]; }

  /// Coordinate of @p r along direction @p a, in lattice vectors when it
  /// repeats and in Angstrom when it is open.
  [[nodiscard]] double along(const double *r, int a) const noexcept {
    return r[0] * dual_[3 * a] + r[1] * dual_[3 * a + 1] +
           r[2] * dual_[3 * a + 2];
  }

  /// Squared separation of @p p and the image of @p q nearest to it. Right
  /// for two points close to each other, which is all the search asks.
  [[nodiscard]] double separation2(const double *p, const double *q) const noexcept {
    double d[3] = {p[0] - q[0], p[1] - q[1], p[2] - q[2]};
    double shift[3];
    for (int a = 0; a < 3; ++a) {
      shift[a] = periodic_[a] ? std::round(along(d, a)) : 0.0;
    }
    for (int k = 0; k < 3; ++k) {
      d[k] -= shift[0] * rows_[k] + shift[1] * rows_[3 + k] +
              shift[2] * rows_[6 + k];
    }
    return d[0] * d[0] + d[1] * d[1] + d[2] * d[2];
  }

private:
  static void cross(const double *a, const double *b, double *out) noexcept {
    const double x = a[1] * b[2] - a[2] * b[1];
    const double y = a[2] * b[0] - a[0] * b[2];
    const double z = a[0] * b[1] - a[1] * b[0];
    out[0] = x;
    out[1] = y;
    out[2] = z;
  }
  static void normalise(double *v) noexcept {
    const double length = std::hypot(v[0], v[1], v[2]);
    for (int k = 0; k < 3; ++k) {
      v[k] /= length;
    }
  }

  double rows_[9]{};
  double dual_[9]{};
  bool periodic_[3]{};
};

/// Bins per lattice vector and per Angstrom. The bins only choose the atoms
/// to compare, so they change the time and not the answer.
inline constexpr std::int64_t kPointBins = 1 << 20;
inline constexpr double kPointBinsPerAngstrom = 1024.0;
/// How near to its edge, in bins, an atom looks across as well.
inline constexpr double kPointEdge = 1.0e-3;
inline constexpr double kPointFar = 4.0e18;

/// Half of a hash and an atom number, which starts at one. Two bins with the
/// same half cost one comparison of two atoms.
struct PointEntry {
  std::uint32_t tag;
  std::uint32_t atom;
};

/// std::floor for a value within kPointFar, without the library call.
inline std::int64_t pointFloor(double u) noexcept {
  const auto whole = static_cast<std::int64_t>(u);
  return whole - (static_cast<double>(whole) > u ? 1 : 0);
}

inline std::uint64_t pointHash(const std::int64_t *at) noexcept {
  std::uint64_t h = static_cast<std::uint64_t>(at[0]) * 0x9e3779b97f4a7c15ULL;
  h = (h ^ (h >> 32) ^ static_cast<std::uint64_t>(at[1])) * 0xbf58476d1ce4e5b9ULL;
  h = (h ^ (h >> 32) ^ static_cast<std::uint64_t>(at[2])) * 0x94d049bb133111ebULL;
  return h ^ (h >> 32);
}

} // namespace detail

/**
 * @brief Throw @c std::domain_error with @p what and both atoms when two of
 * @p n atoms are on one point.
 *
 * For a kernel whose pairs come from a list that leaves such a pair out. The
 * time grows with @p n and not with the pairs. @p box holds the lattice
 * vectors as rows, and an atom on an image of another counts. A null
 * @p box is an open system. An atom with a coordinate that is not finite is
 * left to the kernel.
 */
inline void requireSeparateAtoms(const double *pos, std::size_t n,
                                 const double *box, const char *what) {
  if (n < 2) {
    return;
  }
  const detail::PointLattice lattice(box);
  std::size_t slots = 16;
  while (slots < 2 * n) {
    slots *= 2;
  }
  if (n >= std::numeric_limits<std::uint32_t>::max()) {
    throw std::length_error("too many atoms for the coincident atom search");
  }
  std::vector<detail::PointEntry> table(slots, detail::PointEntry{0, 0});
  for (std::size_t i = 0; i < n; ++i) {
    std::int64_t low[3];
    std::int64_t high[3];
    bool usable = true;
    bool edge = false;
    for (int a = 0; a < 3; ++a) {
      const bool periodic = lattice.periodic(a);
      // Bins are centred on their number, away from the fractions 0, 1/2 and
      // 1/4 that atoms of a crystal have.
      const double u =
          lattice.along(pos + 3 * i, a) *
              (periodic ? static_cast<double>(detail::kPointBins)
                        : detail::kPointBinsPerAngstrom) +
          0.5;
      if (!(std::abs(u) < detail::kPointFar)) {
        usable = false;
        break;
      }
      low[a] = detail::pointFloor(u - detail::kPointEdge);
      high[a] = detail::pointFloor(u + detail::kPointEdge);
      edge = edge || high[a] != low[a];
      if (periodic) {
        low[a] &= detail::kPointBins - 1;
        high[a] &= detail::kPointBins - 1;
      }
    }
    if (!usable) {
      continue;
    }
    // Leaves `slot` at the free place that ends the run.
    std::size_t slot = 0;
    std::uint32_t tag = 0;
    const auto compare = [&](const std::int64_t *at) {
      const std::uint64_t h = detail::pointHash(at);
      tag = static_cast<std::uint32_t>(h >> 32);
      slot = static_cast<std::size_t>(h) & (slots - 1);
      for (; table[slot].atom != 0; slot = (slot + 1) & (slots - 1)) {
        const std::size_t j = table[slot].atom - 1;
        if (table[slot].tag == tag &&
            onePoint(lattice.separation2(pos + 3 * i, pos + 3 * j))) {
          throwCoincident(what, static_cast<std::int64_t>(j),
                          static_cast<std::int64_t>(i));
        }
      }
    };
    for (int corner = 1; edge && corner < 8; ++corner) {
      std::int64_t at[3];
      bool repeat = false;
      for (int a = 0; a < 3; ++a) {
        const bool upper = ((corner >> a) & 1) != 0;
        repeat = repeat || (upper && high[a] == low[a]);
        at[a] = upper ? high[a] : low[a];
      }
      if (!repeat) {
        compare(at);
      }
    }
    compare(low);
    table[slot] = detail::PointEntry{tag, static_cast<std::uint32_t>(i + 1)};
  }
}

} // namespace rgpot::nlist

#undef RGPOT_COINCIDENT_COLD
