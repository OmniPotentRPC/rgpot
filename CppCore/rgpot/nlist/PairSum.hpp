#pragma once
// MIT License
// Copyright 2023--present rgpot developers

/**
 * @brief The pair sum of a two-body potential on the neighbour layer, with
 * the same bits on any number of threads.
 *
 * Below the potential's threshold the half pairs are walked on the calling
 * thread and each term goes straight into the totals. From there up, each atom
 * keeps the energy and strain of the pairs to its partners above it, and
 * the totals add those rows in atom order. One thread walks the pairs of
 * forRowHalf, each pair once. A team walks the rows of forRowTeam by atom
 * range, so it evaluates each pair from both atoms, and each atom adds the
 * force of all its partners itself, in the order in which forRowHalf
 * reaches it. The vectors of forRowTeam make every term the negation of
 * the one-thread term, and the force adds the rounded product, as the
 * one-thread walk does.
 */

#include "rgpot/PerAtom.hpp"
#include "rgpot/Slices.hpp"
#include "rgpot/nlist/Coincident.hpp"
#include "rgpot/nlist/Neighbours.hpp"
#include "rgpot/stress.hpp"

#include <cstddef>
#include <cstdint>
#include <vector>

// A walk calls the pair body once per pair, so the body and the term it
// calls go inline: out of line, the calls cost as much as the arithmetic.
#if defined(__GNUC__) || defined(__clang__)
#define RGPOT_PAIR_SUM_INLINE __attribute__((always_inline, flatten))
#else
#define RGPOT_PAIR_SUM_INLINE
#endif

namespace rgpot::nlist {

/// Deprecated, with the form of sumPairs that takes it. Both values refuse
/// two atoms on one point.
enum class Overlap : std::uint8_t { Skip, Poison };

namespace detail {

/// The half walk. With `Rows` a pair adds its energy to `energy[i]` and its
/// strain to `strain + 6 * i`, in the order of forRowHalf; without, every
/// pair adds to `energy[0]` and `strain`, in the order of forHalf. The body
/// copies what it reads, so a walk keeps it in registers.
template <bool Rows, typename Term>
void halfPairs(const Neighbours &cells, std::size_t n, double cutoff2, Coincident *coincident,
               const Term &term, double *force, double *energy, double *strain,
               const PerAtomOut *atoms) {
  const auto walk = [&](auto &&body) {
    if constexpr (Rows) {
      cells.forRowHalf(body);
    } else {
      cells.forHalf(0, static_cast<std::int64_t>(n), body);
    }
  };
  walk([=](std::int32_t i, std::int32_t j, double dx, double dy, double dz,
           double r2) RGPOT_PAIR_SUM_INLINE {
    if (!(i < j) || r2 > cutoff2) {
      return;
    }
    if (coincident->pair(i, j, r2)) {
      return;
    }
    const std::size_t a = Rows ? static_cast<std::size_t>(i) : 0;
    double pair_e = 0.0;
    double fscale = 0.0;
    term(i, j, r2, pair_e, fscale);
    energy[a] += pair_e;
    const double fx = fscale * dx;
    const double fy = fscale * dy;
    const double fz = fscale * dz;
    force[3 * i] += fx;
    force[3 * i + 1] += fy;
    force[3 * i + 2] += fz;
    force[3 * j] -= fx;
    force[3 * j + 1] -= fy;
    force[3 * j + 2] -= fz;
    if (strain != nullptr) {
      accumulatePairStrain(strain + 6 * a, fscale, dx, dy, dz);
    }
    if (atoms != nullptr) {
      tallyPair(*atoms, static_cast<std::size_t>(i), static_cast<std::size_t>(j),
                pair_e, fscale, dx, dy, dz);
    }
  });
}

} // namespace detail

/**
 * Adds the pairs of `cells` within `cutoff2` over `n` atoms, with the
 * threshold `from` and the teams `team` of teamSize.
 *
 * `term(i, j, r2, energy, fscale)` gives the pair energy and the force on
 * i along d = r_i - r_j as fscale * d, with the same bits for (j, i). The
 * forces go into `force`, the energy into `energy`, the strain of
 * stress.hpp into `strain` when it is set, and half of each pair into the
 * arrays of `atoms` when it is set. Two atoms on one point throw
 * std::domain_error with `undefined`, a sentence, and both atoms.
 */
template <typename Term>
void sumPairs(const Neighbours &cells, std::size_t n, std::size_t from, TeamFrom team,
              double cutoff2, const char *undefined, const Term &term, double *force, double &energy,
              double *strain, const PerAtomOut *atoms) {
  Coincident met;
  Coincident *const coincident = &met;
  if (n < from) {
    detail::halfPairs<false>(cells, n, cutoff2, coincident, term, force, &energy, strain, atoms);
    met.require(undefined);
    return;
  }
  std::vector<double> rows(n, 0.0);
  std::vector<double> row_strain(strain != nullptr ? 6 * n : 0, 0.0);
  double *row_e = rows.data();
  double *row_s = strain != nullptr ? row_strain.data() : nullptr;
  const int slices = teamSize(n, from, team);
  if (slices == 1) {
    detail::halfPairs<true>(cells, n, cutoff2, coincident, term, force, row_e, row_s, atoms);
  } else {
    cells.forRowTeam(slices, [=](int, std::int32_t i, std::int32_t j, double dx, double dy,
                                 double dz, double r2) RGPOT_PAIR_SUM_INLINE {
      if (r2 > cutoff2 || coincident->pair(i, j, r2)) {
        return;
      }
      const auto a = static_cast<std::size_t>(i);
      const bool upper = i < j;
      double pair_e = 0.0;
      double fscale = 0.0;
      term(i, j, r2, pair_e, fscale);
      // Round fscale * d, then add that product. The one-thread walk does
      // this, so a target that contracts within a statement keeps both
      // walks on the same force bits. The reversed vector is the negation
      // of the one-thread vector, and the product of a negation is the
      // negation of the product.
      const double fx = fscale * dx;
      const double fy = fscale * dy;
      const double fz = fscale * dz;
      force[3 * a] += fx;
      force[3 * a + 1] += fy;
      force[3 * a + 2] += fz;
      if (upper) {
        row_e[a] += pair_e;
        if (row_s != nullptr) {
          accumulatePairStrain(row_s + 6 * a, fscale, dx, dy, dz);
        }
      }
      if (atoms != nullptr) {
        if (atoms->energy != nullptr) {
          atoms->energy[a] += 0.5 * pair_e;
        }
        tallyAtomVirial(*atoms, a, 0.5, fscale, dx, dy, dz);
      }
    });
  }
  met.require(undefined);
  for (std::size_t a = 0; a < n; ++a) {
    energy += rows[a];
  }
  if (strain != nullptr) {
    for (std::size_t a = 0; a < n; ++a) {
      for (std::size_t c = 0; c < 6; ++c) {
        strain[c] += row_strain[6 * a + c];
      }
    }
  }
}

/// The form of 4.0.0. An energy without the pair of two atoms on one point,
/// or NaN for it, is not returned any more: such a pair throws
/// std::domain_error.
template <typename Term>
[[deprecated("Use sumPairs with a sentence for two atoms on one point")]]
void sumPairs(const Neighbours &cells, std::size_t n, std::size_t from, TeamFrom team,
              double cutoff2, Overlap, const Term &term, double *force, double &energy,
              double *strain, const PerAtomOut *atoms) {
  sumPairs(cells, n, from, team, cutoff2, "a pair sum is undefined for coincident atoms", term,
           force, energy, strain, atoms);
}

} // namespace rgpot::nlist

#undef RGPOT_PAIR_SUM_INLINE
