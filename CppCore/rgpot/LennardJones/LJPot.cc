// MIT License
// Copyright 2023--present rgpot developers

/**
 * @brief Implementation of the Lennard-Jones potential methods.
 *
 * This file contains the implementation of the force and energy
 * calculation for the Lennard-Jones potential, including periodic
 * boundary condition handling.
 */

// clang-format off
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <memory>
#include <stdexcept>
#include <vector>
// clang-format on

#include "rgpot/LennardJones/LJPair.hpp"
#include "rgpot/LennardJones/LJPot.hpp"
#include "rgpot/Dual.hpp"
#include "rgpot/KeptPotential.hpp"
#include "rgpot/LennardJones/LJPairEnergy.hpp"
#include "rgpot/PairHessian.hpp"
#include "rgpot/nlist/ClosedInput.hpp"
#include "rgpot/nlist/NeighbourList.hpp"
#include "rgpot/nlist/PairSum.hpp"
#include "rgpot/stress.hpp"
#include "rgpot/types/AtomMatrix.hpp"
using rgpot::types::AtomMatrix;

namespace rgpot {
namespace {

struct LjNeighbours {
  nlist::Neighbours cells;
};

using KeptLjNeighbours = Kept<LjNeighbours, 4>;

// One angstrom of skin. A stored list keeps pairs out to cutoff + skin and
// the kernels drop those past the cutoff. Stream asks for no skin: the bins
// are not reused unless the coordinates match.
void updateScratchCells(LjNeighbours &scratch, const ForceInput &in,
                        double cutoff, nlist::Mode mode) {
  const double skin = mode == nlist::Mode::Stream ? 0.0 : 1.0;
  const std::array<bool, 3> periodic{{true, true, true}};
  nlist::updateCells(scratch.cells, in.pos, static_cast<std::size_t>(in.nAtoms),
                     in.box, cutoff, skin, nlist::Image::Round, mode, periodic);
}

// A destructor releases only its own thread's slots. Keyed on the
// address, a potential built where another died would find that one's
// list on every other thread.
KeptKey ljNeighbourKey(std::uint64_t generation, double cutoff,
                       nlist::Mode mode) noexcept {
  KeptKey key;
  key.i64(static_cast<std::int64_t>(generation))
      .f64(cutoff)
      .i64(static_cast<std::int64_t>(mode));
  return key;
}

/// Each half-list pair of @a in once, from the calling thread's kept list,
/// as @c visit(i, j, dx, dy, dz, r2) with @c i < j.
template <typename Visit>
void visitLjPairs(std::uint64_t generation, double cutoff, nlist::Mode mode,
                  const ForceInput &in, Visit &&visit) {
  KeptLjNeighbours::with(
      ljNeighbourKey(generation, cutoff, mode),
      [] { return std::make_unique<LjNeighbours>(); },
      [&](LjNeighbours &scratch) {
        updateScratchCells(scratch, in, cutoff, mode);
        nlist::visitHalf(scratch.cells, 0, static_cast<long>(in.nAtoms), visit);
      });
}

struct LjRadial {
  double d1; //!< phi'(r).
  double d2; //!< phi''(r).
};

/// Radial derivatives of the shifted pair term, or of the switched one when
/// @a sw is set.
LjRadial ljRadial(double r2, double r, double inv_r, double psi2, double fourU0,
                  const QuinticSwitch *sw) noexcept {
  const double sr2 = psi2 / r2;
  const double a = sr2 * sr2 * sr2;
  double d1 = fourU0 * inv_r * (6.0 * a - 12.0 * a * a);
  double d2 = fourU0 * inv_r * inv_r * (156.0 * a * a - 42.0 * a);
  if (sw != nullptr) {
    const double bare = fourU0 * a * (a - 1.0);
    const auto s = (*sw)(r);
    const double s2 = sw->d2sdr2(r);
    d2 = d2 * s.s + 2.0 * d1 * s.dsdr + bare * s2;
    d1 = d1 * s.s + bare * s.dsdr;
  }
  return {d1, d2};
}

/// The pair block from dual numbers: g_s and g_ss of the pair energy at r2.
pair_hessian::Block ljDualBlock(double r2, double dx, double dy, double dz,
                                const simd::LjParams &params) {
  const ad::Dual2 g = lj::pairEnergy(ad::seed2(r2), params);
  return pair_hessian::squared(g.v.d, g.d.d, dx, dy, dz);
}

} // namespace

LJPot::~LJPot() {
  if (!neighbours_.hasGeneration()) {
    return;
  }
  const std::uint64_t gen = neighbours_.generation();
  for (const nlist::Mode mode :
       {nlist::Mode::Auto, nlist::Mode::Stored, nlist::Mode::Stream}) {
    KeptLjNeighbours::release(ljNeighbourKey(gen, cuttOffR, mode));
  }
}

bool LJPot::listReused() const noexcept {
  if (!neighbours_.hasGeneration()) {
    return false;
  }
  const LjNeighbours *kept = KeptLjNeighbours::peek(
      ljNeighbourKey(neighbours_.generation(), cuttOffR, mode_));
  return kept != nullptr && kept->cells.reused();
}

std::size_t LJPot::retainedPairs() const noexcept {
  if (!neighbours_.hasGeneration()) {
    return 0;
  }
  const LjNeighbours *kept = KeptLjNeighbours::peek(
      ljNeighbourKey(neighbours_.generation(), cuttOffR, mode_));
  if (kept == nullptr || kept->cells.streaming()) {
    return 0;
  }
  return kept->cells.slots();
}

/**
 * @class LJPot
 * @details
 *
 * Pairwise interactions within the cutoff radius. While twice the cutoff
 * is at most every face spacing, each partner contributes its minimum
 * image on an orthogonal or sheared box. A narrower face sums every
 * periodic image inside the cutoff, including translations of an atom
 * onto itself. Pairs on the wide-cell path come from the shared neighbour
 * layer: a cell list, a Verlet skin, and either a stored list or a
 * streaming walk. The pair term runs during that walk. A streaming call
 * does not copy a half-list. A stored call keeps candidates out to the
 * cutoff plus the skin and drops the rest from the current distances, so
 * a later call inside half the skin reuses the candidates. The short-cell
 * path updates that list and then sums the images itself. A short cell of
 * at least 4096 atoms streams the list, because the image sum does not
 * read the pairs.
 * nlist::sumPairs adds the wide-cell pairs, with the same bits on any
 * number of threads. A nonzero switch width uses the quintic switch.
 * Cauchy stress is published from the kernel's strain accumulator.
 *
 */
void LJPot::forceImpl(const ForceInput &in, ForceOut *out) const {
  compute(in, out, nullptr);
}

void LJPot::forcePerAtom(const ForceInput &in, ForceOut *out,
                         const PerAtomOut &atoms) const {
  guardForceCall(in, out, kernelNeedsCell(*this), false);
  clearPerAtom(atoms, in.nAtoms);
  compute(in, out, &atoms);
}

void LJPot::noteNeighbours(const ForceInput &in) const {
  if (static_cast<long>(in.nAtoms) < 2 || !(cuttOffR > 0.0)) {
    if (neighbours_.hasGeneration()) {
      KeptLjNeighbours::release(
          ljNeighbourKey(neighbours_.generation(), cuttOffR, mode_));
    }
    return;
  }
  KeptLjNeighbours::with(
      ljNeighbourKey(neighbours_.generation(), cuttOffR, mode_),
      [] { return std::make_unique<LjNeighbours>(); },
      [&](LjNeighbours &scratch) {
        nlist::Mode listed = mode_;
        // The image sum does not read the stored pairs. Past this count
        // the quadratic list dominates a short cell, so Auto streams.
        if (mode_ == nlist::Mode::Auto &&
            static_cast<long>(in.nAtoms) >= 4096 &&
            cutoffPastHalfFace(in.box)) {
          listed = nlist::Mode::Stream;
        }
        updateScratchCells(scratch, in, cuttOffR, listed);
      });
}

void LJPot::compute(const ForceInput &given, ForceOut *out,
                    const PerAtomOut *atoms) const {
  const nlist::ClosedInput closed(given, cuttOffR);
  const ForceInput &in = closed.get();
  if (cutoffPastHalfFace(in.box)) {
    computeAllImages(in, out, atoms);
    return;
  }
  const long N = in.nAtoms;
  const double *box = in.box;
  double *F = out->F;
  double *U = &out->energy;
  StressAccumulator stress(in, out);
  *U = 0;
  for (long i = 0; i < N; i++) {
    F[3 * i] = 0;
    F[3 * i + 1] = 0;
    F[3 * i + 2] = 0;
  }
  if (N < 2 || cuttOffR <= 0.0) {
    if (neighbours_.hasGeneration()) {
      KeptLjNeighbours::release(
          ljNeighbourKey(neighbours_.generation(), cuttOffR, mode_));
    }
    stress.publish(box);
    return;
  }

  const simd::LjParams params =
      makeLjParams(u0, psi, cuttOffU, m_config.switch_width, m_switch);
  const auto n_atoms = static_cast<std::size_t>(N);
  const double cutoff2 = cuttOffR * cuttOffR;
  // Two different atoms on the same point make the energy NaN. Skipping
  // the pair would report a finite energy of zero and hide the singularity.
  KeptLjNeighbours::with(
      ljNeighbourKey(neighbours_.generation(), cuttOffR, mode_),
      [] { return std::make_unique<LjNeighbours>(); },
      [&](LjNeighbours &scratch) {
        updateScratchCells(scratch, in, cuttOffR, mode_);
        nlist::sumPairs(
            scratch.cells, n_atoms, teamThreshold(kTeamMinAtoms), kTeamFrom,
            cutoff2, nlist::Overlap::Poison,
            [&params](std::int32_t, std::int32_t, double r2, double &pair_e,
                      double &fscale) {
              evalLjPair(r2, params, pair_e, fscale);
            },
            F, *U, stress.data(), atoms);
      });
  if (std::isnan(*U)) {
    throw std::domain_error("LJPot force is undefined for coincident atoms");
  }
  stress.publish(box);
}

/**
 * @details
 *
 * With @f$a = (\psi/r)^6@f$ the bare pair term @f$V = 4 u_0 a (a - 1)@f$
 * has @f$V' = (4 u_0 / r)(6 a - 12 a^2)@f$ and
 * @f$V'' = (4 u_0 / r^2)(156 a^2 - 42 a)@f$. The shift is a constant and
 * drops out. The switch multiplies the bare term by @f$S@f$, so
 * @f$\phi' = V' S + V S'@f$ and @f$\phi'' = V'' S + 2 V' S' + V S''@f$.
 * @a v and @a hv must not overlap (`hv` is zeroed up front).
 */
void LJPot::hessianVectorImpl(const ForceInput &given, const double *v,
                              double *hv) const {
  const nlist::ClosedInput closed(given, cuttOffR);
  const ForceInput &in = closed.get();
  if (cutoffPastHalfFace(in.box)) {
    hessianVectorAllImages(in, v, hv);
    return;
  }
  const auto N = static_cast<long>(in.nAtoms);
  std::fill_n(hv, 3 * in.nAtoms, 0.0);
  if (N < 2 || cuttOffR <= 0.0) {
    return;
  }
  const double cutoff2 = cuttOffR * cuttOffR;
  const double psi2 = psi * psi;
  const double fourU0 = 4.0 * u0;
  const QuinticSwitch *sw = m_config.switch_width != 0.0 ? &m_switch : nullptr;
  const auto addPair = [&](std::int32_t i, std::int32_t j, double dx, double dy,
                           double dz, double r2) {
    if (!(i < j) || r2 > cutoff2) {
      return;
    }
    if (!(r2 > 0.0)) {
      throw std::domain_error(
          "LJPot Hessian-vector product is undefined for coincident atoms");
    }
    const double r = std::sqrt(r2);
    const double inv_r = 1.0 / r;
    const auto [d1, d2] = ljRadial(r2, r, inv_r, psi2, fourU0, sw);
    const double ux = dx * inv_r;
    const double uy = dy * inv_r;
    const double uz = dz * inv_r;
    const double *vi = v + 3 * static_cast<std::size_t>(i);
    const double *vj = v + 3 * static_cast<std::size_t>(j);
    const double wx = vi[0] - vj[0];
    const double wy = vi[1] - vj[1];
    const double wz = vi[2] - vj[2];
    const double radial = d1 * inv_r;
    const double along = (d2 - radial) * (ux * wx + uy * wy + uz * wz);
    const double kx = along * ux + radial * wx;
    const double ky = along * uy + radial * wy;
    const double kz = along * uz + radial * wz;
    double *hi = hv + 3 * static_cast<std::size_t>(i);
    double *hj = hv + 3 * static_cast<std::size_t>(j);
    hi[0] += kx;
    hi[1] += ky;
    hi[2] += kz;
    hj[0] -= kx;
    hj[1] -= ky;
    hj[2] -= kz;
  };
  visitLjPairs(neighbours_.generation(), cuttOffR, mode_, in, addPair);
}

/**
 * @details
 *
 * The blocks are @c pair_hessian::radial of the @f$\phi'@f$ and
 * @f$\phi''@f$ that @c hessianVectorImpl contracts with the direction.
 */
void LJPot::hessianImpl(const ForceInput &given, double *h) const {
  const nlist::ClosedInput closed(given, cuttOffR);
  const ForceInput &in = closed.get();
  if (cutoffPastHalfFace(in.box)) {
    hessianAllImages(in, h);
    return;
  }
  const std::size_t dim = 3 * in.nAtoms;
  std::fill_n(h, dim * dim, 0.0);
  if (in.nAtoms < 2 || cuttOffR <= 0.0) {
    return;
  }
  const double cutoff2 = cuttOffR * cuttOffR;
  const double psi2 = psi * psi;
  const double fourU0 = 4.0 * u0;
  const QuinticSwitch *sw = m_config.switch_width != 0.0 ? &m_switch : nullptr;
  visitLjPairs(neighbours_.generation(), cuttOffR, mode_, in,
               [&](std::int32_t i, std::int32_t j, double dx, double dy,
                   double dz, double r2) {
                 if (!(i < j) || r2 > cutoff2) {
                   return;
                 }
                 if (!(r2 > 0.0)) {
                   throw std::domain_error(
                       "LJPot Hessian is undefined for coincident atoms");
                 }
                 const double r = std::sqrt(r2);
                 const double inv_r = 1.0 / r;
                 const auto [d1, d2] = ljRadial(r2, r, inv_r, psi2, fourU0, sw);
                 pair_hessian::scatter(
                     pair_hessian::radial(d1, d2, dx, dy, dz, inv_r),
                     static_cast<std::size_t>(i), static_cast<std::size_t>(j),
                     dim, h);
               });
}

void LJPot::hessianAdImpl(const ForceInput &given, double *h) const {
  const nlist::ClosedInput closed(given, cuttOffR);
  const ForceInput &in = closed.get();
  if (cutoffPastHalfFace(in.box)) {
    hessianAdAllImages(in, h);
    return;
  }
  const std::size_t dim = 3 * in.nAtoms;
  std::fill_n(h, dim * dim, 0.0);
  if (in.nAtoms < 2 || cuttOffR <= 0.0) {
    return;
  }
  const simd::LjParams params =
      makeLjParams(u0, psi, cuttOffU, m_config.switch_width, m_switch);
  const double cutoff2 = cuttOffR * cuttOffR;
  visitLjPairs(neighbours_.generation(), cuttOffR, mode_, in,
               [&](std::int32_t i, std::int32_t j, double dx, double dy,
                   double dz, double r2) {
                 if (!(i < j) || r2 > cutoff2) {
                   return;
                 }
                 if (!(r2 > 0.0)) {
                   throw std::domain_error(
                       "LJPot Hessian is undefined for coincident atoms");
                 }
                 pair_hessian::scatter(ljDualBlock(r2, dx, dy, dz, params),
                                       static_cast<std::size_t>(i),
                                       static_cast<std::size_t>(j), dim, h);
               });
}

void LJPot::hessianVectorAdImpl(const ForceInput &given, const double *v,
                                double *hv) const {
  const nlist::ClosedInput closed(given, cuttOffR);
  const ForceInput &in = closed.get();
  if (cutoffPastHalfFace(in.box)) {
    hessianVectorAdAllImages(in, v, hv);
    return;
  }
  std::fill_n(hv, 3 * in.nAtoms, 0.0);
  if (in.nAtoms < 2 || cuttOffR <= 0.0) {
    return;
  }
  const simd::LjParams params =
      makeLjParams(u0, psi, cuttOffU, m_config.switch_width, m_switch);
  const double cutoff2 = cuttOffR * cuttOffR;
  visitLjPairs(neighbours_.generation(), cuttOffR, mode_, in,
               [&](std::int32_t i, std::int32_t j, double dx, double dy,
                   double dz, double r2) {
                 if (!(i < j) || r2 > cutoff2) {
                   return;
                 }
                 if (!(r2 > 0.0)) {
                   throw std::domain_error("LJPot Hessian-vector product is "
                                           "undefined for coincident atoms");
                 }
                 pair_hessian::apply(ljDualBlock(r2, dx, dy, dz, params),
                                     static_cast<std::size_t>(i),
                                     static_cast<std::size_t>(j), v, hv);
               });
}

void LJPot::forceStage(const HalfList &list, const double *, double *forces,
                       StageTally *tally) const {
  if (cuttOffR <= 0.0) {
    return;
  }
  const simd::LjParams params =
      makeLjParams(u0, psi, cuttOffU, m_config.switch_width, m_switch);
  const double cutoff2 = cuttOffR * cuttOffR;
  staged::withTally(tally, [&](auto tallied) {
    staged::forEachPair(list, [&](int i, int j, double dx, double dy, double dz,
                                  double r2, bool both) {
      if (r2 > cutoff2) {
        return;
      }
      if (!(r2 > 0.0)) {
        throw std::domain_error(
            "LJPot force is undefined for coincident atoms");
      }
      double pair_e = 0.0;
      double fscale = 0.0;
      evalLjPair(r2, params, pair_e, fscale);
      staged::addPair(tallied, forces, tally, i, j, both, pair_e, fscale, dx,
                      dy, dz);
    });
  });
}

} // namespace rgpot
