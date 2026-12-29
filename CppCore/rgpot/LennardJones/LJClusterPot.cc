// MIT License
// Copyright 2023--present rgpot developers

/**
 * @brief Implementation of the free-boundary Lennard-Jones cluster
 * potential.
 *
 * Ported from eOn (https://github.com/TheochemUI/eOn,
 * client/potentials/LJCluster), BSD-3-Clause licensed, copyright the eOn
 * Development Team.
 */

// clang-format off
#include <algorithm>
#include <array>
#include <cmath>
#include <vector>
// clang-format on

#include "rgpot/LennardJones/LJClusterPot.hpp"
#include "rgpot/LennardJones/LJClusterKernel.hpp"
#include "rgpot/LennardJones/LJPair.hpp"
#include "rgpot/PairEval.hpp"
#include "rgpot/nlist/Coincident.hpp"
#include "rgpot/nlist/NeighbourList.hpp"
#include "rgpot/nlist/PairSum.hpp"
#include "rgpot/stress.hpp"

namespace rgpot {
namespace {

constexpr const char *kCoincident =
    "LJClusterPot force is undefined for coincident atoms";

/// Cartesian pair virial of the direct all-pairs kernel. The cutoff test
/// and the unswitched force scale match lj_cluster_direct. The shift is a
/// constant and does not enter the force.
void accumulateOpenVirial(StressAccumulator &stress, const double *positions,
                          long n, double cutoff2,
                          const simd::LjParams &params) {
  for (long i = 0; i < n; ++i) {
    const double xi = positions[3 * i];
    const double yi = positions[3 * i + 1];
    const double zi = positions[3 * i + 2];
    for (long j = i + 1; j < n; ++j) {
      const double dx = xi - positions[3 * j];
      const double dy = yi - positions[3 * j + 1];
      const double dz = zi - positions[3 * j + 2];
      const double r2 = (dx * dx + dy * dy) + dz * dz;
      if (!(r2 <= cutoff2) || !(r2 > 0.0)) {
        continue;
      }
      double pair_e = 0.0;
      double fscale = 0.0;
      evalLjPair(r2, params, pair_e, fscale);
      stress.pair(fscale, dx, dy, dz);
    }
  }
}

/// Same pairs, vectors and force scale as the cell walk, including a
/// quintic switch. The neighbour list is not periodic, so the vectors
/// stay the raw Cartesian differences.
void accumulateCellVirial(StressAccumulator &stress,
                          const nlist::Neighbours &cells, long n,
                          double cutoff2, const simd::LjParams &params) {
  nlist::visitHalf(cells, 0, n,
                   [&](std::int32_t i, std::int32_t j, double dx, double dy,
                       double dz, double r2) {
                     if (!(i < j) || r2 > cutoff2 || !(r2 > 0.0)) {
                       return;
                     }
                     double pair_e = 0.0;
                     double fscale = 0.0;
                     evalLjPair(r2, params, pair_e, fscale);
                     stress.pair(fscale, dx, dy, dz);
                   });
}

} // namespace

/**
 * @class LJClusterPot
 * @details
 *
 * Every pair within the cutoff contributes, with vectors taken straight
 * from the coordinates: periodicity is off, so the walk never folds a
 * separation into the cell. A cluster whose bounding box fits inside
 * the cutoff, and whose call is not a stream, walks ``i < j`` in SoA
 * form. Every other call runs the pair term on the shared cell walk.
 * A stream copies no pair index. A nonzero switch width skips the
 * direct walk, which has no switch. A degenerate input cell is
 * replaced by a 1e6 Angstrom cube for that walk only.
 *
 * When stress is requested, a second pass adds r_ij (x) f_ij for the
 * same pairs and the same force scale, including the switch derivative.
 * The pass runs only then, so a force-only call does not touch the
 * existing loops. The tensor is that virial over the caller cell volume.
 * A missing or singular cell leaves has_stress clear.
 */
void LJClusterPot::forceImpl(const ForceInput &in, ForceOut *out) const {
  compute(in, out, nullptr);
}

void LJClusterPot::forcePerAtom(const ForceInput &in, ForceOut *out,
                                const PerAtomOut &atoms) const {
  guardForceCall(in, out, kernelNeedsCell(*this), false);
  clearPerAtom(atoms, in.nAtoms);
  compute(in, out, &atoms);
}

void LJClusterPot::compute(const ForceInput &in, ForceOut *out,
                           const PerAtomOut *atoms) const {
  requireFinitePositions(in, "LJClusterPot");
  const auto N = static_cast<long>(in.nAtoms);
  const double *R = in.pos;
  double *F = out->F;
  double *U = &out->energy;
  *U = 0.0;
  StressAccumulator stress(in, out);
  for (long i = 0; i < N; i++) {
    F[3 * i] = 0.0;
    F[3 * i + 1] = 0.0;
    F[3 * i + 2] = 0.0;
  }
  if (N < 2) {
    retained_ = 0;
    stress.publish(in.box);
    return;
  }

  const double cutoff = (cuttOffR > 0.0) ? cuttOffR : 1.0e6;

  const double *box_use = freeBoxOrCell(in.box);

  double minx = R[0];
  double maxx = minx;
  double miny = R[1];
  double maxy = miny;
  double minz = R[2];
  double maxz = minz;
  for (long i = 1; i < N; ++i) {
    const double x = R[3 * i];
    const double y = R[3 * i + 1];
    const double z = R[3 * i + 2];
    minx = std::min(minx, x);
    maxx = std::max(maxx, x);
    miny = std::min(miny, y);
    maxy = std::max(maxy, y);
    minz = std::min(minz, z);
    maxz = std::max(maxz, z);
  }
  const double ex = maxx - minx;
  const double ey = maxy - miny;
  const double ez = maxz - minz;
  const bool switched = m_config.switch_width != 0.0;
  // Every pair is at most the box diagonal. When that diagonal sits on
  // the cutoff, the direct walk and the cutoff test agree on the set.
  // The direct walk is the shifted pair term, so a quintic switch stays
  // on the cell walk. A stream never takes the direct walk: that walk
  // is an all-pairs kernel, and a stream has to stay on the shared cells.
  // It reads no list, and at every size of pair_loop_bench it is faster
  // than the held list, which has the same pairs.
  if (!switched && mode_ != nlist::Mode::Stream && atoms == nullptr &&
      ((ex * ex + ey * ey) + ez * ez <= cutoff * cutoff)) {
    double energyAcc = 0.0;
    lj_cluster_direct(R, static_cast<std::size_t>(N), cutoff, u0, psi, cuttOffU,
                      F, &energyAcc);
    if (!std::isfinite(energyAcc)) {
      nlist::requireSeparateAtoms(R, static_cast<std::size_t>(N), nullptr, kCoincident);
    }
    *U = energyAcc;
    retained_ = 0;
    if (stress.enabled()) {
      const double cutoff2 = cutoff * cutoff;
      const simd::LjParams params =
          makeLjParams(u0, psi, cuttOffU, m_config.switch_width, m_switch);
      accumulateOpenVirial(stress, R, N, cutoff2, params);
      stress.publish(in.box);
    }
    return;
  }

  const simd::LjParams params =
      makeLjParams(u0, psi, cuttOffU, m_config.switch_width, m_switch);
  const double skin = mode_ == nlist::Mode::Stream ? 0.0 : cutoff / 5.0;
  const std::array<bool, 3> open{{false, false, false}};
  nlist::updateCells(neighbours_, R, static_cast<std::size_t>(N), box_use,
                     cutoff, skin, nlist::Image::Round, mode_, open);
  retained_ = neighbours_.streaming() ? 0 : neighbours_.slots();
  const double cutoff2 = cutoff * cutoff;
  auto term = [&params](std::int32_t, std::int32_t, double r2, double &pair_e,
                        double &fscale) {
    evalLjPair(r2, params, pair_e, fscale);
  };
  nlist::sumPairs(neighbours_, static_cast<std::size_t>(N),
                  teamThreshold(kTeamMinAtoms), kTeamFrom, cutoff2,
                  kCoincident, term, F, *U, nullptr, atoms);
  if (stress.enabled()) {
    accumulateCellVirial(stress, neighbours_, N, cutoff2, params);
    stress.publish(in.box);
  }
}

} // namespace rgpot
