// MIT License
// Copyright 2023--present rgpot developers

/**
 * @brief Implementation of the ZBL potential methods.
 *
 * Ported from eOn (https://github.com/TheochemUI/eOn,
 * client/potentials/ZBL), BSD-3-Clause licensed, copyright the eOn
 * Development Team, which adapts the GPL-licensed LAMMPS ``pair_zbl``
 * kernel. Constants follow LAMMPS ``metal`` units: eV, Angstrom.
 */

// clang-format off
#include <algorithm>
#include <array>
#include <cmath>
#include <iterator>
#include <stdexcept>
#include <string>
#include <vector>
// clang-format on

#include <rgsafemath_exp.h>

#include "rgpot/ZBL/ZBLPot.hpp"
#include "rgpot/nlist/MultiImage.hpp"
#include "rgpot/nlist/NeighbourList.hpp"
#include "rgpot/nlist/PairSum.hpp"
#include "rgpot/stress.hpp"

namespace rgpot {

namespace {

// Universal ZBL screening function coefficients (pair_zbl_const.h).
constexpr double kC1 = 0.02817;
constexpr double kC2 = 0.28022;
constexpr double kC3 = 0.50986;
constexpr double kC4 = 0.18175;

// Screening exponents as carried by the LAMMPS source, which differ in the
// last digits from the published values.
constexpr double kD1 = 3.19980;
constexpr double kD2 = 0.94229;
constexpr double kD3 = 0.40290;
constexpr double kD4 = 0.20162;

constexpr double kPZBL = 0.23;
/// Screening length prefactor (Angstrom).
constexpr double kA0 = 0.46850;
/// Coulomb conversion in LAMMPS 'metal' units (eV Angstrom).
constexpr double kQQR2E = 14.399645;

/// Unswitched screened Coulomb energy.
double e_zbl(const ZblPairCoeffs &p, double r) {
  const double r_inv = 1.0 / r;
  const double sum = kC4 * rgsafemath_exp_scalar(-p.d1 * r) +
                     kC3 * rgsafemath_exp_scalar(-p.d2 * r) +
                     kC2 * rgsafemath_exp_scalar(-p.d3 * r) +
                     kC1 * rgsafemath_exp_scalar(-p.d4 * r);
  return p.zze * sum * r_inv;
}

/// First derivative of the unswitched energy with respect to r.
double dzbldr(const ZblPairCoeffs &p, double r) {
  const double r_inv = 1.0 / r;
  const double e1 = rgsafemath_exp_scalar(-p.d1 * r);
  const double e2 = rgsafemath_exp_scalar(-p.d2 * r);
  const double e3 = rgsafemath_exp_scalar(-p.d3 * r);
  const double e4 = rgsafemath_exp_scalar(-p.d4 * r);

  const double sum = kC4 * e1 + kC3 * e2 + kC2 * e3 + kC1 * e4;
  const double sum_p =
      -kC4 * p.d1 * e1 - kC3 * p.d2 * e2 - kC2 * p.d3 * e3 - kC1 * p.d4 * e4;

  return p.zze * (sum_p - sum * r_inv) * r_inv;
}

/// Second derivative of the unswitched energy with respect to r.
double d2zbldr2(const ZblPairCoeffs &p, double r) {
  const double r_inv = 1.0 / r;
  const double e1 = rgsafemath_exp_scalar(-p.d1 * r);
  const double e2 = rgsafemath_exp_scalar(-p.d2 * r);
  const double e3 = rgsafemath_exp_scalar(-p.d3 * r);
  const double e4 = rgsafemath_exp_scalar(-p.d4 * r);

  const double sum = kC4 * e1 + kC3 * e2 + kC2 * e3 + kC1 * e4;
  const double sum_p =
      kC4 * e1 * p.d1 + kC3 * e2 * p.d2 + kC2 * e3 * p.d3 + kC1 * e4 * p.d4;
  const double sum_pp = kC4 * e1 * p.d1 * p.d1 + kC3 * e2 * p.d2 * p.d2 +
                        kC2 * e3 * p.d3 * p.d3 + kC1 * e4 * p.d4 * p.d4;

  return p.zze * (sum_pp + 2.0 * sum_p * r_inv + 2.0 * sum * r_inv * r_inv) *
         r_inv;
}

inline void zbl_pair(const ZblPairCoeffs &coeff, double rInner,
                     double rInnerSq, double r2, double &energy_pair,
                     double &fscale) {
  const double r = std::sqrt(r2);
  energy_pair = e_zbl(coeff, r) + coeff.sw5;
  double dEdr = dzbldr(coeff, r);
  if (r2 > rInnerSq) {
    const double t = r - rInner;
    energy_pair += t * t * t * (coeff.sw3 + coeff.sw4 * t);
    dEdr += t * t * (coeff.sw1 + coeff.sw2 * t);
  }
  fscale = -dEdr / r;
}

constexpr const char *kCoincident =
    "ZBLPot force is undefined for coincident atoms";

/// True when a pair can have more than one image inside @p cutoff. The list
/// holds the nearest one only.
bool cutoffPastHalfFace(const double *box, double cutoff) noexcept {
  for (int axis = 0; axis < 3; ++axis) {
    const double spacing = nlist::faceSpacing(box, axis);
    if (spacing > 0.0 && 2.0 * cutoff > spacing) {
      return true;
    }
  }
  return false;
}

/// Adds every image of every pair to @p F, @p stress and @p atoms, and
/// returns the energy.
double sumAllImages(const ForceInput &in, double *F,
                    const ZblPairCoeffs *coeffs, std::size_t nTypes,
                    const int *types, double rInner, double cutoff,
                    StressAccumulator &stress, const PerAtomOut *atoms) {
  const double rInnerSq = rInner * rInner;
  double energy = 0.0;
  nlist::visitInclusiveHalfImages(
      in.pos, in.nAtoms, in.box, cutoff, "ZBLPot", kCoincident,
      [&](std::int32_t i, std::int32_t j, double dx, double dy, double dz,
          double r2) {
        const auto ui = static_cast<std::size_t>(i);
        const auto uj = static_cast<std::size_t>(j);
        double pair_e = 0.0;
        double fscale = 0.0;
        zbl_pair(coeffs[static_cast<std::size_t>(types[ui]) * nTypes +
                        static_cast<std::size_t>(types[uj])],
                 rInner, rInnerSq, r2, pair_e, fscale);
        energy += pair_e;
        const double f[3] = {fscale * dx, fscale * dy, fscale * dz};
        for (std::size_t k = 0; k < 3; ++k) {
          F[3 * ui + k] += f[k];
          F[3 * uj + k] -= f[k];
        }
        stress.pair(fscale, dx, dy, dz);
        if (atoms != nullptr) {
          tallyPair(*atoms, ui, uj, pair_e, fscale, dx, dy, dz);
        }
      });
  return energy;
}

} // namespace

ZBLPot::ZBLPot(const ZBLConfig &c)
    : Potential(PotType::ZBL), cut_inner{c.cut_inner}, cut_global{c.cut_global},
      cut_inner_sq{c.cut_inner * c.cut_inner}, m_config{c} {
  if (!(cut_inner > 0.0) || !(cut_inner < cut_global)) {
    throw std::invalid_argument(
        "ZBLPot: invalid cutoffs, require 0.0 < cut_inner < cut_global.");
  }
  Fnv1a fp;
  fp.u64(kKernelVersion);
  fp.f64(c.cut_inner);
  fp.f64(c.cut_global);
  m_paramsKey = fp.h;
}

std::shared_ptr<const ZblTables>
ZBLPot::buildTables(std::vector<int> uniqueZ) const {
  auto tables = std::make_shared<ZblTables>();
  tables->z = std::move(uniqueZ);
  const std::size_t n = tables->z.size();
  tables->pairs.assign(n * n, ZblPairCoeffs{});

  const double tc = cut_global - cut_inner;
  for (std::size_t i = 0; i < n; ++i) {
    for (std::size_t j = i; j < n; ++j) {
      const double zi = static_cast<double>(tables->z[i]);
      const double zj = static_cast<double>(tables->z[j]);
      const double a_inv = (std::pow(zi, kPZBL) + std::pow(zj, kPZBL)) / kA0;

      ZblPairCoeffs p;
      p.d1 = kD1 * a_inv;
      p.d2 = kD2 * a_inv;
      p.d3 = kD3 * a_inv;
      p.d4 = kD4 * a_inv;
      p.zze = zi * zj * kQQR2E;

      // Switching polynomial: energy and force both vanish at cut_global.
      const double fc = e_zbl(p, cut_global);
      const double fcp = dzbldr(p, cut_global);
      const double fcpp = d2zbldr2(p, cut_global);
      const double swa = (-3.0 * fcp + tc * fcpp) / (tc * tc);
      const double swb = (2.0 * fcp - tc * fcpp) / (tc * tc * tc);
      const double swc = -fc + (tc / 2.0) * fcp - (tc * tc / 12.0) * fcpp;

      p.sw1 = swa;
      p.sw2 = swb;
      p.sw3 = swa / 3.0;
      p.sw4 = swb / 4.0;
      p.sw5 = swc;

      tables->pairs[i * n + j] = p;
      tables->pairs[j * n + i] = p;
    }
  }
  return tables;
}

std::shared_ptr<const ZblTables> ZBLPot::tablesFor(const int *atomicNrs,
                                                   long N) const {
  std::vector<int> uniqueZ(atomicNrs, atomicNrs + N);
  std::sort(uniqueZ.begin(), uniqueZ.end());
  uniqueZ.erase(std::unique(uniqueZ.begin(), uniqueZ.end()), uniqueZ.end());

  {
    std::lock_guard<std::mutex> lock(m_tablesMtx);
    if (m_tables && m_tables->z == uniqueZ) {
      return m_tables;
    }
  }

  auto fresh = buildTables(std::move(uniqueZ));
  std::lock_guard<std::mutex> lock(m_tablesMtx);
  m_tables = fresh;
  return fresh;
}

/**
 * @class ZBLPot
 * @details
 *
 * Every pair within ``cut_global`` contributes. When a cell is given
 * (non-null and not all zero), pairs fold through the shared neighbour
 * layer; a null or zero cell uses free boundaries. A cell with a face
 * spacing below twice ``cut_global`` sums every image. The pair term runs
 * during the shared cell walk. A stream copies no pair index. A stored
 * list keeps candidates out to the cutoff plus one fifth of the cutoff.
 */
void ZBLPot::forceImpl(const ForceInput &in, ForceOut *out) const {
  compute(in, out, nullptr);
}

void ZBLPot::forcePerAtom(const ForceInput &in, ForceOut *out, const PerAtomOut &atoms) const {
  guardForceCall(in, out, kernelNeedsCell(*this));
  clearPerAtom(atoms, in.nAtoms);
  compute(in, out, &atoms);
}

void ZBLPot::compute(const ForceInput &in, ForceOut *out, const PerAtomOut *atoms) const {
  const auto N = static_cast<long>(in.nAtoms);
  const double *R = in.pos;
  double *F = out->F;
  double *U = &out->energy;
  StressAccumulator stress(in, out);
  *U = 0.0;
  std::fill(F, F + 3 * N, 0.0);
  for (long i = 0; i < N; ++i) {
    if (in.atmnrs[i] < 1) {
      throw std::invalid_argument("ZBLPot: atom " + std::to_string(i) + " has atomic number " +
                                  std::to_string(in.atmnrs[i]) + ", which must be positive");
    }
  }
  bool has_cell = false;
  if (in.box != nullptr) {
    for (int k = 0; k < 9; ++k) {
      if (in.box[k] != 0.0) {
        has_cell = true;
        break;
      }
    }
  }
  // One atom in a cell still meets its own images.
  if (N < 1 || (N < 2 && !has_cell)) {
    stress.publish(in.box);
    return;
  }

  const auto tables = tablesFor(in.atmnrs, N);
  const std::size_t nTypes = tables->z.size();
  const ZblPairCoeffs *coeffs = tables->pairs.data();

  // Per-atom type index, so the pair loop indexes flat tables instead of
  // searching per pair.
  std::vector<int> typeIdx(static_cast<std::size_t>(N));
  for (long k = 0; k < N; ++k) {
    const auto it =
        std::lower_bound(tables->z.begin(), tables->z.end(), in.atmnrs[k]);
    typeIdx[static_cast<std::size_t>(k)] =
        static_cast<int>(std::distance(tables->z.begin(), it));
  }

  static constexpr double free_box[9] = {1e6, 0.0, 0.0, 0.0, 1e6,
                                         0.0, 0.0, 0.0, 1e6};
  if (has_cell) {
    const bool sheared =
        in.box[1] != 0.0 || in.box[2] != 0.0 || in.box[3] != 0.0 ||
        in.box[5] != 0.0 || in.box[6] != 0.0 || in.box[7] != 0.0;
    const bool diag_ok =
        in.box[0] > 0.0 && in.box[4] > 0.0 && in.box[8] > 0.0 &&
        std::isfinite(in.box[0]) && std::isfinite(in.box[4]) &&
        std::isfinite(in.box[8]);
    if (!sheared && !diag_ok) {
      throw std::invalid_argument("periodic ZBL needs a real cell");
    }
  }
  const double *box_use = has_cell ? in.box : free_box;
  if (has_cell && cutoffPastHalfFace(in.box, cut_global)) {
    *U = sumAllImages(in, F, coeffs, nTypes, typeIdx.data(), cut_inner,
                      cut_global, stress, atoms);
    stress.publish(in.box);
    return;
  }
  // Auto stores below two million atoms. An explicit stream keeps the
  // pruned stencil in the shared cache.
  nlist::Mode mode = mode_;
  if (mode == nlist::Mode::Auto && N < 2000000) {
    mode = nlist::Mode::Stored;
  }
  const double skin = mode == nlist::Mode::Stream ? 0.0 : neighbourSkin(cut_global);
  const std::array<bool, 3> periodic =
      has_cell ? std::array<bool, 3>{{true, true, true}}
               : std::array<bool, 3>{{false, false, false}};
  nlist::updateCells(neighbours_, R, static_cast<std::size_t>(N), box_use, cut_global, skin,
                     nlist::Image::Round, mode, periodic);
  const double rInner = cut_inner;
  const double rInnerSq = cut_inner_sq;
  const int *types = typeIdx.data();
  const double cutoff2 = cut_global * cut_global;
  // The table is symmetric, so (j, i) reads the coefficients of (i, j).
  auto term = [=](std::int32_t i, std::int32_t j, double r2, double &energy_pair,
                  double &fscale) {
    const auto ti = static_cast<std::size_t>(types[i]);
    const auto tj = static_cast<std::size_t>(types[j]);
    zbl_pair(coeffs[ti * nTypes + tj], rInner, rInnerSq, r2, energy_pair, fscale);
  };
  double energy = 0.0;
  nlist::sumPairs(neighbours_, static_cast<std::size_t>(N), teamThreshold(kTeamMinAtoms),
                  kTeamFrom, cutoff2, kCoincident, term, F, energy, stress.data(),
                  atoms);
  *U = energy;
  stress.publish(in.box);
}

void ZBLPot::forceStage(const HalfList &list, const double *, double *forces,
                        StageTally *tally) const {
  if (cut_global <= 0.0 || list.nAtoms == 0 || list.nRows == 0) {
    return;
  }
  const auto tables = tablesFor(list.atmnrs, static_cast<long>(list.nAtoms));
  const std::size_t nTypes = tables->z.size();
  const ZblPairCoeffs *coeffs = tables->pairs.data();
  std::vector<int> typeIdx(list.nAtoms);
  for (std::size_t k = 0; k < list.nAtoms; ++k) {
    const auto it =
        std::lower_bound(tables->z.begin(), tables->z.end(), list.atmnrs[k]);
    typeIdx[k] = static_cast<int>(std::distance(tables->z.begin(), it));
  }
  const int *types = typeIdx.data();
  const double rInner = cut_inner;
  const double rInnerSq = cut_inner_sq;
  const double cutoff2 = cut_global * cut_global;
  nlist::Coincident coincident;
  staged::withTally(tally, [&](auto tallied) {
    staged::forEachPair(
        list, [&](int i, int j, double dx, double dy, double dz, double r2,
                  bool both) {
          if (r2 > cutoff2 || coincident.pair(i, j, r2)) {
            return;
          }
          const auto ti = static_cast<std::size_t>(types[i]);
          const auto tj = static_cast<std::size_t>(types[j]);
          double pair_e = 0.0;
          double fscale = 0.0;
          zbl_pair(coeffs[ti * nTypes + tj], rInner, rInnerSq, r2, pair_e, fscale);
          staged::addPair(tallied, forces, tally, i, j, both, pair_e, fscale,
                          dx, dy, dz);
        });
  });
  coincident.require(kCoincident);
}

} // namespace rgpot
