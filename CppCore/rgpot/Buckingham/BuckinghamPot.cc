// MIT License
// Copyright 2023--present rgpot developers

/**
 * @brief Buckingham exp-6 energy, force and Cauchy stress.
 *
 * The pair term matches LAMMPS pair_style buck in metal units: eV and
 * Angstrom, with the optional energy shift of pair_modify shift. While
 * twice the cutoff is at most every face spacing, the minimum image is
 * the neighbour layer's image. A narrower face sums every periodic image
 * inside the cutoff, including an atom's own lattice translations. That
 * sum is compiled apart from the stored-list walk. A call writes stress
 * only when ForceInput::compute_stress is set.
 */

// clang-format off
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>
// clang-format on

#include <rgsafemath_exp.h>

#include "rgpot/Buckingham/BuckinghamPot.hpp"
#include "rgpot/nlist/ClosedInput.hpp"
#include "rgpot/nlist/NeighbourList.hpp"
#include "rgpot/nlist/PairSum.hpp"
#include "rgpot/stress.hpp"

namespace rgpot {
namespace {

void requireFinitePositiveRange(double rho, double A, double C) {
  if (!(rho > 0.0) || !std::isfinite(rho) || !std::isfinite(A) ||
      !std::isfinite(C)) {
    throw std::invalid_argument(
        "BuckinghamPot: rho must be positive and A, rho and C must be finite");
  }
}

} // namespace

double BuckinghamPot::bareEnergy(const Coeff &c, double r) {
  const double r2 = r * r;
  const double r6 = r2 * r2 * r2;
  return c.A * rgsafemath_exp_scalar(-r / c.rho) - c.C / r6;
}

BuckinghamPot::Coeff BuckinghamPot::coefficient(double A, double rho, double C,
                                                bool shift, double cutoff) {
  Coeff out;
  out.A = A;
  out.rho = rho;
  out.C = C;
  out.present = true;
  if (shift) {
    out.shift = bareEnergy(out, cutoff);
  }
  return out;
}

BuckinghamPot::BuckinghamPot() : BuckinghamPot(BuckinghamConfig{}) {}

BuckinghamPot::BuckinghamPot(const BuckinghamConfig &c)
    : Potential(PotType::Buckingham), m_config{c}, m_cutoff{c.cutoff},
      m_cutoff2{c.cutoff * c.cutoff}, m_uniform{c.pairs.empty()} {
  if (!(c.cutoff > 0.0) || !std::isfinite(c.cutoff)) {
    throw std::invalid_argument(
        "BuckinghamPot: cutoff must be positive and finite");
  }

  Fnv1a fp;
  fp.u64(kKernelVersion);
  fp.f64(c.cutoff);
  fp.u64(c.shift ? 1 : 0);

  if (m_uniform) {
    requireFinitePositiveRange(c.rho, c.A, c.C);
    m_coeff.push_back(coefficient(c.A, c.rho, c.C, c.shift, c.cutoff));
    fp.u64(0);
    fp.f64(c.A);
    fp.f64(c.rho);
    fp.f64(c.C);
    m_paramsKey = fp.h;
    return;
  }

  struct Key {
    int z1;
    int z2;
    double A;
    double rho;
    double C;
  };
  std::vector<Key> keys;
  keys.reserve(c.pairs.size());
  for (const BuckinghamConfig::Pair &p : c.pairs) {
    if (!(p.z1 > 0) || !(p.z2 > 0)) {
      throw std::invalid_argument(
          "BuckinghamPot: atomic numbers must be positive");
    }
    requireFinitePositiveRange(p.rho, p.A, p.C);
    Key key{std::min(p.z1, p.z2), std::max(p.z1, p.z2), p.A, p.rho, p.C};
    for (const Key &prev : keys) {
      if (prev.z1 == key.z1 && prev.z2 == key.z2) {
        throw std::invalid_argument(
            "BuckinghamPot: pair coefficients are given twice");
      }
    }
    keys.push_back(key);
    if (std::find(m_z.begin(), m_z.end(), p.z1) == m_z.end()) {
      m_z.push_back(p.z1);
    }
    if (std::find(m_z.begin(), m_z.end(), p.z2) == m_z.end()) {
      m_z.push_back(p.z2);
    }
  }
  std::sort(m_z.begin(), m_z.end());
  std::sort(keys.begin(), keys.end(), [](const Key &a, const Key &b) {
    return a.z1 < b.z1 || (a.z1 == b.z1 && a.z2 < b.z2);
  });

  const std::size_t n = m_z.size();
  m_coeff.assign(n * n, Coeff{});
  for (const Key &key : keys) {
    const Coeff coeff = coefficient(key.A, key.rho, key.C, c.shift, c.cutoff);
    const auto i = static_cast<std::size_t>(typeOf(key.z1));
    const auto j = static_cast<std::size_t>(typeOf(key.z2));
    m_coeff[i * n + j] = coeff;
    m_coeff[j * n + i] = coeff;
  }

  fp.u64(1);
  fp.u64(keys.size());
  for (const Key &key : keys) {
    fp.u64(static_cast<uint64_t>(key.z1));
    fp.u64(static_cast<uint64_t>(key.z2));
    fp.f64(key.A);
    fp.f64(key.rho);
    fp.f64(key.C);
  }
  m_paramsKey = fp.h;
}

int BuckinghamPot::typeOf(int z) const {
  const auto it = std::lower_bound(m_z.begin(), m_z.end(), z);
  if (it == m_z.end() || *it != z) {
    return -1;
  }
  return static_cast<int>(std::distance(m_z.begin(), it));
}

void BuckinghamPot::forceImpl(const ForceInput &in, ForceOut *out) const {
  compute(in, out, nullptr);
}

void BuckinghamPot::forcePerAtom(const ForceInput &in, ForceOut *out,
                                 const PerAtomOut &atoms) const {
  guardForceCall(in, out, kernelNeedsCell(*this));
  clearPerAtom(atoms, in.nAtoms);
  compute(in, out, &atoms);
}

void BuckinghamPot::compute(const ForceInput &given, ForceOut *out,
                            const PerAtomOut *atoms) const {
  const nlist::ClosedInput closed(given, m_cutoff);
  const ForceInput &in = closed.get();
  if (cutoffPastHalfFace(in.box)) {
    computeAllImages(in, out, atoms);
    return;
  }
  const auto nAtoms = static_cast<std::size_t>(in.nAtoms);
  double *F = out->F;
  StressAccumulator stress(in, out);
  out->energy = 0.0;
  std::fill(F, F + 3 * nAtoms, 0.0);
  if (nAtoms < 2) {
    stress.publish(in.box);
    return;
  }

  std::vector<int> types(nAtoms, 0);
  if (!m_uniform) {
    for (std::size_t i = 0; i < nAtoms; ++i) {
      const int t = typeOf(in.atmnrs[i]);
      if (t < 0) {
        throw std::invalid_argument(
            "BuckinghamPot: no coefficients for atomic number " +
            std::to_string(in.atmnrs[i]));
      }
      types[i] = t;
    }
  }

  nlist::Mode mode = mode_;
  if (mode == nlist::Mode::Auto && nAtoms < 2000000) {
    mode = nlist::Mode::Stored;
  }
  const double skin = mode == nlist::Mode::Stream ? 0.0 : m_cutoff / 5.0;
  const std::array<bool, 3> periodic{{true, true, true}};
  nlist::updateCells(neighbours_, in.pos, nAtoms, in.box, m_cutoff, skin,
                     nlist::Image::Round, mode, periodic);

  const Coeff *coeffs = m_coeff.data();
  const int *type = types.data();
  const bool uniform = m_uniform;
  const std::size_t nTypes = m_z.size();
  const double cutoff2 = m_cutoff2;
  auto term = [=](std::int32_t i, std::int32_t j, double r2,
                  double &energy_pair, double &fscale) {
    const Coeff &c = uniform
                         ? coeffs[0]
                         : coeffs[static_cast<std::size_t>(type[i]) * nTypes +
                                  static_cast<std::size_t>(type[j])];
    if (!c.present) {
      throw std::invalid_argument(
          "BuckinghamPot: no coefficients for atomic numbers " +
          std::to_string(in.atmnrs[i]) + " and " +
          std::to_string(in.atmnrs[j]));
    }
    const double r = std::sqrt(r2);
    const double rexp = rgsafemath_exp_scalar(-r / c.rho);
    // Powers of 1/r^2. Dividing by r^8 overflows for a tiny r, and with
    // C == 0 that division is 0 * inf.
    const double inv_r2 = 1.0 / r2;
    const double inv_r6 = inv_r2 * inv_r2 * inv_r2;
    energy_pair = c.A * rexp - c.shift;
    fscale = (c.A / c.rho) * rexp / r;
    if (c.C != 0.0) {
      energy_pair -= c.C * inv_r6;
      const double term = 6.0 * c.C * inv_r6 * inv_r2;
      fscale -= term;
    }
  };

  double energy = 0.0;
  nlist::sumPairs(
      neighbours_, nAtoms, kNoTeam, TeamFrom{kNoTeam, kNoTeam, kNoTeam},
      cutoff2, "BuckinghamPot force is undefined for coincident atoms", term, F,
      energy, stress.data(), atoms);
  // A tiny r with C > 0 overflows the attraction, and the force can be
  // non-finite while the energy is not.
  bool finite = std::isfinite(energy);
  for (std::size_t k = 0; finite && k < 3 * nAtoms; ++k) {
    finite = std::isfinite(F[k]);
  }
  if (!finite) {
    throw std::domain_error(
        "BuckinghamPot force is undefined for coincident atoms");
  }
  out->energy = energy;
  stress.publish(in.box);
}

} // namespace rgpot
