// MIT License
// Copyright 2023--present rgpot developers

/**
 * @brief Born-Mayer-Huggins energy, force and Cauchy stress.
 *
 * The pair term is the LAMMPS pair_style born energy in metal units:
 * eV and Angstrom, with the optional energy shift of pair_modify shift.
 * The force is the derivative of the unshifted pair. While twice the
 * cutoff is at most every face spacing, the minimum image is the neighbour
 * layer's image. A narrower face sums every periodic image inside the
 * cutoff, including an atom's own lattice translations. That sum is
 * compiled apart from the stored-list walk. A call writes stress only when
 * ForceInput::compute_stress is set.
 */

// clang-format off
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <string>
#include <vector>
// clang-format on

#include <rgsafemath_exp.h>

#include "rgpot/Born/BornPot.hpp"
#include "rgpot/nlist/ClosedInput.hpp"
#include "rgpot/nlist/Coincident.hpp"
#include "rgpot/nlist/NeighbourList.hpp"
#include "rgpot/stress.hpp"

namespace rgpot {
namespace {

struct Deriv {
  double energy = 0.0;
  double dEdr = 0.0;
};

void requireBorn(double A, double rho, double sigma, double C, double D) {
  const double reciprocal = 1.0 / rho;
  if (!std::isfinite(A) || !std::isfinite(rho) || !(rho > 0.0) ||
      !std::isfinite(reciprocal) || !std::isfinite(sigma) ||
      !std::isfinite(C) || !std::isfinite(D)) {
    throw std::invalid_argument("BornPot: A, sigma, C and D must be finite, "
                                "and a used rho must be positive "
                                "with a finite reciprocal");
  }
}

// Unshifted pair. A term with a zero prefactor is exactly 0, because
// 0 times an overflowing power is NaN and erases a finite exponential.
// The derivative is dE/dr. The Cartesian force is that derivative times
// the unit separation, so a finite derivative is not divided by r first.
Deriv unshifted(double A, double rhoinv, double sigma, double C, double D,
                double r) {
  Deriv out;
  if (A != 0.0) {
    const double rexp = rgsafemath_exp_scalar((sigma - r) * rhoinv);
    const double aexp = A * rexp;
    out.energy += aexp;
    out.dEdr -= aexp * rhoinv;
  }
  if (C != 0.0 || D != 0.0) {
    const double inv_r2 = 1.0 / (r * r);
    const double inv_r4 = inv_r2 * inv_r2;
    if (C != 0.0) {
      const double inv_r6 = inv_r4 * inv_r2;
      out.energy -= C * inv_r6;
      out.dEdr += (6.0 * C * inv_r6) / r;
    }
    if (D != 0.0) {
      const double inv_r8 = inv_r4 * inv_r4;
      out.energy += D * inv_r8;
      out.dEdr -= (8.0 * D * inv_r8) / r;
    }
  }
  return out;
}

void addVoigt(double *w, double scale, double ux, double uy, double uz,
              double dx, double dy, double dz) {
  w[0] += scale * ux * dx;
  w[1] += scale * uy * dy;
  w[2] += scale * uz * dz;
  w[3] += scale * uy * dz;
  w[4] += scale * ux * dz;
  w[5] += scale * ux * dy;
}

} // namespace

BornPot::Coeff BornPot::coefficient(double A, double rho, double sigma,
                                    double C, double D, bool shift,
                                    double cutoff) {
  requireBorn(A, rho, sigma, C, D);
  Coeff out;
  out.A = A;
  out.rho = rho;
  out.sigma = sigma;
  out.C = C;
  out.D = D;
  out.rhoinv = 1.0 / rho;
  out.present = true;
  const Deriv at =
      unshifted(out.A, out.rhoinv, out.sigma, out.C, out.D, cutoff);
  if (!std::isfinite(at.energy) || !std::isfinite(at.dEdr)) {
    throw std::invalid_argument(
        "BornPot: the energy or force at the cutoff is not finite");
  }
  if (shift) {
    out.shift = at.energy;
  }
  return out;
}

BornPot::BornPot() : BornPot(BornConfig{}) {}

BornPot::BornPot(const BornConfig &c)
    : Potential(PotType::Born), m_config{c}, m_cutoff{c.cutoff},
      m_cutoff2{c.cutoff * c.cutoff}, m_uniform{c.pairs.empty()} {
  if (!(c.cutoff > 0.0) || !std::isfinite(c.cutoff)) {
    throw std::invalid_argument("BornPot: cutoff must be positive and finite");
  }

  Fnv1a fp;
  fp.u64(kKernelVersion);
  fp.f64(c.cutoff);
  fp.u64(c.shift ? 1 : 0);

  if (m_uniform) {
    m_coeff.push_back(
        coefficient(c.A, c.rho, c.sigma, c.C, c.D, c.shift, c.cutoff));
    fp.u64(0);
    fp.f64(c.A);
    fp.f64(c.rho);
    fp.f64(c.sigma);
    fp.f64(c.C);
    fp.f64(c.D);
    m_paramsKey = fp.h;
    return;
  }

  struct Key {
    int z1;
    int z2;
    double A;
    double rho;
    double sigma;
    double C;
    double D;
  };
  std::vector<Key> keys;
  keys.reserve(c.pairs.size());
  for (const BornConfig::Pair &p : c.pairs) {
    if (!(p.z1 > 0) || !(p.z2 > 0)) {
      throw std::invalid_argument("BornPot: atomic numbers must be positive");
    }
    requireBorn(p.A, p.rho, p.sigma, p.C, p.D);
    Key key{std::min(p.z1, p.z2),
            std::max(p.z1, p.z2),
            p.A,
            p.rho,
            p.sigma,
            p.C,
            p.D};
    for (const Key &prev : keys) {
      if (prev.z1 == key.z1 && prev.z2 == key.z2) {
        throw std::invalid_argument(
            "BornPot: pair coefficients are given twice");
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

  const std::size_t nSpecies = m_z.size();
  m_coeff.assign(nSpecies * nSpecies, Coeff{});
  for (const Key &key : keys) {
    const Coeff coeff =
        coefficient(key.A, key.rho, key.sigma, key.C, key.D, c.shift, c.cutoff);
    const auto i = static_cast<std::size_t>(typeOf(key.z1));
    const auto j = static_cast<std::size_t>(typeOf(key.z2));
    m_coeff[i * nSpecies + j] = coeff;
    m_coeff[j * nSpecies + i] = coeff;
  }

  fp.u64(1);
  fp.u64(keys.size());
  for (const Key &key : keys) {
    fp.u64(static_cast<uint64_t>(key.z1));
    fp.u64(static_cast<uint64_t>(key.z2));
    fp.f64(key.A);
    fp.f64(key.rho);
    fp.f64(key.sigma);
    fp.f64(key.C);
    fp.f64(key.D);
  }
  m_paramsKey = fp.h;
}

int BornPot::typeOf(int z) const {
  const auto it = std::lower_bound(m_z.begin(), m_z.end(), z);
  if (it == m_z.end() || *it != z) {
    return -1;
  }
  return static_cast<int>(std::distance(m_z.begin(), it));
}

void BornPot::forceImpl(const ForceInput &in, ForceOut *out) const {
  compute(in, out, nullptr);
}

void BornPot::forcePerAtom(const ForceInput &in, ForceOut *out,
                           const PerAtomOut &atoms) const {
  guardForceCall(in, out, kernelNeedsCell(*this), !m_uniform);
  clearPerAtom(atoms, in.nAtoms);
  compute(in, out, &atoms);
}

void BornPot::compute(const ForceInput &given, ForceOut *out,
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
  out->variance = 0.0;
  std::fill(F, F + 3 * nAtoms, 0.0);
  if (nAtoms < 2) {
    stress.publish(in.box);
    return;
  }

  std::vector<int> types(nAtoms, 0);
  const int *numbers = in.atmnrs;
  if (!m_uniform) {
    for (std::size_t i = 0; i < nAtoms; ++i) {
      const int t = typeOf(numbers[i]);
      if (t < 0) {
        throw std::invalid_argument(
            "BornPot: no coefficients for atomic number " +
            std::to_string(numbers[i]));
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
  double *strain = stress.data();
  double energy = 0.0;
  // Same half walk and inclusive cutoff as sumPairs. The force is
  // -(dE/dr) times the unit vector. Forming (dE/dr) / r first overflows
  // while that product is still finite.
  neighbours_.forHalf(
      0, static_cast<std::int64_t>(nAtoms),
      [&](std::int32_t i, std::int32_t j, double dx, double dy, double dz,
          double r2) {
        if (!(i < j) || r2 > cutoff2) {
          return;
        }
        if (!(r2 > nlist::kSamePoint2)) {
          if (nlist::onePoint(r2)) {
            nlist::throwCoincident(
                "BornPot force is undefined for coincident atoms", i, j);
          }
          if (std::isnan(r2)) {
            return;
          }
        }
        const Coeff &c =
            uniform ? coeffs[0]
                    : coeffs[static_cast<std::size_t>(type[i]) * nTypes +
                             static_cast<std::size_t>(type[j])];
        if (!c.present) {
          throw std::invalid_argument(
              "BornPot: no coefficients for atomic numbers " +
              std::to_string(numbers[i]) + " and " +
              std::to_string(numbers[j]));
        }
        const double r = std::sqrt(r2);
        const Deriv bare = unshifted(c.A, c.rhoinv, c.sigma, c.C, c.D, r);
        const double pair_e = bare.energy - c.shift;
        const double inv_r = 1.0 / r;
        const double ux = dx * inv_r;
        const double uy = dy * inv_r;
        const double uz = dz * inv_r;
        const double fx = -bare.dEdr * ux;
        const double fy = -bare.dEdr * uy;
        const double fz = -bare.dEdr * uz;
        energy += pair_e;
        F[3 * i] += fx;
        F[3 * i + 1] += fy;
        F[3 * i + 2] += fz;
        F[3 * j] -= fx;
        F[3 * j + 1] -= fy;
        F[3 * j + 2] -= fz;
        if (strain != nullptr) {
          addVoigt(strain, bare.dEdr, ux, uy, uz, dx, dy, dz);
        }
        if (atoms != nullptr) {
          if (atoms->energy != nullptr) {
            atoms->energy[i] += 0.5 * pair_e;
            atoms->energy[j] += 0.5 * pair_e;
          }
          if (atoms->virial != nullptr) {
            const double share = -0.5 * bare.dEdr;
            addVoigt(atoms->virial + 6 * i, share, ux, uy, uz, dx, dy, dz);
            addVoigt(atoms->virial + 6 * j, share, ux, uy, uz, dx, dy, dz);
          }
        }
      });

  bool finite = std::isfinite(energy);
  for (std::size_t k = 0; finite && k < 3 * nAtoms; ++k) {
    finite = std::isfinite(F[k]);
  }
  if (finite && strain != nullptr) {
    for (int c = 0; finite && c < 6; ++c) {
      finite = std::isfinite(strain[c]);
    }
  }
  if (finite && atoms != nullptr) {
    if (atoms->energy != nullptr) {
      for (std::size_t i = 0; finite && i < nAtoms; ++i) {
        finite = std::isfinite(atoms->energy[i]);
      }
    }
    if (atoms->virial != nullptr) {
      for (std::size_t i = 0; finite && i < 6 * nAtoms; ++i) {
        finite = std::isfinite(atoms->virial[i]);
      }
    }
  }
  if (!finite) {
    throw std::domain_error("BornPot energy, force or stress is not finite");
  }
  out->energy = energy;
  stress.publish(in.box);
}

} // namespace rgpot
