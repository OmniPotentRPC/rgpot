// MIT License
// Copyright 2023--present rgpot developers

/**
 * @brief Mie energy, force and Cauchy stress.
 *
 * The pair term matches LAMMPS pair_style mie/cut in metal units: eV and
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

#include "rgpot/Mie/MiePot.hpp"
#include "rgpot/nlist/ClosedInput.hpp"
#include "rgpot/nlist/NeighbourList.hpp"
#include "rgpot/nlist/PairSum.hpp"
#include "rgpot/stress.hpp"

namespace rgpot {
namespace {

void requireCoeff(double epsilon, double sigma, double n, double m) {
  if (!std::isfinite(epsilon) || !std::isfinite(sigma) || !(sigma > 0.0) ||
      !std::isfinite(n) || !std::isfinite(m) || !(m > 0.0) || !(n > m)) {
    throw std::invalid_argument(
        "MiePot: epsilon must be finite, sigma must be positive, and the "
        "repulsive exponent must exceed the positive attractive exponent");
  }
}

double miePrefactor(double epsilon, double n, double m) {
  const double gap = n - m;
  const double scale = (n / gap) * std::pow(n / m, m / gap);
  const double prefactor = scale * epsilon;
  if (!std::isfinite(prefactor)) {
    throw std::invalid_argument("MiePot: the pair prefactor is not finite");
  }
  return prefactor;
}

// One check for every published value. A value that is not finite throws
// before any caller buffer is written.
bool valuesFinite(const double *values, std::size_t count) {
  for (std::size_t i = 0; i < count; ++i) {
    if (!std::isfinite(values[i])) {
      return false;
    }
  }
  return true;
}

// Same products as publishCauchyStress. A quotient that is not finite stays
// in the scratch tensor so the publish check can see it.
void cauchyFromStrain(const double acc[6], double volume, bool request,
                      double out[9], int &hasStress) {
  std::fill(out, out + 9, 0.0);
  hasStress = 0;
  if (!request || !(volume > 0.0)) {
    return;
  }
  const double s = 1.0 / volume;
  const double xx = acc[0] * s;
  const double yy = acc[1] * s;
  const double zz = acc[2] * s;
  const double yz = acc[3] * s;
  const double xz = acc[4] * s;
  const double xy = acc[5] * s;
  out[0] = xx;
  out[1] = xy;
  out[2] = xz;
  out[3] = xy;
  out[4] = yy;
  out[5] = yz;
  out[6] = xz;
  out[7] = yz;
  out[8] = zz;
  hasStress = 1;
}

void publishFinite(ForceOut *out, const PerAtomOut *atoms, std::size_t nAtoms,
                   double energy, double variance, const double *force,
                   const double *atomEnergy, const double *atomVirial,
                   const double stress[9], int hasStress) {
  const bool energyOn = atomEnergy != nullptr;
  const bool virialOn = atomVirial != nullptr;
  const bool finite = std::isfinite(energy) && std::isfinite(variance) &&
                      valuesFinite(force, 3 * nAtoms) &&
                      (!energyOn || valuesFinite(atomEnergy, nAtoms)) &&
                      (!virialOn || valuesFinite(atomVirial, 6 * nAtoms)) &&
                      valuesFinite(stress, 9);
  if (!finite) {
    throw std::domain_error(
        "MiePot energy, force, per-atom value or stress is not finite");
  }
  std::copy_n(force, 3 * nAtoms, out->F);
  out->energy = energy;
  out->variance = variance;
  if (energyOn) {
    std::copy_n(atomEnergy, nAtoms, atoms->energy);
  }
  if (virialOn) {
    std::copy_n(atomVirial, 6 * nAtoms, atoms->virial);
  }
  std::copy_n(stress, 9, out->stress);
  out->has_stress = hasStress;
}

} // namespace

double MiePot::bareEnergy(const Coeff &c, double r) {
  const double sr = c.sigma / r;
  return c.prefactor * (std::pow(sr, c.n) - std::pow(sr, c.m));
}

MiePot::Coeff MiePot::coefficient(double epsilon, double sigma, double n,
                                  double m, bool shift, double cutoff) {
  requireCoeff(epsilon, sigma, n, m);
  Coeff out;
  out.epsilon = epsilon;
  out.sigma = sigma;
  out.n = n;
  out.m = m;
  out.prefactor = miePrefactor(epsilon, n, m);
  out.present = true;
  if (shift) {
    out.shift = bareEnergy(out, cutoff);
    if (!std::isfinite(out.shift)) {
      throw std::invalid_argument(
          "MiePot: the energy at the cutoff is not finite");
    }
  }
  return out;
}

MiePot::MiePot() : MiePot(MieConfig{}) {}

MiePot::MiePot(const MieConfig &c)
    : Potential(PotType::Mie), m_config{c}, m_cutoff{c.cutoff},
      m_cutoff2{c.cutoff * c.cutoff}, m_uniform{c.pairs.empty()} {
  if (!(c.cutoff > 0.0) || !std::isfinite(c.cutoff)) {
    throw std::invalid_argument("MiePot: cutoff must be positive and finite");
  }
  // Uniform coefficients are checked even when a species table is used.
  const Coeff uniformCoeff =
      coefficient(c.epsilon, c.sigma, c.n, c.m, c.shift, c.cutoff);

  Fnv1a fp;
  fp.u64(kKernelVersion);
  fp.f64(c.cutoff);
  fp.u64(c.shift ? 1 : 0);

  if (m_uniform) {
    m_coeff.push_back(uniformCoeff);
    fp.u64(0);
    fp.f64(c.epsilon);
    fp.f64(c.sigma);
    fp.f64(c.n);
    fp.f64(c.m);
    m_paramsKey = fp.h;
    return;
  }

  struct Key {
    int z1;
    int z2;
    double epsilon;
    double sigma;
    double n;
    double m;
  };
  std::vector<Key> keys;
  keys.reserve(c.pairs.size());
  for (const MieConfig::Pair &p : c.pairs) {
    if (!(p.z1 > 0) || !(p.z2 > 0)) {
      throw std::invalid_argument("MiePot: atomic numbers must be positive");
    }
    requireCoeff(p.epsilon, p.sigma, p.n, p.m);
    Key key{std::min(p.z1, p.z2),
            std::max(p.z1, p.z2),
            p.epsilon,
            p.sigma,
            p.n,
            p.m};
    for (const Key &prev : keys) {
      if (prev.z1 == key.z1 && prev.z2 == key.z2) {
        throw std::invalid_argument(
            "MiePot: pair coefficients are given twice");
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
        coefficient(key.epsilon, key.sigma, key.n, key.m, c.shift, c.cutoff);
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
    fp.f64(key.epsilon);
    fp.f64(key.sigma);
    fp.f64(key.n);
    fp.f64(key.m);
  }
  m_paramsKey = fp.h;
}

int MiePot::typeOf(int z) const {
  const auto it = std::lower_bound(m_z.begin(), m_z.end(), z);
  if (it == m_z.end() || *it != z) {
    return -1;
  }
  return static_cast<int>(std::distance(m_z.begin(), it));
}

// operator() calls forceImpl, and forcePerAtom calls compute, so the three
// entry points share publishFinite.
void MiePot::forceImpl(const ForceInput &in, ForceOut *out) const {
  guardForceCall(in, out, kernelNeedsCell(*this), !m_uniform);
  compute(in, out, nullptr);
}

void MiePot::forcePerAtom(const ForceInput &in, ForceOut *out,
                          const PerAtomOut &atoms) const {
  guardForceCall(in, out, kernelNeedsCell(*this), !m_uniform);
  compute(in, out, &atoms);
}

void MiePot::compute(const ForceInput &given, ForceOut *out,
                     const PerAtomOut *atoms) const {
  const nlist::ClosedInput closed(given, m_cutoff);
  const ForceInput &in = closed.get();
  if (cutoffPastHalfFace(in.box)) {
    computeAllImages(in, out, atoms);
    return;
  }
  const auto nAtoms = static_cast<std::size_t>(in.nAtoms);
  if (nAtoms < 2) {
    std::vector<double> force(3 * nAtoms, 0.0);
    std::vector<double> atomEnergy;
    std::vector<double> atomVirial;
    const double *energyRows = nullptr;
    const double *virialRows = nullptr;
    if (atoms != nullptr) {
      if (atoms->energy != nullptr) {
        atomEnergy.assign(nAtoms, 0.0);
        energyRows = atomEnergy.data();
      }
      if (atoms->virial != nullptr) {
        atomVirial.assign(6 * nAtoms, 0.0);
        virialRows = atomVirial.data();
      }
    }
    const double strain[6] = {};
    double stress[9];
    int hasStress = 0;
    cauchyFromStrain(strain, cellVolume(in.box), in.compute_stress, stress,
                     hasStress);
    publishFinite(out, atoms, nAtoms, 0.0, 0.0, force.data(), energyRows,
                  virialRows, stress, hasStress);
    return;
  }

  std::vector<int> types(nAtoms, 0);
  if (!m_uniform) {
    const std::size_t nTypes = m_z.size();
    std::vector<std::size_t> seen(nTypes, 0);
    for (std::size_t i = 0; i < nAtoms; ++i) {
      const int t = typeOf(in.atmnrs[i]);
      if (t < 0) {
        throw std::invalid_argument(
            "MiePot: no coefficients for atomic number " +
            std::to_string(in.atmnrs[i]));
      }
      types[i] = t;
      seen[static_cast<std::size_t>(t)] += 1;
    }
    for (std::size_t a = 0; a < nTypes; ++a) {
      if (seen[a] == 0) {
        continue;
      }
      for (std::size_t b = a; b < nTypes; ++b) {
        if (seen[b] == 0 || (a == b && seen[a] < 2)) {
          continue;
        }
        if (!m_coeff[a * nTypes + b].present) {
          throw std::invalid_argument(
              "MiePot: no coefficients for atomic numbers " +
              std::to_string(m_z[a]) + " and " + std::to_string(m_z[b]));
        }
      }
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
          "MiePot: no coefficients for atomic numbers " +
          std::to_string(in.atmnrs[i]) + " and " +
          std::to_string(in.atmnrs[j]));
    }
    const double r = std::sqrt(r2);
    const double sr = c.sigma / r;
    const double rep = std::pow(sr, c.n);
    const double att = std::pow(sr, c.m);
    energy_pair = c.prefactor * (rep - att) - c.shift;
    fscale = c.prefactor * (c.n * rep - c.m * att) / r2;
  };

  // Sum the energy, the forces, the per-atom rows and the stress into
  // scratch. publishFinite checks those values and the variance, then copies
  // them to the caller. A value that is not finite throws, and the caller
  // buffers stay as they were. Coincident atoms make the energy NaN. At a
  // finite separation the energy can stay finite while the force, a per-atom
  // virial or the stress overflows.
  std::vector<double> scratch(3 * nAtoms, 0.0);
  std::vector<double> atomEnergy;
  std::vector<double> atomVirial;
  PerAtomOut atomScratch;
  const PerAtomOut *tally = nullptr;
  if (atoms != nullptr) {
    if (atoms->energy != nullptr) {
      atomEnergy.assign(nAtoms, 0.0);
      atomScratch.energy = atomEnergy.data();
    }
    if (atoms->virial != nullptr) {
      atomVirial.assign(6 * nAtoms, 0.0);
      atomScratch.virial = atomVirial.data();
    }
    tally = &atomScratch;
  }
  double strain[6] = {};
  double *strainPtr = in.compute_stress ? strain : nullptr;
  double energy = 0.0;
  nlist::sumPairs(neighbours_, nAtoms, kNoTeam,
                  TeamFrom{kNoTeam, kNoTeam, kNoTeam}, cutoff2,
                  nlist::Overlap::Poison, term, scratch.data(), energy,
                  strainPtr, tally);
  double stress[9];
  int hasStress = 0;
  cauchyFromStrain(strain, cellVolume(in.box), in.compute_stress, stress,
                   hasStress);
  publishFinite(out, atoms, nAtoms, energy, 0.0, scratch.data(),
                atomScratch.energy, atomScratch.virial, stress, hasStress);
}

} // namespace rgpot
