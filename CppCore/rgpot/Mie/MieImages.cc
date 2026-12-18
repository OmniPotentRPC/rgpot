// MIT License
// Copyright 2023--present rgpot developers

/**
 * @brief Mie images past half a face spacing.
 *
 * Compiled apart from MiePot::compute. That stored pair walk is the wide
 * cell kernel. Inlining this walk into it changes the code the wide cell
 * runs. The image enumeration is nlist::visitInclusiveHalfImages.
 * Results stay in scratch until every value is finite, as the wide path
 * does, so a rejected call leaves the caller buffers unchanged.
 */

#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "rgpot/Mie/MiePot.hpp"
#include "rgpot/nlist/MultiImage.hpp"
#include "rgpot/nlist/NeighbourList.hpp"
#include "rgpot/stress.hpp"

#if defined(__GNUC__) || defined(__clang__)
#define RGPOT_MIE_IMAGES __attribute__((noinline))
#elif defined(_MSC_VER)
#define RGPOT_MIE_IMAGES __declspec(noinline)
#else
#define RGPOT_MIE_IMAGES
#endif

namespace rgpot {
namespace {

bool valuesFinite(const double *values, std::size_t count) {
  for (std::size_t i = 0; i < count; ++i) {
    if (!std::isfinite(values[i])) {
      return false;
    }
  }
  return true;
}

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

bool MiePot::cutoffPastHalfFace(const double *box) const noexcept {
  if (box == nullptr || !(m_cutoff > 0.0) || !std::isfinite(m_cutoff)) {
    return false;
  }
  for (int axis = 0; axis < 3; ++axis) {
    const double spacing = nlist::faceSpacing(box, axis);
    if (spacing > 0.0 && 2.0 * m_cutoff > spacing) {
      return true;
    }
  }
  return false;
}

RGPOT_MIE_IMAGES
void MiePot::computeAllImages(const ForceInput &in, ForceOut *out,
                              const PerAtomOut *atoms) const {
  const auto nAtoms = static_cast<std::size_t>(in.nAtoms);
  std::vector<int> types(nAtoms, 0);
  if (nAtoms >= 2 && !m_uniform) {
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
  } else if (nAtoms == 1 && !m_uniform) {
    const int t = typeOf(in.atmnrs[0]);
    if (t < 0) {
      throw std::invalid_argument("MiePot: no coefficients for atomic number " +
                                  std::to_string(in.atmnrs[0]));
    }
    types[0] = t;
  }

  if (nAtoms >= 2) {
    nlist::Mode mode = mode_;
    // The image sum does not read the stored pairs. Past this count the
    // quadratic list dominates, so Auto streams.
    if (mode == nlist::Mode::Auto && nAtoms >= 4096) {
      mode = nlist::Mode::Stream;
    } else if (mode == nlist::Mode::Auto && nAtoms < 2000000) {
      mode = nlist::Mode::Stored;
    }
    const double skin = mode == nlist::Mode::Stream ? 0.0 : m_cutoff / 5.0;
    const std::array<bool, 3> periodic{{true, true, true}};
    nlist::updateCells(neighbours_, in.pos, nAtoms, in.box, m_cutoff, skin,
                       nlist::Image::Round, mode, periodic);
  }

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
  const Coeff *coeffs = m_coeff.data();
  const int *type = types.data();
  const bool uniform = m_uniform;
  const std::size_t nTypes = m_z.size();
  double energy = 0.0;
  if (nAtoms >= 1) {
    constexpr const char *kUndefined =
        "MiePot energy, force, per-atom value or stress is not finite";
    nlist::visitInclusiveHalfImages(
        in.pos, nAtoms, in.box, m_cutoff, "MiePot", kUndefined,
        [&](std::int32_t i, std::int32_t j, double dx, double dy, double dz,
            double r2) {
          const Coeff &c =
              uniform ? coeffs[0]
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
          const double pair_e = c.prefactor * (rep - att) - c.shift;
          const double fscale = c.prefactor * (c.n * rep - c.m * att) / r2;
          energy += pair_e;
          const double fx = fscale * dx;
          const double fy = fscale * dy;
          const double fz = fscale * dz;
          const auto ui = static_cast<std::size_t>(i);
          const auto uj = static_cast<std::size_t>(j);
          scratch[3 * ui] += fx;
          scratch[3 * ui + 1] += fy;
          scratch[3 * ui + 2] += fz;
          scratch[3 * uj] -= fx;
          scratch[3 * uj + 1] -= fy;
          scratch[3 * uj + 2] -= fz;
          if (strainPtr != nullptr) {
            accumulatePairStrain(strainPtr, fscale, dx, dy, dz);
          }
          if (tally != nullptr) {
            tallyPair(*tally, ui, uj, pair_e, fscale, dx, dy, dz);
          }
        });
  }
  double stress[9];
  int hasStress = 0;
  cauchyFromStrain(strain, cellVolume(in.box), in.compute_stress, stress,
                   hasStress);
  publishFinite(out, atoms, nAtoms, energy, 0.0, scratch.data(),
                atomScratch.energy, atomScratch.virial, stress, hasStress);
}

} // namespace rgpot
