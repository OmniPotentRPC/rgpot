// MIT License
// Copyright 2023--present rgpot developers

/**
 * @brief Buckingham images past half a face spacing.
 *
 * Compiled apart from BuckinghamPot::compute. That stored pair walk is the
 * wide cell kernel. Inlining this walk into it changes the code the wide
 * cell runs. The image enumeration is nlist::visitInclusiveHalfImages.
 */

#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <rgsafemath_exp.h>

#include "rgpot/Buckingham/BuckinghamPot.hpp"
#include "rgpot/nlist/MultiImage.hpp"
#include "rgpot/nlist/NeighbourList.hpp"
#include "rgpot/stress.hpp"

#if defined(__GNUC__) || defined(__clang__)
#define RGPOT_BUCK_IMAGES __attribute__((noinline))
#elif defined(_MSC_VER)
#define RGPOT_BUCK_IMAGES __declspec(noinline)
#else
#define RGPOT_BUCK_IMAGES
#endif

namespace rgpot {

bool BuckinghamPot::cutoffPastHalfFace(const double *box) const noexcept {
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

RGPOT_BUCK_IMAGES
void BuckinghamPot::computeAllImages(const ForceInput &in, ForceOut *out,
                                     const PerAtomOut *atoms) const {
  const auto nAtoms = static_cast<std::size_t>(in.nAtoms);
  double *F = out->F;
  StressAccumulator stress(in, out);
  out->energy = 0.0;
  std::fill(F, F + 3 * nAtoms, 0.0);
  if (nAtoms < 1) {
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

  const Coeff *coeffs = m_coeff.data();
  const int *type = types.data();
  const bool uniform = m_uniform;
  const std::size_t nTypes = m_z.size();
  constexpr const char *kCoincident =
      "BuckinghamPot force is undefined for coincident atoms";
  double energy = 0.0;
  nlist::visitInclusiveHalfImages(
      in.pos, nAtoms, in.box, m_cutoff, "BuckinghamPot", kCoincident,
      [&](std::int32_t i, std::int32_t j, double dx, double dy, double dz,
          double r2) {
        const Coeff &c =
            uniform ? coeffs[0]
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
        const double inv_r2 = 1.0 / r2;
        const double inv_r6 = inv_r2 * inv_r2 * inv_r2;
        double pair_e = c.A * rexp - c.shift;
        double fscale = (c.A / c.rho) * rexp / r;
        if (c.C != 0.0) {
          pair_e -= c.C * inv_r6;
          const double attraction = 6.0 * c.C * inv_r6 * inv_r2;
          fscale -= attraction;
        }
        energy += pair_e;
        const double fx = fscale * dx;
        const double fy = fscale * dy;
        const double fz = fscale * dz;
        const auto ui = static_cast<std::size_t>(i);
        const auto uj = static_cast<std::size_t>(j);
        F[3 * ui] += fx;
        F[3 * ui + 1] += fy;
        F[3 * ui + 2] += fz;
        F[3 * uj] -= fx;
        F[3 * uj + 1] -= fy;
        F[3 * uj + 2] -= fz;
        stress.pair(fscale, dx, dy, dz);
        if (atoms != nullptr) {
          tallyPair(*atoms, ui, uj, pair_e, fscale, dx, dy, dz);
        }
      });
  bool finite = std::isfinite(energy);
  for (std::size_t k = 0; finite && k < 3 * nAtoms; ++k) {
    finite = std::isfinite(F[k]);
  }
  if (!finite) {
    throw std::domain_error(kCoincident);
  }
  out->energy = energy;
  stress.publish(in.box);
}

} // namespace rgpot
