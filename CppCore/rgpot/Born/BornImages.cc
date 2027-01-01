// MIT License
// Copyright 2023--present rgpot developers

/**
 * @brief Born-Mayer-Huggins images past half a face spacing.
 *
 * Compiled apart from BornPot::compute. That stored pair walk is the wide
 * cell kernel. Inlining this walk into it changes the code the wide cell
 * runs. The image enumeration is nlist::visitInclusiveHalfImages.
 */

#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <rgsafemath_exp.h>

#include "rgpot/Born/BornPot.hpp"
#include "rgpot/nlist/MultiImage.hpp"
#include "rgpot/nlist/NeighbourList.hpp"
#include "rgpot/stress.hpp"

#if defined(__GNUC__) || defined(__clang__)
#define RGPOT_BORN_IMAGES __attribute__((noinline))
#elif defined(_MSC_VER)
#define RGPOT_BORN_IMAGES __declspec(noinline)
#else
#define RGPOT_BORN_IMAGES
#endif

namespace rgpot {
namespace {

struct Deriv {
  double energy = 0.0;
  double dEdr = 0.0;
};

// Same unshifted pair as the wide-cell walk. A zero prefactor stays zero.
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

bool BornPot::cutoffPastHalfFace(const double *box) const noexcept {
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

RGPOT_BORN_IMAGES
void BornPot::computeAllImages(const ForceInput &in, ForceOut *out,
                               const PerAtomOut *atoms) const {
  const auto nAtoms = static_cast<std::size_t>(in.nAtoms);
  double *F = out->F;
  StressAccumulator stress(in, out);
  out->energy = 0.0;
  out->variance = 0.0;
  std::fill(F, F + 3 * nAtoms, 0.0);
  if (nAtoms < 1) {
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
  double *strain = stress.data();
  double energy = 0.0;
  constexpr const char *kUndefined =
      "BornPot energy, force or stress is not finite";
  nlist::visitInclusiveHalfImages(
      in.pos, nAtoms, in.box, m_cutoff, "BornPot",
      "BornPot force is undefined for coincident atoms",
      [&](std::int32_t i, std::int32_t j, double dx, double dy, double dz,
          double r2) {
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
    throw std::domain_error(kUndefined);
  }
  out->energy = energy;
  stress.publish(in.box);
}

} // namespace rgpot
