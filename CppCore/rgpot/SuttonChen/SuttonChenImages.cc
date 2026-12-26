// MIT License
// Copyright 2023--present rgpot developers

/**
 * @brief Sutton-Chen images past half a face spacing.
 *
 * Compiled apart from SuttonChenPot::compute, so the stored pair kernel of
 * the large cell does not take this walk in.
 */

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>

#include "rgpot/SuttonChen/SuttonChenPot.hpp"
#include "rgpot/SuttonChen/detail/SuttonChenTerms.hpp"
#include "rgpot/nlist/MultiImage.hpp"
#include "rgpot/stress.hpp"

#if defined(__GNUC__) || defined(__clang__)
#define RGPOT_SC_IMAGES __attribute__((noinline))
#elif defined(_MSC_VER)
#define RGPOT_SC_IMAGES __declspec(noinline)
#else
#define RGPOT_SC_IMAGES
#endif

namespace rgpot {

RGPOT_SC_IMAGES
void SuttonChenPot::computeAllImages(const ForceInput &in, ForceOut *out,
                                     const PerAtomOut *atoms) const {
  // No list serves this cell, so listReused() is false.
  neighbours_ = nlist::Neighbours{};
  const SuttonChenConfig &cfg = m_config;
  const std::size_t n = in.nAtoms;
  double *F = out->F;
  std::fill_n(F, 3 * n, 0.0);
  StressAccumulator stress(in, out, cfg.stress);
  const double a2 = cfg.a * cfg.a;
  const auto visit = [&](auto &&pair) {
    nlist::visitInclusiveHalfImages(in.pos, n, in.box, cfg.cutoff,
                                    "Sutton-Chen",
                                    "Sutton-Chen: the force is undefined for coincident atoms",
                                    pair);
  };

  // The walk meets one of the two opposite images an atom has of itself. Both
  // add to the density of that atom, and with i == j both sums below do.
  rho_.assign(n, 0.0);
  double *rho = rho_.data();
  visit([&](std::int32_t i, std::int32_t j, double, double, double, double r2) {
    const double phi = detail::pow_ar(a2 / r2, cfg.m);
    rho[i] += phi;
    rho[j] += phi;
  });

  double energy = 0.0;
  weight_.assign(n, 0.0);
  double *weight = weight_.data();
  const double ec = cfg.epsilon * cfg.c;
  for (std::size_t i = 0; i < n; ++i) {
    if (!(rho[i] > 0.0)) {
      continue;
    }
    const double root = std::sqrt(rho[i]);
    energy -= ec * root;
    weight[i] = ec / (2.0 * root);
    if (atoms != nullptr && atoms->energy != nullptr) {
      atoms->energy[i] -= ec * root;
    }
  }

  visit([&](std::int32_t i, std::int32_t j, double dx, double dy, double dz,
            double r2) {
    const double inv_r2 = 1.0 / r2;
    const double ar2 = a2 * inv_r2;
    const double rep = cfg.epsilon * detail::pow_ar(ar2, cfg.n);
    const double phi = detail::pow_ar(ar2, cfg.m);
    const double fscale =
        (cfg.n * rep - cfg.m * phi * (weight[i] + weight[j])) * inv_r2;
    const auto ui = static_cast<std::size_t>(i);
    const auto uj = static_cast<std::size_t>(j);
    energy += rep;
    F[3 * ui] += fscale * dx;
    F[3 * ui + 1] += fscale * dy;
    F[3 * ui + 2] += fscale * dz;
    F[3 * uj] -= fscale * dx;
    F[3 * uj + 1] -= fscale * dy;
    F[3 * uj + 2] -= fscale * dz;
    stress.pair(fscale, dx, dy, dz);
    if (atoms != nullptr) {
      tallyPair(*atoms, ui, uj, rep, fscale, dx, dy, dz);
    }
  });

  out->energy = energy;
  out->variance = 0.0;
  stress.publish(in.box);
}

} // namespace rgpot
