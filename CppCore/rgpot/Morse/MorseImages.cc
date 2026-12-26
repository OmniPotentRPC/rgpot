// MIT License
// Copyright 2023--present rgpot developers

/**
 * @brief Morse images past half a face spacing.
 *
 * Compiled apart from MorsePot::compute. That stored pair walk is the wide
 * cell kernel. Inlining this walk into it changes the code the wide cell
 * runs. The image enumeration is nlist::visitInclusiveHalfImages.
 */

#include <algorithm>
#include <cmath>
#include <utility>

#include "rgpot/Morse/MorsePot.hpp"
#include "rgpot/PairHessian.hpp"
#include "rgpot/nlist/MultiImage.hpp"
#include "rgpot/simd/exp.hpp"
#include "rgpot/stress.hpp"

#if defined(__GNUC__) || defined(__clang__)
#define RGPOT_MORSE_IMAGES __attribute__((noinline))
#elif defined(_MSC_VER)
#define RGPOT_MORSE_IMAGES __declspec(noinline)
#else
#define RGPOT_MORSE_IMAGES
#endif

namespace rgpot {
namespace {

struct MorseImageRadial {
  double d1;
  double d2;
};

/// Radial derivatives of the shifted pair term, or of the switched one when
/// @a sw is set. Same expressions as the wide-cell Hessian.
MorseImageRadial morseImageRadial(double r, double De, double a, double re,
                                  const QuinticSwitch *sw) noexcept {
  const double twoDeA = 2.0 * De * a;
  const double e = simd::exp_fixed(-a * (r - re));
  double d1 = twoDeA * e * (1.0 - e);
  double d2 = twoDeA * a * e * (2.0 * e - 1.0);
  if (sw != nullptr) {
    const double bare = De * (1.0 - e) * (1.0 - e) - De;
    const auto s = (*sw)(r);
    const double s2 = sw->d2sdr2(r);
    d2 = d2 * s.s + 2.0 * d1 * s.dsdr + bare * s2;
    d1 = d1 * s.s + bare * s.dsdr;
  }
  return {d1, d2};
}

template <typename Fn>
void visitMorseImages(const double *pos, std::size_t n, const double *box,
                      double cutoff, Fn &&fn) {
  // A zero separation has no direction. The wide kernel skips it, and so
  // does this walk: coincident is null.
  nlist::visitInclusiveHalfImages(pos, n, box, cutoff, "MorsePot", nullptr,
                                  std::forward<Fn>(fn));
}

} // namespace

bool MorsePot::cutoffPastHalfFace(const double *box) const noexcept {
  if (box == nullptr || !(cuttOffR > 0.0) || !std::isfinite(cuttOffR)) {
    return false;
  }
  for (int axis = 0; axis < 3; ++axis) {
    const double spacing = nlist::faceSpacing(box, axis);
    if (spacing > 0.0 && 2.0 * cuttOffR > spacing) {
      return true;
    }
  }
  return false;
}

RGPOT_MORSE_IMAGES
void MorsePot::computeAllImages(const ForceInput &in, ForceOut *out,
                                const PerAtomOut *atoms) const {
  const long N = static_cast<long>(in.nAtoms);
  double *F = out->F;
  double *U = &out->energy;
  StressAccumulator stress(in, out);
  *U = 0;
  for (long i = 0; i < N; i++) {
    F[3 * i] = 0;
    F[3 * i + 1] = 0;
    F[3 * i + 2] = 0;
  }
  if (N >= 2 && cuttOffR > 0.0) {
    updateNeighbours(in);
  }
  if (N < 1 || !(cuttOffR > 0.0)) {
    stress.publish(in.box);
    releaseRetainedWorkspace();
    return;
  }
  const double twoDeA = 2.0 * De * a;
  const bool switched = m_config.switch_width != 0.0;
  visitMorseImages(
      in.pos, static_cast<std::size_t>(N), in.box, cuttOffR,
      [&](std::int32_t i, std::int32_t j, double dx, double dy, double dz,
          double r2) {
        const double r = std::sqrt(r2);
        const double d = 1.0 - simd::detail::exp_fixed_lane(-a * (r - re));
        const double bare = De * d * d - De;
        double pair_e = 0.0;
        double fscale = 0.0;
        if (switched) {
          const auto s = m_switch(r);
          pair_e = bare * s.s;
          fscale = (twoDeA * d * (d - 1.0) * s.s - bare * s.dsdr) / r;
        } else {
          pair_e = bare - energyCutoff;
          fscale = twoDeA * d * (d - 1.0) / r;
        }
        *U += pair_e;
        const auto ui = static_cast<std::size_t>(i);
        const auto uj = static_cast<std::size_t>(j);
        F[3 * ui] += fscale * dx;
        F[3 * ui + 1] += fscale * dy;
        F[3 * ui + 2] += fscale * dz;
        F[3 * uj] -= fscale * dx;
        F[3 * uj + 1] -= fscale * dy;
        F[3 * uj + 2] -= fscale * dz;
        stress.pair(fscale, dx, dy, dz);
        if (atoms != nullptr) {
          tallyPair(*atoms, ui, uj, pair_e, fscale, dx, dy, dz);
        }
      });
  stress.publish(in.box);
  releaseRetainedWorkspace();
}

RGPOT_MORSE_IMAGES
void MorsePot::hessianVectorAllImages(const ForceInput &in, const double *v,
                                      double *hv) const {
  std::fill_n(hv, 3 * in.nAtoms, 0.0);
  if (in.nAtoms < 2 || !(cuttOffR > 0.0)) {
    return;
  }
  updateNeighbours(in);
  const QuinticSwitch *sw = m_config.switch_width != 0.0 ? &m_switch : nullptr;
  visitMorseImages(
      in.pos, in.nAtoms, in.box, cuttOffR,
      [&](std::int32_t i, std::int32_t j, double dx, double dy, double dz,
          double r2) {
        if (!(i < j)) {
          return;
        }
        const double r = std::sqrt(r2);
        const auto [d1, d2] = morseImageRadial(r, De, a, re, sw);
        const double inv_r = 1.0 / r;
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
      });
}

RGPOT_MORSE_IMAGES
void MorsePot::hessianAllImages(const ForceInput &in, double *h) const {
  const std::size_t dim = 3 * in.nAtoms;
  std::fill_n(h, dim * dim, 0.0);
  if (in.nAtoms < 2 || !(cuttOffR > 0.0)) {
    return;
  }
  updateNeighbours(in);
  const QuinticSwitch *sw = m_config.switch_width != 0.0 ? &m_switch : nullptr;
  visitMorseImages(
      in.pos, in.nAtoms, in.box, cuttOffR,
      [&](std::int32_t i, std::int32_t j, double dx, double dy, double dz,
          double r2) {
        if (!(i < j)) {
          return;
        }
        const double r = std::sqrt(r2);
        const auto [d1, d2] = morseImageRadial(r, De, a, re, sw);
        pair_hessian::scatter(pair_hessian::radial(d1, d2, dx, dy, dz, 1.0 / r),
                              static_cast<std::size_t>(i),
                              static_cast<std::size_t>(j), dim, h);
      });
}

} // namespace rgpot
