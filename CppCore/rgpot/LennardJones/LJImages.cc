// MIT License
// Copyright 2023--present rgpot developers

/**
 * @brief Lennard-Jones images past half a face spacing.
 *
 * Compiled apart from LJPot::compute. That stored pair walk is the wide
 * cell kernel. Inlining this walk into it changes the code the wide cell
 * runs. The image enumeration is nlist::visitInclusiveHalfImages.
 */

#include <algorithm>
#include <cmath>
#include <limits>
#include <utility>

#include "rgpot/Dual.hpp"
#include "rgpot/LennardJones/LJPair.hpp"
#include "rgpot/LennardJones/LJPairEnergy.hpp"
#include "rgpot/LennardJones/LJPot.hpp"
#include "rgpot/PairHessian.hpp"
#include "rgpot/nlist/MultiImage.hpp"
#include "rgpot/nlist/detail/OrthorhombicCell.hpp"
#include "rgpot/stress.hpp"

#if defined(__GNUC__) || defined(__clang__)
#define RGPOT_LJ_IMAGES __attribute__((noinline))
#elif defined(_MSC_VER)
#define RGPOT_LJ_IMAGES __declspec(noinline)
#else
#define RGPOT_LJ_IMAGES
#endif

namespace rgpot {
namespace {

struct LjRadial {
  double d1;
  double d2;
};

LjRadial ljRadial(double r2, double r, double inv_r, double psi2, double fourU0,
                  const QuinticSwitch *sw) noexcept {
  const double sr2 = psi2 / r2;
  const double a = sr2 * sr2 * sr2;
  double d1 = fourU0 * inv_r * (6.0 * a - 12.0 * a * a);
  double d2 = fourU0 * inv_r * inv_r * (156.0 * a * a - 42.0 * a);
  if (sw != nullptr) {
    const double bare = fourU0 * a * (a - 1.0);
    const auto s = (*sw)(r);
    const double s2 = sw->d2sdr2(r);
    d2 = d2 * s.s + 2.0 * d1 * s.dsdr + bare * s2;
    d1 = d1 * s.s + bare * s.dsdr;
  }
  return {d1, d2};
}

pair_hessian::Block ljDualBlock(double r2, double dx, double dy, double dz,
                                const simd::LjParams &params) {
  const ad::Dual2 g = lj::pairEnergy(ad::seed2(r2), params);
  return pair_hessian::squared(g.v.d, g.d.d, dx, dy, dz);
}

// Same bound as the external skew gate: 32 * eps on the determinant
// after each row is scaled to unit length.
constexpr double kSkewNormalizedBound =
    32.0 * std::numeric_limits<double>::epsilon();

double skewRowNormalizedDet(const double box[9]) noexcept {
  double rows[9];
  for (int row = 0; row < 3; ++row) {
    const int b = 3 * row;
    const double maxabs =
        std::max(std::abs(box[b]),
                 std::max(std::abs(box[b + 1]), std::abs(box[b + 2])));
    if (!(maxabs > 0.0) || !std::isfinite(maxabs)) {
      return std::numeric_limits<double>::quiet_NaN();
    }
    const double x = box[b] / maxabs;
    const double y = box[b + 1] / maxabs;
    const double z = box[b + 2] / maxabs;
    const double norm = std::hypot(x, y, z);
    if (!(norm > 0.0) || !std::isfinite(norm)) {
      return std::numeric_limits<double>::quiet_NaN();
    }
    rows[b] = x / norm;
    rows[b + 1] = y / norm;
    rows[b + 2] = z / norm;
  }
  return rows[0] * (rows[4] * rows[8] - rows[5] * rows[7]) -
         rows[1] * (rows[3] * rows[8] - rows[5] * rows[6]) +
         rows[2] * (rows[3] * rows[7] - rows[4] * rows[6]);
}

/// True when `reject_singular_skew_cell` would throw, ignoring its
/// atom-count return. An orthorhombic cell is not rejected here.
bool skewGateWouldReject(const double *box) noexcept {
  for (int i = 0; i < 9; ++i) {
    if (!std::isfinite(box[i])) {
      return true;
    }
  }
  if (nlist::detail::orthorhombicCell(box)) {
    return false;
  }
  for (int row = 0; row < 3; ++row) {
    const int b = 3 * row;
    if (std::hypot(box[b], box[b + 1], box[b + 2]) == 0.0) {
      return true;
    }
  }
  double norm = 0.0;
  for (int row = 0; row < 3; ++row) {
    const int b = 3 * row;
    const double sum =
        (std::abs(box[b]) + std::abs(box[b + 1])) + std::abs(box[b + 2]);
    if (sum > norm) {
      norm = sum;
    }
  }
  if (!std::isfinite(norm)) {
    return true;
  }
  const double scaled = skewRowNormalizedDet(box);
  return std::isfinite(scaled) && std::abs(scaled) <= kSkewNormalizedBound;
}

/// True when one atom has no lattice to sum. An image cap is not this
/// case: the walk still raises that `invalid_argument`.
bool oneAtomCellHasNoImages(const double *box) noexcept {
  if (box == nullptr) {
    return true;
  }
  const double columns[9] = {box[0], box[1], box[2], box[3], box[4],
                             box[5], box[6], box[7], box[8]};
  double inverse[9];
  if (!nlist::detail::invertColumns(columns, inverse)) {
    return true;
  }
  (void)inverse;
  for (int axis = 0; axis < 3; ++axis) {
    const double spacing = nlist::faceSpacing(box, axis);
    if (!(spacing > 0.0) || !std::isfinite(spacing)) {
      return true;
    }
  }
  return skewGateWouldReject(box);
}

/// Every image with `0 < r2 <= cutoff^2`. A distinct pair at `r2 == 0`
/// throws `coincident`. An atom's own zero shift is skipped. The half list
/// keeps one of each self-image pair `±S`.
template <typename Fn>
void visitLjImages(const double *pos, std::size_t n, const double *box,
                   double cutoff, const char *coincident, Fn &&fn) {
  nlist::visitInclusiveHalfImages(pos, n, box, cutoff, "LJPot", coincident,
                                  std::forward<Fn>(fn));
}

} // namespace

bool LJPot::cutoffPastHalfFace(const double *box) const noexcept {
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

RGPOT_LJ_IMAGES
void LJPot::computeAllImages(const ForceInput &in, ForceOut *out,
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
  noteNeighbours(in);
  if (N < 1 || !(cuttOffR > 0.0)) {
    stress.publish(in.box);
    return;
  }
  // One atom returns zero when the columns do not invert, a face
  // spacing is not positive and finite, or the skew gate would reject
  // the cell. A cap on the extent or the count is not that case.
  // The walk then raises the same invalid_argument it raises for a pair.
  if (N == 1 && oneAtomCellHasNoImages(in.box)) {
    stress.publish(in.box);
    return;
  }
  const simd::LjParams params =
      makeLjParams(u0, psi, cuttOffU, m_config.switch_width, m_switch);
  constexpr const char *kCoincident =
      "LJPot force is undefined for coincident atoms";
  visitLjImages(in.pos, static_cast<std::size_t>(N), in.box, cuttOffR,
                kCoincident,
                [&](std::int32_t i, std::int32_t j, double dx, double dy,
                    double dz, double r2) {
                  double pair_e = 0.0;
                  double fscale = 0.0;
                  evalLjPair(r2, params, pair_e, fscale);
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
  if (std::isnan(*U)) {
    throw std::domain_error(kCoincident);
  }
  stress.publish(in.box);
}

RGPOT_LJ_IMAGES
void LJPot::hessianVectorAllImages(const ForceInput &in, const double *v,
                                   double *hv) const {
  std::fill_n(hv, 3 * in.nAtoms, 0.0);
  if (in.nAtoms < 2 || !(cuttOffR > 0.0)) {
    return;
  }
  noteNeighbours(in);
  const double psi2 = psi * psi;
  const double fourU0 = 4.0 * u0;
  const QuinticSwitch *sw = m_config.switch_width != 0.0 ? &m_switch : nullptr;
  visitLjImages(
      in.pos, in.nAtoms, in.box, cuttOffR,
      "LJPot Hessian-vector product is undefined for coincident atoms",
      [&](std::int32_t i, std::int32_t j, double dx, double dy, double dz,
          double r2) {
        if (!(i < j)) {
          return;
        }
        const double r = std::sqrt(r2);
        const double inv_r = 1.0 / r;
        const auto [d1, d2] = ljRadial(r2, r, inv_r, psi2, fourU0, sw);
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

RGPOT_LJ_IMAGES
void LJPot::hessianAllImages(const ForceInput &in, double *h) const {
  const std::size_t dim = 3 * in.nAtoms;
  std::fill_n(h, dim * dim, 0.0);
  if (in.nAtoms < 2 || !(cuttOffR > 0.0)) {
    return;
  }
  noteNeighbours(in);
  const double psi2 = psi * psi;
  const double fourU0 = 4.0 * u0;
  const QuinticSwitch *sw = m_config.switch_width != 0.0 ? &m_switch : nullptr;
  visitLjImages(
      in.pos, in.nAtoms, in.box, cuttOffR,
      "LJPot Hessian is undefined for coincident atoms",
      [&](std::int32_t i, std::int32_t j, double dx, double dy, double dz,
          double r2) {
        if (!(i < j)) {
          return;
        }
        const double r = std::sqrt(r2);
        const double inv_r = 1.0 / r;
        const auto [d1, d2] = ljRadial(r2, r, inv_r, psi2, fourU0, sw);
        pair_hessian::scatter(pair_hessian::radial(d1, d2, dx, dy, dz, inv_r),
                              static_cast<std::size_t>(i),
                              static_cast<std::size_t>(j), dim, h);
      });
}

RGPOT_LJ_IMAGES
void LJPot::hessianAdAllImages(const ForceInput &in, double *h) const {
  const std::size_t dim = 3 * in.nAtoms;
  std::fill_n(h, dim * dim, 0.0);
  if (in.nAtoms < 2 || !(cuttOffR > 0.0)) {
    return;
  }
  noteNeighbours(in);
  const simd::LjParams params =
      makeLjParams(u0, psi, cuttOffU, m_config.switch_width, m_switch);
  visitLjImages(in.pos, in.nAtoms, in.box, cuttOffR,
                "LJPot Hessian is undefined for coincident atoms",
                [&](std::int32_t i, std::int32_t j, double dx, double dy,
                    double dz, double r2) {
                  if (!(i < j)) {
                    return;
                  }
                  pair_hessian::scatter(ljDualBlock(r2, dx, dy, dz, params),
                                        static_cast<std::size_t>(i),
                                        static_cast<std::size_t>(j), dim, h);
                });
}

RGPOT_LJ_IMAGES
void LJPot::hessianVectorAdAllImages(const ForceInput &in, const double *v,
                                     double *hv) const {
  std::fill_n(hv, 3 * in.nAtoms, 0.0);
  if (in.nAtoms < 2 || !(cuttOffR > 0.0)) {
    return;
  }
  noteNeighbours(in);
  const simd::LjParams params =
      makeLjParams(u0, psi, cuttOffU, m_config.switch_width, m_switch);
  visitLjImages(
      in.pos, in.nAtoms, in.box, cuttOffR,
      "LJPot Hessian-vector product is undefined for coincident atoms",
      [&](std::int32_t i, std::int32_t j, double dx, double dy, double dz,
          double r2) {
        if (!(i < j)) {
          return;
        }
        pair_hessian::apply(ljDualBlock(r2, dx, dy, dz, params),
                            static_cast<std::size_t>(i),
                            static_cast<std::size_t>(j), v, hv);
      });
}

} // namespace rgpot
