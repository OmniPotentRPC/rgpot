// MIT License
// Copyright 2023--present rgpot developers
//
// Periodic Lennard-Jones when a face is narrower than twice the cutoff.
// The reference is a hand-written 12-6, not LJPot and not the image walk:
// every lattice shift whose distance is inside the cutoff, with a self
// image counted once for the pair of opposite shifts.

#include <array>
#include <bit>
#include <cmath>
#include <stdexcept>
#include <string>
#include <vector>

#include <catch2/catch_all.hpp>

#include "DenseHessianOracle.hpp"
#include "rgpot/LennardJones/LJPot.hpp"
#include "rgpot/PerAtom.hpp"
#include "rgpot/nlist/MultiImage.hpp"
#include "rgpot/nlist/detail/SkewCell.hpp"

using Catch::Matchers::WithinAbs;

namespace {

struct Term {
  double u0 = 1.0;
  double psi = 1.0;
  double cutoff = 5.0;
  double width = 0.0;
};

double bare(double r, const Term &t) {
  const double a = std::pow(t.psi / r, 6.0);
  return 4.0 * t.u0 * a * (a - 1.0);
}

void quintic(double r, const Term &t, double &s, double &dsdr) {
  s = 1.0;
  dsdr = 0.0;
  if (!(t.width > 0.0)) {
    return;
  }
  const double inv = 1.0 / t.width;
  const double raw = (r - (t.cutoff - t.width)) * inv;
  const double clamped = raw < 0.0 ? 0.0 : (raw > 1.0 ? 1.0 : raw);
  const double t2 = clamped * clamped;
  const double t3 = t2 * clamped;
  // S(t) = 1 - 10 t^3 + 15 t^4 - 6 t^5.
  s = 1.0 - 10.0 * t3 + 15.0 * t3 * clamped - 6.0 * t3 * t2;
  const double one_minus = 1.0 - clamped;
  dsdr = -30.0 * t2 * one_minus * one_minus * inv;
}

void pairTerm(double r, double r2, const Term &t, double &energy,
              double &fscale) {
  const double a = std::pow(t.psi / r, 6.0);
  const double v = 4.0 * t.u0 * a * (a - 1.0);
  const double f_un = 24.0 * t.u0 * a * (2.0 * a - 1.0) / r2;
  if (!(t.width > 0.0)) {
    energy = v - bare(t.cutoff, t);
    fscale = f_un;
    return;
  }
  double s = 0.0;
  double dsdr = 0.0;
  quintic(r, t, s, dsdr);
  energy = v * s;
  fscale = f_un * s - (v * dsdr) / r;
}

struct Shell {
  double energy = 0.0;
  std::vector<double> force;
  double strain[6] = {};
};

Shell sumImages(const std::vector<double> &pos, const double box[9],
                const Term &t) {
  const std::size_t n = pos.size() / 3;
  Shell shell;
  shell.force.assign(pos.size(), 0.0);
  const double cut2 = t.cutoff * t.cutoff;
  constexpr int kExtent = 8;
  for (std::size_t i = 0; i < n; ++i) {
    for (std::size_t j = i; j < n; ++j) {
      for (int h = -kExtent; h <= kExtent; ++h) {
        for (int k = -kExtent; k <= kExtent; ++k) {
          for (int l = -kExtent; l <= kExtent; ++l) {
            if (i == j && h == 0 && k == 0 && l == 0) {
              continue;
            }
            const double sx = h * box[0] + k * box[3] + l * box[6];
            const double sy = h * box[1] + k * box[4] + l * box[7];
            const double sz = h * box[2] + k * box[5] + l * box[8];
            const double dx = pos[3 * i] - pos[3 * j] - sx;
            const double dy = pos[3 * i + 1] - pos[3 * j + 1] - sy;
            const double dz = pos[3 * i + 2] - pos[3 * j + 2] - sz;
            const double r2 = dx * dx + dy * dy + dz * dz;
            if (!(r2 > 0.0) || r2 > cut2) {
              continue;
            }
            const double weight = i == j ? 0.5 : 1.0;
            double energy = 0.0;
            double fscale = 0.0;
            pairTerm(std::sqrt(r2), r2, t, energy, fscale);
            shell.energy += weight * energy;
            shell.force[3 * i] += weight * fscale * dx;
            shell.force[3 * i + 1] += weight * fscale * dy;
            shell.force[3 * i + 2] += weight * fscale * dz;
            shell.force[3 * j] -= weight * fscale * dx;
            shell.force[3 * j + 1] -= weight * fscale * dy;
            shell.force[3 * j + 2] -= weight * fscale * dz;
            const double c = -weight * fscale;
            shell.strain[0] += c * dx * dx;
            shell.strain[1] += c * dy * dy;
            shell.strain[2] += c * dz * dz;
            shell.strain[3] += c * dy * dz;
            shell.strain[4] += c * dx * dz;
            shell.strain[5] += c * dx * dy;
          }
        }
      }
    }
  }
  return shell;
}

double volumeOf(const double box[9]) {
  return std::abs(box[0] * (box[4] * box[8] - box[5] * box[7]) -
                  box[1] * (box[3] * box[8] - box[5] * box[6]) +
                  box[2] * (box[3] * box[7] - box[4] * box[6]));
}

struct Eval {
  double energy = 0.0;
  std::vector<double> force;
  std::array<double, 9> stress{};
  int has_stress = 0;
};

Eval run(const rgpot::LJPot &pot, const std::vector<double> &pos,
         const double box[9], bool stress) {
  const std::size_t n = pos.size() / 3;
  const std::vector<int> z(n, 1);
  Eval out;
  out.force.assign(pos.size(), 0.0);
  rgpot::ForceInput in{n, pos.data(), z.data(), box};
  in.compute_stress = stress;
  rgpot::ForceOut result{out.force.data(), 0.0, 0.0, {}, 0};
  pot.forceImpl(in, &result);
  out.energy = result.energy;
  out.stress = {result.stress[0], result.stress[1], result.stress[2],
                result.stress[3], result.stress[4], result.stress[5],
                result.stress[6], result.stress[7], result.stress[8]};
  out.has_stress = result.has_stress;
  return out;
}

void requireShell(const rgpot::LJPot &pot, const std::vector<double> &pos,
                  const double box[9], const Term &t) {
  const Shell ref = sumImages(pos, box, t);
  const Eval got = run(pot, pos, box, true);
  const Eval plain = run(pot, pos, box, false);
  REQUIRE_THAT(got.energy, WithinAbs(ref.energy, 1e-9));
  REQUIRE(std::bit_cast<std::uint64_t>(plain.energy) ==
          std::bit_cast<std::uint64_t>(got.energy));
  REQUIRE(plain.has_stress == 0);
  REQUIRE(got.has_stress == 1);
  for (std::size_t c = 0; c < got.force.size(); ++c) {
    REQUIRE_THAT(got.force[c], WithinAbs(ref.force[c], 1e-9));
    REQUIRE(std::bit_cast<std::uint64_t>(plain.force[c]) ==
            std::bit_cast<std::uint64_t>(got.force[c]));
  }
  const double volume = volumeOf(box);
  const double expect[9] = {
      ref.strain[0] / volume, ref.strain[5] / volume, ref.strain[4] / volume,
      ref.strain[5] / volume, ref.strain[1] / volume, ref.strain[3] / volume,
      ref.strain[4] / volume, ref.strain[3] / volume, ref.strain[2] / volume};
  for (int c = 0; c < 9; ++c) {
    REQUIRE_THAT(got.stress[static_cast<std::size_t>(c)],
                 WithinAbs(expect[c], 1e-9));
  }
}

std::string capMessage(const rgpot::LJPot &pot, const std::vector<double> &pos,
                       const double box[9]) {
  const std::vector<int> z(pos.size() / 3, 1);
  std::vector<double> force(pos.size(), 0.0);
  rgpot::ForceOut out{force.data(), 0.0, 0.0, {}, 0};
  try {
    pot.forceImpl(
        rgpot::ForceInput{pos.size() / 3, pos.data(), z.data(), box}, &out);
  } catch (const std::invalid_argument &ex) {
    return ex.what();
  }
  return {};
}

void requireSameCap(const rgpot::LJPot &pot, const double box[9],
                    const char *part) {
  const std::vector<double> one{0.2, 0.3, 0.4};
  const std::vector<double> two{0.0, 0.0, 0.0, 0.1, 0.0, 0.0};
  const std::string alone = capMessage(pot, one, box);
  const std::string pair = capMessage(pot, two, box);
  REQUIRE(alone.find(part) != std::string::npos);
  REQUIRE(alone == pair);
}

Shell sumThinAxis(double edge, const Term &t) {
  Shell shell;
  shell.force.assign(3, 0.0);
  const double cut2 = t.cutoff * t.cutoff;
  constexpr int kExtent = 1024;
  for (int h = -kExtent; h <= kExtent; ++h) {
    if (h == 0) {
      continue;
    }
    const double dx = -static_cast<double>(h) * edge;
    const double r2 = dx * dx;
    if (!(r2 > 0.0) || r2 > cut2) {
      continue;
    }
    constexpr double weight = 0.5;
    double energy = 0.0;
    double fscale = 0.0;
    pairTerm(std::sqrt(r2), r2, t, energy, fscale);
    shell.energy += weight * energy;
    const double c = -weight * fscale;
    shell.strain[0] += c * dx * dx;
  }
  return shell;
}

} // namespace

TEST_CASE("one atom in a short cell sees its axis images", "[LJPot][images]") {
  const Term t{.cutoff = 5.0};
  const double box[9] = {4.0, 0, 0, 0, 4.0, 0, 0, 0, 4.0};
  const std::vector<double> pos{0.2, 0.3, 0.4};
  const double hand = 3.0 * (bare(4.0, t) - bare(5.0, t));
  REQUIRE(std::abs(hand) > 1e-6);
  const Shell ref = sumImages(pos, box, t);
  REQUIRE_THAT(ref.energy, WithinAbs(hand, 1e-12));
  rgpot::LJPot pot(
      rgpot::LJConfig{.u0 = t.u0, .cutoff = t.cutoff, .psi = t.psi});
  requireShell(pot, pos, box, t);
}

TEST_CASE("two images of one pair are both inside a short cell",
          "[LJPot][images]") {
  const Term t{.cutoff = 6.0};
  const double box[9] = {8.0, 0, 0, 0, 8.0, 0, 0, 0, 8.0};
  const std::vector<double> pos{0.0, 0.0, 0.0, 3.0, 0.0, 0.0};
  const double near = bare(3.0, t) - bare(6.0, t);
  const double far = bare(5.0, t) - bare(6.0, t);
  REQUIRE(std::abs(far) > 1e-6);
  const Shell ref = sumImages(pos, box, t);
  REQUIRE_THAT(ref.energy, WithinAbs(near + far, 1e-12));
  rgpot::LJPot pot(
      rgpot::LJConfig{.u0 = t.u0, .cutoff = t.cutoff, .psi = t.psi});
  requireShell(pot, pos, box, t);

  const std::vector<double> unwrapped{80.0, 0.0, 0.0, 83.0, 0.0, 0.0};
  const Eval wrapped = run(pot, pos, box, true);
  const Eval shifted = run(pot, unwrapped, box, true);
  REQUIRE_THAT(shifted.energy, WithinAbs(wrapped.energy, 1e-12));
  for (std::size_t c = 0; c < wrapped.force.size(); ++c) {
    REQUIRE_THAT(shifted.force[c], WithinAbs(wrapped.force[c], 1e-12));
  }
}

TEST_CASE("a switched short cell uses the published quintic",
          "[LJPot][images]") {
  const Term t{.cutoff = 6.0, .width = 1.5};
  const double box[9] = {8.0, 0, 0, 0, 8.0, 0, 0, 0, 8.0};
  const std::vector<double> pos{0.1, 0.2, -0.3, 3.1, 0.2, -0.3};
  rgpot::LJPot pot(rgpot::LJConfig{
      .u0 = t.u0, .cutoff = t.cutoff, .psi = t.psi, .switch_width = t.width});
  requireShell(pot, pos, box, t);
}

TEST_CASE("a sheared short cell matches the direct image sum",
          "[LJPot][images]") {
  const Term t{.cutoff = 7.0};
  const double box[9] = {6.0, 0.2, 0.1, 0.3, 5.5, -0.2, 0.1, 0.4, 5.2};
  const std::vector<double> pos{0.2, 0.1, 0.3, 2.2, 1.0, 0.4};
  Shell nearest;
  nearest.force.assign(pos.size(), 0.0);
  double best = 1.0e300;
  constexpr int kExtent = 8;
  for (int h = -kExtent; h <= kExtent; ++h) {
    for (int k = -kExtent; k <= kExtent; ++k) {
      for (int l = -kExtent; l <= kExtent; ++l) {
        const double dx =
            pos[0] - pos[3] - (h * box[0] + k * box[3] + l * box[6]);
        const double dy =
            pos[1] - pos[4] - (h * box[1] + k * box[4] + l * box[7]);
        const double dz =
            pos[2] - pos[5] - (h * box[2] + k * box[5] + l * box[8]);
        const double r2 = dx * dx + dy * dy + dz * dz;
        if (r2 < best) {
          best = r2;
        }
      }
    }
  }
  double near_e = 0.0;
  double unused = 0.0;
  pairTerm(std::sqrt(best), best, t, near_e, unused);
  const Shell full = sumImages(pos, box, t);
  REQUIRE(std::abs(full.energy - near_e) > 1e-6);
  rgpot::LJPot pot(
      rgpot::LJConfig{.u0 = t.u0, .cutoff = t.cutoff, .psi = t.psi});
  requireShell(pot, pos, box, t);
}

TEST_CASE("a wide cell still matches the one image inside the cutoff",
          "[LJPot][images]") {
  const Term t{.cutoff = 15.0};
  const double box[9] = {40.0, 0, 0, 0, 40.0, 0, 0, 0, 40.0};
  const std::vector<double> pos{1.0, 2.0, 3.0, 3.0, 2.0, 3.0};
  const double hand = bare(2.0, t) - bare(15.0, t);
  const Shell ref = sumImages(pos, box, t);
  REQUIRE_THAT(ref.energy, WithinAbs(hand, 1e-12));
  rgpot::LJPot pot(
      rgpot::LJConfig{.u0 = t.u0, .cutoff = t.cutoff, .psi = t.psi});
  requireShell(pot, pos, box, t);
}

TEST_CASE("twice the cutoff equal to the spacing keeps one image",
          "[LJPot][images]") {
  const Term t{.cutoff = 4.0};
  const double box[9] = {8.0, 0, 0, 0, 8.0, 0, 0, 0, 8.0};
  const std::vector<double> pos{0.0, 0.0, 0.0, 4.0, 0.0, 0.0};
  rgpot::LJPot pot(
      rgpot::LJConfig{.u0 = t.u0, .cutoff = t.cutoff, .psi = t.psi});
  const Eval got = run(pot, pos, box, true);
  REQUIRE_THAT(got.energy, WithinAbs(0.0, 1e-12));
  double norm = 0.0;
  for (double f : got.force) {
    norm += f * f;
  }
  REQUIRE(norm > 1e-8);
}

TEST_CASE("the cutoff image is kept when another image is closer",
          "[LJPot][images]") {
  const Term t{.cutoff = 4.0};
  const double box[9] = {6.0, 0, 0, 0, 6.0, 0, 0, 0, 6.0};
  const std::vector<double> pos{0.0, 0.0, 0.0, 4.0, 0.0, 0.0};
  const double near = bare(2.0, t) - bare(4.0, t);
  const Shell ref = sumImages(pos, box, t);
  REQUIRE_THAT(ref.energy, WithinAbs(near, 1e-12));
  double fscale = 0.0;
  double boundary = 0.0;
  pairTerm(4.0, 16.0, t, boundary, fscale);
  REQUIRE_THAT(boundary, WithinAbs(0.0, 1e-15));
  REQUIRE(std::abs(fscale) > 1e-8);
  rgpot::LJPot pot(
      rgpot::LJConfig{.u0 = t.u0, .cutoff = t.cutoff, .psi = t.psi});
  requireShell(pot, pos, box, t);
}

TEST_CASE("per-atom terms of a short cell sum to the pair totals",
          "[LJPot][images]") {
  const double box[9] = {8.0, 0, 0, 0, 8.0, 0, 0, 0, 8.0};
  const std::vector<double> pos{0.0, 0.2, 0.1, 3.0, 0.4, -0.2};
  const std::vector<int> z{1, 1};
  rgpot::LJPot pot(rgpot::LJConfig{.u0 = 1.0, .cutoff = 6.0, .psi = 1.0});
  std::vector<double> force(6, 0.0);
  std::vector<double> atom_e(2, 0.0);
  std::vector<double> atom_w(12, 0.0);
  rgpot::ForceInput in{2, pos.data(), z.data(), box};
  in.compute_stress = true;
  rgpot::ForceOut out{force.data(), 0.0, 0.0, {}, 0};
  rgpot::PerAtomOut atoms{atom_e.data(), atom_w.data()};
  pot.forcePerAtom(in, &out, atoms);
  REQUIRE_THAT(atom_e[0] + atom_e[1], WithinAbs(out.energy, 1e-12));
  double virial[6] = {};
  for (int a = 0; a < 2; ++a) {
    for (int c = 0; c < 6; ++c) {
      virial[c] += atom_w[static_cast<std::size_t>(6 * a + c)];
    }
  }
  const double volume = 512.0;
  const double stress[6] = {out.stress[0], out.stress[4], out.stress[8],
                            out.stress[5], out.stress[2], out.stress[1]};
  for (int c = 0; c < 6; ++c) {
    REQUIRE_THAT(virial[c], WithinAbs(-volume * stress[c], 1e-9));
  }
}

TEST_CASE("short-cell Hessian agrees with a difference of the forces",
          "[LJPot][images]") {
  const double box_a[9] = {8.0, 0, 0, 0, 8.0, 0, 0, 0, 8.0};
  const std::vector<double> pos{0.2, -0.1, 0.3, 3.1, 0.4, -0.2};
  const std::vector<int> z{1, 1};
  const std::array<double, 9> box{box_a[0], box_a[1], box_a[2],
                                  box_a[3], box_a[4], box_a[5],
                                  box_a[6], box_a[7], box_a[8]};
  rgpot::LJPot pot(rgpot::LJConfig{
      .u0 = 1.1, .cutoff = 6.0, .psi = 0.9, .switch_width = 1.25});
  const std::vector<double> direction{0.2, -0.4, 0.1, 0.3, 0.5, -0.6};
  std::vector<double> hv(6, 0.0);
  std::vector<double> hv_ad(6, 0.0);
  rgpot::ForceInput in{2, pos.data(), z.data(), box_a};
  pot.hessianVectorImpl(in, direction.data(), hv.data());
  pot.hessianVectorAdImpl(in, direction.data(), hv_ad.data());
  const DenseOracle oracle =
      finiteDifferenceOracle(pot, pos, z, box, direction);
  for (std::size_t c = 0; c < hv.size(); ++c) {
    REQUIRE(std::abs(hv[c] - oracle.product[c]) <= oracle.bound[c] + 1e-8);
    REQUIRE_THAT(hv_ad[c], WithinAbs(hv[c], 1e-8));
  }
  std::vector<double> dense(36, 0.0);
  std::vector<double> dense_ad(36, 0.0);
  pot.hessianImpl(in, dense.data());
  pot.hessianAdImpl(in, dense_ad.data());
  for (std::size_t r = 0; r < 6; ++r) {
    for (std::size_t c = 0; c < 6; ++c) {
      REQUIRE_THAT(dense[r * 6 + c], WithinAbs(dense[c * 6 + r], 0.0));
      REQUIRE_THAT(dense_ad[r * 6 + c], WithinAbs(dense[r * 6 + c], 1e-8));
    }
  }
}

TEST_CASE("coincident atoms in a short cell have no force", "[LJPot][images]") {
  const double box[9] = {8.0, 0, 0, 0, 8.0, 0, 0, 0, 8.0};
  const std::vector<double> same{1.0, 2.0, 3.0, 1.0, 2.0, 3.0};
  const std::vector<double> lattice{1.0, 2.0, 3.0, 9.0, 2.0, 3.0};
  const std::vector<int> z{1, 1};
  rgpot::LJPot pot(rgpot::LJConfig{.u0 = 1.0, .cutoff = 6.0, .psi = 1.0});
  std::vector<double> force(6, 0.0);
  rgpot::ForceOut out{force.data(), 0.0, 0.0, {}, 0};
  REQUIRE_THROWS_AS(
      pot.forceImpl(rgpot::ForceInput{2, same.data(), z.data(), box}, &out),
      std::domain_error);
  REQUIRE_THROWS_AS(
      pot.forceImpl(rgpot::ForceInput{2, lattice.data(), z.data(), box}, &out),
      std::domain_error);
  std::vector<double> hv(6, 0.0);
  const std::vector<double> direction(6, 0.1);
  REQUIRE_THROWS_AS(
      pot.hessianVectorImpl(rgpot::ForceInput{2, same.data(), z.data(), box},
                            direction.data(), hv.data()),
      std::domain_error);
}

/// The 2x2x2 FCC cell of LJPotThreadsTest, orthogonal or with that test's
/// shear. The cutoff is past half the face, so the call takes the image sum.
std::vector<double> fcc222(double a, bool sheared, double phase) {
  constexpr double basis[4][3] = {
      {0.0, 0.0, 0.0},
      {0.0, 0.5, 0.5},
      {0.5, 0.0, 0.5},
      {0.5, 0.5, 0.0},
  };
  const double lx = 2.0 * a;
  const double box[9] = {lx,
                         0.0,
                         0.0,
                         sheared ? 0.0625 * lx : 0.0,
                         lx,
                         0.0,
                         sheared ? 0.03125 * lx : 0.0,
                         sheared ? -0.03125 * lx : 0.0,
                         lx};
  std::vector<double> pos;
  for (int ix = 0; ix < 2; ++ix) {
    for (int iy = 0; iy < 2; ++iy) {
      for (int iz = 0; iz < 2; ++iz) {
        for (const auto &b : basis) {
          const double fx = (static_cast<double>(ix) + b[0]) / 2.0;
          const double fy = (static_cast<double>(iy) + b[1]) / 2.0;
          const double fz = (static_cast<double>(iz) + b[2]) / 2.0;
          for (std::size_t c = 0; c < 3; ++c) {
            const auto slot = static_cast<double>(pos.size());
            const double cell = fx * box[c] + fy * box[3 + c] + fz * box[6 + c];
            pos.push_back(cell + 0.03125 * std::sin(1.7 * slot + phase));
          }
        }
      }
    }
  }
  return pos;
}

void fccBox(double a, bool sheared, double box[9]) {
  const double lx = 2.0 * a;
  box[0] = lx;
  box[1] = 0.0;
  box[2] = 0.0;
  box[3] = sheared ? 0.0625 * lx : 0.0;
  box[4] = lx;
  box[5] = 0.0;
  box[6] = sheared ? 0.03125 * lx : 0.0;
  box[7] = sheared ? -0.03125 * lx : 0.0;
  box[8] = lx;
}

TEST_CASE("a thread-test FCC cell sums every image inside the cutoff",
          "[LJPot][images]") {
  const double a = std::pow(2.0, 1.0 / 6.0) * std::sqrt(2.0);
  const double cutoffs[] = {2.6, 3.0, 3.2, 3.4};
  for (const double cutoff : cutoffs) {
    for (const bool sheared : {false, true}) {
      double box[9];
      fccBox(a, sheared, box);
      const std::vector<double> pos = fcc222(a, sheared, 0.25);
      const Term t{.cutoff = cutoff};
      rgpot::LJPot pot(
          rgpot::LJConfig{.u0 = t.u0, .cutoff = t.cutoff, .psi = t.psi});
      requireShell(pot, pos, box, t);
    }
  }
}

TEST_CASE("a thin periodic face beside very long axes still sums its images",
          "[LJPot][images]") {
  // 3 by 1e5 by 1e5 angstrom. Twice the cutoff is past the short face and
  // inside the long ones. The row grid cannot bin the long axes. The short
  // face still contributes the image at 3 angstrom, and the pair at 1
  // angstrom has further images inside the cutoff.
  const Term t{.cutoff = 4.5};
  const double box[9] = {3.0, 0, 0, 0, 1.0e5, 0, 0, 0, 1.0e5};
  const std::vector<double> pos{0.2, 0.0, 0.0, 1.2, 0.0, 0.0};
  const Shell ref = sumImages(pos, box, t);
  const double near = bare(1.0, t) - bare(t.cutoff, t);
  REQUIRE(std::abs(ref.energy - near) > 1e-3);
  rgpot::LJPot pot(
      rgpot::LJConfig{.u0 = t.u0, .cutoff = t.cutoff, .psi = t.psi});
  requireShell(pot, pos, box, t);

  // The same pair given two cells away along each axis.
  const std::vector<double> along_x{0.2, 0.0, 0.0, 7.2, 0.0, 0.0};
  const std::vector<double> along_y{0.2, 0.0, 0.0, 1.2, 2.0e5, 0.0};
  REQUIRE_THAT(sumImages(along_x, box, t).energy, WithinAbs(ref.energy, 1e-12));
  REQUIRE_THAT(sumImages(along_y, box, t).energy, WithinAbs(ref.energy, 1e-12));
  requireShell(pot, along_x, box, t);
  requireShell(pot, along_y, box, t);

  // Half a face apart, the image two shells from the nearest one is
  // still inside a cutoff of 5.
  const Term wide_t{.cutoff = 5.0};
  const std::vector<double> half{0.2, 0.0, 0.0, 1.7, 0.0, 0.0};
  const std::vector<double> half_far{0.2, 0.0, 0.0, 7.7, 0.0, 0.0};
  rgpot::LJPot wide_pot(rgpot::LJConfig{
      .u0 = wide_t.u0, .cutoff = wide_t.cutoff, .psi = wide_t.psi});
  requireShell(wide_pot, half, box, wide_t);
  requireShell(wide_pot, half_far, box, wide_t);
}

TEST_CASE("a thin cell with several bins matches the direct image sum",
          "[LJPot][images]") {
  // 4 by 28 by 28 angstrom, cutoff 7. The short face is under twice the
  // cutoff. Each long face is four bins of 7 angstrom, so neighbouring
  // bins supply the pairs. The reference walks every shift out to eight
  // shells, which covers this cutoff. One pair sits across a bin boundary
  // and well inside the cutoff, and one atom is outside the cell.
  const Term t{.cutoff = 7.0};
  const double box[9] = {4.0, 0, 0, 0, 28.0, 0, 0, 0, 28.0};
  std::vector<double> pos;
  for (int iy = 0; iy < 4; ++iy) {
    for (int iz = 0; iz < 4; ++iz) {
      pos.push_back(0.4);
      pos.push_back(1.5 + 7.0 * iy);
      pos.push_back(2.5 + 7.0 * iz);
    }
  }
  pos.push_back(0.5);
  pos.push_back(6.0);
  pos.push_back(6.0);
  pos.push_back(0.5);
  pos.push_back(8.0);
  pos.push_back(6.0);
  pos.push_back(0.4);
  pos.push_back(-3.5);
  pos.push_back(2.5);
  rgpot::LJPot pot(
      rgpot::LJConfig{.u0 = t.u0, .cutoff = t.cutoff, .psi = t.psi});
  requireShell(pot, pos, box, t);

  // The same atoms on a cell whose short edge points the other way.
  const double flipped[9] = {-4.0, 0, 0, 0, 28.0, 0, 0, 0, 28.0};
  requireShell(pot, pos, flipped, t);

  // The bridge-stress shape, fewer atoms: one bin on each axis, so the
  // shift bounds are what drops the images outside the cutoff.
  const Term cube_t{.cutoff = 15.0};
  const double cube_box[9] = {10, 0, 0, 0, 10, 0, 0, 0, 10};
  std::vector<double> cube;
  unsigned rng = 42;
  for (int a = 0; a < 16; ++a) {
    for (int c = 0; c < 3; ++c) {
      rng = rng * 1664525u + 1013904223u;
      const double unit = (rng >> 8) * (1.0 / 16777216.0);
      cube.push_back(-10.0 + 20.0 * unit);
    }
  }
  rgpot::LJPot cube_pot(rgpot::LJConfig{
      .u0 = cube_t.u0, .cutoff = cube_t.cutoff, .psi = cube_t.psi});
  requireShell(cube_pot, cube, cube_box, cube_t);
}

TEST_CASE("one atom past the extent cap raises like a pair",
          "[LJPot][images]") {
  // Face spacing 1e-6 and cutoff 5. The shell count is 5e6, past 1024.
  // The other faces stay inside the cap, so the refusal is the extent.
  const Term t{.cutoff = 5.0};
  REQUIRE(std::ceil(t.cutoff / 1.0e-6) > 1024.0);
  const double box[9] = {1.0e-6, 0, 0, 0, 4.0, 0, 0, 0, 4.0};
  rgpot::LJPot pot(
      rgpot::LJConfig{.u0 = t.u0, .cutoff = t.cutoff, .psi = t.psi});
  requireSameCap(pot, box, "image extent on axis 0 exceeds cap 1024");
}

TEST_CASE("one atom past the count cap raises like a pair",
          "[LJPot][images]") {
  const Term t{.cutoff = 8.0};
  REQUIRE(std::ceil(t.cutoff / 0.25) == 32.0);
  const double box[9] = {0.25, 0, 0, 0, 0.25, 0, 0, 0, 0.25};
  rgpot::LJPot pot(
      rgpot::LJConfig{.u0 = t.u0, .cutoff = t.cutoff, .psi = t.psi});
  requireSameCap(pot, box, "image count exceeds cap");
}

TEST_CASE("one atom at extent 1024 still sums its images",
          "[LJPot][images]") {
  const Term t{.cutoff = 8.0};
  const double edge = t.cutoff / 1024.0;
  REQUIRE(std::ceil(t.cutoff / edge) == 1024.0);
  const double box[9] = {edge, 0, 0, 0, 20.0, 0, 0, 0, 20.0};
  const Shell ref = sumThinAxis(edge, t);
  REQUIRE(std::abs(ref.energy) > 1.0e24);
  rgpot::LJPot pot(
      rgpot::LJConfig{.u0 = t.u0, .cutoff = t.cutoff, .psi = t.psi});
  const std::vector<double> pos{0.0, 0.0, 0.0};
  const Eval got = run(pot, pos, box, true);
  INFO("ref " << ref.energy << " got " << got.energy);
  REQUIRE(std::isfinite(got.energy));
  REQUIRE(std::abs(got.energy - ref.energy) <= 1.0e-9 * std::abs(ref.energy));
  REQUIRE(got.has_stress == 1);
  const double volume = std::abs(edge * 20.0 * 20.0);
  const double expect[9] = {ref.strain[0] / volume, 0, 0, 0, 0, 0, 0, 0, 0};
  for (int c = 0; c < 9; ++c) {
    const double scale = std::max(1.0, std::abs(expect[c]));
    REQUIRE(std::abs(got.stress[static_cast<std::size_t>(c)] - expect[c]) <=
            1.0e-9 * scale);
  }
  for (double component : got.force) {
    REQUIRE(component == 0.0);
  }
}

TEST_CASE("one atom on a rank-2 residual the skew gate rejects returns zero",
          "[LJPot][images]") {
  // Rows (1, -0.4, 0.2), (0.3, 1.1, -0.7) and 0.5 * row0 - 1.25 * row1.
  // The stored determinant is not zero, so inversion succeeds, and the
  // shared gate rejects the row-normalized determinant.
  const double row0[3] = {1.0, -0.4, 0.2};
  const double row1[3] = {0.3, 1.1, -0.7};
  double box[9];
  for (int c = 0; c < 3; ++c) {
    box[c] = row0[c];
    box[3 + c] = row1[c];
    box[6 + c] = 0.5 * row0[c] - 1.25 * row1[c];
  }
  double inverse[9];
  REQUIRE(rgpot::nlist::detail::invertColumns(box, inverse));
  REQUIRE(rgpot::nlist::detail::singularSkewGate(box) ==
          rgpot::nlist::detail::SkewCellGate::Singular);
  const Term t{.cutoff = 8.0};
  rgpot::LJPot pot(
      rgpot::LJConfig{.u0 = t.u0, .cutoff = t.cutoff, .psi = t.psi});
  const std::vector<double> pos{0.2, 0.1, 0.3};
  const Eval got = run(pot, pos, box, true);
  REQUIRE(got.energy == 0.0);
  for (double component : got.force) {
    REQUIRE(component == 0.0);
  }
  REQUIRE(got.has_stress == 1);
  for (double component : got.stress) {
    REQUIRE(component == 0.0);
  }
}

TEST_CASE("one atom in a sheared short cell still sums its images",
          "[LJPot][images]") {
  const Term t{.cutoff = 7.0};
  const double box[9] = {6.0, 0.2, 0.1, 0.3, 5.5, -0.2, 0.1, 0.4, 5.2};
  REQUIRE(rgpot::nlist::detail::singularSkewGate(box) ==
          rgpot::nlist::detail::SkewCellGate::Accept);
  const std::vector<double> pos{0.2, 0.1, 0.3};
  rgpot::LJPot pot(
      rgpot::LJConfig{.u0 = t.u0, .cutoff = t.cutoff, .psi = t.psi});
  requireShell(pot, pos, box, t);
}
