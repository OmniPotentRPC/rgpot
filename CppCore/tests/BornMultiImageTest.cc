// MIT License
// Copyright 2023--present rgpot developers
//
// Periodic Born when a face is narrower than twice the cutoff.
// The reference is a hand-written Born-Mayer-Huggins pair, not BornPot and not
// the image walk: every lattice shift whose distance is inside the cutoff,
// with a self image counted once for the pair of opposite shifts.

#include <array>
#include <bit>
#include <cmath>
#include <stdexcept>
#include <vector>

#include <catch2/catch_all.hpp>

#include "rgpot/Born/BornPot.hpp"
#include "rgpot/PerAtom.hpp"

using Catch::Matchers::WithinAbs;

namespace {

struct Term {
  double A = 5.0;
  double rho = 0.4;
  double sigma = 1.2;
  double C = 8.0;
  double D = 2.0;
  double cutoff = 5.0;
  bool shift = false;
};

double bare(double r, const Term &t) {
  const double rhoinv = 1.0 / t.rho;
  const double inv_r2 = 1.0 / (r * r);
  const double inv_r4 = inv_r2 * inv_r2;
  return t.A * std::exp((t.sigma - r) * rhoinv) - t.C * inv_r4 * inv_r2 +
         t.D * inv_r4 * inv_r4;
}

void pairTerm(double r, const Term &t, double &energy, double &fscale) {
  const double rhoinv = 1.0 / t.rho;
  const double aexp = t.A * std::exp((t.sigma - r) * rhoinv);
  const double inv_r2 = 1.0 / (r * r);
  const double inv_r4 = inv_r2 * inv_r2;
  const double inv_r6 = inv_r4 * inv_r2;
  const double inv_r8 = inv_r4 * inv_r4;
  double dEdr = -aexp * rhoinv;
  dEdr += (6.0 * t.C * inv_r6) / r;
  dEdr -= (8.0 * t.D * inv_r8) / r;
  energy = aexp - t.C * inv_r6 + t.D * inv_r8;
  if (t.shift) {
    energy -= bare(t.cutoff, t);
  }
  fscale = -dEdr / r;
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
            pairTerm(std::sqrt(r2), t, energy, fscale);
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

Eval run(const rgpot::BornPot &pot, const std::vector<double> &pos,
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

rgpot::BornPot makePot(const Term &t) {
  rgpot::BornConfig cfg;
  cfg.cutoff = t.cutoff;
  cfg.A = t.A;
  cfg.rho = t.rho;
  cfg.sigma = t.sigma;
  cfg.C = t.C;
  cfg.D = t.D;
  cfg.shift = t.shift;
  return rgpot::BornPot(cfg);
}

void requireShell(const rgpot::BornPot &pot, const std::vector<double> &pos,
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

} // namespace

TEST_CASE("one atom in a short cell sees its axis images",
          "[BornPot][images]") {
  const Term t{.cutoff = 5.0};
  const double box[9] = {4.0, 0, 0, 0, 4.0, 0, 0, 0, 4.0};
  const std::vector<double> pos{0.2, 0.3, 0.4};
  const double hand = 3.0 * bare(4.0, t);
  REQUIRE(std::abs(hand) > 1e-6);
  const Shell ref = sumImages(pos, box, t);
  REQUIRE_THAT(ref.energy, WithinAbs(hand, 1e-12));
  requireShell(makePot(t), pos, box, t);
}

TEST_CASE("two images of one pair are both inside a short cell",
          "[BornPot][images]") {
  const Term t{.cutoff = 6.0};
  const double box[9] = {8.0, 0, 0, 0, 8.0, 0, 0, 0, 8.0};
  const std::vector<double> pos{0.0, 0.0, 0.0, 3.0, 0.0, 0.0};
  double near = 0.0;
  double far = 0.0;
  double unused = 0.0;
  pairTerm(3.0, t, near, unused);
  pairTerm(5.0, t, far, unused);
  REQUIRE(std::abs(far) > 1e-6);
  const Shell ref = sumImages(pos, box, t);
  REQUIRE_THAT(ref.energy, WithinAbs(near + far, 1e-12));
  const rgpot::BornPot pot = makePot(t);
  requireShell(pot, pos, box, t);

  const std::vector<double> unwrapped{80.0, 0.0, 0.0, 83.0, 0.0, 0.0};
  const Eval wrapped = run(pot, pos, box, true);
  const Eval shifted = run(pot, unwrapped, box, true);
  REQUIRE_THAT(shifted.energy, WithinAbs(wrapped.energy, 1e-12));
  for (std::size_t c = 0; c < wrapped.force.size(); ++c) {
    REQUIRE_THAT(shifted.force[c], WithinAbs(wrapped.force[c], 1e-12));
  }
}

TEST_CASE("a shifted short cell subtracts only the cutoff energy",
          "[BornPot][images]") {
  const Term t{.cutoff = 6.0, .shift = true};
  const double box[9] = {8.0, 0, 0, 0, 8.0, 0, 0, 0, 8.0};
  const std::vector<double> pos{0.1, 0.2, -0.3, 3.1, 0.2, -0.3};
  double near = 0.0;
  double far = 0.0;
  double unused = 0.0;
  pairTerm(3.0, t, near, unused);
  pairTerm(5.0, t, far, unused);
  REQUIRE(std::abs(near - far) > 1e-6);
  requireShell(makePot(t), pos, box, t);
}

TEST_CASE("a sheared short cell matches the direct image sum",
          "[BornPot][images]") {
  const Term t{.cutoff = 7.0};
  const double box[9] = {6.0, 0.2, 0.1, 0.3, 5.5, -0.2, 0.1, 0.4, 5.2};
  const std::vector<double> pos{0.2, 0.1, 0.3, 2.2, 1.0, 0.4};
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
  pairTerm(std::sqrt(best), t, near_e, unused);
  const Shell full = sumImages(pos, box, t);
  REQUIRE(std::abs(full.energy - near_e) > 1e-6);
  requireShell(makePot(t), pos, box, t);
}

TEST_CASE("a wide cell still matches the one image inside the cutoff",
          "[BornPot][images]") {
  const Term t{.cutoff = 6.0};
  const double box[9] = {40.0, 0, 0, 0, 40.0, 0, 0, 0, 40.0};
  const std::vector<double> pos{1.0, 2.0, 3.0, 3.0, 2.0, 3.0};
  double hand = 0.0;
  double unused = 0.0;
  pairTerm(2.0, t, hand, unused);
  const Shell ref = sumImages(pos, box, t);
  REQUIRE_THAT(ref.energy, WithinAbs(hand, 1e-12));
  requireShell(makePot(t), pos, box, t);
}

TEST_CASE("twice the cutoff equal to the spacing keeps one image",
          "[BornPot][images]") {
  const Term t{.cutoff = 4.0};
  const double box[9] = {8.0, 0, 0, 0, 8.0, 0, 0, 0, 8.0};
  const std::vector<double> pos{0.0, 0.0, 0.0, 4.0, 0.0, 0.0};
  double one = 0.0;
  double unused = 0.0;
  pairTerm(4.0, t, one, unused);
  REQUIRE(std::abs(one) > 1e-6);
  const Shell both = sumImages(pos, box, t);
  REQUIRE_THAT(both.energy, WithinAbs(2.0 * one, 1e-12));
  const Eval got = run(makePot(t), pos, box, true);
  REQUIRE_THAT(got.energy, WithinAbs(one, 1e-9));
  double norm = 0.0;
  for (double f : got.force) {
    norm += f * f;
  }
  REQUIRE(norm > 1e-8);
}

TEST_CASE("the cutoff image is kept when another image is closer",
          "[BornPot][images]") {
  const Term t{.cutoff = 4.0};
  const double box[9] = {6.0, 0, 0, 0, 6.0, 0, 0, 0, 6.0};
  const std::vector<double> pos{0.0, 0.0, 0.0, 4.0, 0.0, 0.0};
  double near = 0.0;
  double boundary = 0.0;
  double unused = 0.0;
  pairTerm(2.0, t, near, unused);
  pairTerm(4.0, t, boundary, unused);
  REQUIRE(std::abs(boundary) > 1e-6);
  const Shell ref = sumImages(pos, box, t);
  REQUIRE_THAT(ref.energy, WithinAbs(near + boundary, 1e-12));
  REQUIRE(std::abs(ref.energy - near) > 1e-6);
  requireShell(makePot(t), pos, box, t);
}

TEST_CASE("per-atom terms of a short cell sum to the pair totals",
          "[BornPot][images]") {
  const double box[9] = {8.0, 0, 0, 0, 8.0, 0, 0, 0, 8.0};
  const std::vector<double> pos{0.0, 0.2, 0.1, 3.0, 0.4, -0.2};
  const std::vector<int> z{1, 1};
  const rgpot::BornPot pot = makePot(Term{.cutoff = 6.0});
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

TEST_CASE("a lattice copy is a pair and not a coincidence",
          "[BornPot][images]") {
  const Term t{.cutoff = 5.0};
  const double box[9] = {4.0, 0, 0, 0, 4.0, 0, 0, 0, 4.0};
  const std::vector<double> alone{1.0, 2.0, 3.0};
  const Shell ref = sumImages(alone, box, t);
  REQUIRE(std::abs(ref.energy) > 1e-6);
  requireShell(makePot(t), alone, box, t);

  const std::vector<double> same{1.0, 2.0, 3.0, 1.0, 2.0, 3.0};
  REQUIRE_THROWS_AS(run(makePot(t), same, box, false), std::domain_error);
}
