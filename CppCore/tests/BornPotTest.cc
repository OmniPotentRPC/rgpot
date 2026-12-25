// MIT License
// Copyright 2023--present rgpot developers
//
// Born-Mayer-Huggins pair against the closed form of pair_style born,
// a central difference of that energy, and the species table.

#include <cmath>
#include <stdexcept>
#include <tuple>
#include <utility>
#include <vector>

#include <catch2/catch_all.hpp>

#include "TestFixtures.hpp"
#include "rgpot/Born/BornPot.hpp"
#include "rgpot/types/AtomMatrix.hpp"

using Catch::Matchers::ContainsSubstring;
using Catch::Matchers::WithinAbs;
using Catch::Matchers::WithinRel;
using rgpot::test_fixtures::cubicCell;
using rgpot::types::AtomMatrix;

namespace {

struct PairTerm {
  double energy;
  double fscale;
};

PairTerm bornTerm(double A, double rho, double sigma, double C, double D, double r, bool shift,
                  double cutoff) {
  const auto bare = [](double A, double rho, double sigma, double C, double D, double r) {
    const double rexp = std::exp((sigma - r) / rho);
    const double r2 = r * r;
    const double r4 = r2 * r2;
    const double r6 = r4 * r2;
    return A * rexp - C / r6 + D / (r6 * r2);
  };
  const double rexp = std::exp((sigma - r) / rho);
  const double r2 = r * r;
  const double r4 = r2 * r2;
  const double r6 = r4 * r2;
  const double inv8 = 1.0 / (r6 * r2);
  PairTerm out;
  out.energy = bare(A, rho, sigma, C, D, r);
  if (shift) {
    out.energy -= bare(A, rho, sigma, C, D, cutoff);
  }
  out.fscale = (A / rho) * rexp / r - 6.0 * C * inv8 + 8.0 * D * inv8 / r2;
  return out;
}

void evaluate(const rgpot::BornPot &pot, const double *pos, const int *z, const double *box,
              bool stress, double *forces, rgpot::ForceOut *out) {
  rgpot::ForceInput in{2, pos, z, box, stress};
  out->F = forces;
  pot.forceImpl(in, out);
}

double bondDerivative(double A, double rho, double sigma, double C, double D, double r) {
  double dEdr = 0.0;
  if (A != 0.0) {
    const double rexp = std::exp((sigma - r) / rho);
    dEdr -= (A * rexp) / rho;
  }
  if (C != 0.0 || D != 0.0) {
    const double inv_r2 = 1.0 / (r * r);
    const double inv_r4 = inv_r2 * inv_r2;
    if (C != 0.0) {
      dEdr += (6.0 * C * inv_r4 * inv_r2) / r;
    }
    if (D != 0.0) {
      const double inv_r8 = inv_r4 * inv_r4;
      dEdr -= (8.0 * D * inv_r8) / r;
    }
  }
  return dEdr;
}

const double kBox[9] = {40.0, 0.0, 0.0, 0.0, 40.0, 0.0, 0.0, 0.0, 40.0};

void expectFiniteBond(const rgpot::BornConfig &cfg, double r, double energy, double dEdr) {
  const rgpot::BornPot pot(cfg);
  const int z[2] = {1, 1};
  const double pos[6] = {0.0, 0.0, 0.0, r, 0.0, 0.0};
  double forces[6] = {};
  rgpot::ForceOut out{};
  evaluate(pot, pos, z, kBox, true, forces, &out);
  REQUIRE(std::isfinite(out.energy));
  REQUIRE_THAT(out.energy, WithinRel(energy, 1e-12));
  REQUIRE(std::isfinite(dEdr));
  REQUIRE(std::isfinite(forces[0]));
  REQUIRE(std::isfinite(forces[3]));
  REQUIRE_THAT(forces[0], WithinRel(dEdr, 1e-12));
  REQUIRE_THAT(forces[3], WithinRel(-dEdr, 1e-12));
  REQUIRE_THAT(forces[1], WithinAbs(0.0, 0.0));
  REQUIRE_THAT(forces[2], WithinAbs(0.0, 0.0));
  REQUIRE_THAT(forces[4], WithinAbs(0.0, 0.0));
  REQUIRE_THAT(forces[5], WithinAbs(0.0, 0.0));
  REQUIRE(out.has_stress == 1);
  for (double component : out.stress) {
    REQUIRE(std::isfinite(component));
  }
}

void expectUndefined(const rgpot::BornConfig &cfg, double r) {
  const rgpot::BornPot pot(cfg);
  const int z[2] = {1, 1};
  const double pos[6] = {0.0, 0.0, 0.0, r, 0.0, 0.0};
  double forces[6] = {};
  rgpot::ForceOut out{};
  REQUIRE_THROWS_AS(evaluate(pot, pos, z, kBox, true, forces, &out), std::domain_error);
  REQUIRE_THROWS_WITH(evaluate(pot, pos, z, kBox, true, forces, &out),
                      ContainsSubstring("not finite"));
}

} // namespace

TEST_CASE("BornPot matches the closed form and a central difference", "[BornPot]") {
  rgpot::BornConfig cfg;
  cfg.A = 6.08;
  cfg.rho = 0.317;
  cfg.sigma = 2.340;
  cfg.C = 24.18;
  cfg.D = 11.51;
  cfg.cutoff = 10.0;
  cfg.shift = false;
  const rgpot::BornPot pot(cfg);
  const int z[2] = {11, 17};
  const double box[9] = {30.0, 0.0, 0.0, 0.0, 30.0, 0.0, 0.0, 0.0, 30.0};
  const double r = 2.5;
  const double pos[6] = {0.0, 0.0, 0.0, r, 0.0, 0.0};
  double forces[6] = {};
  rgpot::ForceOut out{};
  evaluate(pot, pos, z, box, false, forces, &out);

  const PairTerm term = bornTerm(cfg.A, cfg.rho, cfg.sigma, cfg.C, cfg.D, r, false, cfg.cutoff);
  REQUIRE_THAT(out.energy, WithinAbs(term.energy, 1e-12));
  REQUIRE_THAT(forces[0], WithinAbs(-term.fscale * r, 1e-12));
  REQUIRE_THAT(forces[3], WithinAbs(term.fscale * r, 1e-12));
  REQUIRE_THAT(forces[1], WithinAbs(0.0, 0.0));
  REQUIRE_THAT(forces[2], WithinAbs(0.0, 0.0));
  REQUIRE(out.has_stress == 0);
  REQUIRE_THAT(out.variance, WithinAbs(0.0, 0.0));

  const double h = 1e-6;
  auto energyAt = [&](double separation) {
    const double moved[6] = {0.0, 0.0, 0.0, separation, 0.0, 0.0};
    double step_f[6] = {};
    rgpot::ForceOut step{};
    evaluate(pot, moved, z, box, false, step_f, &step);
    return step.energy;
  };
  const double slope = (energyAt(r + h) - energyAt(r - h)) / (2.0 * h);
  REQUIRE_THAT(forces[3], WithinAbs(-slope, 1e-8));
}

TEST_CASE("BornPot shift changes only the energy", "[BornPot]") {
  rgpot::BornConfig cfg;
  cfg.cutoff = 4.0;
  cfg.shift = true;
  const rgpot::BornPot pot(cfg);
  const rgpot::BornConfig bare = pot.config();
  REQUIRE(bare.shift);
  const int z[2] = {1, 1};
  const double box[9] = {20.0, 0.0, 0.0, 0.0, 20.0, 0.0, 0.0, 0.0, 20.0};
  const double r = 2.2;
  const double pos[6] = {1.0, 2.0, 3.0, 1.0 + r, 2.0, 3.0};
  double shifted_f[6] = {};
  double plain_f[6] = {};
  rgpot::ForceOut shifted{};
  rgpot::ForceOut plain{};
  evaluate(pot, pos, z, box, false, shifted_f, &shifted);
  rgpot::BornConfig unshifted = cfg;
  unshifted.shift = false;
  const rgpot::BornPot plain_pot(unshifted);
  evaluate(plain_pot, pos, z, box, false, plain_f, &plain);

  const PairTerm term = bornTerm(cfg.A, cfg.rho, cfg.sigma, cfg.C, cfg.D, r, true, cfg.cutoff);
  REQUIRE_THAT(shifted.energy, WithinAbs(term.energy, 1e-12));
  const PairTerm at_cut = bornTerm(cfg.A, cfg.rho, cfg.sigma, cfg.C, cfg.D, cfg.cutoff, false, cfg.cutoff);
  REQUIRE_THAT(plain.energy - shifted.energy, WithinAbs(at_cut.energy, 1e-12));
  for (int i = 0; i < 6; ++i) {
    REQUIRE_THAT(shifted_f[i], WithinAbs(plain_f[i], 1e-12));
  }
}

TEST_CASE("BornPot drops pairs outside the cutoff and splits the energy", "[BornPot]") {
  rgpot::BornConfig cfg;
  cfg.cutoff = 3.0;
  const rgpot::BornPot pot(cfg);
  const int z[2] = {8, 8};
  const double box[9] = {20.0, 0.0, 0.0, 0.0, 20.0, 0.0, 0.0, 0.0, 20.0};
  const double far[6] = {0.0, 0.0, 0.0, 3.5, 0.0, 0.0};
  double forces[6] = {1.0, 1.0, 1.0, 1.0, 1.0, 1.0};
  rgpot::ForceOut out{};
  evaluate(pot, far, z, box, true, forces, &out);
  REQUIRE_THAT(out.energy, WithinAbs(0.0, 0.0));
  for (double f : forces) {
    REQUIRE_THAT(f, WithinAbs(0.0, 0.0));
  }
  REQUIRE(out.has_stress == 1);
  for (double s : out.stress) {
    REQUIRE_THAT(s, WithinAbs(0.0, 0.0));
  }

  const double r = 2.0;
  const double pos[6] = {0.0, 0.0, 0.0, r, 0.0, 0.0};
  double near_f[6] = {};
  rgpot::ForceOut near{};
  evaluate(pot, pos, z, box, true, near_f, &near);
  double per_atom[2] = {4.0, 5.0};
  double virial[12] = {};
  rgpot::ForceOut split{};
  split.F = near_f;
  const rgpot::ForceInput in{2, pos, z, box, true};
  pot.forcePerAtom(in, &split, rgpot::PerAtomOut{per_atom, virial});
  REQUIRE_THAT(per_atom[0] + per_atom[1], WithinAbs(split.energy, 1e-12));
  REQUIRE_THAT(per_atom[0], WithinAbs(0.5 * split.energy, 1e-12));
  const PairTerm term = bornTerm(cfg.A, cfg.rho, cfg.sigma, cfg.C, cfg.D, r, false, cfg.cutoff);
  const double volume = 20.0 * 20.0 * 20.0;
  const double xx = -term.fscale * r * r / volume;
  REQUIRE(split.has_stress == 1);
  REQUIRE_THAT(split.stress[0], WithinAbs(xx, 1e-12));
  REQUIRE_THAT(split.stress[4], WithinAbs(0.0, 0.0));
  REQUIRE_THAT(virial[0] + virial[6], WithinAbs(-xx * volume, 1e-12));
}

TEST_CASE("BornPot uses the minimum image", "[BornPot]") {
  rgpot::BornConfig cfg;
  cfg.cutoff = 5.0;
  const rgpot::BornPot pot(cfg);
  const int z[2] = {11, 11};
  const double box[9] = {10.0, 0.0, 0.0, 0.0, 10.0, 0.0, 0.0, 0.0, 10.0};
  const double pos[6] = {0.0, 0.0, 0.0, 9.5, 0.0, 0.0};
  double forces[6] = {};
  rgpot::ForceOut out{};
  evaluate(pot, pos, z, box, false, forces, &out);
  const double image = 0.5;
  const PairTerm term = bornTerm(cfg.A, cfg.rho, cfg.sigma, cfg.C, cfg.D, image, false, cfg.cutoff);
  REQUIRE_THAT(out.energy, WithinRel(term.energy, 1e-12));
  REQUIRE_THAT(forces[0], WithinRel(term.fscale * image, 1e-12));
  REQUIRE_THAT(forces[3], WithinRel(-term.fscale * image, 1e-12));
}

TEST_CASE("BornPot species table selects the unordered pair", "[BornPot]") {
  rgpot::BornConfig cfg;
  cfg.cutoff = 6.0;
  cfg.pairs.push_back({11, 17, 4.0, 0.3, 2.0, 10.0, 1.0});
  cfg.pairs.push_back({11, 11, 1.5, 0.25, 1.8, 0.0, 0.0});
  const rgpot::BornPot pot(cfg);
  rgpot::BornConfig flipped = cfg;
  std::swap(flipped.pairs[0], flipped.pairs[1]);
  flipped.pairs[1].z1 = 17;
  flipped.pairs[1].z2 = 11;
  const rgpot::BornPot other(flipped);
  REQUIRE(pot.paramsKey() == other.paramsKey());

  const double box[9] = {20.0, 0.0, 0.0, 0.0, 20.0, 0.0, 0.0, 0.0, 20.0};
  const double pos[6] = {0.0, 0.0, 0.0, 2.4, 0.0, 0.0};
  const int nacl[2] = {17, 11};
  const int nana[2] = {11, 11};
  double cross_f[6] = {};
  double same_f[6] = {};
  rgpot::ForceOut cross{};
  rgpot::ForceOut same{};
  evaluate(pot, pos, nacl, box, false, cross_f, &cross);
  evaluate(pot, pos, nana, box, false, same_f, &same);
  const PairTerm cross_term = bornTerm(4.0, 0.3, 2.0, 10.0, 1.0, 2.4, false, cfg.cutoff);
  const PairTerm same_term = bornTerm(1.5, 0.25, 1.8, 0.0, 0.0, 2.4, false, cfg.cutoff);
  REQUIRE_THAT(cross.energy, WithinAbs(cross_term.energy, 1e-12));
  REQUIRE_THAT(same.energy, WithinAbs(same_term.energy, 1e-12));
  REQUIRE(cross.energy != same.energy);

  const int missing[2] = {17, 17};
  double unused[6] = {};
  rgpot::ForceOut bad{};
  REQUIRE_THROWS_AS(evaluate(pot, pos, missing, box, false, unused, &bad), std::invalid_argument);

  rgpot::BornConfig twice = cfg;
  twice.pairs.push_back({17, 11, 1.0, 0.2, 1.0, 0.0, 0.0});
  REQUIRE_THROWS_AS(rgpot::BornPot(twice), std::invalid_argument);
  rgpot::BornConfig soft = cfg;
  soft.pairs[0].rho = 0.0;
  REQUIRE_THROWS_AS(rgpot::BornPot(soft), std::invalid_argument);
}

TEST_CASE("BornPot rejects a non-finite energy", "[BornPot]") {
  rgpot::BornConfig cfg;
  cfg.cutoff = 3.0;
  const rgpot::BornPot pot(cfg);
  const int z[2] = {1, 1};
  const double box[9] = {20.0, 0.0, 0.0, 0.0, 20.0, 0.0, 0.0, 0.0, 20.0};
  // The inverse eighth power overflows.
  const double pos[6] = {0.0, 0.0, 0.0, 1e-40, 0.0, 0.0};
  double forces[6] = {};
  rgpot::ForceOut out{};
  REQUIRE_THROWS_AS(evaluate(pot, pos, z, box, false, forces, &out), std::domain_error);
  REQUIRE_THROWS_WITH(evaluate(pot, pos, z, box, false, forces, &out),
                      ContainsSubstring("not finite"));
}

TEST_CASE("BornPot default coefficients are the documented pair", "[BornPot]") {
  rgpot::BornPot pot;
  const rgpot::BornConfig &cfg = pot.config();
  REQUIRE_THAT(cfg.A, WithinAbs(6.08, 0.0));
  REQUIRE_THAT(cfg.rho, WithinAbs(0.317, 0.0));
  REQUIRE_THAT(cfg.sigma, WithinAbs(2.340, 0.0));
  REQUIRE_THAT(cfg.C, WithinAbs(24.18, 0.0));
  REQUIRE_THAT(cfg.D, WithinAbs(11.51, 0.0));
  REQUIRE_THAT(cfg.cutoff, WithinAbs(10.0, 0.0));
  REQUIRE_FALSE(cfg.shift);
  REQUIRE(cfg.pairs.empty());
  REQUIRE(pot.locality().pairwise);
  REQUIRE_THAT(pot.locality().cutoff, WithinAbs(10.0, 0.0));
  REQUIRE(pot.caps().stress);

  const AtomMatrix positions{{0.0, 0.0, 0.0}, {2.5, 0.0, 0.0}};
  const std::vector<int> types{11, 17};
  double forces[6] = {};
  rgpot::ForceOut out{};
  const double pos[6] = {0.0, 0.0, 0.0, 2.5, 0.0, 0.0};
  const int z[2] = {11, 17};
  const auto cell = cubicCell(30.0);
  double box[9] = {};
  for (int i = 0; i < 3; ++i) {
    for (int j = 0; j < 3; ++j) {
      box[3 * i + j] = cell[static_cast<std::size_t>(i)][static_cast<std::size_t>(j)];
    }
  }
  evaluate(pot, pos, z, box, false, forces, &out);
  const auto called = pot(positions, types, cell);
  REQUIRE_THAT(std::get<0>(called), WithinAbs(out.energy, 1e-12));

  const int other[2] = {8, 6};
  double other_f[6] = {};
  rgpot::ForceOut other_out{};
  evaluate(pot, pos, other, box, false, other_f, &other_out);
  REQUIRE_THAT(other_out.energy, WithinAbs(out.energy, 0.0));
}

TEST_CASE("BornPot keeps a zero inverse power finite at a tiny separation", "[BornPot]") {
  rgpot::BornConfig cfg;
  cfg.C = 0.0;
  cfg.D = 0.0;
  const double r = 1e-40;
  const double rexp = std::exp((cfg.sigma - r) / cfg.rho);
  const double energy = cfg.A * rexp;
  REQUIRE_THAT(energy, WithinAbs(9766.45, 0.01));
  expectFiniteBond(cfg, r, energy, bondDerivative(cfg.A, cfg.rho, cfg.sigma, 0.0, 0.0, r));
}

TEST_CASE("BornPot keeps a finite derivative finite when dividing by r would overflow",
          "[BornPot]") {
  rgpot::BornConfig defaults;
  for (double r : {1e-32, 1e-31}) {
    const double dEdr = bondDerivative(defaults.A, defaults.rho, defaults.sigma, defaults.C,
                                       defaults.D, r);
    REQUIRE(std::isfinite(dEdr));
    const double inv_r2 = 1.0 / (r * r);
    const double inv_r8 = inv_r2 * inv_r2 * inv_r2 * inv_r2;
    expectFiniteBond(defaults, r, defaults.D * inv_r8, dEdr);
  }

  rgpot::BornConfig repulsion;
  repulsion.A = 0.0;
  repulsion.C = 0.0;
  repulsion.D = 1.0;
  for (double r : {1e-32, 1e-33, 1e-34}) {
    const double inv_r2 = 1.0 / (r * r);
    const double inv_r8 = inv_r2 * inv_r2 * inv_r2 * inv_r2;
    const double dEdr = -(8.0 * repulsion.D * inv_r8) / r;
    REQUIRE(std::isfinite(dEdr));
    expectFiniteBond(repulsion, r, repulsion.D * inv_r8, dEdr);
  }
}

TEST_CASE("BornPot rejects a non-finite force", "[BornPot]") {
  rgpot::BornConfig defaults;
  expectUndefined(defaults, 1e-37);
  expectUndefined(defaults, 1e-38);

  rgpot::BornConfig steep;
  steep.A = 1e307;
  steep.rho = 0.01;
  steep.sigma = 2.0;
  steep.C = 0.0;
  steep.D = 0.0;
  steep.cutoff = 10.0;
  steep.shift = false;
  expectUndefined(steep, 2.0);

  rgpot::BornConfig eighth;
  eighth.A = 0.0;
  eighth.C = 0.0;
  eighth.D = 1.0;
  expectUndefined(eighth, 1e-35);

  rgpot::BornConfig both;
  both.A = 0.0;
  both.C = 1.0;
  both.D = 1.0;
  expectUndefined(both, 1e-36);
}

TEST_CASE("BornPot rejects a non-finite cutoff energy or force", "[BornPot]") {
  rgpot::BornConfig cfg;
  cfg.A = 0.0;
  cfg.C = 1.0;
  cfg.D = 0.0;
  cfg.cutoff = 1e-60;
  cfg.shift = false;
  REQUIRE_THROWS_AS(rgpot::BornPot(cfg), std::invalid_argument);
  cfg.shift = true;
  REQUIRE_THROWS_AS(rgpot::BornPot(cfg), std::invalid_argument);

  cfg = {};
  cfg.A = 1e308;
  cfg.rho = 0.1;
  cfg.sigma = 10.0;
  cfg.cutoff = 1.0;
  cfg.C = 0.0;
  cfg.D = 0.0;
  cfg.shift = false;
  REQUIRE_THROWS_AS(rgpot::BornPot(cfg), std::invalid_argument);
  cfg.shift = true;
  REQUIRE_THROWS_AS(rgpot::BornPot(cfg), std::invalid_argument);

  cfg = {};
  cfg.cutoff = 0.05;
  cfg.A = 1.0;
  cfg.rho = 0.3;
  cfg.sigma = 1.0;
  cfg.C = 0.0;
  cfg.D = 1e300;
  cfg.shift = false;
  REQUIRE_THROWS_AS(rgpot::BornPot(cfg), std::invalid_argument);
  cfg.shift = true;
  REQUIRE_THROWS_AS(rgpot::BornPot(cfg), std::invalid_argument);

  cfg = {};
  cfg.A = 0.0;
  cfg.C = 0.0;
  cfg.D = 0.0;
  cfg.rho = 1e-320;
  REQUIRE_THROWS_AS(rgpot::BornPot(cfg), std::invalid_argument);
  cfg.rho = 0.317;
  cfg.pairs.push_back({1, 1, 0.0, 1e-320, 0.0, 0.0, 0.0});
  REQUIRE_THROWS_AS(rgpot::BornPot(cfg), std::invalid_argument);

  cfg = {};
  cfg.cutoff = 4.0;
  cfg.shift = false;
  REQUIRE_NOTHROW(rgpot::BornPot(cfg));
  cfg.shift = true;
  REQUIRE_NOTHROW(rgpot::BornPot(cfg));
}

TEST_CASE("BornPot missing pair throws only inside the cutoff", "[BornPot]") {
  rgpot::BornConfig cfg;
  cfg.cutoff = 6.0;
  cfg.pairs.push_back({11, 17, 4.0, 0.3, 2.0, 10.0, 1.0});
  const rgpot::BornPot pot(cfg);
  const double box[9] = {40.0, 0.0, 0.0, 0.0, 40.0, 0.0, 0.0, 0.0, 40.0};
  const double far[6] = {0.0, 0.0, 0.0, 9.0, 0.0, 0.0};
  const int missing[2] = {17, 17};
  double forces[6] = {1.0, 1.0, 1.0, 1.0, 1.0, 1.0};
  rgpot::ForceOut out{};
  evaluate(pot, far, missing, box, false, forces, &out);
  REQUIRE_THAT(out.energy, WithinAbs(0.0, 0.0));
  for (double component : forces) {
    REQUIRE_THAT(component, WithinAbs(0.0, 0.0));
  }

  const double near[6] = {0.0, 0.0, 0.0, 2.4, 0.0, 0.0};
  double unused[6] = {};
  rgpot::ForceOut bad{};
  REQUIRE_THROWS_AS(evaluate(pot, near, missing, box, false, unused, &bad), std::invalid_argument);

  const int unknown[2] = {8, 17};
  REQUIRE_THROWS_AS(evaluate(pot, far, unknown, box, false, unused, &bad), std::invalid_argument);
}
