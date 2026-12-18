// MIT License
// Copyright 2023--present rgpot developers
//
// Buckingham exp-6 against the closed form of LAMMPS pair_style buck:
// E = A exp(-r/rho) - C/r^6, optional subtraction of E(cutoff).

#include <array>
#include <cmath>
#include <cstring>
#include <stdexcept>
#include <string>
#include <vector>

#include <catch2/catch_all.hpp>

#include "TestFixtures.hpp"
#include "rgpot/Buckingham/BuckinghamPot.hpp"
#include "rgpot/types/AtomMatrix.hpp"

using Catch::Matchers::WithinAbs;
using rgpot::types::AtomMatrix;

namespace {

double bare(double A, double rho, double C, double r) {
  const double r2 = r * r;
  const double r6 = r2 * r2 * r2;
  return A * std::exp(-r / rho) - C / r6;
}

rgpot::BuckinghamConfig uniform(double cutoff, bool shift) {
  rgpot::BuckinghamConfig cfg;
  cfg.A = 100.0;
  cfg.rho = 1.5;
  cfg.C = 200.0;
  cfg.cutoff = cutoff;
  cfg.shift = shift;
  return cfg;
}

std::array<std::array<double, 3>, 3> cube(double side) {
  return rgpot::test_fixtures::cubicCell(side);
}

struct Eval {
  double energy = 0.0;
  AtomMatrix forces;
  double stress[9]{};
  int has_stress = 0;
};

Eval run(const rgpot::BuckinghamPot &pot, const AtomMatrix &pos, const std::vector<int> &z,
         const std::array<std::array<double, 3>, 3> &cell, bool stress) {
  Eval out;
  out.forces = AtomMatrix::Zero(pos.rows(), 3);
  double box[9];
  std::memcpy(box, static_cast<const void *>(&cell), sizeof(box));
  const rgpot::ForceInput in{static_cast<std::size_t>(pos.rows()), pos.data(), z.data(), box,
                             stress};
  rgpot::ForceOut fo;
  fo.F = out.forces.data();
  pot.forceImpl(in, &fo);
  out.energy = fo.energy;
  out.has_stress = fo.has_stress;
  std::memcpy(out.stress, fo.stress, sizeof(out.stress));
  return out;
}

} // namespace

TEST_CASE("BuckinghamPot matches the exp-6 pair and its derivative", "[BuckinghamPot]") {
  const rgpot::BuckinghamPot pot(uniform(10.0, false));
  const AtomMatrix pos{{1.0, 2.0, 3.0}, {3.0, 2.5, 3.4}};
  const double dx = 2.0;
  const double dy = 0.5;
  const double dz = 0.4;
  const double r = std::sqrt(dx * dx + dy * dy + dz * dz);
  const auto got = run(pot, pos, {1, 1}, cube(40.0), false);
  const double expect = bare(100.0, 1.5, 200.0, r);
  REQUIRE_THAT(got.energy, WithinAbs(expect, 1e-12));

  const double dEdr = -(100.0 / 1.5) * std::exp(-r / 1.5) + 6.0 * 200.0 / std::pow(r, 7);
  const double scale = -dEdr / r;
  // d = r_i - r_j. Atom 0 sits at the lower coordinates, so its force is
  // scale times the negation of (dx, dy, dz).
  REQUIRE_THAT(got.forces(0, 0), WithinAbs(-scale * dx, 1e-12));
  REQUIRE_THAT(got.forces(0, 1), WithinAbs(-scale * dy, 1e-12));
  REQUIRE_THAT(got.forces(0, 2), WithinAbs(-scale * dz, 1e-12));
  REQUIRE_THAT(got.forces(1, 0), WithinAbs(scale * dx, 1e-12));
  REQUIRE_THAT(got.forces(1, 1), WithinAbs(scale * dy, 1e-12));
  REQUIRE_THAT(got.forces(1, 2), WithinAbs(scale * dz, 1e-12));
  REQUIRE(got.has_stress == 0);
}

TEST_CASE("BuckinghamPot shift removes the cutoff energy and not the force", "[BuckinghamPot]") {
  const double cutoff = 2.5;
  const rgpot::BuckinghamPot plain(uniform(cutoff, false));
  const rgpot::BuckinghamPot shifted(uniform(cutoff, true));
  const AtomMatrix at{{0.0, 0.0, 0.0}, {2.0, 0.0, 0.0}};
  const auto cell = cube(30.0);
  const auto a = run(plain, at, {8, 8}, cell, false);
  const auto b = run(shifted, at, {8, 8}, cell, false);
  const double offset = bare(100.0, 1.5, 200.0, cutoff);
  REQUIRE_THAT(a.energy - b.energy, WithinAbs(offset, 1e-12));
  REQUIRE_THAT(a.forces(1, 0), WithinAbs(b.forces(1, 0), 1e-12));

  const AtomMatrix edge{{0.0, 0.0, 0.0}, {cutoff, 0.0, 0.0}};
  const auto on_plain = run(plain, edge, {8, 8}, cell, false);
  const auto on = run(shifted, edge, {8, 8}, cell, false);
  REQUIRE_THAT(on.energy, WithinAbs(0.0, 1e-12));
  REQUIRE_THAT(on.forces(1, 0), WithinAbs(on_plain.forces(1, 0), 1e-12));
  REQUIRE(std::abs(on.forces(1, 0)) > 1.0);

  const AtomMatrix far{{0.0, 0.0, 0.0}, {cutoff + 0.1, 0.0, 0.0}};
  const auto out = run(plain, far, {8, 8}, cell, false);
  REQUIRE_THAT(out.energy, WithinAbs(0.0, 0.0));
  REQUIRE_THAT(out.forces(1, 0), WithinAbs(0.0, 0.0));
}

TEST_CASE("BuckinghamPot finite difference agrees with the force", "[BuckinghamPot]") {
  const rgpot::BuckinghamPot pot(uniform(8.0, true));
  const AtomMatrix pos{{0.2, -0.4, 0.7}, {1.4, 0.8, -0.3}};
  const auto base = run(pot, pos, {6, 6}, cube(25.0), false);
  const double delta = 1e-6;
  for (int axis = 0; axis < 3; ++axis) {
    AtomMatrix plus = pos;
    AtomMatrix minus = pos;
    plus(1, axis) += delta;
    minus(1, axis) -= delta;
    const double e_plus = run(pot, plus, {6, 6}, cube(25.0), false).energy;
    const double e_minus = run(pot, minus, {6, 6}, cube(25.0), false).energy;
    const double numerical = -(e_plus - e_minus) / (2.0 * delta);
    REQUIRE_THAT(base.forces(1, axis), WithinAbs(numerical, 1e-6));
  }
}

TEST_CASE("BuckinghamPot stress matches a scaled cell", "[BuckinghamPot]") {
  const rgpot::BuckinghamPot pot(uniform(8.0, false));
  const double side = 12.0;
  const AtomMatrix pos{{0.0, 0.0, 0.0}, {2.2, 0.0, 0.0}};
  const auto got = run(pot, pos, {1, 1}, cube(side), true);
  REQUIRE(got.has_stress == 1);
  const double volume = side * side * side;
  const double eps = 1e-6;
  auto stretched = [&](double e) {
    const double scale = 1.0 + e;
    const AtomMatrix moved{{0.0, 0.0, 0.0}, {2.2 * scale, 0.0, 0.0}};
    return run(pot, moved, {1, 1}, cube(side * scale), false).energy;
  };
  const double dE = (stretched(eps) - stretched(-eps)) / (2.0 * eps);
  REQUIRE_THAT(got.stress[0], WithinAbs(dE / volume, 1e-8));
  REQUIRE_THAT(got.stress[4], WithinAbs(0.0, 1e-12));
  REQUIRE_THAT(got.stress[8], WithinAbs(0.0, 1e-12));
  REQUIRE_THAT(got.stress[1], WithinAbs(got.stress[3], 0.0));
}

TEST_CASE("BuckinghamPot uses the minimum image", "[BuckinghamPot]") {
  const rgpot::BuckinghamPot pot(uniform(6.0, false));
  const AtomMatrix across{{0.5, 1.0, 1.0}, {9.5, 1.0, 1.0}};
  const auto wrapped = run(pot, across, {2, 2}, cube(10.0), false);
  const AtomMatrix direct{{0.0, 0.0, 0.0}, {1.0, 0.0, 0.0}};
  const auto near = run(pot, direct, {2, 2}, cube(40.0), false);
  REQUIRE_THAT(wrapped.energy, WithinAbs(near.energy, 1e-12));
  REQUIRE_THAT(wrapped.forces(1, 0), WithinAbs(-near.forces(1, 0), 1e-12));
}

TEST_CASE("BuckinghamPot species pairs are unordered and required", "[BuckinghamPot]") {
  rgpot::BuckinghamConfig cfg;
  cfg.cutoff = 5.0;
  cfg.pairs.push_back({11, 17, 50.0, 0.8, 10.0});
  const rgpot::BuckinghamPot pot(cfg);
  const AtomMatrix pos{{0.0, 0.0, 0.0}, {1.7, 0.2, -0.4}};
  const auto ab = run(pot, pos, {11, 17}, cube(20.0), false);
  const auto ba = run(pot, pos, {17, 11}, cube(20.0), false);
  REQUIRE_THAT(ab.energy, WithinAbs(ba.energy, 0.0));
  REQUIRE(std::abs(ab.forces(0, 0)) + std::abs(ab.forces(0, 1)) + std::abs(ab.forces(0, 2)) >
          0.0);
  for (int atom = 0; atom < 2; ++atom) {
    for (int axis = 0; axis < 3; ++axis) {
      REQUIRE_THAT(ab.forces(atom, axis), WithinAbs(ba.forces(atom, axis), 0.0));
    }
  }
  REQUIRE_THAT(ab.energy, WithinAbs(bare(50.0, 0.8, 10.0, std::sqrt(1.7 * 1.7 + 0.2 * 0.2 + 0.4 * 0.4)),
                                    1e-12));

  REQUIRE_THROWS_AS(run(pot, pos, {11, 11}, cube(20.0), false), std::invalid_argument);
  REQUIRE_THROWS_AS(run(pot, pos, {8, 17}, cube(20.0), false), std::invalid_argument);

  rgpot::BuckinghamConfig twice = cfg;
  twice.pairs.push_back({17, 11, 1.0, 1.0, 1.0});
  REQUIRE_THROWS_AS(rgpot::BuckinghamPot(twice), std::invalid_argument);
}

TEST_CASE("BuckinghamPot rejects a bad cutoff or range and coincident atoms", "[BuckinghamPot]") {
  rgpot::BuckinghamConfig cfg = uniform(10.0, false);
  cfg.cutoff = 0.0;
  REQUIRE_THROWS_AS(rgpot::BuckinghamPot(cfg), std::invalid_argument);
  cfg = uniform(10.0, false);
  cfg.rho = 0.0;
  REQUIRE_THROWS_AS(rgpot::BuckinghamPot(cfg), std::invalid_argument);
  cfg = uniform(10.0, false);
  cfg.pairs.push_back({1, 1, 1.0, -1.0, 0.0});
  REQUIRE_THROWS_AS(rgpot::BuckinghamPot(cfg), std::invalid_argument);

  const rgpot::BuckinghamPot pot(uniform(10.0, false));
  const AtomMatrix same{{1.0, 1.0, 1.0}, {1.0, 1.0, 1.0}};
  REQUIRE_THROWS_AS(run(pot, same, {1, 1}, cube(20.0), false), std::domain_error);
}

TEST_CASE("BuckinghamPot keeps a zero attraction finite at a tiny separation",
          "[BuckinghamPot]") {
  rgpot::BuckinghamConfig cfg = uniform(10.0, false);
  cfg.C = 0.0;
  const rgpot::BuckinghamPot pot(cfg);
  const double r = 1e-40;
  const AtomMatrix pos{{0.0, 0.0, 0.0}, {r, 0.0, 0.0}};
  const auto got = run(pot, pos, {1, 1}, cube(40.0), true);
  REQUIRE(std::isfinite(got.energy));
  REQUIRE(std::isfinite(got.forces(0, 0)));
  REQUIRE(std::isfinite(got.forces(1, 0)));
  REQUIRE_THAT(got.energy, WithinAbs(bare(100.0, 1.5, 0.0, r), 1e-9));
  for (int i = 0; i < 9; ++i) {
    REQUIRE(std::isfinite(got.stress[i]));
  }
}

TEST_CASE("BuckinghamPot rejects a non-finite dispersion force", "[BuckinghamPot]") {
  const rgpot::BuckinghamPot pot(uniform(10.0, false));
  const double r = 1e-40;
  const AtomMatrix pos{{0.0, 0.0, 0.0}, {r, 0.0, 0.0}};
  REQUIRE_THROWS_AS(run(pot, pos, {1, 1}, cube(40.0), false), std::domain_error);
}

TEST_CASE("BuckinghamPot splits pair energy and virial in half", "[BuckinghamPot]") {
  const rgpot::BuckinghamPot pot(uniform(8.0, false));
  const AtomMatrix pos{{0.0, 0.0, 0.0}, {1.5, 0.4, -0.2}};
  double box[9] = {20, 0, 0, 0, 20, 0, 0, 0, 20};
  const int z[2] = {3, 3};
  double forces[6] = {};
  double per_e[2] = {};
  double per_v[12] = {};
  const rgpot::ForceInput in{2, pos.data(), z, box, true};
  rgpot::ForceOut fo;
  fo.F = forces;
  const rgpot::PerAtomOut atoms{per_e, per_v};
  pot.forcePerAtom(in, &fo, atoms);
  REQUIRE_THAT(per_e[0] + per_e[1], WithinAbs(fo.energy, 1e-12));
  REQUIRE_THAT(per_e[0], WithinAbs(per_e[1], 1e-12));
  const double volume = 20.0 * 20.0 * 20.0;
  double sum[6] = {};
  for (int atom = 0; atom < 2; ++atom) {
    for (int c = 0; c < 6; ++c) {
      sum[c] += per_v[6 * atom + c];
    }
  }
  REQUIRE(fo.has_stress == 1);
  REQUIRE_THAT(sum[0], WithinAbs(-volume * fo.stress[0], 1e-9));
  REQUIRE_THAT(sum[1], WithinAbs(-volume * fo.stress[4], 1e-9));
  REQUIRE_THAT(sum[5], WithinAbs(-volume * fo.stress[1], 1e-9));
}

TEST_CASE("BuckinghamPot uniform defaults ignore atomic numbers", "[BuckinghamPot]") {
  const rgpot::BuckinghamPot zero;
  REQUIRE(zero.locality().cutoff == 10.0);
  REQUIRE(zero.locality().pairwise);
  REQUIRE(zero.caps().stress);
  const auto got = run(zero, AtomMatrix{{0.0, 0.0, 0.0}, {1.2, 0.0, 0.0}}, {79, 8}, cube(15.0),
                       true);
  REQUIRE_THAT(got.energy, WithinAbs(0.0, 0.0));
  REQUIRE_THAT(got.forces(0, 0), WithinAbs(0.0, 0.0));
  REQUIRE(got.has_stress == 1);
  REQUIRE_THAT(got.stress[0], WithinAbs(0.0, 0.0));
}

TEST_CASE("BuckinghamPot one atom and a null cell are quiet or refused", "[BuckinghamPot]") {
  const rgpot::BuckinghamPot pot(uniform(4.0, false));
  const AtomMatrix one{{0.3, 0.4, 0.5}};
  const auto lonely = run(pot, one, {1}, cube(8.0), true);
  REQUIRE_THAT(lonely.energy, WithinAbs(0.0, 0.0));
  REQUIRE(lonely.has_stress == 1);

  double forces[3] = {};
  const int z = 1;
  const double pos[3] = {0.0, 0.0, 0.0};
  const rgpot::ForceInput in{1, pos, &z, nullptr, false};
  rgpot::ForceOut fo;
  fo.F = forces;
  const rgpot::PerAtomOut atoms{};
  REQUIRE_THROWS_AS(pot.forcePerAtom(in, &fo, atoms), std::invalid_argument);
}
