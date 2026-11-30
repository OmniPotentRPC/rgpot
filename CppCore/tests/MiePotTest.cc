// MIT License
// Copyright 2023--present rgpot developers
//
// Mie pair against the closed form of LAMMPS pair_style mie/cut:
// E = C epsilon ((sigma/r)^n - (sigma/r)^m),
// C = (n/(n-m)) (n/m)^(m/(n-m)),
// optional subtraction of E(cutoff).

#include <array>
#include <cmath>
#include <cstring>
#include <limits>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>

#include <catch2/catch_all.hpp>

#include "TestFixtures.hpp"
#include "rgpot/LennardJones/LJPot.hpp"
#include "rgpot/Mie/MiePot.hpp"
#include "rgpot/types/AtomMatrix.hpp"

using Catch::Matchers::WithinAbs;
using Catch::Matchers::WithinRel;
using rgpot::types::AtomMatrix;

namespace {

double prefactor(double epsilon, double n, double m) {
  const double gap = n - m;
  return epsilon * (n / gap) * std::pow(n / m, m / gap);
}

double bare(double epsilon, double sigma, double n, double m, double r) {
  const double sr = sigma / r;
  return prefactor(epsilon, n, m) * (std::pow(sr, n) - std::pow(sr, m));
}

rgpot::MieConfig uniform(double cutoff, bool shift) {
  rgpot::MieConfig cfg;
  cfg.epsilon = 0.72;
  cfg.sigma = 3.40;
  cfg.n = 12.0;
  cfg.m = 6.0;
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

Eval run(const rgpot::MiePot &pot, const AtomMatrix &pos, const std::vector<int> &z,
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

Eval runLj(const rgpot::LJPot &pot, const AtomMatrix &pos, const std::vector<int> &z,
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

// A tiny separation can leave the pair energy finite while a force
// component overflows. The call must reject that pair and leave the
// caller's energy and forces as they were.
void rejectNonFiniteForce(double n, double cutoff, double separation) {
  rgpot::MieConfig cfg;
  cfg.epsilon = 1.0;
  cfg.sigma = 1.0;
  cfg.n = n;
  cfg.m = 6.0;
  cfg.cutoff = cutoff;
  const rgpot::MiePot pot(cfg);
  const double pos[6] = {0.0, 0.0, 0.0, separation, 0.0, 0.0};
  const int z[2] = {1, 1};
  double box[9] = {40.0, 0.0, 0.0, 0.0, 40.0, 0.0, 0.0, 0.0, 40.0};
  double forces[6];
  for (double &component : forces) {
    component = 3.0;
  }
  rgpot::ForceOut fo;
  fo.energy = 5.0;
  fo.F = forces;
  const rgpot::ForceInput in{2, pos, z, box, false};
  bool threw = false;
  try {
    pot.forceImpl(in, &fo);
  } catch (const std::domain_error &) {
    threw = true;
  }
  INFO("energy=" << fo.energy);
  INFO("F=" << forces[0] << "," << forces[1] << "," << forces[2] << ","
            << forces[3] << "," << forces[4] << "," << forces[5]);
  CHECK(threw);
  if (!threw) {
    return;
  }
  REQUIRE(fo.energy == 5.0);
  for (double component : forces) {
    REQUIRE(component == 3.0);
  }
}

} // namespace

TEST_CASE("MiePot matches the Mie pair and its derivative", "[MiePot]") {
  const rgpot::MiePot pot(uniform(10.0, false));
  const AtomMatrix pos{{1.0, 2.0, 3.0}, {4.2, 2.5, 3.4}};
  const double dx = 3.2;
  const double dy = 0.5;
  const double dz = 0.4;
  const double r = std::sqrt(dx * dx + dy * dy + dz * dz);
  const auto got = run(pot, pos, {1, 1}, cube(40.0), false);
  const double expect = bare(0.72, 3.40, 12.0, 6.0, r);
  REQUIRE_THAT(got.energy, WithinAbs(expect, 1e-12));

  const double sr = 3.40 / r;
  const double rep = std::pow(sr, 12.0);
  const double att = std::pow(sr, 6.0);
  const double dEdr = prefactor(0.72, 12.0, 6.0) * (-12.0 * rep + 6.0 * att) / r;
  const double scale = -dEdr / r;
  REQUIRE_THAT(got.forces(0, 0), WithinAbs(-scale * dx, 1e-12));
  REQUIRE_THAT(got.forces(0, 1), WithinAbs(-scale * dy, 1e-12));
  REQUIRE_THAT(got.forces(0, 2), WithinAbs(-scale * dz, 1e-12));
  REQUIRE_THAT(got.forces(1, 0), WithinAbs(scale * dx, 1e-12));
  REQUIRE_THAT(got.forces(1, 1), WithinAbs(scale * dy, 1e-12));
  REQUIRE_THAT(got.forces(1, 2), WithinAbs(scale * dz, 1e-12));
  REQUIRE(got.has_stress == 0);
}

TEST_CASE("MiePot 12-6 prefactor is four", "[MiePot]") {
  REQUIRE_THAT(prefactor(1.0, 12.0, 6.0), WithinAbs(4.0, 0.0));
  rgpot::MieConfig cfg;
  cfg.epsilon = 1.0;
  cfg.sigma = 1.0;
  cfg.n = 12.0;
  cfg.m = 6.0;
  cfg.cutoff = 10.0;
  const rgpot::MiePot pot(cfg);
  const double r = 2.0;
  const auto got =
      run(pot, AtomMatrix{{0.0, 0.0, 0.0}, {r, 0.0, 0.0}}, {1, 1}, cube(40.0), false);
  const double closed = 4.0 * (std::pow(1.0 / r, 12.0) - std::pow(1.0 / r, 6.0));
  REQUIRE_THAT(got.energy, WithinAbs(closed, 1e-12));
}

TEST_CASE("MiePot shift removes the cutoff energy and not the force", "[MiePot]") {
  const double cutoff = 4.0;
  const rgpot::MiePot plain(uniform(cutoff, false));
  const rgpot::MiePot shifted(uniform(cutoff, true));
  const AtomMatrix at{{0.0, 0.0, 0.0}, {3.2, 0.0, 0.0}};
  const auto cell = cube(30.0);
  const auto a = run(plain, at, {8, 8}, cell, false);
  const auto b = run(shifted, at, {8, 8}, cell, false);
  const double offset = bare(0.72, 3.40, 12.0, 6.0, cutoff);
  REQUIRE_THAT(a.energy - b.energy, WithinAbs(offset, 1e-12));
  REQUIRE_THAT(a.forces(1, 0), WithinAbs(b.forces(1, 0), 1e-12));

  const AtomMatrix edge{{0.0, 0.0, 0.0}, {cutoff, 0.0, 0.0}};
  const auto on_plain = run(plain, edge, {8, 8}, cell, false);
  const auto on = run(shifted, edge, {8, 8}, cell, false);
  REQUIRE_THAT(on.energy, WithinAbs(0.0, 1e-12));
  REQUIRE_THAT(on.forces(1, 0), WithinAbs(on_plain.forces(1, 0), 1e-12));
  REQUIRE(std::abs(on.forces(1, 0)) > 1e-6);

  const AtomMatrix far{{0.0, 0.0, 0.0}, {cutoff + 0.1, 0.0, 0.0}};
  const auto out = run(plain, far, {8, 8}, cell, false);
  REQUIRE_THAT(out.energy, WithinAbs(0.0, 0.0));
  REQUIRE_THAT(out.forces(1, 0), WithinAbs(0.0, 0.0));
}

TEST_CASE("MiePot adds each pair inside the cutoff once", "[MiePot]") {
  const rgpot::MiePot pot(uniform(4.0, false));
  const AtomMatrix pos{{0.0, 0.0, 0.0}, {2.2, 0.0, 0.0}, {5.0, 0.0, 0.0}};
  const auto got = run(pot, pos, {1, 1, 1}, cube(30.0), false);
  const double e01 = bare(0.72, 3.40, 12.0, 6.0, 2.2);
  const double e12 = bare(0.72, 3.40, 12.0, 6.0, 2.8);
  const double e02 = bare(0.72, 3.40, 12.0, 6.0, 5.0);
  REQUIRE(std::abs(e02) > 1e-6);
  REQUIRE_THAT(got.energy, WithinAbs(e01 + e12, 1e-12));
}

TEST_CASE("MiePot species table finite difference agrees with the force", "[MiePot]") {
  rgpot::MieConfig cfg;
  cfg.cutoff = 8.0;
  cfg.shift = true;
  cfg.pairs.push_back({11, 17, 0.5, 2.8, 23.0, 6.66});
  const rgpot::MiePot pot(cfg);
  const AtomMatrix pos{{0.2, -0.4, 0.7}, {3.4, 0.8, -0.3}};
  const auto base = run(pot, pos, {11, 17}, cube(25.0), false);
  REQUIRE(std::abs(base.forces(1, 0)) > 1e-6);
  const double delta = 1e-6;
  for (int axis = 0; axis < 3; ++axis) {
    AtomMatrix plus = pos;
    AtomMatrix minus = pos;
    plus(1, axis) += delta;
    minus(1, axis) -= delta;
    const double e_plus = run(pot, plus, {11, 17}, cube(25.0), false).energy;
    const double e_minus = run(pot, minus, {11, 17}, cube(25.0), false).energy;
    const double numerical = -(e_plus - e_minus) / (2.0 * delta);
    REQUIRE_THAT(base.forces(1, axis), WithinAbs(numerical, 1e-6));
  }
}

TEST_CASE("MiePot finite difference agrees with the force", "[MiePot]") {
  rgpot::MieConfig cfg = uniform(8.0, true);
  cfg.n = 23.0;
  cfg.m = 6.66;
  const rgpot::MiePot pot(cfg);
  const AtomMatrix pos{{0.2, -0.4, 0.7}, {3.4, 0.8, -0.3}};
  const auto base = run(pot, pos, {6, 6}, cube(25.0), false);
  const double dx = 3.2;
  const double dy = 1.2;
  const double dz = -1.0;
  const double r = std::sqrt(dx * dx + dy * dy + dz * dz);
  const double sr = 3.40 / r;
  const double rep = std::pow(sr, 23.0);
  const double att = std::pow(sr, 6.66);
  const double c = prefactor(0.72, 23.0, 6.66);
  const double dEdr = c * (-23.0 * rep + 6.66 * att) / r;
  const double scale = -dEdr / r;
  REQUIRE(std::abs(scale * dx) > 1e-6);
  REQUIRE(std::abs(scale * dy) > 1e-6);
  REQUIRE(std::abs(scale * dz) > 1e-6);
  REQUIRE_THAT(base.forces(1, 0), WithinAbs(scale * dx, 1e-9));
  REQUIRE_THAT(base.forces(1, 1), WithinAbs(scale * dy, 1e-9));
  REQUIRE_THAT(base.forces(1, 2), WithinAbs(scale * dz, 1e-9));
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

TEST_CASE("MiePot stress matches a scaled cell", "[MiePot]") {
  const rgpot::MiePot pot(uniform(8.0, false));
  const double side = 12.0;
  const AtomMatrix pos{{0.0, 0.0, 0.0}, {3.2, 0.0, 0.0}};
  const auto got = run(pot, pos, {1, 1}, cube(side), true);
  REQUIRE(got.has_stress == 1);
  const double volume = side * side * side;
  const double eps = 1e-6;
  auto stretched = [&](double e) {
    const double scale = 1.0 + e;
    const AtomMatrix moved{{0.0, 0.0, 0.0}, {3.2 * scale, 0.0, 0.0}};
    return run(pot, moved, {1, 1}, cube(side * scale), false).energy;
  };
  const double dE = (stretched(eps) - stretched(-eps)) / (2.0 * eps);
  const double pair_r = 3.2;
  const double sr = 3.40 / pair_r;
  const double rep = std::pow(sr, 12.0);
  const double att = std::pow(sr, 6.0);
  const double fscale = prefactor(0.72, 12.0, 6.0) * (12.0 * rep - 6.0 * att) / (pair_r * pair_r);
  const double stress_xx = -fscale * pair_r * pair_r / volume;
  REQUIRE(std::abs(stress_xx) > 1e-8);
  REQUIRE_THAT(got.stress[0], WithinAbs(stress_xx, 1e-12));
  REQUIRE_THAT(got.stress[0], WithinAbs(dE / volume, 1e-8));
  REQUIRE_THAT(got.stress[4], WithinAbs(0.0, 1e-12));
  REQUIRE_THAT(got.stress[8], WithinAbs(0.0, 1e-12));
  REQUIRE_THAT(got.stress[1], WithinAbs(got.stress[3], 0.0));
}

TEST_CASE("MiePot uses the minimum image", "[MiePot]") {
  const rgpot::MiePot pot(uniform(6.0, false));
  const AtomMatrix across{{0.5, 1.0, 1.0}, {9.5, 1.0, 1.0}};
  const auto wrapped = run(pot, across, {2, 2}, cube(10.0), false);
  const AtomMatrix direct{{0.0, 0.0, 0.0}, {1.0, 0.0, 0.0}};
  const auto near = run(pot, direct, {2, 2}, cube(40.0), false);
  const double expect = bare(0.72, 3.40, 12.0, 6.0, 1.0);
  REQUIRE(std::abs(expect) > 1.0);
  REQUIRE(std::abs(near.energy) > 1.0);
  REQUIRE(std::abs(near.forces(1, 0)) > 1.0);
  REQUIRE_THAT(near.energy, WithinRel(expect, 1e-12));
  REQUIRE_THAT(wrapped.energy, WithinAbs(near.energy, 1e-12));
  REQUIRE_THAT(wrapped.forces(1, 0), WithinAbs(-near.forces(1, 0), 1e-12));
}

TEST_CASE("MiePot species pairs are unordered and required", "[MiePot]") {
  rgpot::MieConfig cfg;
  cfg.cutoff = 6.0;
  cfg.pairs.push_back({11, 17, 0.5, 2.8, 12.0, 6.0});
  const rgpot::MiePot pot(cfg);
  const AtomMatrix pos{{0.0, 0.0, 0.0}, {2.7, 0.2, -0.4}};
  const auto ab = run(pot, pos, {11, 17}, cube(20.0), false);
  const auto ba = run(pot, pos, {17, 11}, cube(20.0), false);
  const double r = std::sqrt(2.7 * 2.7 + 0.2 * 0.2 + 0.4 * 0.4);
  REQUIRE_THAT(ab.energy, WithinAbs(ba.energy, 0.0));
  REQUIRE_THAT(ab.energy, WithinAbs(bare(0.5, 2.8, 12.0, 6.0, r), 1e-12));

  REQUIRE_THROWS_AS(run(pot, pos, {11, 11}, cube(20.0), false), std::invalid_argument);
  REQUIRE_THROWS_AS(run(pot, pos, {8, 17}, cube(20.0), false), std::invalid_argument);

  const AtomMatrix far{{0.0, 0.0, 0.0}, {9.0, 0.0, 0.0}};
  REQUIRE_THROWS_AS(run(pot, far, {11, 11}, cube(30.0), false), std::invalid_argument);
  const auto beyond = run(pot, far, {11, 17}, cube(30.0), false);
  REQUIRE_THAT(beyond.energy, WithinAbs(0.0, 0.0));
  REQUIRE_THAT(beyond.forces(1, 0), WithinAbs(0.0, 0.0));

  rgpot::MieConfig twice = cfg;
  twice.pairs.push_back({17, 11, 1.0, 1.0, 12.0, 6.0});
  REQUIRE_THROWS_AS(rgpot::MiePot(twice), std::invalid_argument);
}

TEST_CASE("MiePot rejects a bad cutoff or exponent and coincident atoms", "[MiePot]") {
  rgpot::MieConfig cfg = uniform(10.0, false);
  cfg.cutoff = 0.0;
  REQUIRE_THROWS_AS(rgpot::MiePot(cfg), std::invalid_argument);
  cfg = uniform(10.0, false);
  cfg.sigma = 0.0;
  REQUIRE_THROWS_AS(rgpot::MiePot(cfg), std::invalid_argument);
  cfg = uniform(10.0, false);
  cfg.m = 12.0;
  REQUIRE_THROWS_AS(rgpot::MiePot(cfg), std::invalid_argument);
  cfg = uniform(10.0, false);
  cfg.pairs.push_back({1, 1, 1.0, 1.0, 6.0, 12.0});
  REQUIRE_THROWS_AS(rgpot::MiePot(cfg), std::invalid_argument);

  auto unused = [](double epsilon, double sigma, double n, double m) {
    rgpot::MieConfig row;
    row.cutoff = 6.0;
    row.epsilon = epsilon;
    row.sigma = sigma;
    row.n = n;
    row.m = m;
    row.pairs.push_back({11, 17, 0.5, 2.8, 12.0, 6.0});
    REQUIRE_THROWS_AS(rgpot::MiePot(row), std::invalid_argument);
  };
  unused(std::numeric_limits<double>::quiet_NaN(), 1.0, 12.0, 6.0);
  unused(0.72, -1.0, 12.0, 6.0);
  unused(0.72, 1.0, 1.0, 12.0);
  unused(std::numeric_limits<double>::quiet_NaN(), -1.0, 1.0, 12.0);

  const rgpot::MiePot pot(uniform(10.0, false));
  const AtomMatrix same{{1.0, 1.0, 1.0}, {1.0, 1.0, 1.0}};
  REQUIRE_THROWS_AS(run(pot, same, {1, 1}, cube(20.0), false), std::domain_error);

  // The separation is 1e-24 Angstrom, so r2 is positive and the pair term
  // runs. The closed-form force is not finite.
  const double tiny = 1e-24;
  const double sr = 3.40 / tiny;
  const double rep = std::pow(sr, 12.0);
  const double att = std::pow(sr, 6.0);
  const double fscale =
      prefactor(0.72, 12.0, 6.0) * (12.0 * rep - 6.0 * att) / (tiny * tiny);
  REQUIRE_FALSE(std::isfinite(fscale * tiny));
  const AtomMatrix close{{0.0, 0.0, 0.0}, {tiny, 0.0, 0.0}};
  REQUIRE_THROWS_AS(run(pot, close, {1, 1}, cube(40.0), false), std::domain_error);
}

TEST_CASE("MiePot splits pair energy and virial in half", "[MiePot]") {
  const rgpot::MiePot pot(uniform(8.0, false));
  const AtomMatrix pos{{0.0, 0.0, 0.0}, {3.1, 0.4, -0.2}};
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
  const double dx = 3.1;
  const double dy = 0.4;
  const double dz = -0.2;
  const double r = std::sqrt(dx * dx + dy * dy + dz * dz);
  const double expect = bare(0.72, 3.40, 12.0, 6.0, r);
  const double sr = 3.40 / r;
  const double rep = std::pow(sr, 12.0);
  const double att = std::pow(sr, 6.0);
  const double fscale = prefactor(0.72, 12.0, 6.0) * (12.0 * rep - 6.0 * att) / (r * r);
  const double virial_xx = fscale * dx * dx;
  REQUIRE(std::abs(expect) > 1e-6);
  REQUIRE(std::abs(virial_xx) > 1e-6);
  REQUIRE_THAT(fo.energy, WithinAbs(expect, 1e-12));
  REQUIRE_THAT(per_e[0], WithinAbs(0.5 * expect, 1e-12));
  REQUIRE_THAT(per_e[1], WithinAbs(0.5 * expect, 1e-12));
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
  REQUIRE_THAT(sum[0], WithinAbs(virial_xx, 1e-9));
  REQUIRE_THAT(sum[0], WithinAbs(-volume * fo.stress[0], 1e-9));
  REQUIRE_THAT(sum[1], WithinAbs(-volume * fo.stress[4], 1e-9));
  REQUIRE_THAT(sum[5], WithinAbs(-volume * fo.stress[1], 1e-9));
}

TEST_CASE("MiePot uniform defaults ignore atomic numbers", "[MiePot]") {
  const rgpot::MiePot zero;
  REQUIRE(zero.locality().cutoff == 10.0);
  REQUIRE(zero.locality().pairwise);
  REQUIRE(zero.caps().stress);
  const auto got = run(zero, AtomMatrix{{0.0, 0.0, 0.0}, {3.2, 0.0, 0.0}}, {79, 8}, cube(15.0),
                       true);
  REQUIRE_THAT(got.energy, WithinAbs(0.0, 0.0));
  REQUIRE_THAT(got.forces(0, 0), WithinAbs(0.0, 0.0));
  REQUIRE(got.has_stress == 1);
  REQUIRE_THAT(got.stress[0], WithinAbs(0.0, 0.0));
}

TEST_CASE("MiePot one atom and a null cell are quiet or refused", "[MiePot]") {
  const rgpot::MiePot pot(uniform(4.0, false));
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

TEST_CASE("MiePot 12-6 with the shift matches LJPot", "[MiePot]") {
  rgpot::LJConfig lj;
  lj.u0 = 0.25;
  lj.psi = 2.5;
  lj.cutoff = 7.0;
  rgpot::MieConfig mie;
  mie.epsilon = lj.u0;
  mie.sigma = lj.psi;
  mie.n = 12.0;
  mie.m = 6.0;
  mie.cutoff = lj.cutoff;
  mie.shift = true;
  const rgpot::LJPot left(lj);
  const rgpot::MiePot right(mie);
  const AtomMatrix pos{{0.1, 0.2, 0.3}, {2.4, 0.5, -0.2}, {0.6, 3.2, 1.1}};
  const std::vector<int> z{18, 18, 18};
  const auto cell = cube(18.0);
  const auto a = runLj(left, pos, z, cell, true);
  const auto b = run(right, pos, z, cell, true);
  REQUIRE_THAT(b.energy, WithinAbs(a.energy, 1e-9));
  for (int i = 0; i < 3; ++i) {
    for (int k = 0; k < 3; ++k) {
      REQUIRE_THAT(b.forces(i, k), WithinAbs(a.forces(i, k), 1e-9));
    }
  }
  for (int k = 0; k < 9; ++k) {
    REQUIRE_THAT(b.stress[k], WithinAbs(a.stress[k], 1e-9));
  }
  REQUIRE(a.has_stress == 1);
  REQUIRE(b.has_stress == 1);
}

TEST_CASE("MiePot rejects a finite energy with a non-finite force",
          "[MiePot]") {
  // Separation 1e-24 Angstrom, repulsive exponent 12, cutoff 10.
  rejectNonFiniteForce(12.0, 10.0, 1e-24);
  // Separation 0.0009 Angstrom, repulsive exponent 100, cutoff 5.
  rejectNonFiniteForce(100.0, 5.0, 0.0009);
}

TEST_CASE("MiePot leaves per-atom rows unwritten when the force is not finite",
          "[MiePot]") {
  rgpot::MieConfig cfg;
  cfg.epsilon = 1.0;
  cfg.sigma = 1.0;
  cfg.n = 12.0;
  cfg.m = 6.0;
  cfg.cutoff = 10.0;
  const rgpot::MiePot pot(cfg);
  const double separation = 1e-24;
  const double pos[6] = {0.0, 0.0, 0.0, separation, 0.0, 0.0};
  const int z[2] = {1, 1};
  double box[9] = {40.0, 0.0, 0.0, 0.0, 40.0, 0.0, 0.0, 0.0, 40.0};
  double forces[6];
  for (double &component : forces) {
    component = 3.0;
  }
  double per_e[2];
  double per_v[12];
  for (double &entry : per_e) {
    entry = 7.0;
  }
  for (double &entry : per_v) {
    entry = 9.0;
  }
  rgpot::ForceOut fo;
  fo.energy = 5.0;
  fo.variance = 1.5;
  fo.F = forces;
  fo.has_stress = 1;
  for (double &entry : fo.stress) {
    entry = 4.0;
  }
  const rgpot::ForceInput in{2, pos, z, box, false};
  const rgpot::PerAtomOut atoms{per_e, per_v};
  REQUIRE_THROWS_AS(pot.forcePerAtom(in, &fo, atoms), std::domain_error);
  INFO("per_e0=" << per_e[0] << " per_v0=" << per_v[0]);
  REQUIRE(fo.energy == 5.0);
  REQUIRE(fo.variance == 1.5);
  for (double component : forces) {
    REQUIRE(component == 3.0);
  }
  for (double entry : per_e) {
    REQUIRE(entry == 7.0);
  }
  for (double entry : per_v) {
    REQUIRE(entry == 9.0);
  }
  REQUIRE(fo.has_stress == 1);
  for (double entry : fo.stress) {
    REQUIRE(entry == 4.0);
  }
}

namespace {

constexpr double kMarkEnergy = 5.0;
constexpr double kMarkVariance = 1.5;
constexpr double kMarkForce = 3.0;
constexpr double kMarkAtomEnergy = 7.0;
constexpr double kMarkAtomVirial = 9.0;
constexpr double kMarkStress = 7.0;

void paint(rgpot::ForceOut &fo, double *force, std::size_t nForce, double *atomEnergy,
           std::size_t nAtom, double *atomVirial, std::size_t nVirial) {
  fo.energy = kMarkEnergy;
  fo.variance = kMarkVariance;
  fo.F = force;
  fo.has_stress = 1;
  for (std::size_t i = 0; i < nForce; ++i) {
    force[i] = kMarkForce;
  }
  for (double &entry : fo.stress) {
    entry = kMarkStress;
  }
  for (std::size_t i = 0; i < nAtom; ++i) {
    atomEnergy[i] = kMarkAtomEnergy;
  }
  for (std::size_t i = 0; i < nVirial; ++i) {
    atomVirial[i] = kMarkAtomVirial;
  }
}

void expectPaint(const rgpot::ForceOut &fo, const double *force, std::size_t nForce,
                 const double *atomEnergy, std::size_t nAtom, const double *atomVirial,
                 std::size_t nVirial) {
  REQUIRE(fo.energy == kMarkEnergy);
  REQUIRE(fo.variance == kMarkVariance);
  REQUIRE(fo.has_stress == 1);
  for (double entry : fo.stress) {
    REQUIRE(entry == kMarkStress);
  }
  for (std::size_t i = 0; i < nForce; ++i) {
    REQUIRE(force[i] == kMarkForce);
  }
  for (std::size_t i = 0; i < nAtom; ++i) {
    REQUIRE(atomEnergy[i] == kMarkAtomEnergy);
  }
  for (std::size_t i = 0; i < nVirial; ++i) {
    REQUIRE(atomVirial[i] == kMarkAtomVirial);
  }
}

template <typename Ex>
void throwOnFlat(const rgpot::MiePot &pot, const double *pos, std::size_t n, const int *z,
                 double *box, bool stress) {
  std::vector<double> force(3 * n, 0.0);
  std::vector<double> atomEnergy(n, 0.0);
  std::vector<double> atomVirial(6 * n, 0.0);
  rgpot::ForceOut fo;
  paint(fo, force.data(), force.size(), atomEnergy.data(), n, atomVirial.data(), atomVirial.size());
  const rgpot::ForceInput in{n, pos, z, box, stress};
  const rgpot::PerAtomOut atoms{atomEnergy.data(), atomVirial.data()};
  REQUIRE_THROWS_AS(pot.forceImpl(in, &fo), Ex);
  expectPaint(fo, force.data(), force.size(), atomEnergy.data(), n, atomVirial.data(),
              atomVirial.size());
  paint(fo, force.data(), force.size(), atomEnergy.data(), n, atomVirial.data(), atomVirial.size());
  REQUIRE_THROWS_AS(pot.forcePerAtom(in, &fo, atoms), Ex);
  expectPaint(fo, force.data(), force.size(), atomEnergy.data(), n, atomVirial.data(),
              atomVirial.size());
}

template <typename Ex>
void throwOnCall(rgpot::MiePot &pot, const double *pos, std::size_t n, const int *z,
                 const double *box) {
  AtomMatrix placed(n, 3);
  std::memcpy(placed.data(), pos, 3 * n * sizeof(double));
  std::vector<int> species(z, z + n);
  std::array<std::array<double, 3>, 3> cell{};
  std::memcpy(&cell, box, sizeof(cell));
  REQUIRE_THROWS_AS(pot(placed, species, cell), Ex);
}

} // namespace

TEST_CASE("MiePot guard throws leave every caller output in place", "[MiePot]") {
  const rgpot::MiePot uniformPot(uniform(10.0, false));
  const double pos[6] = {0.0, 0.0, 0.0, 2.0, 0.0, 0.0};
  const int z[2] = {1, 1};
  double box[9] = {40.0, 0.0, 0.0, 0.0, 40.0, 0.0, 0.0, 0.0, 40.0};

  // A null cell is rejected before compute. operator() takes the cell by
  // reference, so this guard is the flat entry points.
  throwOnFlat<std::invalid_argument>(uniformPot, pos, 2, z, nullptr, false);

  double forces[6];
  double perEnergy[2];
  double perVirial[12];
  rgpot::ForceOut fo;
  paint(fo, forces, 6, perEnergy, 2, perVirial, 12);
  fo.F = nullptr;
  const rgpot::ForceInput badForce{2, pos, z, box, false};
  const rgpot::PerAtomOut atoms{perEnergy, perVirial};
  REQUIRE_THROWS_AS(uniformPot.forceImpl(badForce, &fo), std::invalid_argument);
  REQUIRE(fo.energy == kMarkEnergy);
  REQUIRE(fo.variance == kMarkVariance);
  REQUIRE(fo.has_stress == 1);
  for (double entry : fo.stress) {
    REQUIRE(entry == kMarkStress);
  }
  for (double entry : perEnergy) {
    REQUIRE(entry == kMarkAtomEnergy);
  }
  for (double entry : perVirial) {
    REQUIRE(entry == kMarkAtomVirial);
  }
  paint(fo, forces, 6, perEnergy, 2, perVirial, 12);
  fo.F = nullptr;
  REQUIRE_THROWS_AS(uniformPot.forcePerAtom(badForce, &fo, atoms), std::invalid_argument);
  REQUIRE(fo.energy == kMarkEnergy);
  REQUIRE(fo.has_stress == 1);
  for (double entry : fo.stress) {
    REQUIRE(entry == kMarkStress);
  }

  REQUIRE_THROWS_AS(uniformPot.forceImpl(badForce, nullptr), std::invalid_argument);
  REQUIRE_THROWS_AS(uniformPot.forcePerAtom(badForce, nullptr, atoms), std::invalid_argument);

  rgpot::MieConfig table;
  table.cutoff = 6.0;
  table.pairs.push_back({11, 17, 0.5, 2.8, 12.0, 6.0});
  rgpot::MiePot speciesPot(table);
  const int missing[2] = {11, 11};
  throwOnFlat<std::invalid_argument>(speciesPot, pos, 2, missing, box, true);
  throwOnCall<std::invalid_argument>(speciesPot, pos, 2, missing, box);
}

TEST_CASE("MiePot domain_error leaves every caller output in place", "[MiePot]") {
  const double near[6] = {0.0, 0.0, 0.0, 1e-24, 0.0, 0.0};
  const double wider[6] = {0.0, 0.0, 0.0, 0.0009, 0.0, 0.0};
  const int z[2] = {1, 1};
  double box[9] = {40.0, 0.0, 0.0, 0.0, 40.0, 0.0, 0.0, 0.0, 40.0};

  rgpot::MieConfig twelve;
  twelve.epsilon = 1.0;
  twelve.sigma = 1.0;
  twelve.n = 12.0;
  twelve.m = 6.0;
  twelve.cutoff = 10.0;
  rgpot::MiePot pot12(twelve);
  throwOnFlat<std::domain_error>(pot12, near, 2, z, box, false);
  throwOnCall<std::domain_error>(pot12, near, 2, z, box);
  throwOnFlat<std::domain_error>(pot12, near, 2, z, box, true);

  rgpot::MieConfig steep;
  steep.epsilon = 1.0;
  steep.sigma = 1.0;
  steep.n = 100.0;
  steep.m = 6.0;
  steep.cutoff = 5.0;
  rgpot::MiePot pot100(steep);
  throwOnFlat<std::domain_error>(pot100, wider, 2, z, box, false);
  throwOnCall<std::domain_error>(pot100, wider, 2, z, box);
  throwOnFlat<std::domain_error>(pot100, wider, 2, z, box, true);
}

TEST_CASE("MiePot forcePerAtom rejects a finite force with a non-finite virial",
          "[MiePot]") {
  rgpot::MieConfig cfg;
  cfg.epsilon = 1.0;
  cfg.sigma = 1.399705e+26;
  cfg.n = 12.0;
  cfg.m = 6.0;
  // Radius 4 with cutoff 4.25 keeps every centre pair inside the cutoff
  // and every neighbour-neighbour chord outside it.
  cfg.cutoff = 4.25;
  cfg.shift = false;
  rgpot::MiePot pot(cfg);
  const int n = 6;
  AtomMatrix pos(static_cast<std::size_t>(n), 3);
  pos(0, 0) = 0.0;
  pos(0, 1) = 0.0;
  pos(0, 2) = 0.0;
  for (int k = 0; k < 5; ++k) {
    const double angle = 2.0 * std::acos(-1.0) * static_cast<double>(k) / 5.0;
    pos(static_cast<std::size_t>(k + 1), 0) = 4.0 * std::cos(angle);
    pos(static_cast<std::size_t>(k + 1), 1) = 4.0 * std::sin(angle);
    pos(static_cast<std::size_t>(k + 1), 2) = 0.0;
    const double x = pos(static_cast<std::size_t>(k + 1), 0);
    const double y = pos(static_cast<std::size_t>(k + 1), 1);
    REQUIRE(x * x + y * y <= cfg.cutoff * cfg.cutoff);
  }
  for (int a = 1; a < 5; ++a) {
    for (int b = a + 1; b <= 5; ++b) {
      const double dx = pos(static_cast<std::size_t>(a), 0) - pos(static_cast<std::size_t>(b), 0);
      const double dy = pos(static_cast<std::size_t>(a), 1) - pos(static_cast<std::size_t>(b), 1);
      REQUIRE(dx * dx + dy * dy > cfg.cutoff * cfg.cutoff);
    }
  }
  const int z[6] = {1, 1, 1, 1, 1, 1};
  double box[9] = {400.0, 0.0, 0.0, 0.0, 400.0, 0.0, 0.0, 0.0, 400.0};
  const double closed = bare(1.0, cfg.sigma, 12.0, 6.0, 4.0);
  REQUIRE(std::isfinite(5.0 * closed));
  const double sr = cfg.sigma / 4.0;
  const double rep = std::pow(sr, 12.0);
  const double att = std::pow(sr, 6.0);
  const double fscale = prefactor(1.0, 12.0, 6.0) * (12.0 * rep - 6.0 * att) / 16.0;
  double virialXx = 0.0;
  for (int k = 0; k < 5; ++k) {
    const double angle = 2.0 * std::acos(-1.0) * static_cast<double>(k) / 5.0;
    const double dx = -4.0 * std::cos(angle);
    const double dy = -4.0 * std::sin(angle);
    REQUIRE(std::isfinite(fscale * dx));
    REQUIRE(std::isfinite(fscale * dy));
    virialXx += 0.5 * fscale * dx * dx;
  }
  REQUIRE_FALSE(std::isfinite(virialXx));

  std::vector<double> force(3 * n, 0.0);
  std::vector<double> atomEnergy(n, 0.0);
  std::vector<double> atomVirial(6 * n, 0.0);
  rgpot::ForceOut fo;
  paint(fo, force.data(), force.size(), atomEnergy.data(), n, atomVirial.data(), atomVirial.size());
  const rgpot::ForceInput in{static_cast<std::size_t>(n), pos.data(), z, box, false};
  const rgpot::PerAtomOut atoms{atomEnergy.data(), atomVirial.data()};
  REQUIRE_THROWS_AS(pot.forcePerAtom(in, &fo, atoms), std::domain_error);
  expectPaint(fo, force.data(), force.size(), atomEnergy.data(), n, atomVirial.data(),
              atomVirial.size());

  paint(fo, force.data(), force.size(), atomEnergy.data(), n, atomVirial.data(), atomVirial.size());
  const rgpot::ForceInput stressed{static_cast<std::size_t>(n), pos.data(), z, box, true};
  REQUIRE_THROWS_AS(pot.forceImpl(stressed, &fo), std::domain_error);
  expectPaint(fo, force.data(), force.size(), atomEnergy.data(), n, atomVirial.data(),
              atomVirial.size());

  std::vector<int> species(z, z + n);
  const auto returned = pot(pos, species, cube(400.0));
  REQUIRE(std::isfinite(std::get<0>(returned)));
}

TEST_CASE("MiePot rejects a finite force when only the stress is not finite", "[MiePot]") {
  rgpot::MieConfig cfg;
  cfg.epsilon = 1.0;
  cfg.sigma = 1.0e22;
  cfg.n = 12.0;
  cfg.m = 6.0;
  cfg.cutoff = 2.0e-3;
  cfg.shift = false;
  rgpot::MiePot pot(cfg);
  const double r = 1.0e-3;
  const double side = 6.0e-3;
  const double pos[6] = {0.0, 0.0, 0.0, r, 0.0, 0.0};
  const int z[2] = {1, 1};
  double box[9] = {side, 0.0, 0.0, 0.0, side, 0.0, 0.0, 0.0, side};
  const double energy = bare(1.0, cfg.sigma, 12.0, 6.0, r);
  const double sr = cfg.sigma / r;
  const double rep = std::pow(sr, 12.0);
  const double att = std::pow(sr, 6.0);
  const double fscale = prefactor(1.0, 12.0, 6.0) * (12.0 * rep - 6.0 * att) / (r * r);
  const double force = fscale * r;
  const double virial = 0.5 * fscale * r * r;
  const double volume = side * side * side;
  const double stress = -(fscale * r * r) / volume;
  REQUIRE(std::isfinite(energy));
  REQUIRE(std::isfinite(force));
  REQUIRE(std::isfinite(virial));
  REQUIRE(volume > 0.0);
  REQUIRE_FALSE(std::isfinite(stress));

  throwOnFlat<std::domain_error>(pot, pos, 2, z, box, true);

  double quietForce[6] = {};
  rgpot::ForceOut quiet;
  quiet.F = quietForce;
  const rgpot::ForceInput forceOnly{2, pos, z, box, false};
  pot.forceImpl(forceOnly, &quiet);
  REQUIRE(std::isfinite(quiet.energy));
  REQUIRE(std::isfinite(quietForce[0]));
  REQUIRE(quiet.has_stress == 0);

  AtomMatrix placed{{0.0, 0.0, 0.0}, {r, 0.0, 0.0}};
  const auto returned = pot(placed, std::vector<int>{1, 1}, cube(side));
  REQUIRE(std::isfinite(std::get<0>(returned)));
}
