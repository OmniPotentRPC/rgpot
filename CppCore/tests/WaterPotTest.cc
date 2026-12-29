// MIT License
// Copyright 2023--present rgpot developers

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <limits>
#include <memory>
#include <stdexcept>
#include <thread>
#include <vector>

#include <catch2/catch_all.hpp>

#include "CoincidentAtoms.hpp"
#include "rgpot/Water/WaterPots.hpp"
#include "rgpot/Water/ccl.hpp"
#include "rgpot/Water/potential_base.hpp"
#include "rgpot/Water/tip4p_ccl.hpp"
#include "rgpot/Water/zhu_philpott.hpp"

using Catch::Matchers::WithinAbs;

namespace {

// One flexible water, off the TIP4P equilibrium geometry, in a cell
// larger than the 8.5 angstrom cutoff. Order is H, H, O.
rgpot::types::AtomMatrix waterPositions() {
  rgpot::types::AtomMatrix positions(3, 3);
  const double xyz[3][3] = {
      {0.80, 0.10, 0.50},
      {-0.70, 0.05, 0.55},
      {0.0, 0.0, 0.0},
  };
  for (int i = 0; i < 3; ++i) {
    for (int k = 0; k < 3; ++k) {
      positions(i, k) = xyz[i][k];
    }
  }
  return positions;
}

const std::array<std::array<double, 3>, 3> kBox = {{
    {40.0, 0.0, 0.0},
    {0.0, 40.0, 0.0},
    {0.0, 0.0, 40.0},
}};

double maxForce(const rgpot::types::AtomMatrix &forces) {
  double worst = 0.0;
  for (std::size_t i = 0; i < forces.rows(); ++i) {
    const double n2 = forces(i, 0) * forces(i, 0) +
                      forces(i, 1) * forces(i, 1) + forces(i, 2) * forces(i, 2);
    worst = std::max(worst, std::sqrt(n2));
  }
  return worst;
}

void requireNetForce(const rgpot::types::AtomMatrix &forces) {
  double sum[3] = {0.0, 0.0, 0.0};
  for (std::size_t i = 0; i < forces.rows(); ++i) {
    sum[0] += forces(i, 0);
    sum[1] += forces(i, 1);
    sum[2] += forces(i, 2);
  }
  REQUIRE_THAT(sum[0], WithinAbs(0.0, 1e-8));
  REQUIRE_THAT(sum[1], WithinAbs(0.0, 1e-8));
  REQUIRE_THAT(sum[2], WithinAbs(0.0, 1e-8));
}

class PtLjProbe : public forcefields::PotentialBase {
public:
  void eval(int nAtoms, double positions[], double forces[], double &energy,
            double const periods[], bool const fixed[]) {
    computePt(nAtoms, positions, forces, energy, periods, fixed);
  }
};

} // namespace

TEST_CASE("TIP4P energy and force on one distorted water", "[water]") {
  rgpot::TIP4PPot pot(rgpot::WaterConfig{});
  const std::vector<int> types = {1, 1, 8};
  const auto [energy, forces, variance] = pot(waterPositions(), types, kBox);
  std::printf("TIP4P_ENERGY %.12f TIP4P_MAX_FORCE %.12f\n", energy,
              maxForce(forces));
  REQUIRE_THAT(energy, WithinAbs(0.141344038570, 1e-9));
  REQUIRE_THAT(maxForce(forces), WithinAbs(4.479603395144, 1e-6));
  REQUIRE(variance == 0.0);
  REQUIRE(pot.config().cutoff == 8.5);
  REQUIRE(pot.config().switching_width == 1.0);
  REQUIRE(pot.paramsKey() != 0);
  REQUIRE(pot.getType() == rgpot::PotType::TIP4P);
  requireNetForce(forces);
  const auto [again, forces2, variance2] = pot(waterPositions(), types, kBox);
  REQUIRE_THAT(again, WithinAbs(energy, 0.0));
  (void)forces2;
  (void)variance2;
}

TEST_CASE("SPC/E energy and force on one distorted water", "[water]") {
  rgpot::SPCEPot pot(rgpot::WaterConfig{});
  const std::vector<int> types = {1, 1, 8};
  const auto [energy, forces, variance] = pot(waterPositions(), types, kBox);
  std::printf("SPCE_ENERGY %.12f SPCE_MAX_FORCE %.12f\n", energy,
              maxForce(forces));
  REQUIRE_THAT(energy, WithinAbs(0.532963694950, 1e-9));
  REQUIRE_THAT(maxForce(forces), WithinAbs(8.458875831491, 1e-6));
  REQUIRE(variance == 0.0);
  REQUIRE(pot.paramsKey() != 0);
  REQUIRE(pot.getType() == rgpot::PotType::SPCE);
  requireNetForce(forces);
  rgpot::TIP4PPot tip(rgpot::WaterConfig{});
  const auto [tipEnergy, tipForces, tipVar] =
      tip(waterPositions(), types, kBox);
  REQUIRE(energy != tipEnergy);
  (void)tipForces;
  (void)tipVar;
}

TEST_CASE("TIP4P-Pt energy on one water and one platinum", "[water]") {
  // The mirror plane is z = 0, the plane of the top platinum layer.
  // The water sits above that plane.
  rgpot::types::AtomMatrix positions(4, 3);
  positions(0, 0) = 0.80;
  positions(0, 1) = 0.10;
  positions(0, 2) = 2.50;
  positions(1, 0) = -0.70;
  positions(1, 1) = 0.05;
  positions(1, 2) = 2.55;
  positions(2, 0) = 0.0;
  positions(2, 1) = 0.0;
  positions(2, 2) = 2.0;
  positions(3, 0) = 0.0;
  positions(3, 1) = 0.0;
  positions(3, 2) = 0.0;
  const std::vector<int> types = {1, 1, 8, 78};
  rgpot::TIP4PPtPot pot(rgpot::WaterConfig{});
  const auto [energy, forces, variance] = pot(positions, types, kBox);
  std::printf("TIP4P_PT_ENERGY %.12f TIP4P_PT_MAX_FORCE %.12f\n", energy,
              maxForce(forces));
  REQUIRE_THAT(energy, WithinAbs(1.642427227258, 1e-9));
  REQUIRE_THAT(maxForce(forces), WithinAbs(15.396689248363, 1e-6));
  REQUIRE(variance == 0.0);
  REQUIRE(pot.paramsKey() != 0);
  REQUIRE(pot.getType() == rgpot::PotType::TIP4PPt);
  for (std::size_t i = 0; i < forces.rows(); ++i) {
    REQUIRE(std::isfinite(forces(i, 0)));
    REQUIRE(std::isfinite(forces(i, 1)));
    REQUIRE(std::isfinite(forces(i, 2)));
  }
}

namespace {

/// Energy of the atoms @p pos with atomic numbers @p z, or none when null.
double energyOf(const auto &pot, const std::vector<double> &pos, const int *z) {
  const double box[9] = {40, 0, 0, 0, 40, 0, 0, 0, 40};
  std::vector<double> forces(pos.size(), 0.0);
  rgpot::ForceOut out{};
  out.F = forces.data();
  pot.forceImpl(
      {.nAtoms = pos.size() / 3, .pos = pos.data(), .atmnrs = z, .box = box},
      &out);
  return out.energy;
}

void requireRefused(const auto &pot, const std::vector<double> &pos,
                    const std::vector<std::vector<int>> &orders) {
  for (const auto &z : orders) {
    INFO("atomic numbers " << Catch::rangeToString(z));
    CHECK_THROWS_AS(energyOf(pot, pos, z.data()), std::invalid_argument);
  }
}

} // namespace

TEST_CASE("A water potential refuses atoms out of its order",
          "[water][elements]") {
  // Two molecules, H H H H O O, 3 angstrom apart.
  const std::vector<double> water = {0.80, 0.10, 0.50, -0.70, 0.05, 0.55,
                                     3.80, 0.10, 0.50, 2.30,  0.05, 0.55,
                                     0.0,  0.0,  0.0,  3.0,   0.0,  0.0};
  const std::vector<int> right = {1, 1, 1, 1, 8, 8};
  const std::vector<std::vector<int>> wrong = {
      {8, 1, 1, 8, 1, 1}, {1, 1, 8, 1, 1, 8},  {8, 8, 1, 1, 1, 1},
      {1, 1, 1, 1, 1, 1}, {1, 1, 1, 1, 8, 16}, {1, 1, 1, 9, 8, 8},
      {0, 1, 1, 1, 8, 8}};
  const auto check = [&](const auto &pot) {
    const double energy = energyOf(pot, water, right.data());
    REQUIRE(std::isfinite(energy));
    // A caller that names no element answers for the order.
    REQUIRE(energyOf(pot, water, nullptr) == energy);
    requireRefused(pot, water, wrong);
  };
  SECTION("TIP4P") { check(rgpot::TIP4PPot{}); }
  SECTION("SPC/E") { check(rgpot::SPCEPot{}); }
  SECTION("TIP4P-Pt") {
    const rgpot::TIP4PPtPot pot;
    const std::vector<double> pos = {0.80, 0.10, 2.50, -0.70, 0.05, 2.55,
                                     0.0,  0.0,  2.0,  0.0,   0.0,  0.0};
    const std::vector<int> z = {1, 1, 8, 78};
    REQUIRE(std::isfinite(energyOf(pot, pos, z.data())));
    requireRefused(pot, pos,
                   {{1, 6, 8, 78},
                    {1, 8, 1, 78},
                    {8, 1, 1, 78},
                    {1, 1, 78, 8},
                    {1, 1, 8, 79},
                    {1, 1, 8, 1},
                    {78, 1, 1, 8},
                    {1, 1, 1, 8},
                    {8, 78, 78, 78}});
    REQUIRE_THROWS_AS(energyOf(pot, pos, nullptr), std::invalid_argument);
  }
}

TEST_CASE("computePt keeps an LJ pair when one atom is fixed", "[water][pt]") {
  auto evalPair = [](bool fixed0, bool fixed1) {
    PtLjProbe pot;
    double positions[6] = {0.0, 0.0, 0.0, 3.0, 0.0, 0.0};
    double periods[3] = {40.0, 40.0, 40.0};
    bool fixed[2] = {fixed0, fixed1};
    std::array<double, 6> forces{};
    double energy = 0.0;
    pot.eval(2, positions, forces.data(), energy, periods, fixed);
    return std::pair<double, std::array<double, 6>>{energy, forces};
  };
  const auto free = evalPair(false, false);
  REQUIRE(free.first != 0.0);
  REQUIRE(free.second[0] != 0.0);
  REQUIRE(free.second[0] == -free.second[3]);
  REQUIRE(free.second[1] == 0.0);
  REQUIRE(free.second[2] == 0.0);

  const auto fix0 = evalPair(true, false);
  const auto fix1 = evalPair(false, true);
  REQUIRE(fix0.first == free.first);
  REQUIRE(fix1.first == free.first);
  REQUIRE(fix0.second == free.second);
  REQUIRE(fix1.second == free.second);

  const auto both = evalPair(true, true);
  REQUIRE(both.first == 0.0);
  for (double component : both.second) {
    REQUIRE(component == 0.0);
  }
}

TEST_CASE("Two fixed molecules of water add no pair energy", "[water]") {
  forcefields::Tip4p kernel(8.5, 1.0);
  const forcefields::Cell cell{40, 0, 0, 0, 40, 0, 0, 0, 40};
  // The molecule of waterPositions() twice, 3 angstrom apart: H, H, H, H, O, O.
  const double pos[18] = {0.80, 0.10, 0.50, -0.70, 0.05, 0.55, 3.80, 0.10, 0.50,
                          2.30, 0.05, 0.55, 0.0,   0.0,  0.0,  3.0,  0.0,  0.0};
  const auto energyWith = [&](bool first, bool second) {
    const bool fixed[6] = {first, first, second, second, first, second};
    double forces[18] = {};
    double energy = 0.0;
    kernel.computeHH_O_(6, pos, forces, energy, cell, fixed);
    return energy;
  };
  double alone = 0.0;
  double forces[9] = {};
  const double one[9] = {0.80, 0.10, 0.50, -0.70, 0.05, 0.55, 0.0, 0.0, 0.0};
  kernel.computeHH_O_(3, one, forces, alone, cell);
  const double free = energyWith(false, false);
  REQUIRE(std::abs(free - 2.0 * alone) > 1e-3);
  REQUIRE(energyWith(true, false) == free);
  REQUIRE(energyWith(false, true) == free);
  // The intramolecular terms of both molecules are left.
  REQUIRE_THAT(energyWith(true, true), WithinAbs(2.0 * alone, 1e-12));
}

TEST_CASE("A water potential refuses a cutoff and a width that do not fit",
          "[water]") {
  const double nan = std::numeric_limits<double>::quiet_NaN();
  const double inf = std::numeric_limits<double>::infinity();
  const std::vector<rgpot::WaterConfig> bad = {
      {1.0, 2.0}, {8.5, -1.0}, {0.0, 0.0}, {-2.0, -3.0},
      {nan, 1.0}, {8.5, nan},  {inf, 1.0}, {inf, inf}};
  for (const rgpot::WaterConfig &config : bad) {
    INFO("cutoff " << config.cutoff << " width " << config.switching_width);
    REQUIRE_THROWS_AS(rgpot::TIP4PPot(config), std::invalid_argument);
    REQUIRE_THROWS_AS(rgpot::SPCEPot(config), std::invalid_argument);
    REQUIRE_THROWS_AS(rgpot::TIP4PPtPot(config), std::invalid_argument);
  }
  REQUIRE_NOTHROW(rgpot::TIP4PPot(rgpot::WaterConfig{8.5, 0.0}));
  REQUIRE_NOTHROW(rgpot::TIP4PPot(rgpot::WaterConfig{8.5, 8.5}));
}

TEST_CASE("Ccl::computeHH_O_ handles null fixed mask without crashing",
          "[water]") {
  forcefields::Ccl ccl;
  double pos[9] = {0.80, 0.10, 0.50, -0.70, 0.05, 0.55, 0.0, 0.0, 0.0};
  double forces[9] = {};
  double energy = 0.0;
  double box[3] = {40.0, 40.0, 40.0};
  ccl.computeHH_O_(3, pos, forces, energy, box);
  REQUIRE(std::isfinite(energy));
  REQUIRE(energy > 0.0);
}

TEST_CASE("ZhuPhilpott copy and assignment preserve cutoff and switching width",
          "[water]") {
  forcefields::ZhuPhilpott<> src(9.25, 1.75);
  forcefields::ZhuPhilpott<> copied(src);
  CHECK_THAT(copied.getCutoff(), WithinAbs(9.25, 1e-12));
  CHECK_THAT(copied.getSwitchingWidth(), WithinAbs(1.75, 1e-12));

  forcefields::ZhuPhilpott<> assigned(5.0, 0.5);
  assigned = src;
  CHECK_THAT(assigned.getCutoff(), WithinAbs(9.25, 1e-12));
  CHECK_THAT(assigned.getSwitchingWidth(), WithinAbs(1.75, 1e-12));
}

TEST_CASE("Water potentials are thread-safe across distinct boxes", "[water]") {
  rgpot::TIP4PPot tip4p(rgpot::WaterConfig{});
  rgpot::SPCEPot spce(rgpot::WaterConfig{});
  const std::vector<int> types = {1, 1, 8};
  const auto pos = waterPositions();
  const auto [ref_t, ref_ft, ref_vt] = tip4p(pos, types, kBox);
  const auto [ref_s, ref_fs, ref_vs] = spce(pos, types, kBox);
  (void)ref_ft;
  (void)ref_vt;
  (void)ref_fs;
  (void)ref_vs;

  std::vector<std::thread> threads;
  std::atomic<int> failures{0};
  for (int t = 0; t < 4; ++t) {
    threads.emplace_back([&, t]() {
      auto box = kBox;
      box[0][0] = 35.0 + t * 2.0;
      box[1][1] = 35.0 + t * 2.0;
      box[2][2] = 35.0 + t * 2.0;
      for (int iter = 0; iter < 50; ++iter) {
        const auto [e1, f1, v1] = tip4p(pos, types, box);
        const auto [e2, f2, v2] = spce(pos, types, box);
        (void)f1;
        (void)v1;
        (void)f2;
        (void)v2;
        if (std::abs(e1 - ref_t) > 1e-9 || std::abs(e2 - ref_s) > 1e-9) {
          failures.fetch_add(1, std::memory_order_relaxed);
        }
      }
    });
  }
  for (auto &th : threads) {
    th.join();
  }
  REQUIRE(failures.load() == 0);
}

TEST_CASE("A water potential refuses two atoms on one point",
          "[water][coincident]") {
  coincident::System two;
  two.positions = {0.96, 0.0,  0.0, -0.24, 0.93, 0.0, 3.96, 0.1, 0.2,
                   2.76, 1.03, 0.2, 0.0,   0.0,  0.0, 3.0,  0.1, 0.2};
  two.numbers = {1, 1, 1, 1, 8, 8};
  two.box = {20.0, 0.0, 0.0, 0.0, 20.0, 0.0, 0.0, 0.0, 20.0};
  const rgpot::WaterConfig config;
  coincident::requireAllRefused(
      "TIP4P", [&] { return std::make_unique<rgpot::TIP4PPot>(config); }, two);
  coincident::requireAllRefused(
      "SPC/E", [&] { return std::make_unique<rgpot::SPCEPot>(config); }, two);
  // The metal is a mirror in the plane z = 0.
  for (std::size_t atom = 0; atom < 6; ++atom) {
    two.positions[3 * atom + 2] += 2.5;
  }
  two.positions.insert(two.positions.end(), {1.0, 1.0, -3.0, 3.7, 1.0, -3.0});
  two.numbers.insert(two.numbers.end(), {78, 78});
  coincident::requireAllRefused(
      "TIP4P-Pt", [&] { return std::make_unique<rgpot::TIP4PPtPot>(config); },
      two);
}
