// MIT License
// Copyright 2023--present rgpot developers
//
// dftd4 ISO C API smoke (dftd4.h). Golden pins live on rgpot-0r9w.
// This suite only checks that D4Pot evaluates the same water fixture as
// D3Pot, that the explicit ATM (mdb) flag changes the energy, and that
// charge is forwarded to the C API.

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <iterator>
#include <regex>
#include <stdexcept>
#include <string>
#include <tuple>
#include <type_traits>
#include <vector>

#include "CoincidentAtoms.hpp"
#include "rgpot/D4Pot/D4Pot.hpp"
#include "rgpot/stress.hpp"
#include "rgpot/types/AtomMatrix.hpp"
#ifdef RGPOT_HAS_CACHE
#include "rgpot/PotentialCache.hpp"
#include <rocksdb/options.h>
#endif

using rgpot::types::AtomMatrix;
using Catch::Matchers::WithinAbs;

// Water (A): O + 2H -- same fixture as D3PotTest
static const double kWaterPos[] = {
    0.00000000, 0.00000000,  0.11779000,  // O
    0.00000000, 0.75545000,  -0.47116000, // H
    0.00000000, -0.75545000, -0.47116000  // H
};
static const int kWaterZ[] = {8, 1, 1};

static void fill_water(AtomMatrix &positions, std::vector<int> &atmtypes,
                       std::array<std::array<double, 3>, 3> &box) {
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j)
      positions(static_cast<size_t>(i), static_cast<size_t>(j)) =
          kWaterPos[i * 3 + j];
  atmtypes.assign(kWaterZ, kWaterZ + 3);
  box = {{{100.0, 0.0, 0.0}, {0.0, 100.0, 0.0}, {0.0, 0.0, 100.0}}};
}

TEST_CASE("D4 stress is opt-in and matches triclinic strain", "[d4][stress]") {
  std::vector<double> positions(std::begin(kWaterPos), std::end(kWaterPos));
  std::vector<int> numbers(std::begin(kWaterZ), std::end(kWaterZ));
  // Every image of the molecule lies past dftd4's real-space cutoffs (60
  // bohr for the pair term), which it applies without smoothing. A denser
  // cell moves image pairs across them under strain and the energy steps.
  std::array<double, 9> box = {
      40.0, 0.7, -0.2, 5.0, 38.0, 0.5, -3.0, 4.0, 39.0};
  auto evaluate = [&](const std::vector<double> &pos,
                      const std::array<double, 9> &cell, bool stress) {
    rgpot::D4Pot pot(rgpot::D4Config{.periodic = true});
    std::vector<double> forces(pos.size());
    rgpot::ForceOut out{};
    out.F = forces.data();
    rgpot::ForceInput in{
        numbers.size(), pos.data(), numbers.data(), cell.data()};
    in.compute_stress = stress;
    pot.forceImpl(in, &out);
    return std::pair{out, forces};
  };
  const auto [plain, plain_forces] = evaluate(positions, box, false);
  const auto [analytic, analytic_forces] = evaluate(positions, box, true);
  REQUIRE(plain.has_stress == 0);
  REQUIRE(analytic.has_stress == 1);
  REQUIRE(plain.energy == analytic.energy);
  REQUIRE(plain_forces == analytic_forces);

  constexpr int rows[6] = {0, 1, 2, 1, 0, 0};
  constexpr int cols[6] = {0, 1, 2, 2, 2, 1};
  constexpr int slots[6] = {0, 4, 8, 5, 2, 1};
  constexpr double step = 1e-5;
  const double volume = rgpot::cellVolume(box.data());
  double largest = 0.0;
  double error = 0.0;
  for (int component = 0; component < 6; ++component) {
    double energies[2]{};
    for (int side = 0; side < 2; ++side) {
      const double delta = side == 0 ? -step : step;
      double transform[9] = {1, 0, 0, 0, 1, 0, 0, 0, 1};
      const int a = rows[component];
      const int b = cols[component];
      if (a == b) {
        transform[3 * a + b] += delta;
      } else {
        transform[3 * a + b] += 0.5 * delta;
        transform[3 * b + a] += 0.5 * delta;
      }
      auto apply = [&](const double *source, double *target,
                       std::size_t count) {
        for (std::size_t i = 0; i < count; ++i) {
          for (int c = 0; c < 3; ++c) {
            target[3 * i + c] =
                source[3 * i] * transform[c] +
                source[3 * i + 1] * transform[3 + c] +
                source[3 * i + 2] * transform[6 + c];
          }
        }
      };
      std::vector<double> moved(positions.size());
      std::array<double, 9> strained{};
      apply(positions.data(), moved.data(), numbers.size());
      apply(box.data(), strained.data(), 3);
      energies[side] = evaluate(moved, strained, false).first.energy;
    }
    const double numerical =
        (energies[1] - energies[0]) / (2.0 * step * volume);
    const double value = analytic.stress[slots[component]];
    largest = std::max(largest, std::abs(value));
    error = std::max(error, std::abs(value - numerical));
  }
  const double relative = error / std::max(largest, 1e-20);
  std::cout << "STRESS_ERROR D4 " << relative << '\n';
  REQUIRE(relative <= 1e-5);
}

TEST_CASE("D4Pot is a Potential and PotentialConfig.d4 keeps its defaults",
          "[d4][schema]") {
  STATIC_REQUIRE(
      std::is_base_of_v<rgpot::Potential<rgpot::D4Pot>, rgpot::D4Pot>);
  std::ifstream in("CppCore/rgpot/rpc/Potentials.capnp");
  REQUIRE(in);
  const std::string schema((std::istreambuf_iterator<char>(in)),
                           std::istreambuf_iterator<char>());
  // Upstream aligns the arm columns, so match any run of blanks.
  REQUIRE(std::regex_search(schema, std::regex(R"(\bd4\s+@13\s*:D4Params;)")));
  const auto begin = schema.find("struct D4Params {");
  REQUIRE(begin != std::string::npos);
  const std::string params =
      schema.substr(begin, schema.find('}', begin) - begin);
  const rgpot::D4Config defaults;
  REQUIRE(defaults.functional == "pbe");
  REQUIRE(std::regex_search(
      params, std::regex(R"(functional\s+@0\s*:Text\s*=\s*"pbe";)")));
  REQUIRE(defaults.charge == 0.0);
  REQUIRE(std::regex_search(
      params, std::regex(R"(charge\s+@1\s*:Float64\s*=\s*0\.0;)")));
  REQUIRE(defaults.atm);
  REQUIRE(
      std::regex_search(params, std::regex(R"(atm\s+@2\s*:Bool\s*=\s*true;)")));
}

TEST_CASE("D4Pot default is PBE charge 0 with ATM on", "[d4][config]") {
  rgpot::D4Pot pot;
  REQUIRE(pot.getType() == rgpot::PotType::D4);
  REQUIRE(pot.config().functional == "pbe");
  REQUIRE(pot.config().charge == 0.0);
  REQUIRE(pot.config().atm);
}

TEST_CASE("D4Pot rejects an empty functional key", "[d4][config]") {
  rgpot::D4Config cfg;
  cfg.functional.clear();
  REQUIRE_THROWS_AS(rgpot::D4Pot(cfg), std::invalid_argument);
}

TEST_CASE("D4Pot water energy is finite and ATM flips it", "[d4][atm]") {
  AtomMatrix positions(3, 3);
  std::vector<int> atmtypes;
  std::array<std::array<double, 3>, 3> box{};
  fill_water(positions, atmtypes, box);

  rgpot::D4Config on;
  on.functional = "pbe";
  on.charge = 0.0;
  on.atm = true;
  rgpot::D4Config off = on;
  off.atm = false;

  rgpot::D4Pot pot_on(on);
  rgpot::D4Pot pot_off(off);
  auto [e_on, f_on, v_on] = pot_on(positions, atmtypes, box);
  auto [e_off, f_off, v_off] = pot_off(positions, atmtypes, box);
  (void)v_on;
  (void)v_off;

  REQUIRE(std::isfinite(e_on));
  REQUIRE(std::isfinite(e_off));
  REQUIRE(e_on != e_off);
  REQUIRE(std::abs(e_on - e_off) > 1e-12);

  REQUIRE(f_on.rows() == 3);
  REQUIRE(f_off.rows() == 3);
  for (size_t i = 0; i < 3; ++i)
    for (size_t j = 0; j < 3; ++j) {
      REQUIRE(std::isfinite(f_on(i, j)));
      REQUIRE(std::isfinite(f_off(i, j)));
    }

  double fx = 0, fy = 0, fz = 0;
  for (size_t i = 0; i < 3; ++i) {
    fx += f_on(i, 0);
    fy += f_on(i, 1);
    fz += f_on(i, 2);
  }
  REQUIRE_THAT(fx, WithinAbs(0.0, 1e-8));
  REQUIRE_THAT(fy, WithinAbs(0.0, 1e-8));
  REQUIRE_THAT(fz, WithinAbs(0.0, 1e-8));
}

TEST_CASE("D4Pot charge is forwarded and flips water energy", "[d4][charge]") {
  AtomMatrix positions(3, 3);
  std::vector<int> atmtypes;
  std::array<std::array<double, 3>, 3> box{};
  fill_water(positions, atmtypes, box);

  rgpot::D4Config zero;
  zero.functional = "pbe";
  zero.charge = 0.0;
  zero.atm = true;
  rgpot::D4Config cation = zero;
  cation.charge = 1.0;

  rgpot::D4Pot pot0(zero);
  rgpot::D4Pot pot1(cation);
  auto [e0, f0, v0] = pot0(positions, atmtypes, box);
  auto [e1, f1, v1] = pot1(positions, atmtypes, box);
  (void)f0;
  (void)f1;
  (void)v0;
  (void)v1;

  REQUIRE(std::isfinite(e0));
  REQUIRE(std::isfinite(e1));
  REQUIRE(e0 != e1);
  REQUIRE(std::abs(e0 - e1) > 1e-12);
}

TEST_CASE("D4Pot warm update_structure path is stable", "[d4][capi]") {
  rgpot::D4Pot pot;
  AtomMatrix positions(3, 3);
  std::vector<int> atmtypes;
  std::array<std::array<double, 3>, 3> box{};
  fill_water(positions, atmtypes, box);

  auto [e1, f1, v1] = pot(positions, atmtypes, box);
  positions(1, 1) += 0.01;
  auto [e2, f2, v2] = pot(positions, atmtypes, box);
  (void)f1;
  (void)f2;
  (void)v1;
  (void)v2;
  REQUIRE(std::isfinite(e1));
  REQUIRE(std::isfinite(e2));
  REQUIRE(e1 != e2);
}

TEST_CASE("D4Pot paramsKey separates distinct configurations", "[d4][params]") {
  rgpot::D4Config pbe;
  pbe.functional = "pbe";
  pbe.charge = 0.0;
  pbe.atm = true;
  pbe.periodic = false;
  rgpot::D4Config blyp = pbe;
  blyp.functional = "blyp";
  rgpot::D4Config charged = pbe;
  charged.charge = 1.0;
  rgpot::D4Config no_atm = pbe;
  no_atm.atm = false;
  rgpot::D4Config periodic = pbe;
  periodic.periodic = true;

  rgpot::D4Pot a(pbe);
  rgpot::D4Pot b(blyp);
  rgpot::D4Pot c(charged);
  rgpot::D4Pot d(no_atm);
  rgpot::D4Pot e(periodic);
  REQUIRE(a.paramsKey() != b.paramsKey());
  REQUIRE(a.paramsKey() != c.paramsKey());
  REQUIRE(a.paramsKey() != d.paramsKey());
  REQUIRE(a.paramsKey() != e.paramsKey());

#ifdef RGPOT_HAS_CACHE
  AtomMatrix positions(3, 3);
  std::vector<int> atmtypes;
  std::array<std::array<double, 3>, 3> box{};
  fill_water(positions, atmtypes, box);
  const auto path_template =
      std::filesystem::temp_directory_path() / "rgpot_d4_params_XXXXXX";
  const std::string path_pattern = path_template.string();
  std::vector<char> mutable_path(path_pattern.begin(), path_pattern.end());
  mutable_path.push_back('\0');
  REQUIRE(mkdtemp(mutable_path.data()) != nullptr);
  const std::string db_path(mutable_path.data());
  {
    rgpot::cache::PotentialCache cache(db_path);
    a.setCache(&cache);
    b.setCache(&cache);
    (void)a(positions, atmtypes, box);
    (void)b(positions, atmtypes, box);
    REQUIRE(cache.counts().computed == 2);
    (void)a(positions, atmtypes, box);
    (void)b(positions, atmtypes, box);
    REQUIRE(cache.counts().served == 2);
    a.setCache(nullptr);
    b.setCache(nullptr);
  }
  REQUIRE(rocksdb::DestroyDB(db_path, rocksdb::Options()).ok());
#endif
}

TEST_CASE("D4Pot reads the species again when only the species change",
          "[d4]") {
  AtomMatrix positions(3, 3);
  std::vector<int> water;
  std::array<std::array<double, 3>, 3> box{};
  fill_water(positions, water, box);
  const std::vector<int> swapped = {16, 1, 1};

  rgpot::D4Pot reused;
  (void)reused(positions, water, box);
  const auto [e_reused, f_reused, v_reused] = reused(positions, swapped, box);

  rgpot::D4Pot fresh;
  const auto [e_fresh, f_fresh, v_fresh] = fresh(positions, swapped, box);

  REQUIRE_THAT(e_reused, WithinAbs(e_fresh, 1e-12));
  for (size_t i = 0; i < 3; ++i) {
    for (size_t k = 0; k < 3; ++k) {
      REQUIRE_THAT(f_reused(i, k), WithinAbs(f_fresh(i, k), 1e-12));
    }
  }
}

TEST_CASE("D4Pot of a molecule reads no box", "[d4][box]") {
  const std::vector<double> pos(kWaterPos, kWaterPos + 9);
  auto run = [&](rgpot::D4Pot &pot, const double *box) {
    std::vector<double> forces(9, 0.0);
    const rgpot::ForceInput in{3, pos.data(), kWaterZ, box};
    rgpot::ForceOut out{};
    out.F = forces.data();
    pot.forceBatch(rgpot::ForceBatch{.nSystems = 1, .in = &in, .out = &out});
    return std::make_pair(out.energy, forces);
  };
  const double wide[9] = {100.0, 0.0, 0.0, 0.0, 100.0, 0.0, 0.0, 0.0, 100.0};

  rgpot::D4Pot boxed;
  const auto with_box = run(boxed, wide);

  // The first call builds the structure, the second updates it; neither
  // may read a box that was not passed.
  rgpot::D4Pot open;
  const auto first = run(open, nullptr);
  const auto warm = run(open, nullptr);
  REQUIRE(first.first == with_box.first);
  REQUIRE(first.second == with_box.second);
  REQUIRE(warm.first == with_box.first);
  REQUIRE(warm.second == with_box.second);

#ifdef RGPOT_HAS_CACHE
  const std::string db_path =
      (std::filesystem::temp_directory_path() /
       ("rgpot_d4_null_box_" +
        std::to_string(
            std::chrono::steady_clock::now().time_since_epoch().count())))
          .string();
  {
    rgpot::cache::PotentialCache cache(db_path);
    open.setCache(&cache);
    const auto cached_cold = run(open, nullptr);
    const auto cached_warm = run(open, nullptr);
    REQUIRE(cache.counts().computed == 1);
    REQUIRE(cache.counts().served == 1);
    REQUIRE(cached_cold.first == with_box.first);
    REQUIRE(cached_cold.second == with_box.second);
    REQUIRE(cached_warm.first == with_box.first);
    REQUIRE(cached_warm.second == with_box.second);
    const double zero_box[9] = {};
    (void)run(open, zero_box);
    REQUIRE(cache.counts().computed == 2);
    REQUIRE(cache.counts().served == 1);
    (void)run(open, wide);
    REQUIRE(cache.counts().computed == 3);
    REQUIRE(cache.counts().served == 1);
    open.setCache(nullptr);
  }
  REQUIRE(rocksdb::DestroyDB(db_path, rocksdb::Options()).ok());
#endif

  rgpot::D4Config lattice_config;
  lattice_config.periodic = true;
  rgpot::D4Pot lattice(lattice_config);
  REQUIRE_THROWS_AS(run(lattice, nullptr), std::invalid_argument);
}

TEST_CASE("D4Pot answers its last system after it refused another one",
          "[d4]") {
  AtomMatrix water(3, 3);
  std::vector<int> atmtypes;
  std::array<std::array<double, 3>, 3> box{};
  fill_water(water, atmtypes, box);
  rgpot::D4Pot pot;
  const double want = std::get<0>(pot(water, atmtypes, box));

  // Two atoms on one point stop at D4Pot's own check. These pass it, and the
  // library refuses them.
  AtomMatrix too_close(2, 3);
  for (size_t j = 0; j < 3; ++j) {
    too_close(0, j) = too_close(1, j) = 0.0;
  }
  too_close(1, 0) = 1e-10;
  const std::vector<int> pair{8, 1};
  REQUIRE_THROWS_AS(pot(too_close, pair, box), std::runtime_error);

  CHECK_THAT(std::get<0>(pot(water, atmtypes, box)), WithinAbs(want, 1e-14));
}

TEST_CASE("D4Pot refuses two atoms on one point", "[d4][coincident]") {
  coincident::System water;
  water.positions = {0.0, 0.0, 0.0, 0.96, 0.0, 0.0, -0.24, 0.93, 0.0};
  water.numbers = {8, 1, 1};
  water.box = {20.0, 0.0, 0.0, 0.0, 20.0, 0.0, 0.0, 0.0, 20.0};
  coincident::requireAllRefused(
      "D4Pot", [] { return std::make_unique<rgpot::D4Pot>(); }, water, false);
}
