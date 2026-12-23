// MIT License
// Copyright 2023--present rgpot developers
//
// One table in two implementations: EAMTablePot, and the evaluation of
// rgpot-core behind PotentialHandle::eam_table. They share no code, neither
// for the tables nor for the periodic images, so cells shorter than the
// cutoff have to give both the same energy, forces and stress.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <string>
#include <vector>

#include <catch2/catch_all.hpp>

#include "rgpot/EAMTable/EAMTablePot.hpp"
#include "rgpot/PotentialHandle.hpp"

namespace {

const std::string kTable = "CppCore/tests/data/eam_table/CuNi.eam.alloy";

struct Answer {
  double energy = 0.0;
  std::vector<double> forces;
  std::array<double, 9> stress{};
};

Answer fromCpp(const std::vector<double> &pos, const std::vector<int> &z,
               const std::array<double, 9> &cell) {
  const rgpot::EAMTablePot pot({.path = kTable,
                                .format = rgpot::EAMTableFormat::Setfl,
                                .periodic = true,
                                .stress = true});
  Answer answer;
  answer.forces.assign(pos.size(), 0.0);
  rgpot::ForceOut out{};
  out.F = answer.forces.data();
  pot.forceImpl(rgpot::ForceInput{z.size(), pos.data(), z.data(), cell.data()},
                &out);
  REQUIRE(out.has_stress == 1);
  answer.energy = out.energy;
  std::copy_n(out.stress, 9, answer.stress.begin());
  return answer;
}

Answer fromCore(std::vector<double> pos, std::vector<int> z,
                std::array<double, 9> cell) {
  auto handle =
      rgpot::PotentialHandle::eam_table(kTable, RGPOT_EAM_TABLE_SETFL);
  rgpot::InputSpec input(pos, z, cell.data());
  input.with_stress();
  const auto result = handle.calculate(input);
  REQUIRE(result.has_forces());
  REQUIRE(result.has_stress());
  Answer answer;
  answer.energy = result.energy();
  answer.forces = result.forces_vec();
  std::copy_n(result.stress_data(), 9, answer.stress.begin());
  return answer;
}

double gap(const double *a, const double *b, std::size_t n) {
  double worst = 0.0;
  for (std::size_t k = 0; k < n; ++k) {
    worst = std::max(worst, std::abs(a[k] - b[k]));
  }
  return worst;
}

} // namespace

TEST_CASE("both EAM tables sum the same periodic images", "[EAMTable]") {
  // A distorted fcc cell of two elements. The cutoff of the table is 6.39.
  const std::vector<double> pos = {0.05, -0.02, 0.03, 1.86, 1.78, -0.04,
                                   1.74, 0.06,  1.83, 0.01, 1.85, 1.76};
  const std::vector<int> z = {28, 29, 29, 28};
  struct Cell {
    const char *name;
    std::array<double, 9> rows;
  };
  const std::vector<Cell> cells = {
      {"cube", {3.6, 0.0, 0.0, 0.0, 3.6, 0.0, 0.0, 0.0, 3.6}},
      {"sheared", {4.3, 0.4, -0.2, 0.9, 4.1, 0.3, -0.5, 0.7, 4.6}},
      {"left-handed", {0.9, 4.1, 0.3, 4.3, 0.4, -0.2, -0.5, 0.7, 4.6}},
      {"slab", {3.6, 0.0, 0.0, 0.0, 3.6, 0.0, 0.0, 0.0, 200.0}},
      {"wide", {200.0, 0.0, 0.0, 10.0, 200.0, 0.0, 0.0, 5.0, 200.0}},
  };
  for (const Cell &cell : cells) {
    INFO(cell.name);
    const Answer cpp = fromCpp(pos, z, cell.rows);
    const Answer core = fromCore(pos, z, cell.rows);
    const double energy = std::abs(cpp.energy - core.energy);
    const double force = gap(cpp.forces.data(), core.forces.data(), pos.size());
    const double stress = gap(cpp.stress.data(), core.stress.data(), 9);
    INFO("energy " << cpp.energy << " eV, gaps " << energy << " eV, " << force
                   << " eV/Angstrom, " << stress << " eV/Angstrom^3");
    // An atom has at most 100 partners. The two separations of a pair differ
    // by rounding of at most 6e-15 Angstrom. From 2.3 Angstrom on, no pair of
    // this table has a slope above 7 eV/Angstrom or a curvature above 20
    // eV/Angstrom^2. These bounds hold with every error of one sign, and an
    // image that one side leaves out changes the energy by far more.
    CHECK(energy < 1.0e-11);
    CHECK(force < 1.5e-11);
    CHECK(stress < 4.0e-12);
  }
}
