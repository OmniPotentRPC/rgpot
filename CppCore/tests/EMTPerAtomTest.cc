// MIT License
// Copyright 2023--present rgpot developers
//
// Opt-in per-atom energy and virial of EMTPot. A force-only call keeps the
// totals of forceImpl.

#include <array>
#include <cmath>
#include <cstring>
#include <stdexcept>
#include <vector>

#include <catch2/catch_all.hpp>

#include "rgpot/EMT/EMTPot.hpp"
#include "rgpot/PerAtom.hpp"
#include "rgpot/stress.hpp"
#include "rgpot/types/AtomMatrix.hpp"

using Catch::Matchers::WithinAbs;
using rgpot::types::AtomMatrix;

namespace {

constexpr std::array<std::array<double, 3>, 4> kCluster{{
    {{8.1925, 8.1925, 8.1925}},
    {{10.0, 10.0, 8.1925}},
    {{10.0, 8.1925, 10.0}},
    {{8.1925, 10.0, 10.0}},
}};

AtomMatrix clusterPositions() {
  AtomMatrix positions(4, 3);
  for (int i = 0; i < 4; ++i) {
    for (int k = 0; k < 3; ++k) {
      positions(i, k) = kCluster[static_cast<std::size_t>(i)][static_cast<std::size_t>(k)];
    }
  }
  return positions;
}

std::array<std::array<double, 3>, 3> cube(double side) {
  return {{{{side, 0.0, 0.0}}, {{0.0, side, 0.0}}, {{0.0, 0.0, side}}}};
}

struct Result {
  double energy = 0.0;
  AtomMatrix forces;
  double stress[9]{};
  int has_stress = 0;
  std::vector<double> energyAtoms;
  std::vector<double> virial;
};

Result call(const rgpot::EMTPot &pot, const AtomMatrix &pos, const std::vector<int> &z,
            const std::array<std::array<double, 3>, 3> &cell, bool stress, bool perAtom) {
  Result out;
  const auto n = static_cast<std::size_t>(pos.rows());
  out.forces = AtomMatrix::Zero(pos.rows(), 3);
  double box[9];
  std::memcpy(box, static_cast<const void *>(&cell), sizeof(box));
  const rgpot::ForceInput in{n, pos.data(), z.data(), box, stress};
  rgpot::ForceOut fo{};
  fo.F = out.forces.data();
  if (perAtom) {
    out.energyAtoms.assign(n, 0.0);
    if (stress) {
      out.virial.assign(6 * n, 0.0);
    }
    const rgpot::PerAtomOut atoms{out.energyAtoms.data(),
                                  stress ? out.virial.data() : nullptr};
    pot.forcePerAtom(in, &fo, atoms);
  } else {
    pot.forceImpl(in, &fo);
  }
  out.energy = fo.energy;
  out.has_stress = fo.has_stress;
  std::memcpy(out.stress, fo.stress, sizeof(out.stress));
  return out;
}

void requireSameTotals(const Result &plain, const Result &split) {
  REQUIRE(split.energy == plain.energy);
  REQUIRE(split.has_stress == plain.has_stress);
  for (std::size_t i = 0; i < plain.forces.rows(); ++i) {
    for (int k = 0; k < 3; ++k) {
      REQUIRE(split.forces(i, k) == plain.forces(i, k));
    }
  }
  for (int k = 0; k < 9; ++k) {
    REQUIRE(split.stress[k] == plain.stress[k]);
  }
}

double voigt(const double stress[9], int component) {
  const int index[6] = {0, 4, 8, 5, 2, 1};
  return stress[index[component]];
}

} // namespace

TEST_CASE("EMT per-atom energies and virials sum to the totals", "[emt][per-atom]") {
  const rgpot::EMTPot pot;
  const AtomMatrix pos = clusterPositions();
  const std::vector<int> copper(4, 29);
  const auto cell = cube(20.0);

  const Result plain = call(pot, pos, copper, cell, true, false);
  const Result split = call(pot, pos, copper, cell, true, true);
  requireSameTotals(plain, split);
  REQUIRE_THAT(plain.energy, WithinAbs(5.12916734874268, 1e-9));
  REQUIRE_THAT(plain.forces(0, 0), WithinAbs(1.1052004536303262, 1e-9));
  REQUIRE_THAT(plain.stress[0], WithinAbs(0.0004994124549842, 1e-9));

  double energySum = 0.0;
  for (double value : split.energyAtoms) {
    energySum += value;
  }
  REQUIRE_THAT(energySum, WithinAbs(split.energy, 1e-9));

  const double volume = rgpot::cellVolume(cell[0].data());
  for (int component = 0; component < 6; ++component) {
    double virialSum = 0.0;
    for (std::size_t atom = 0; atom < 4; ++atom) {
      virialSum += split.virial[6 * atom + static_cast<std::size_t>(component)];
    }
    REQUIRE_THAT(virialSum, WithinAbs(-volume * voigt(split.stress, component), 1e-9));
  }

  bool distinct = false;
  AtomMatrix moved = pos;
  moved(0, 0) += 0.2;
  const Result shifted = call(pot, moved, copper, cell, true, true);
  for (std::size_t atom = 1; atom < shifted.energyAtoms.size(); ++atom) {
    if (shifted.energyAtoms[atom] != shifted.energyAtoms[0]) {
      distinct = true;
    }
  }
  REQUIRE(distinct);

  std::vector<int> alloy = copper;
  alloy[1] = 28;
  const Result mixed = call(pot, pos, alloy, cell, true, true);
  const Result mixedPlain = call(pot, pos, alloy, cell, true, false);
  requireSameTotals(mixedPlain, mixed);
  double mixedSum = 0.0;
  for (double value : mixed.energyAtoms) {
    mixedSum += value;
  }
  REQUIRE_THAT(mixedSum, WithinAbs(mixed.energy, 1e-9));
  const double mixedVolume = rgpot::cellVolume(cell[0].data());
  for (int component = 0; component < 6; ++component) {
    double virialSum = 0.0;
    for (std::size_t atom = 0; atom < 4; ++atom) {
      virialSum += mixed.virial[6 * atom + static_cast<std::size_t>(component)];
    }
    REQUIRE_THAT(virialSum,
                 WithinAbs(-mixedVolume * voigt(mixed.stress, component), 1e-9));
  }
}

TEST_CASE("EMT force-only per-atom call leaves the stress clear", "[emt][per-atom]") {
  const rgpot::EMTPot pot;
  const AtomMatrix pos = clusterPositions();
  const Result plain = call(pot, pos, std::vector<int>(4, 29), cube(20.0), false, false);
  const Result split = call(pot, pos, std::vector<int>(4, 29), cube(20.0), false, true);
  requireSameTotals(plain, split);
  REQUIRE(split.has_stress == 0);
  REQUIRE(split.virial.empty());
  double energySum = 0.0;
  for (double value : split.energyAtoms) {
    energySum += value;
  }
  REQUIRE_THAT(energySum, WithinAbs(split.energy, 1e-9));
}

TEST_CASE("EMT per-atom call rejects an empty system", "[emt][per-atom]") {
  const rgpot::EMTPot pot;
  const AtomMatrix pos(0, 3);
  const auto cell = cube(20.0);
  double box[9];
  std::memcpy(box, static_cast<const void *>(&cell), sizeof(box));
  double forces = 0.0;
  const rgpot::ForceInput in{0, pos.data(), nullptr, box, false};
  rgpot::ForceOut fo{};
  fo.F = &forces;
  const rgpot::PerAtomOut atoms{};
  REQUIRE_THROWS_AS(pot.forcePerAtom(in, &fo, atoms), std::invalid_argument);
}
