// MIT License
// Copyright 2023--present rgpot developers
//
// Free-boundary Lennard-Jones cluster checks: the eOn energy pin, agreement
// with the periodic LJPot on an isolated cluster, and cell independence.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstring>
#include <iostream>
#include <limits>
#include <numbers>
#include <vector>

#include <catch2/catch_all.hpp>

#include "TestFixtures.hpp"
#include "rgpot/LennardJones/LJClusterPot.hpp"
#include "rgpot/LennardJones/LJPot.hpp"
#include "rgpot/Morse/MorsePot.hpp"
#include "rgpot/PerAtom.hpp"
#include "rgpot/ZBL/ZBLPot.hpp"
#include "rgpot/stress.hpp"
#include "rgpot/types/AtomMatrix.hpp"

using Catch::Matchers::WithinAbs;
using Catch::Matchers::WithinRel;
using rgpot::test_fixtures::maxForceNorm;
using rgpot::test_fixtures::nebMorseCell;
using rgpot::test_fixtures::nebMorseCluster;
using rgpot::types::AtomMatrix;

TEST_CASE("LJClusterPot energy on the neb_morse cluster", "[LJClusterPot]") {
  rgpot::LJClusterPot pot;
  const auto positions = nebMorseCluster();
  const std::vector<int> atmtypes(13, 1);

  auto [energy, forces, variance] = pot(positions, atmtypes, nebMorseCell());
  (void)variance;

  // eOn reference (client/unit_tests/PotTest.cpp, "LJCluster energy matches
  // SVN"), carried over with its epsilon.
  REQUIRE_THAT(energy, WithinRel(-39.965379, 1e-4));
  // Tighter pin from an independent double-precision evaluation of this
  // kernel; eOn's LJ case pins the same maximum force to 1e-2.
  REQUIRE_THAT(energy, WithinRel(-39.9653513626179, 1e-9));
  REQUIRE_THAT(maxForceNorm(forces), WithinRel(0.00470419517301762, 1e-9));
}

TEST_CASE("LJClusterPot matches LJPot on an isolated cluster",
          "[LJClusterPot]") {
  // Same 12-6 kernel and cutoff shift; the cell is wide enough that the
  // minimum image convention leaves LJPot with the identical pair set.
  rgpot::LJClusterPot cluster;
  rgpot::LJPot periodic;
  const auto positions = nebMorseCluster();
  const std::vector<int> atmtypes(13, 1);
  const auto cell = nebMorseCell();

  auto [e_cluster, f_cluster, v_cluster] = cluster(positions, atmtypes, cell);
  auto [e_periodic, f_periodic, v_periodic] =
      periodic(positions, atmtypes, cell);
  (void)v_cluster;
  (void)v_periodic;

  REQUIRE_THAT(e_cluster, WithinRel(e_periodic, 1e-12));
  for (size_t i = 0; i < f_cluster.rows(); ++i) {
    for (size_t j = 0; j < f_cluster.cols(); ++j) {
      REQUIRE_THAT(f_cluster(i, j), WithinAbs(f_periodic(i, j), 1e-12));
    }
  }
}

TEST_CASE("LJClusterPot ignores the cell", "[LJClusterPot]") {
  // Free boundaries: a cell narrower than the cutoff must not fold any pair
  // vector, so the energy is unchanged.
  rgpot::LJClusterPot pot;
  const auto positions = nebMorseCluster();
  const std::vector<int> atmtypes(13, 1);
  const std::array<std::array<double, 3>, 3> tight{
      {{5.0, 0.0, 0.0}, {0.0, 5.0, 0.0}, {0.0, 0.0, 5.0}}};

  auto [e_wide, f_wide, v_wide] = pot(positions, atmtypes, nebMorseCell());
  auto [e_tight, f_tight, v_tight] = pot(positions, atmtypes, tight);
  (void)v_wide;
  (void)v_tight;

  REQUIRE_THAT(e_tight, WithinRel(e_wide, 1e-12));
  REQUIRE_FALSE(pot.caps().periodic);
}

TEST_CASE("LJClusterPot parameter fingerprint tracks the config",
          "[LJClusterPot]") {
  const rgpot::LJClusterPot defaults;
  const rgpot::LJClusterPot wider{rgpot::LJClusterConfig{.cutoff = 20.0}};
  const rgpot::LJClusterPot sameAsDefaults{rgpot::LJClusterConfig{}};

  REQUIRE(defaults.paramsKey() == sameAsDefaults.paramsKey());
  REQUIRE(defaults.paramsKey() != wider.paramsKey());
  REQUIRE(defaults.getType() == rgpot::PotType::LJCluster);
  // Identical numbers hash identically; the result cache keeps the two
  // kernels apart through PotType, not through paramsKey.
  REQUIRE(defaults.paramsKey() == rgpot::LJPot{}.paramsKey());
}

TEST_CASE("LJPot stress matches a coordinate difference", "[LJPot]") {
  rgpot::LJPot pot;
  REQUIRE(pot.caps().stress);

  AtomMatrix pos{{0.0, 0.0, 0.0}, {1.3, 0.4, -0.25}};
  const std::vector<int> types{1, 1};
  // Row-major cell, large enough that the pair is the minimum image.
  const double box[9] = {12.0, 0.0, 0.0, 0.4, 11.0, 0.0, -0.2, 0.3, 10.0};
  double forces[6] = {};
  rgpot::ForceOut out{forces, 0.0, 0.0, {}, 0};
  rgpot::ForceInput requested{2, pos.data(), types.data(), box};
  requested.compute_stress = true;
  pot.forceImpl(requested, &out);
  REQUIRE(out.has_stress == 1);

  const double volume = std::abs(box[0] * (box[4] * box[8] - box[5] * box[7]) -
                                 box[1] * (box[3] * box[8] - box[5] * box[6]) +
                                 box[2] * (box[3] * box[7] - box[4] * box[6]));
  constexpr double step = 1e-6;
  const int rows[6] = {0, 1, 2, 1, 0, 0};
  const int cols[6] = {0, 1, 2, 2, 2, 1};
  for (int comp = 0; comp < 6; ++comp) {
    const int row = rows[comp];
    const int col = cols[comp];
    auto energyAt = [&](double eps) {
      AtomMatrix shifted = pos;
      double strained[9];
      std::copy(box, box + 9, strained);
      for (int atom = 0; atom < 2; ++atom) {
        shifted(atom, col) += pos(atom, row) * eps;
      }
      for (int k = 0; k < 3; ++k) {
        strained[k * 3 + col] += box[k * 3 + row] * eps;
      }
      double f2[6] = {};
      rgpot::ForceOut sample{f2, 0.0, 0.0, {}, 0};
      pot.forceImpl(
          rgpot::ForceInput{2, shifted.data(), types.data(), strained},
          &sample);
      return sample.energy;
    };
    const double derivative = (energyAt(step) - energyAt(-step)) / (2.0 * step);
    const double expected = derivative / volume;
    const double got = out.stress[row * 3 + col];
    REQUIRE_THAT(got, WithinAbs(expected, 1e-6));
  }
}

namespace {
template <class Potential>
void checkPairStressByStrain(const Potential &pot, const AtomMatrix &positions,
                             const std::vector<int> &types, const char *name) {
  REQUIRE(pot.caps().stress);
  const std::array<double, 9> box{20.0, 0.0, 0.0, 0.0, 21.0,
                                  0.0,  0.0, 0.0, 22.0};
  constexpr double volume = 20.0 * 21.0 * 22.0;
  constexpr double step = 1e-6;
  AtomMatrix forces(positions.rows(), 3);
  rgpot::ForceOut result{forces.data(), 0.0, 0.0, {}, 0};
  rgpot::ForceInput input{static_cast<size_t>(positions.rows()),
                          positions.data(), types.data(), box.data()};
  input.compute_stress = true;
  pot.forceImpl(input, &result);
  REQUIRE(result.has_stress == 1);
  AtomMatrix plain_forces(positions.rows(), 3);
  rgpot::ForceOut plain{plain_forces.data(), 0.0, 0.0, {}, 1};
  rgpot::ForceInput plain_input = input;
  plain_input.compute_stress = false;
  pot.forceImpl(plain_input, &plain);
  REQUIRE(plain.has_stress == 0);
  REQUIRE(plain.energy == result.energy);
  REQUIRE(std::memcmp(plain_forces.data(), forces.data(),
                      positions.rows() * 3 * sizeof(double)) == 0);
  double max_error = 0.0;
  double max_stress = 0.0;
  for (int row = 0; row < 3; ++row) {
    for (int col = 0; col < 3; ++col) {
      const auto energyAt = [&](double strain) {
        AtomMatrix moved = positions;
        auto cell = box;
        for (int atom = 0; atom < positions.rows(); ++atom) {
          moved(atom, col) += strain * positions(atom, row);
        }
        for (int axis = 0; axis < 3; ++axis) {
          cell[3 * axis + col] += strain * box[3 * axis + row];
        }
        AtomMatrix sample_forces(positions.rows(), 3);
        rgpot::ForceOut sample{sample_forces.data(), 0.0, 0.0, {}, 0};
        pot.forceImpl({static_cast<size_t>(positions.rows()), moved.data(),
                       types.data(), cell.data()},
                      &sample);
        return sample.energy;
      };
      const double expected =
          (energyAt(step) - energyAt(-step)) / (2.0 * step * volume);
      CAPTURE(row, col, expected);
      max_error = std::max(max_error,
                           std::abs(result.stress[3 * row + col] - expected));
      max_stress = std::max(max_stress, std::abs(result.stress[3 * row + col]));
      REQUIRE_THAT(result.stress[3 * row + col], WithinAbs(expected, 1e-8));
    }
  }
  std::cout << "STRESS_ERROR " << name << ' '
            << max_error / std::max(max_stress, 1e-8) << '\n';
  rgpot::ForceOut repeated{forces.data(), 0.0, 0.0, {}, 0};
  pot.forceImpl(input, &repeated);
  REQUIRE(repeated.energy == result.energy);
  REQUIRE(repeated.has_stress == 1);
  for (size_t i = 0; i < 9; ++i) {
    REQUIRE(repeated.stress[i] == result.stress[i]);
  }
}
} // namespace

TEST_CASE(
    "Pair stresses differentiate the actual truncated and switched energy",
    "[stress][LJPot][MorsePot][ZBLPot]") {
  const std::vector<int> types{6, 8};
  SECTION("periodic Lennard-Jones pair crosses the cell boundary") {
    rgpot::LJPot pot;
    AtomMatrix positions{{19.1, 0.1, -0.2}, {0.5, 0.4, 0.3}};
    checkPairStressByStrain(pot, positions, types, "LJ");
  }
  SECTION("Lennard-Jones switch contributes to stress") {
    rgpot::LJPot pot(rgpot::LJConfig{.cutoff = 3.0, .switch_width = 0.8});
    AtomMatrix positions{{0.0, 0.0, 0.0}, {2.6, 0.2, -0.1}};
    checkPairStressByStrain(pot, positions, types, "LJ-switched");
  }
  SECTION("Morse shifted energy") {
    rgpot::MorsePot pot;
    AtomMatrix positions{{0.0, 0.0, 0.0}, {3.1, 0.3, -0.2}};
    checkPairStressByStrain(pot, positions, types, "Morse");
  }
  SECTION("Morse switch contributes to stress") {
    rgpot::MorsePot pot(rgpot::MorseConfig{.cutoff = 5.0, .switch_width = 1.0});
    AtomMatrix positions{{0.0, 0.0, 0.0}, {4.3, 0.3, -0.2}};
    checkPairStressByStrain(pot, positions, types, "Morse-switched");
  }
  SECTION("ZBL screened pair") {
    rgpot::ZBLPot pot;
    AtomMatrix positions{{0.0, 0.0, 0.0}, {1.3, 0.3, -0.2}};
    checkPairStressByStrain(pot, positions, types, "ZBL");
  }
}

TEST_CASE("Pair stress is cleared when the configuration has no pair",
          "[stress][LJPot][MorsePot][ZBLPot]") {
  const int type = 6;
  const double position[3] = {0.0, 0.0, 0.0};
  const double box[9] = {20.0, 0.0, 0.0, 0.0, 21.0, 0.0, 0.0, 0.0, 22.0};
  double forces[3] = {};
  const auto check = [&](const auto &pot) {
    rgpot::ForceOut out{
        forces, 1.0, 0.0, {1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0}, 0};
    rgpot::ForceInput in{1, position, &type, box};
    in.compute_stress = true;
    pot.forceImpl(in, &out);
    REQUIRE(out.has_stress == 1);
    REQUIRE(out.energy == 0.0);
    for (double component : out.stress) {
      REQUIRE(component == 0.0);
    }
  };
  check(rgpot::LJPot{});
  check(rgpot::MorsePot{});
  check(rgpot::ZBLPot{});
}

namespace {

constexpr double kFdStep = 2.0e-4;
constexpr double kFdTol = 5.0e-9;

void scaleGeometry(AtomMatrix &positions, std::array<double, 9> &box,
                   double factor) {
  for (size_t i = 0; i < positions.size(); ++i) {
    positions.data()[i] *= factor;
  }
  for (double &entry : box) {
    entry *= factor;
  }
}

/// Fourth-order central difference of the force-only energy, divided by
/// the cell volume. The strain is the right stretch of stress.hpp.
double fourthOrderStress(const rgpot::LJClusterPot &pot,
                         const AtomMatrix &positions,
                         const std::vector<int> &types,
                         const std::array<double, 9> &box, int row, int col) {
  const auto energyAt = [&](double eps) {
    AtomMatrix moved = positions;
    auto cell = box;
    for (size_t atom = 0; atom < positions.rows(); ++atom) {
      moved(atom, static_cast<size_t>(col)) +=
          eps * positions(atom, static_cast<size_t>(row));
    }
    for (int axis = 0; axis < 3; ++axis) {
      cell[static_cast<size_t>(3 * axis + col)] +=
          eps * box[static_cast<size_t>(3 * axis + row)];
    }
    AtomMatrix sample_forces(positions.rows(), 3);
    rgpot::ForceOut sample{sample_forces.data(), 0.0, 0.0, {}, 0};
    pot.forceImpl({static_cast<size_t>(positions.rows()), moved.data(),
                   types.data(), cell.data()},
                  &sample);
    return sample.energy;
  };
  const double h = kFdStep;
  const double plus2 = energyAt(2.0 * h);
  const double plus1 = energyAt(h);
  const double minus1 = energyAt(-h);
  const double minus2 = energyAt(-2.0 * h);
  const double derivative =
      (-plus2 + 8.0 * plus1 - 8.0 * minus1 + minus2) / (12.0 * h);
  return derivative / rgpot::cellVolume(box.data());
}

/// Stress against the strain derivative, a cleared stale tensor, and a
/// force-only repeat that matches the stressed call bit for bit.
double checkClusterStress(rgpot::LJClusterPot &pot, const AtomMatrix &positions,
                          const std::vector<int> &types,
                          const std::array<double, 9> &box) {
  REQUIRE(pot.caps().stress);
  REQUIRE_FALSE(pot.caps().periodic);
  const double volume = rgpot::cellVolume(box.data());
  REQUIRE(volume > 0.0);

  AtomMatrix plain_forces(positions.rows(), 3);
  rgpot::ForceOut plain{plain_forces.data(),
                        0.0,
                        0.0,
                        {1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0},
                        1};
  const rgpot::ForceInput plain_input{static_cast<size_t>(positions.rows()),
                                      positions.data(), types.data(),
                                      box.data()};
  pot.forceImpl(plain_input, &plain);
  REQUIRE(plain.has_stress == 0);
  for (double component : plain.stress) {
    REQUIRE(component == 0.0);
  }

  AtomMatrix forces(positions.rows(), 3);
  rgpot::ForceOut result{forces.data(), 0.0, 0.0, {}, 0};
  rgpot::ForceInput input{static_cast<size_t>(positions.rows()),
                          positions.data(), types.data(), box.data()};
  input.compute_stress = true;
  pot.forceImpl(input, &result);
  REQUIRE(result.has_stress == 1);
  REQUIRE(result.energy == plain.energy);
  REQUIRE(std::memcmp(forces.data(), plain_forces.data(),
                      positions.rows() * 3 * sizeof(double)) == 0);

  AtomMatrix again_forces(positions.rows(), 3);
  rgpot::ForceOut again{again_forces.data(),
                        0.0,
                        0.0,
                        {9.0, 8.0, 7.0, 6.0, 5.0, 4.0, 3.0, 2.0, 1.0},
                        1};
  pot.forceImpl(plain_input, &again);
  REQUIRE(again.has_stress == 0);
  REQUIRE(again.energy == plain.energy);
  REQUIRE(std::memcmp(again_forces.data(), plain_forces.data(),
                      positions.rows() * 3 * sizeof(double)) == 0);
  for (double component : again.stress) {
    REQUIRE(component == 0.0);
  }

  double max_error = 0.0;
  double max_stress = 0.0;
  for (int row = 0; row < 3; ++row) {
    for (int col = 0; col < 3; ++col) {
      const double expected =
          fourthOrderStress(pot, positions, types, box, row, col);
      const double got = result.stress[3 * row + col];
      const double err = std::abs(got - expected);
      INFO("fd error " << err << " at " << row << "," << col);
      max_error = std::max(max_error, err);
      max_stress = std::max(max_stress, std::abs(got));
      REQUIRE(err <= kFdTol);
    }
  }
  INFO("max fd error " << max_error);
  REQUIRE(max_stress > 1.0e-8);
  return max_error;
}

void checkVirialSumsToStress(rgpot::LJClusterPot &pot,
                             const AtomMatrix &positions,
                             const std::vector<int> &types,
                             const std::array<double, 9> &box) {
  const auto n = static_cast<size_t>(positions.rows());
  const double volume = rgpot::cellVolume(box.data());
  AtomMatrix forces(positions.rows(), 3);
  std::vector<double> energy(n, 1.0);
  std::vector<double> virial(6 * n, 1.0);
  rgpot::ForceOut out{forces.data(), 0.0, 0.0, {}, 0};
  rgpot::ForceInput in{n, positions.data(), types.data(), box.data()};
  in.compute_stress = true;
  pot.forcePerAtom(in, &out, {energy.data(), virial.data()});
  REQUIRE(out.has_stress == 1);
  double esum = 0.0;
  double wsum[6] = {};
  for (size_t atom = 0; atom < n; ++atom) {
    esum += energy[atom];
    for (int c = 0; c < 6; ++c) {
      wsum[c] += virial[6 * atom + static_cast<size_t>(c)];
    }
  }
  REQUIRE_THAT(esum, WithinAbs(out.energy, 1.0e-12));
  const int rows[6] = {0, 1, 2, 1, 0, 0};
  const int cols[6] = {0, 1, 2, 2, 2, 1};
  for (int c = 0; c < 6; ++c) {
    const double want = -volume * out.stress[3 * rows[c] + cols[c]];
    REQUIRE_THAT(wsum[c], WithinAbs(want, 1.0e-12));
  }
}

} // namespace

TEST_CASE("LJClusterPot virial stress matches a fourth-order strain derivative",
          "[stress][LJClusterPot]") {
  const std::vector<int> pair_types{6, 8};
  const std::vector<int> rattled_types{6, 8, 6, 8, 6};

  SECTION("compressed orthorhombic cell, direct pairs") {
    rgpot::LJClusterPot pot({.cutoff = 6.0});
    AtomMatrix positions{{0.0, 0.0, 0.0}, {1.22, 0.11, -0.07}};
    std::array<double, 9> box{8.0, 0.0, 0.0, 0.0, 9.0, 0.0, 0.0, 0.0, 10.0};
    scaleGeometry(positions, box, 0.82);
    INFO(
        "max fd error " << checkClusterStress(pot, positions, pair_types, box));
    checkVirialSumsToStress(pot, positions, pair_types, box);
  }

  SECTION("sheared cell") {
    rgpot::LJClusterPot pot({.cutoff = 8.0});
    const AtomMatrix positions{{0.30, 0.20, 0.15}, {1.55, 0.85, 0.55}};
    const std::array<double, 9> box{6.0,  0.70,  -0.40, 0.50, 6.5,
                                    0.35, -0.25, 0.40,  7.0};
    INFO(
        "max fd error " << checkClusterStress(pot, positions, pair_types, box));
    checkVirialSumsToStress(pot, positions, pair_types, box);
  }

  SECTION("rattled cell wider than the cutoff") {
    rgpot::LJClusterPot pot({.cutoff = 2.2});
    const AtomMatrix positions{{0.20, 0.30, 0.10},
                               {1.40, 0.50, 0.40},
                               {0.60, 2.20, 0.80},
                               {2.10, 1.70, 2.40},
                               {1.10, 0.90, 1.80}};
    const std::array<double, 9> box{4.5,  0.35,  -0.20, 0.25, 4.8,
                                    0.30, -0.15, 0.22,  5.1};
    INFO("max fd error " << checkClusterStress(pot, positions, rattled_types,
                                               box));
    checkVirialSumsToStress(pot, positions, rattled_types, box);
    pot.setNeighbourMode(rgpot::nlist::Mode::Stream);
    INFO("max fd error " << checkClusterStress(pot, positions, rattled_types,
                                               box));
    checkVirialSumsToStress(pot, positions, rattled_types, box);
  }

  SECTION("quintic switch derivative") {
    rgpot::LJClusterPot pot({.cutoff = 3.0, .switch_width = 0.8});
    const AtomMatrix positions{{0.0, 0.0, 0.0}, {2.6, 0.2, -0.1}};
    const std::array<double, 9> box{8.0, 0.0, 0.0, 0.0, 9.0,
                                    0.0, 0.0, 0.0, 10.0};
    INFO(
        "max fd error " << checkClusterStress(pot, positions, pair_types, box));
    checkVirialSumsToStress(pot, positions, pair_types, box);
  }

  SECTION("bond across a periodic face stays unwrapped") {
    rgpot::LJClusterPot pot({.u0 = 1.0, .cutoff = 6.0, .psi = 1.0});
    const AtomMatrix positions{{0.20, 0.15, 0.10}, {3.70, 0.40, 0.25}};
    const std::array<double, 9> box{4.0, 0.0, 0.0, 0.0, 4.5,
                                    0.0, 0.0, 0.0, 5.0};
    INFO(
        "max fd error " << checkClusterStress(pot, positions, pair_types, box));

    AtomMatrix forces(2, 3);
    rgpot::ForceOut open{forces.data(), 0.0, 0.0, {}, 0};
    rgpot::ForceInput in{2, positions.data(), pair_types.data(), box.data()};
    in.compute_stress = true;
    pot.forceImpl(in, &open);
    rgpot::LJPot wrapped({.u0 = 1.0, .cutoff = 6.0, .psi = 1.0});
    AtomMatrix wrapped_forces(2, 3);
    rgpot::ForceOut wrapped_out{wrapped_forces.data(), 0.0, 0.0, {}, 0};
    wrapped.forceImpl(in, &wrapped_out);
    REQUIRE(wrapped_out.has_stress == 1);
    REQUIRE(std::abs(wrapped_out.energy - open.energy) > 1.0e-2);
    REQUIRE(std::abs(wrapped_out.stress[0] - open.stress[0]) > 1.0e-2);
  }
}

TEST_CASE("LJClusterPot stress follows the cell volume",
          "[stress][LJClusterPot]") {
  rgpot::LJClusterPot pot({.cutoff = 6.0});
  REQUIRE(pot.caps().stress);
  REQUIRE_FALSE(pot.caps().periodic);

  const double one_pos[3] = {0.2, 0.3, 0.4};
  const int one_type = 6;
  double one_force[3] = {1.0, 1.0, 1.0};
  const double box[9] = {4.0, 0.0, 0.0, 0.0, 5.0, 0.0, 0.0, 0.0, 6.0};
  rgpot::ForceOut one{one_force, 1.0, 0.0, {1, 2, 3, 4, 5, 6, 7, 8, 9}, 1};
  rgpot::ForceInput one_in{1, one_pos, &one_type, box};
  one_in.compute_stress = true;
  pot.forceImpl(one_in, &one);
  REQUIRE(one.has_stress == 1);
  REQUIRE(one.energy == 0.0);
  REQUIRE(one_force[0] == 0.0);
  for (double component : one.stress) {
    REQUIRE(component == 0.0);
  }

  const double pos[6] = {0.0, 0.0, 0.0, 1.3, 0.2, -0.1};
  const int types[2] = {6, 8};
  double forces[6] = {};
  rgpot::ForceOut plain{forces, 0.0, 0.0, {}, 0};
  const rgpot::ForceInput plain_in{2, pos, types, nullptr};
  pot.forceImpl(plain_in, &plain);

  double stressed_forces[6] = {};
  rgpot::ForceOut missing{
      stressed_forces, 0.0, 0.0, {1, 2, 3, 4, 5, 6, 7, 8, 9}, 1};
  rgpot::ForceInput missing_in{2, pos, types, nullptr};
  missing_in.compute_stress = true;
  pot.forceImpl(missing_in, &missing);
  REQUIRE(missing.has_stress == 0);
  REQUIRE(missing.energy == plain.energy);
  REQUIRE(std::memcmp(stressed_forces, forces, sizeof forces) == 0);
  for (double component : missing.stress) {
    REQUIRE(component == 0.0);
  }

  const double zero_box[9] = {};
  rgpot::ForceOut singular{
      stressed_forces, 0.0, 0.0, {1, 2, 3, 4, 5, 6, 7, 8, 9}, 1};
  rgpot::ForceInput singular_in{2, pos, types, zero_box};
  singular_in.compute_stress = true;
  pot.forceImpl(singular_in, &singular);
  REQUIRE(singular.has_stress == 0);
  for (double component : singular.stress) {
    REQUIRE(component == 0.0);
  }

  const double flat[9] = {4.0, 1.0, 0.0, 8.0, 2.0, 0.0, 0.0, 0.0, 5.0};
  rgpot::ForceOut flat_out{
      stressed_forces, 0.0, 0.0, {1, 2, 3, 4, 5, 6, 7, 8, 9}, 1};
  rgpot::ForceInput flat_in{2, pos, types, flat};
  flat_in.compute_stress = true;
  pot.forceImpl(flat_in, &flat_out);
  REQUIRE(flat_out.has_stress == 0);

  const double wide[9] = {12.0, 0.0, 0.0, 0.0, 12.0, 0.0, 0.0, 0.0, 12.0};
  const double far[6] = {0.0, 0.0, 0.0, 8.0, 0.0, 0.0};
  double far_forces[6] = {};
  rgpot::ForceOut empty{far_forces, 1.0, 0.0, {1, 2, 3, 4, 5, 6, 7, 8, 9}, 0};
  rgpot::ForceInput empty_in{2, far, types, wide};
  empty_in.compute_stress = true;
  pot.forceImpl(empty_in, &empty);
  REQUIRE(empty.has_stress == 1);
  REQUIRE(empty.energy == 0.0);
  for (double component : empty.stress) {
    REQUIRE(component == 0.0);
  }
}

TEST_CASE("LJClusterPot refuses a position that is not finite",
          "[LJClusterPot][errors]") {
  // The second pot switches, so it takes the cell walk and not the direct sum.
  rgpot::LJClusterConfig switched;
  switched.switch_width = 1.0;
  rgpot::LJClusterPot direct;
  rgpot::LJClusterPot walked(switched);
  const std::vector<int> atmtypes(13, 1);
  for (rgpot::LJClusterPot *pot : {&direct, &walked}) {
    for (const double value : {std::numeric_limits<double>::quiet_NaN(),
                               std::numeric_limits<double>::infinity()}) {
      for (const int atom : {0, 6, 12}) {
        auto positions = nebMorseCluster();
        positions(atom, 1) = value;
        REQUIRE_THROWS_AS((*pot)(positions, atmtypes, nebMorseCell()),
                          std::invalid_argument);
      }
    }
  }
}

namespace {

rgpot::ForceInput withStress(rgpot::ForceInput in) {
  in.compute_stress = true;
  return in;
}

constexpr double kFccBasis[4][3] = {
    {0, 0, 0}, {0.5, 0.5, 0}, {0.5, 0, 0.5}, {0, 0.5, 0.5}};

std::pair<double, double> closedFormLjTail(const std::vector<std::size_t> &counts,
                                           double u0, double psi, double rc,
                                           double volume) {
  const double sig6 = std::pow(psi, 6.0);
  const double rc3 = rc * rc * rc, rc6 = rc3 * rc3, rc9 = rc3 * rc6;
  double etail = 0.0, ptail = 0.0;
  for (std::size_t i = 0; i < counts.size(); ++i) {
    for (std::size_t j = i; j < counts.size(); ++j) {
      const double nij = static_cast<double>(counts[i] * counts[j]);
      const double pre = (8.0 * std::numbers::pi * nij * u0 * sig6) / (9.0 * rc9);
      const double w = (i == j) ? 1.0 : 2.0;
      etail += w * pre * (sig6 - 3.0 * rc6);
      ptail += w * 2.0 * pre * (2.0 * sig6 - 3.0 * rc6);
    }
  }
  return {etail / volume, ptail / (volume * volume)};
}

std::pair<double, double> directFccLj(double u0, double psi, double a, double r_max) {
  const int lim = static_cast<int>(std::ceil(r_max / a)) + 2;
  const double r_max2 = r_max * r_max, psi2 = psi * psi;
  double e_atom = 0.0, w_atom = 0.0;
  for (int ix = -lim; ix <= lim; ++ix) {
    for (int iy = -lim; iy <= lim; ++iy) {
      for (int iz = -lim; iz <= lim; ++iz) {
        for (const auto &s : kFccBasis) {
          const double dx = (ix + s[0]) * a, dy = (iy + s[1]) * a, dz = (iz + s[2]) * a;
          const double r2 = dx * dx + dy * dy + dz * dz;
          if (r2 > 0.0 && r2 <= r_max2) {
            const double sr6 = std::pow(psi2 / r2, 3.0);
            e_atom += 2.0 * u0 * (sr6 * sr6 - sr6);
            w_atom += 4.0 * u0 * (2.0 * sr6 * sr6 - sr6);
          }
        }
      }
    }
  }
  return {e_atom, (4.0 / (a * a * a)) * w_atom};
}

} // namespace

TEST_CASE("LJPot analytic tail correction and default-off parity", "[LJPot][tail]") {
  const rgpot::LJPot implicit_off;
  const rgpot::LJPot explicit_off(rgpot::LJConfig{.tail_correction = false});
  const rgpot::LJPot tail_on(rgpot::LJConfig{.tail_correction = true});

  REQUIRE_FALSE(implicit_off.config().tail_correction);
  REQUIRE(tail_on.config().tail_correction);
  REQUIRE(implicit_off.paramsKey() == explicit_off.paramsKey());
  REQUIRE(implicit_off.paramsKey() == rgpot::LJClusterPot{}.paramsKey());
  REQUIRE(tail_on.paramsKey() != implicit_off.paramsKey());

  const AtomMatrix cluster = nebMorseCluster();
  const std::vector<int> cz{18, 36, 18, 54, 36, 18, 54, 18, 36, 18, 54, 36, 18};
  const double cbox[9] = {20.0, 0.0, 0.0, 0.5, 21.0, 0.0, -0.3, 0.4, 22.0};
  const std::size_t cn = cz.size();
  std::vector<double> f1(3 * cn, 0.0), f2(3 * cn, 0.0), e1(cn, 0.0), e2(cn, 0.0),
      v1(6 * cn, 0.0), v2(6 * cn, 0.0);
  rgpot::ForceOut o1{f1.data(), 0.0, 0.0, {}, 0}, o2{f2.data(), 0.0, 0.0, {}, 0};
  implicit_off.forcePerAtom(withStress({cn, cluster.data(), cz.data(), cbox}), &o1, {e1.data(), v1.data()});
  explicit_off.forcePerAtom(withStress({cn, cluster.data(), cz.data(), cbox}), &o2, {e2.data(), v2.data()});
  REQUIRE(std::memcmp(&o1.energy, &o2.energy, sizeof(double)) == 0);
  REQUIRE(std::memcmp(o1.stress, o2.stress, sizeof(o1.stress)) == 0);
  REQUIRE(std::memcmp(f1.data(), f2.data(), 3 * cn * sizeof(double)) == 0);
  REQUIRE(std::memcmp(e1.data(), e2.data(), cn * sizeof(double)) == 0);
  REQUIRE(std::memcmp(v1.data(), v2.data(), 6 * cn * sizeof(double)) == 0);

  const double u0 = 0.0104, psi = 3.40, rc = 8.5;
  const rgpot::LJPot pot_tail(
      rgpot::LJConfig{.u0 = u0, .cutoff = rc, .psi = psi, .tail_correction = true});

  SECTION("closed form (rho, rc) and multi-species composition") {
    const AtomMatrix pos{{0.0, 0.0, 0.0},   {10.5, 0.0, 0.0},  {0.0, 11.0, 0.0},
                         {0.0, 0.0, 11.5},  {10.5, 11.0, 0.0}, {10.5, 11.0, 11.5}};
    const std::vector<int> z{18, 36, 36, 54, 54, 54};
    const double box[9] = {30.0, 0.0, 0.0, 1.2, 32.0, 0.0, -0.8, 0.9, 34.0};
    const double volume = rgpot::cellVolume(box);
    const double rho = static_cast<double>(z.size()) / volume;
    std::vector<double> forces(3 * z.size(), 0.0);
    rgpot::ForceOut out{forces.data(), 0.0, 0.0, {}, 0};
    pot_tail.forceImpl(withStress({z.size(), pos.data(), z.data(), box}), &out);

    const auto [want_e, want_p] = closedFormLjTail({1, 2, 3}, u0, psi, rc, volume);
    const double sr3 = std::pow(psi / rc, 3.0), sr9 = sr3 * sr3 * sr3;
    const double closed_e =
        (8.0 * std::numbers::pi * static_cast<double>(z.size()) * rho * u0 *
         std::pow(psi, 3.0) / 9.0) * (sr9 - 3.0 * sr3);
    const double closed_p =
        (16.0 * std::numbers::pi * rho * rho * u0 * std::pow(psi, 3.0) / 9.0) *
        (2.0 * sr9 - 3.0 * sr3);

    REQUIRE_THAT(want_e, WithinRel(closed_e, 1e-14));
    REQUIRE_THAT(want_p, WithinRel(closed_p, 1e-14));
    REQUIRE_THAT(out.energy, WithinRel(want_e, 1e-14));
    for (int k : {0, 4, 8}) {
      REQUIRE_THAT(-out.stress[k], WithinRel(want_p, 1e-14));
    }
    for (int k : {1, 2, 3, 5, 6, 7}) {
      REQUIRE(out.stress[k] == 0.0);
    }

    const double slab[9] = {30.0, 0.0, 0.0, 0.0, 32.0, 0.0, 0.0, 0.0, 0.0};
    rgpot::ForceOut out_slab{forces.data(), 0.0, 0.0, {}, 0};
    pot_tail.forceImpl(withStress({z.size(), pos.data(), z.data(), slab}), &out_slab);
    REQUIRE(out_slab.energy == 0.0);
    REQUIRE(out_slab.has_stress == 0);
  }

  SECTION("direct fcc sum to a large cutoff") {
    const double a = std::cbrt(4.0), rc_fcc = 3.5, side = 8.0 * a;
    const double box[9] = {side, 0.0, 0.0, 0.0, side, 0.0, 0.0, 0.0, side};
    std::vector<double> pos;
    std::vector<int> z;
    for (int ix = 0; ix < 8; ++ix) {
      for (int iy = 0; iy < 8; ++iy) {
        for (int iz = 0; iz < 8; ++iz) {
          for (const auto &s : kFccBasis) {
            pos.push_back((ix + s[0]) * a);
            pos.push_back((iy + s[1]) * a);
            pos.push_back((iz + s[2]) * a);
            z.push_back(18);
          }
        }
      }
    }
    const std::size_t n = z.size();
    const auto [e_direct, p_direct] = directFccLj(1.0, 1.0, a, 25.0);
    const rgpot::LJPot fcc_tail(
        rgpot::LJConfig{.u0 = 1.0, .cutoff = rc_fcc, .psi = 1.0, .tail_correction = true});
    std::vector<double> forces(3 * n, 0.0);
    rgpot::ForceOut out{forces.data(), 0.0, 0.0, {}, 0};
    fcc_tail.forceImpl(withStress({n, pos.data(), z.data(), box}), &out);
    REQUIRE_THAT(out.energy / static_cast<double>(n), WithinRel(e_direct, 1e-3));
    REQUIRE_THAT(-(out.stress[0] + out.stress[4] + out.stress[8]) / 3.0,
                 WithinRel(p_direct, 1e-3));
  }
}
