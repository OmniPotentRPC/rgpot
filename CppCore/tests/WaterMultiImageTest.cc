// MIT License
// Copyright 2023--present rgpot developers
//
// The water kernels in cells that are short compared with their cutoff.

#include <algorithm>
#include <array>
#include <cstddef>
#include <limits>
#include <memory>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>

#include <catch2/catch_all.hpp>

#include "ImageSums.hpp"
#include "rgpot/Water/WaterPots.hpp"
#include "rgpot/Water/potential_base.hpp"

namespace {

/// A water kernel takes all hydrogens, then all oxygens, then all platinum.
/// A repeated cell lists whole copies, so this puts its atoms in that order.
template <typename Pot> struct Sorted {
  Pot pot;

  [[nodiscard]] rgpot::PotCaps caps() const { return pot.caps(); }

  void forceImpl(const rgpot::ForceInput &in, rgpot::ForceOut *out) {
    forceBatch({.nSystems = 1, .in = &in, .out = out});
  }

  void forceBatch(const rgpot::ForceBatch &batch) {
    const rgpot::ForceInput &in = *batch.in;
    std::vector<std::size_t> order(in.nAtoms);
    std::iota(order.begin(), order.end(), std::size_t{0});
    std::stable_sort(order.begin(), order.end(),
                     [&](std::size_t a, std::size_t b) {
                       return in.atmnrs[a] < in.atmnrs[b];
                     });
    std::vector<int> numbers;
    std::vector<double> positions;
    for (std::size_t a : order) {
      numbers.push_back(in.atmnrs[a]);
      positions.insert(positions.end(), in.pos + 3 * a, in.pos + 3 * a + 3);
    }
    std::vector<double> forces(positions.size());
    rgpot::ForceInput sorted = in;
    sorted.pos = positions.data();
    sorted.atmnrs = numbers.data();
    double *const given = batch.out->F;
    batch.out->F = forces.data();
    pot.forceBatch({.nSystems = 1, .in = &sorted, .out = batch.out});
    batch.out->F = given;
    for (std::size_t k = 0; k < order.size(); ++k) {
      std::copy_n(&forces[3 * k], 3, given + 3 * order[k]);
    }
  }
};

/// The platinum of PotentialBase, with every atom movable.
struct Platinum : forcefields::PotentialBase {
  static constexpr bool kEdgesOnly = true;

  [[nodiscard]] static rgpot::PotCaps caps() { return {}; }

  void forceBatch(const rgpot::ForceBatch &batch) {
    const rgpot::ForceInput &in = *batch.in;
    std::vector<double> positions(in.pos, in.pos + 3 * in.nAtoms);
    const double periods[3] = {in.box[0], in.box[4], in.box[8]};
    const std::unique_ptr<bool[]> fixed(new bool[in.nAtoms]());
    computePt(static_cast<int>(in.nAtoms), positions.data(), batch.out->F,
              batch.out->energy, periods, fixed.get());
  }
};

const std::array<double, 9> kCube{10, 0, 0, 0, 10, 0, 0, 0, 10};

/// Two molecules, the second one moved by `shift`.
template <typename Pot>
image_sums::Result dimer(const std::array<double, 3> &shift,
                         const std::array<double, 9> &cell) {
  const std::vector<double> one{0.8, 0.1, 2.5, -0.7, 0.05, 2.55, 0, 0, 2};
  std::vector<double> positions(18);
  for (std::size_t k = 0; k < 9; ++k) {
    positions[k < 6 ? k : 6 + k] = one[k];
    positions[k < 6 ? 6 + k : 9 + k] = one[k] + shift[k % 3];
  }
  Pot pot;
  return image_sums::evaluate(pot, {1, 1, 1, 1, 8, 8}, positions, cell, false);
}

template <typename Pot> void requireRefusals() {
  const double nan = std::numeric_limits<double>::quiet_NaN();
  const std::array<double, 9> flat{10, 10, 0, 10, 10, 0, 0, 0, 10};
  REQUIRE_NOTHROW(dimer<Pot>({3, 0, 0}, kCube));
  REQUIRE_THROWS_AS(dimer<Pot>({3, nan, 0}, kCube), std::invalid_argument);
  REQUIRE_THROWS_AS(dimer<Pot>({3, 0, 0}, flat), std::invalid_argument);
  // The second molecule is an image of the first.
  REQUIRE_THROWS_AS(dimer<Pot>({10, 0, 0}, kCube), std::domain_error);
}

} // namespace

TEST_CASE("Water sums every periodic image", "[water][images]") {
  image_sums::requireFrames(Sorted<rgpot::TIP4PPot>{}, "tip4p");
  image_sums::requireFrames(Sorted<rgpot::SPCEPot>{}, "spce");
}

TEST_CASE("Water on platinum sums every periodic image", "[water][images]") {
  image_sums::requireFrames(Sorted<rgpot::TIP4PPtPot>{}, "tip4p_pt");
}

TEST_CASE("The platinum of the water kernels sums every periodic image",
          "[water][pt][images]") {
  image_sums::requireFrames(Platinum{}, "pt");
}

TEST_CASE("A water kernel sums every image of a slab and a wire",
          "[water][images]") {
  image_sums::requireOpenRows(Sorted<rgpot::TIP4PPot>{}, "tip4p");
  image_sums::requireOpenRows(Sorted<rgpot::SPCEPot>{}, "spce");
}

TEST_CASE("Water on platinum leaves the row off its mirror open",
          "[water][images]") {
  image_sums::Frame frame = image_sums::frameOf("tip4p_pt", "square");
  rgpot::TIP4PPtPot pot;
  const auto along = [&](double edge) {
    frame.cell[8] = edge;
    return image_sums::evaluate(pot, frame.numbers, frame.positions, frame.cell,
                                false);
  };
  image_sums::requireEqual(along(0.0), along(100.0), frame);
}

TEST_CASE("Water on platinum needs a lattice that the mirror keeps",
          "[water][images]") {
  image_sums::Frame frame = image_sums::frameOf("tip4p_pt", "square");
  rgpot::TIP4PPtPot pot;
  const auto along = [&](double x, double y) {
    frame.cell[6] = x;
    frame.cell[7] = y;
    return image_sums::evaluate(pot, frame.numbers, frame.positions, frame.cell,
                                false);
  };
  // The images along the third vector are out of range, so its slant does not
  // change the energy. Half a face diagonal is mirrored onto the lattice.
  frame.cell[8] = 24.0;
  const double half = 0.5 * frame.cell[0];
  image_sums::requireEqual(along(half, half), along(0.0, 0.0), frame);
  REQUIRE_THROWS_AS(along(0.5, 0.0), std::invalid_argument);
}

TEST_CASE("A water kernel refuses what has no lattice sum", "[water][images]") {
  requireRefusals<rgpot::TIP4PPot>();
  requireRefusals<rgpot::SPCEPot>();
  requireRefusals<rgpot::TIP4PPtPot>();
}
