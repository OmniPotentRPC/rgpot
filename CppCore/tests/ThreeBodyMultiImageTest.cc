// MIT License
// Copyright 2023--present rgpot developers
//
// Stillinger-Weber and Tersoff in cells that are short compared with their
// cutoff.

#include <algorithm>
#include <array>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

#include <catch2/catch_all.hpp>

#include "ImageSums.hpp"
#include "rgpot/StillingerWeber/SWPot.hpp"
#include "rgpot/StillingerWeber/SWSi.hpp"
#include "rgpot/Tersoff/TersoffSiC.hpp"

namespace {

rgpot::StillingerWeberPot table() {
  return rgpot::StillingerWeberPot(rgpot::StillingerWeberConfig::fromFile(
      "CppCore/tests/data/image_sums/sw_table.sw"));
}

/// An edge of length zero gives what an edge longer than every bond gives.
template <typename Pot>
void requireOpenEdge(Pot &&pot, const std::string &file) {
  using Catch::Matchers::WithinAbs;
  image_sums::Frame frame = image_sums::load(file).front();
  const auto along = [&](double edge) {
    frame.cell[8] = edge;
    return image_sums::evaluate(pot, frame.numbers, frame.positions, frame.cell,
                                false);
  };
  const image_sums::Result open = along(0.0);
  const image_sums::Result wide = along(100.0);
  REQUIRE_THAT(open.energy,
               WithinAbs(wide.energy, image_sums::energyBound(frame)));
  for (std::size_t k = 0; k < open.forces.size(); ++k) {
    INFO("force component " << k);
    REQUIRE_THAT(open.forces[k],
                 WithinAbs(wide.forces[k], image_sums::forceBound(frame)));
  }
}

/// A batch has the bits of single calls.
template <typename Pot> void requireBatch(Pot &&pot, const std::string &file) {
  for (const image_sums::Frame &frame : image_sums::load(file)) {
    INFO(file << " " << frame.name);
    const std::size_t dim = frame.positions.size();
    std::vector<double> positions = frame.positions;
    positions.insert(positions.end(), frame.positions.begin(),
                     frame.positions.end());
    positions[dim] += 0.1;
    std::array<double, 2> energies{};
    std::vector<double> gradients(2 * dim);
    pot.energyAndGradientBatch(2, positions.data(), frame.numbers.data(),
                               frame.cell.data(), frame.numbers.size(),
                               energies.data(), gradients.data());
    for (std::size_t c = 0; c < 2; ++c) {
      double energy = 0.0;
      std::vector<double> gradient(dim);
      pot.energyAndGradient(&positions[c * dim], frame.numbers.data(),
                            frame.cell.data(), frame.numbers.size(), &energy,
                            gradient.data());
      REQUIRE(energies[c] == energy);
      REQUIRE(
          std::equal(gradient.begin(), gradient.end(),
                     gradients.begin() + static_cast<std::ptrdiff_t>(c * dim)));
    }
  }
}

/// Neither a position that is not finite nor a flat cell has a lattice sum.
template <typename Pot> void requireRefusals(Pot &&pot, int z) {
  const std::array<double, 9> cube{3, 0, 0, 0, 3, 0, 0, 0, 3};
  const std::array<double, 9> flat{3, 3, 0, 3, 3, 0, 0, 0, 3};
  const double nan = std::numeric_limits<double>::quiet_NaN();
  REQUIRE_THROWS_AS(
      image_sums::evaluate(pot, {z, z}, {0, 0, 0, 1.5, nan, 1.5}, cube, false),
      std::invalid_argument);
  REQUIRE_THROWS_AS(image_sums::evaluate(pot, {z}, {0, 0, 0}, flat, false),
                    std::invalid_argument);
}

} // namespace

TEST_CASE("Stillinger-Weber sums every periodic image", "[sw][images]") {
  image_sums::requireFrames(rgpot::StillingerWeberSi(), "sw_1985");
  image_sums::requireFrames(table(), "sw_table");
}

TEST_CASE("Tersoff sums every periodic image", "[tersoff][images]") {
  image_sums::requireFrames(rgpot::TersoffSiC(), "tersoff_si");
  image_sums::requireFrames(rgpot::TersoffSiC(), "tersoff_sic");
}

TEST_CASE("A three-body kernel leaves an edge of length zero open",
          "[sw][tersoff][images]") {
  requireOpenEdge(rgpot::StillingerWeberSi(), "sw_1985");
  requireOpenEdge(table(), "sw_table");
  requireOpenEdge(rgpot::TersoffSiC(), "tersoff_sic");
}

TEST_CASE("A batch of three-body cells sums every periodic image",
          "[sw][tersoff][images]") {
  requireBatch(rgpot::StillingerWeberSi(), "sw_1985");
  requireBatch(rgpot::TersoffSiC(), "tersoff_sic");
}

TEST_CASE("A three-body kernel refuses what has no lattice sum",
          "[sw][tersoff][images]") {
  requireRefusals(rgpot::StillingerWeberSi(), 14);
  requireRefusals(table(), 14);
  requireRefusals(rgpot::TersoffSiC(), 6);
}

TEST_CASE("Tersoff keeps no list of a short cell", "[tersoff][images]") {
  const image_sums::Frame frame = image_sums::load("tersoff_sic").front();
  rgpot::TersoffSiC pot;
  rgpot::TersoffSiC fresh;
  pot.setNeighbourMode(rgpot::nlist::Mode::Stored);
  fresh.setNeighbourMode(rgpot::nlist::Mode::Stored);
  image_sums::requireListDropped(pot, fresh, frame);

  pot.setHeldSkin(0.5);
  const image_sums::Supercell wide = image_sums::repeated(frame);
  image_sums::evaluate(pot, wide.numbers, wide.positions, wide.cell, false);
  REQUIRE(pot.heldList().built);
  image_sums::evaluate(pot, frame.numbers, frame.positions, frame.cell, false);
  REQUIRE_FALSE(pot.heldList().built);
}
