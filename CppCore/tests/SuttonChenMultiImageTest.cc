// MIT License
// Copyright 2023--present rgpot developers
//
// Sutton-Chen in cells that are short compared with its cutoff.

#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <vector>

#include <catch2/catch_all.hpp>

#include "ImageSums.hpp"
#include "rgpot/SuttonChen/SuttonChenPot.hpp"
#include "rgpot/SuttonChen/SuttonChenScales.hpp"

namespace {

rgpot::SuttonChenConfig periodicGold() {
  rgpot::SuttonChenConfig gold = rgpot::sutton_chen_gold();
  gold.cutoff = 8.0;
  gold.periodic = true;
  return gold;
}

} // namespace

TEST_CASE("Sutton-Chen sums every periodic image", "[SuttonChen][images]") {
  image_sums::requireFrames(rgpot::SuttonChenPot(periodicGold()),
                            "sutton_chen");
}

TEST_CASE("Sutton-Chen sums every image of a slab and a wire",
          "[SuttonChen][images]") {
  rgpot::SuttonChenConfig gold = periodicGold();
  image_sums::requireOpenRows(rgpot::SuttonChenPot(gold), "sutton_chen");
}

TEST_CASE("The C entry of Sutton-Chen sums every periodic image",
          "[SuttonChen][images]") {
  using Catch::Matchers::WithinAbs;
  const rgpot::SuttonChenConfig gold = periodicGold();
  const rgpot_sc_config raw{gold.epsilon, gold.c,      gold.a, gold.n,
                            gold.m,       gold.cutoff, 1};
  for (const image_sums::Frame &frame : image_sums::load("sutton_chen")) {
    DYNAMIC_SECTION(frame.name) {
      double energy = 0.0;
      std::vector<double> forces(frame.positions.size());
      REQUIRE(rgpot_sutton_chen_energy_forces(
                  &raw, static_cast<int32_t>(frame.numbers.size()),
                  frame.positions.data(), frame.cell.data(), &energy,
                  forces.data()) == 0);
      REQUIRE_THAT(energy,
                   WithinAbs(frame.energy, image_sums::energyBound(frame)));
      for (std::size_t k = 0; k < forces.size(); ++k) {
        INFO("force component " << k);
        REQUIRE_THAT(forces[k],
                     WithinAbs(frame.forces[k], image_sums::forceBound(frame)));
      }
    }
  }
}

TEST_CASE("Sutton-Chen keeps no list of a short cell", "[SuttonChen][images]") {
  rgpot::SuttonChenPot pot(periodicGold());
  rgpot::SuttonChenPot fresh(periodicGold());
  pot.setNeighbourMode(rgpot::nlist::Mode::Stored);
  fresh.setNeighbourMode(rgpot::nlist::Mode::Stored);
  image_sums::requireListDropped(pot, fresh,
                                 image_sums::load("sutton_chen").front());
}

TEST_CASE("A flat periodic cell is refused by Sutton-Chen",
          "[SuttonChen][images]") {
  const rgpot::SuttonChenPot pot(periodicGold());
  const double flat[9] = {4, 4, 0, 4, 4, 0, 0, 0, 4};
  const double pos[3] = {0, 0, 0};
  const int type = 79;
  double force[3] = {};
  rgpot::ForceOut out{};
  out.F = force;
  REQUIRE_THROWS_AS(pot.forceImpl({1, pos, &type, flat}, &out),
                    std::invalid_argument);
}
