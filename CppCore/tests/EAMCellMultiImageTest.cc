// MIT License
// Copyright 2023--present rgpot developers
//
// EAMPot in cells that are short compared with its cutoff, and in cells
// whose vectors are not at right angles.

#include <array>
#include <stdexcept>

#include <catch2/catch_all.hpp>

#include "ImageSums.hpp"
#include "rgpot/EAM/EAMPot.hpp"

TEST_CASE("EAMPot sums every periodic image", "[eam][images]") {
  image_sums::requireFrames(rgpot::EAMPot(), "eam_cell");
}

TEST_CASE("EAMPot sums every image of a slab and a wire", "[eam][images]") {
  image_sums::requireOpenRows(rgpot::EAMPot(), "eam_cell");
}

TEST_CASE("EAMPot keeps no list of a short cell", "[eam][images]") {
  rgpot::EAMPot pot;
  rgpot::EAMPot fresh;
  pot.setNeighbourMode(rgpot::nlist::Mode::Stored);
  fresh.setNeighbourMode(rgpot::nlist::Mode::Stored);
  image_sums::requireListDropped(pot, fresh,
                                 image_sums::load("eam_cell").front());
}

TEST_CASE("EAMPot refuses what has no lattice sum", "[eam][images]") {
  rgpot::EAMPot pot;
  // Its first two vectors are parallel.
  const std::array<double, 9> flat{4, 4, 0, 4, 4, 0, 0, 0, 4};
  REQUIRE_THROWS_AS(image_sums::evaluate(pot, {13}, {0, 0, 0}, flat, false),
                    std::invalid_argument);
  const std::array<double, 9> cube{4, 0, 0, 0, 4, 0, 0, 0, 4};
  REQUIRE_THROWS_AS(
      image_sums::evaluate(pot, {13, 13}, {1, 1, 1, 1, 1, 1}, cube, false),
      std::domain_error);
}
