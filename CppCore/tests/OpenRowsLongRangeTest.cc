// MIT License
// Copyright 2023--present rgpot developers
//
// Slabs and wires in the dispersion models of rgpot::lr. A model that reads
// pairs and nothing else takes them. One that sums over the reciprocal
// lattice refuses them.

#include <vector>

#include <catch2/catch_all.hpp>

#include "OpenRows.hpp"
#include "rgpot/LongRange/Dispersion.hpp"

using open_rows::Cell;
using rgpot::lr::DispersionConfig;
using rgpot::lr::DispersionKind;
using rgpot::lr::DispersionPot;

namespace {

const Cell kCube{6.2, 0, 0, 0, 5.8, 0, 0, 0, 6.5};
const Cell kSlanted{5.9, 0.8, -0.3, 1.9, 5.6, 0.7, -1.2, 1.4, 6.1};
const std::vector<double> kPositions{0.2, 0.1, 0.3, 3.1, 0.4, 2.9,
                                     0.5, 3.0, 3.3, 2.8, 3.2, 0.1};
const std::vector<int> kNumbers{6, 8, 1, 6};

DispersionConfig periodic(DispersionKind kind) {
  DispersionConfig config;
  config.kind = kind;
  config.periodic = true;
  return config;
}

} // namespace

TEST_CASE("Dispersion from pairs takes a slab and a wire",
          "[images][open-rows][long-range]") {
  std::vector<DispersionKind> kinds{DispersionKind::QDO};
#ifdef RGPOT_HAS_DFTD3
  kinds.push_back(DispersionKind::D3BJ);
#endif
  for (const DispersionKind kind : kinds) {
    INFO("kind " << static_cast<int>(kind));
    for (const Cell &cell : {kCube, kSlanted}) {
      open_rows::requireOpen(DispersionPot(periodic(kind)), kNumbers,
                             kPositions, cell, 1e-10, 1e-10);
    }
  }
}

TEST_CASE("Dispersion with a reciprocal sum refuses a slab and a wire",
          "[images][open-rows][long-range]") {
  std::vector<DispersionKind> kinds{DispersionKind::MBD};
#ifdef RGPOT_HAS_DFTD4
  kinds.push_back(DispersionKind::D4);
#endif
  for (const DispersionKind kind : kinds) {
    INFO("kind " << static_cast<int>(kind));
    for (const open_rows::Open &open : open_rows::openings(kSlanted)) {
      INFO(open.name);
      DispersionPot pot(periodic(kind));
      REQUIRE_THROWS(
          open_rows::evaluate(pot, kNumbers, kPositions, open.zero, false));
    }
  }
}
