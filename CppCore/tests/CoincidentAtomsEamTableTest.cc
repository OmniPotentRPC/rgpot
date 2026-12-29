// MIT License
// Copyright 2023--present rgpot developers

#include <memory>
#include <string>

#include <catch2/catch_all.hpp>

#include "CoincidentAtoms.hpp"
#include "rgpot/EAMTable/EAMTablePot.hpp"

TEST_CASE("Tabulated EAM refuses two atoms on one point", "[coincident]") {
  const int cells = GENERATE(1, 4);
  CAPTURE(cells);
  rgpot::EAMTableConfig config;
  config.path = "CppCore/tests/data/eam_table/CuNi.eam.alloy";
  coincident::requireAllRefused(
      "EAM table",
      [&] { return std::make_unique<rgpot::EAMTablePot>(config); },
      coincident::crystal(3.6, cells, coincident::fcc(), {29, 28, 29, 28}));
}
