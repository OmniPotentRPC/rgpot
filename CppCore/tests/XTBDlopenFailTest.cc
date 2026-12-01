// MIT License
// Copyright 2023--present rgpot developers

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>

#include <array>
#include <cstdlib>
#include <stdexcept>
#include <string>

#include "rgpot/XTBPot/XTBDlopen.hpp"

TEST_CASE("XTBDlopen clears stress when the engine fails", "[xtb][dlopen]") {
  const char *path = std::getenv("RGPOT_XTB_FAIL_ENGINE");
  REQUIRE(path != nullptr);
  rgpot::XTBDlopenConfig cfg;
  cfg.engine_path = path;
  rgpot::XTBDlopen pot(cfg);

  const double pos[3] = {0.0, 0.0, 0.0};
  const int z = 8;
  const double box[9] = {20, 0, 0, 0, 20, 0, 0, 0, 20};
  std::array<double, 3> forces{{9.0, 9.0, 9.0}};
  rgpot::ForceOut out{};
  out.F = forces.data();
  out.energy = 4.0;
  out.variance = 5.0;
  out.has_stress = 7;
  for (int i = 0; i < 9; ++i) {
    out.stress[i] = static_cast<double>(i + 1);
  }
  const rgpot::ForceInput in{1, pos, &z, box};
  REQUIRE_THROWS_WITH(
      pot.forceImpl(in, &out),
      Catch::Matchers::ContainsSubstring("force evaluation failed"));
  REQUIRE(out.has_stress == 0);
  REQUIRE(out.energy == 4.0);
  REQUIRE(out.variance == 5.0);
  REQUIRE(forces[0] == 9.0);
  for (double component : out.stress) {
    REQUIRE(component == 0.0);
  }
}
