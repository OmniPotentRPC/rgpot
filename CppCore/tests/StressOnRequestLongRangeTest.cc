// MIT License
// Copyright 2023--present rgpot developers

#include "rgpot/LongRange/Dispersion.hpp"
#include "rgpot/LongRange/Electro.hpp"
#include "rgpot/LongRange/Nlh.hpp"

#include "StressOnRequest.hpp"

#include <memory>

TEST_CASE("NLH stress is the always-on tensor only on request",
          "[stress][nlh]") {
  rgpot::lr::NlhPot pot;
  const std::array<double, 9> published = {-0.0001390025876900353, 0, 0, 0, 0,
                                           0,                       0, 0, 0};
  requireStressOnRequest(pot, cubePair(1.0, 6.0, 1, 1), published, 1);
}

TEST_CASE("QDO dispersion stress is the always-on tensor only on request",
          "[stress][qdo]") {
  rgpot::lr::DispersionConfig cfg;
  cfg.cutoff = 8.0;
  rgpot::lr::DispersionPot pot(cfg);
  const std::array<double, 9> published = {1.4189894041398266e-05, 0, 0, 0, 0,
                                           0,                      0, 0, 0};
  requireStressOnRequest(pot, cubePair(3.5, 12.0, 6, 6), published, 1);
}

TEST_CASE("Ewald stress is the always-on tensor only on request",
          "[stress][coulomb]") {
  rgpot::lr::CoulombConfig cfg;
  cfg.cutoff = 6.0;
  cfg.kmax = 5;
  cfg.grid[0] = cfg.grid[1] = cfg.grid[2] = 16;
  cfg.stress = false;
  auto charges = std::make_shared<rgpot::lr::FixedCharges>(
      std::vector<double>{1.0, -1.0}, 0.0);
  rgpot::lr::CoulombPot pot(cfg, charges);
  const std::array<double, 9> published = {
      0.0074206073907956138, -3.9535870793244004e-21, 2.8080450420158262e-21,
      -3.9535870793244004e-21, -5.3753342327354023e-05, 3.9261547455930966e-21,
      2.8080450420158262e-21, 3.9261547455930966e-21, -5.3753342327354227e-05};
  requireStressOnRequest(pot, cubePair(2.0, 10.0, 1, 1), published, 1);
}
