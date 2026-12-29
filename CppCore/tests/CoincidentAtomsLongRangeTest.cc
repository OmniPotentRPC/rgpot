// MIT License
// Copyright 2023--present rgpot developers

#include <cstddef>
#include <memory>
#include <vector>

#include <catch2/catch_all.hpp>

#include "CoincidentAtoms.hpp"
#include "rgpot/LongRange/Dispersion.hpp"
#include "rgpot/LongRange/Electro.hpp"
#include "rgpot/LongRange/Nlh.hpp"

using coincident::crystal;
using coincident::diamond;
using coincident::fcc;
using coincident::requireAllRefused;
namespace lr = rgpot::lr;

TEST_CASE("The Coulomb sums refuse two atoms on one point",
          "[coincident][long_range]") {
  const auto method =
      GENERATE(lr::CoulombMethod::Ewald, lr::CoulombMethod::SPME,
               lr::CoulombMethod::DSF);
  CAPTURE(static_cast<int>(method));
  lr::CoulombConfig config;
  config.method = method;
  config.alpha = 0.45;
  config.kmax = 6;
  config.cutoff = 6.0;
  // DSF reads no cell: only equal positions coincide.
  requireAllRefused(
      "Coulomb",
      [&] {
        std::vector<double> charges(8);
        for (std::size_t i = 0; i < charges.size(); ++i) {
          charges[i] = i % 2 == 0 ? 1.0 : -1.0;
        }
        return std::make_unique<lr::CoulombPot>(
            config, std::make_shared<lr::FixedCharges>(charges, 0.0));
      },
      crystal(6.0, 1, diamond(), std::vector<int>(8, 11)),
      method != lr::CoulombMethod::DSF);
}

TEST_CASE("Dispersion and NLH refuse two atoms on one point",
          "[coincident][long_range]") {
  lr::DispersionConfig qdo;
  qdo.kind = lr::DispersionKind::QDO;
  qdo.periodic = true;
  qdo.cutoff = 12.0;
  requireAllRefused("QDO", [&] { return std::make_unique<lr::DispersionPot>(qdo); },
                    crystal(5.0, 1, fcc(), {6, 8, 1, 6}));
  requireAllRefused("NLH", [] { return std::make_unique<lr::NlhPot>(); },
                    crystal(4.0, 1, fcc(), {14, 29, 8, 1}), false);
}
