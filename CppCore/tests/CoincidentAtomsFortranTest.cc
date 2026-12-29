// MIT License
// Copyright 2023--present rgpot developers

#include <memory>
#include <vector>

#include <catch2/catch_all.hpp>

#include "CoincidentAtoms.hpp"
#include "rgpot/fortran/FortranPots.hpp"

using coincident::crystal;
using coincident::diamond;
using coincident::fcc;
using coincident::requireAllRefused;
using namespace rgpot::fortranpots;

namespace {
template <class Pot> std::unique_ptr<Pot> make() {
  return std::make_unique<Pot>();
}
} // namespace

TEST_CASE("The Fortran kernels refuse two atoms on one point",
          "[coincident][fortran]") {
  const int cells = GENERATE(1, 3);
  CAPTURE(cells);
  const auto silicon =
      crystal(5.43, cells, diamond(), std::vector<int>(8, 14));
  requireAllRefused("SW", make<SWPot>, silicon);
  requireAllRefused("EDIP", make<EDIPPot>, silicon);
  requireAllRefused("Lenosky", make<LenoskyPot>, silicon);
  requireAllRefused("Tersoff", make<TersoffPot>, silicon);
  requireAllRefused("Tersoff of silicon carbide", make<TersoffPot>,
                    crystal(4.36, cells, diamond(),
                            {14, 14, 14, 14, 6, 6, 6, 6}));
  requireAllRefused("EAM-Al", make<EAMAlPot>,
                    crystal(4.05, cells, fcc(), {13, 13, 13, 13}));
  requireAllRefused("FeHe", make<FeHePot>,
                    crystal(3.6, cells, fcc(), {26, 26, 2, 26}));
  auto sites = fcc();
  sites.push_back({0.5, 0.5, 0.5});
  requireAllRefused("CuH2", make<CuH2Pot>,
                    crystal(3.7, cells, sites, {29, 29, 29, 29, 1}));
}
