// MIT License
// Copyright 2023--present rgpot developers
//
// xtb before 6.8.0 changes the dispersion data of GFN2 for the whole process
// when GFN0 is loaded. This program is one test case, because the order of
// the loads is what it checks.

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>

#include <cstdlib>
#include <vector>

#include "rgpot/XTBPot/XTBDlopen.hpp"
#include "rgpot/XTBPot/XTBPot.hpp"

using Catch::Matchers::ContainsSubstring;
using Catch::Matchers::WithinAbs;
using rgpot::GFNMethod;

namespace {

struct Molecule {
  std::vector<int> z;
  std::vector<double> x;
};

// The shift of silane is 5e-3 eV.
const Molecule kSilane = {{14, 1, 1, 1, 1},
                          {0.0, 0.0, 0.0, 0.855, 0.855, 0.855, -0.855, -0.855,
                           0.855, -0.855, 0.855, -0.855, 0.855, -0.855,
                           -0.855}};
const Molecule kWater = {
    {8, 1, 1},
    {0.0, 0.0, 0.11779, 0.0, 0.75545, -0.47116, 0.0, -0.75545, -0.47116}};

rgpot::XTBConfig with(GFNMethod method) {
  rgpot::XTBConfig cfg;
  cfg.method = method;
  return cfg;
}

template <class Pot> double energy(Pot &pot, const Molecule &m) {
  const double cell[9] = {50.0, 0.0, 0.0, 0.0, 50.0, 0.0, 0.0, 0.0, 50.0};
  std::vector<double> forces(m.x.size());
  rgpot::ForceOut out{};
  out.F = forces.data();
  pot.forceImpl({m.z.size(), m.x.data(), m.z.data(), cell}, &out);
  return out.energy;
}

} // namespace

TEST_CASE("GFN2 loaded after GFN0 has the right energy or is refused",
          "[xtb][gfn0]") {
  constexpr double kTol = 1e-6;
  const bool shared_data = xtb_getAPIVersion() < 20000;

  rgpot::XTBPot early(with(GFNMethod::GFN2xTB));
  const double gfn2 = energy(early, kSilane);
  rgpot::XTBPot gfn1_before(with(GFNMethod::GFN1xTB));
  const double gfn1 = energy(gfn1_before, kSilane);

  rgpot::XTBPot gfn0(with(GFNMethod::GFN0xTB));
  const double first_gfn0 = energy(gfn0, kSilane);

  rgpot::XTBPot gfn1_after(with(GFNMethod::GFN1xTB));
  CHECK_THAT(energy(gfn1_after, kSilane), WithinAbs(gfn1, kTol));
  rgpot::XTBPot gfn0_again(with(GFNMethod::GFN0xTB));
  CHECK_THAT(energy(gfn0_again, kSilane), WithinAbs(first_gfn0, kTol));
  CHECK_THAT(energy(early, kSilane), WithinAbs(gfn2, kTol));

  rgpot::XTBPot late(with(GFNMethod::GFN2xTB));
  if (shared_data) {
    CHECK_THROWS_WITH(energy(late, kSilane),
                      ContainsSubstring("after GFN0-xTB") &&
                          ContainsSubstring("new process") &&
                          ContainsSubstring("6.8.0"));
    // Another composition loads the parametrization again.
    CHECK_THROWS_WITH(energy(early, kWater),
                      ContainsSubstring("after GFN0-xTB"));
  } else {
    CHECK_THAT(energy(late, kSilane), WithinAbs(gfn2, kTol));
    energy(early, kWater);
  }
  CHECK_THAT(energy(early, kSilane), WithinAbs(gfn2, kTol));

  // The engine library carries its own XTBPot. The refusal keeps its reason
  // across the C ABI.
  const char *engine = std::getenv("RGPOT_XTB_ENGINE");
  REQUIRE(engine != nullptr);
  rgpot::XTBDlopenConfig cfg;
  cfg.engine_path = engine;
  cfg.xtb = with(GFNMethod::GFN0xTB);
  rgpot::XTBDlopen engine_gfn0(cfg);
  CHECK_THAT(energy(engine_gfn0, kSilane), WithinAbs(first_gfn0, kTol));
  cfg.xtb = with(GFNMethod::GFN2xTB);
  rgpot::XTBDlopen engine_gfn2(cfg);
  if (shared_data)
    CHECK_THROWS_WITH(energy(engine_gfn2, kSilane),
                      ContainsSubstring("after GFN0-xTB") &&
                          ContainsSubstring("6.8.0"));
  else
    CHECK_THAT(energy(engine_gfn2, kSilane), WithinAbs(gfn2, kTol));
}
