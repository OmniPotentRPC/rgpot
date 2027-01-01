// MIT License
// Copyright 2023--present rgpot developers
//
// xtb before 6.8.0 changes the dispersion data of GFN2 for the whole process
// when GFN0 is loaded. The order of the loads is what this program checks,
// so each test case needs a process of its own.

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
          "[xtb][gfn0][loaded]") {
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

TEST_CASE("GFN0-xTB treats a nonzero box as periodic",
          "[xtb][gfn0][loaded][periodic]") {
  const double edge = 6.0;
  const double box[9] = {edge, 0.0, 0.0, 0.0, edge, 0.0, 0.0, 0.0, edge};
  const double zero[9] = {};
  const std::vector<double> pos = {1.0, 1.0, 1.1177, 1.0, 1.75545, 0.52884,
                                   1.0, 0.24455, 0.52884};
  auto imaged = pos;
  imaged[6] += edge;
  imaged[8] -= edge;
  const std::vector<int> z = {8, 1, 1};

  rgpot::XTBPot pot(with(GFNMethod::GFN0xTB));
  CHECK(pot.caps().periodic);
  CHECK_FALSE(pot.caps().stress);

  auto eval = [&](const std::vector<double> &x, const double *cell) {
    std::vector<double> f(9, 0.0);
    rgpot::ForceOut out{};
    out.F = f.data();
    pot.forceImpl({3, x.data(), z.data(), cell}, &out);
    return out.energy;
  };
  const double e_iso = eval(pos, zero);
  const double e_per = eval(pos, box);
  const double e_img = eval(imaged, box);
  const double e_iso_again = eval(pos, zero);
  CHECK_THAT(e_img, WithinAbs(e_per, 1e-6));
  CHECK_THAT(e_iso_again, WithinAbs(e_iso, 1e-6));
  CHECK(std::abs(e_per - e_iso) > 1e-4);
}

// XTBPATH leads nowhere here. xtb before 6.8.0 then has no parameters for GFN0
// and stops before it changes the data of GFN2.
TEST_CASE("GFN2 has the right energy after a GFN0 without parameters",
          "[xtb][gfn0][no_file]") {
  rgpot::XTBPot early(with(GFNMethod::GFN2xTB));
  const double gfn2 = energy(early, kSilane);

  rgpot::XTBPot gfn0(with(GFNMethod::GFN0xTB));
  if (xtb_getAPIVersion() < 20000)
    CHECK_THROWS_WITH(energy(gfn0, kSilane),
                      ContainsSubstring("param_gfn0-xtb.txt not found"));
  else
    energy(gfn0, kSilane);

  rgpot::XTBPot late(with(GFNMethod::GFN2xTB));
  CHECK_THAT(energy(late, kSilane), WithinAbs(gfn2, 1e-6));
}
