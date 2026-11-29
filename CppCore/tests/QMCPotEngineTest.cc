// MIT License
// Copyright 2023--present rgpot developers
//
// QMCPot over the libqmcpackc built from subprojects/qmcpackc.wrap
// (-Dqmcpackc_main=enabled). The engine's own stand-in for the qmcpack
// executable writes the reference series of the engine's tests, with every
// energy of section k raised by k * 1e-5 hartree, so the pooled numbers are
// known: 31 blocks after one equilibration block for the first call and 62
// for the second. The templates are the engine's helium example.
//
// The environment names the pieces: RGPOT_QMCPACKC_REAL (the library),
// RGPOT_QMCPACKC_TREE (the engine's source tree) and RGPOT_QMCPACKC_PYTHON.

#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <stdexcept>
#include <string>

#include <catch2/catch_all.hpp>

#include "TestTempDir.hpp"
#include "rgpot/QMCPot/QMCPot.hpp"
#include "rgpot/units.hpp"

using Catch::Matchers::ContainsSubstring;
using Catch::Matchers::MessageMatches;
using Catch::Matchers::WithinRel;
namespace fs = std::filesystem;

namespace {

// The reference series after one equilibration block, in hartree.
constexpr double kMean = -1.1103968078553303;
constexpr double kStandardError = 2.3140567996479366e-4;

std::string env(const char *name) {
  const char *value = std::getenv(name);
  REQUIRE(value != nullptr);
  return value;
}

rgpot::QMCConfig config(const fs::path &work, const std::string &mode) {
  const fs::path tree = env("RGPOT_QMCPACKC_TREE");
  rgpot::QMCConfig c;
  c.engine_path = env("RGPOT_QMCPACKC_REAL");
  c.command = {env("RGPOT_QMCPACKC_PYTHON"),
               (tree / "tests" / "data" / "qmcpack_stub.py").string(),
               (tree / "tests" / "data" / "heg_SJ_dmc.s001.scalar.dat").string(),
               mode, "@RGPOT_INPUT@"};
  c.system_template_path = (tree / "examples" / "he" / "he_system.xml").string();
  c.section_template_path =
      (tree / "examples" / "he" / "he_vmc_section.xml").string();
  c.method = "vmc";
  c.walkers = 32;
  c.time_step = 0.1;
  c.blocks_per_section = 32;
  c.steps_per_block = 100;
  c.work_dir = work.string();
  return c;
}

struct Helium {
  double pos[3] = {0.0, 0.0, 0.0};
  int numbers[1] = {2};
  double box[9] = {};
  double forces[3] = {};
  rgpot::ForceInput in{1, pos, numbers, box};
  rgpot::ForceOut out{};
  Helium() { out.F = forces; }
};

} // namespace

TEST_CASE("QMCPot pools sections through the real engine", "[qmc][engine]") {
  rgpot::tests::TestTempDir dir{"rgpot-qmc-engine"};
  rgpot::QMCPot pot(config(dir.path(), "ok"));
  REQUIRE(pot.configured());
  REQUIRE(pot.engineVersion().rfind("qmcpackc/", 0) == 0);

  const double to_ev = rgpot::units::HARTREE_TO_EV;
  Helium helium;
  pot.forceImpl(helium.in, &helium.out);
  REQUIRE_THAT(helium.out.energy, WithinRel(kMean * to_ev, 1e-10));
  REQUIRE_THAT(pot.lastUncertainty(), WithinRel(kStandardError * to_ev, 1e-8));
  REQUIRE(pot.lastSamples() == 31);
  REQUIRE_THAT(helium.out.variance,
               WithinRel(pot.lastUncertainty() * pot.lastUncertainty(), 1e-12));
  for (const double f : helium.forces) {
    REQUIRE(std::isnan(f));
  }
  const double first_error = pot.lastUncertainty();

  // The second section sits 1e-5 hartree higher and has the same weights,
  // so the pooled mean is half of that above the first.
  pot.forceImpl(helium.in, &helium.out);
  REQUIRE_THAT(helium.out.energy, WithinRel((kMean + 0.5e-5) * to_ev, 1e-10));
  REQUIRE(pot.lastUncertainty() < first_error);
  REQUIRE(pot.lastSamples() > 31);

  // Another geometry starts a pool of its own.
  helium.pos[2] = 0.1;
  pot.forceImpl(helium.in, &helium.out);
  REQUIRE_THAT(helium.out.energy, WithinRel(kMean * to_ev, 1e-10));
  REQUIRE(pot.lastSamples() == 31);
}

TEST_CASE("a failed run of the real engine carries the output tail",
          "[qmc][engine]") {
  rgpot::tests::TestTempDir dir{"rgpot-qmc-engine"};
  rgpot::QMCPot pot(config(dir.path(), "fail"));
  Helium helium;
  REQUIRE_THROWS_MATCHES(
      pot.forceImpl(helium.in, &helium.out), rgpot::QMCError,
      MessageMatches(ContainsSubstring("exited with status 3") &&
                     ContainsSubstring("QMCPACK-STUB-STDERR-MARKER")));

  rgpot::QMCConfig bad = config(dir.path(), "ok");
  bad.system_template_path = (dir.path() / "missing.xml").string();
  REQUIRE_THROWS_MATCHES(rgpot::QMCPot(bad), std::invalid_argument,
                         MessageMatches(ContainsSubstring("missing.xml")));
}
