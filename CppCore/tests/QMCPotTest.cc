// MIT License
// Copyright 2023--present rgpot developers
//
// QMCPot checks. CI has no QMCPACK, so tests/qmcpack_stub.py stands in for
// it: it refuses a deck whose tokens were not replaced and writes the
// reference series of CppCore/tests/data/qmcpack as the last series of the
// run, after a first series whose energies are one hartree higher. Its modes
// cover a run that fails, one that writes nothing, one that is too short and
// one with a file per twist.

#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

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
constexpr std::uint64_t kSamples = 31;

const char *const kDeck =
    "<simulation>\n"
    "  <project id=\"stub\" series=\"0\"/>\n"
    "  <sposet href=\"@RGPOT_ORBITAL_FILE@\"/>\n"
    "  <particleset name=\"ion0\" size=\"@RGPOT_NATOMS@\">\n"
    "    <attrib name=\"ionid\">@RGPOT_IONIDS@</attrib>\n"
    "    <attrib name=\"position\" condition=\"0\">\n"
    "<!-- positions -->\n"
    "@RGPOT_POSITIONS@\n"
    "<!-- /positions -->\n"
    "    </attrib>\n"
    "  </particleset>\n"
    "  <qmc method=\"@RGPOT_METHOD@\" blocks=\"@RGPOT_BLOCKS@\"/>\n"
    "</simulation>\n";

std::string slurp(const fs::path &path) {
  std::ifstream file(path, std::ios::binary);
  REQUIRE(file.good());
  std::ostringstream all;
  all << file.rdbuf();
  return all.str();
}

struct Fixture {
  rgpot::tests::TestTempDir dir{"rgpot-qmc-test"};
  fs::path deck = dir.path() / "template.xml";

  Fixture() {
    std::ofstream file(deck);
    file << kDeck;
  }

  /// Unit tests run in the source root.
  rgpot::QMCConfig config(const std::string &mode = "ok") const {
    rgpot::QMCConfig c;
    c.command = {"python3",
                 (fs::current_path() / "tests" / "qmcpack_stub.py").string(),
                 "@RGPOT_INPUT@", mode};
    c.deck_template_path = deck.string();
    c.max_blocks = 32;
    c.work_dir = (dir.path() / "work").string();
    c.orbital_file_template =
        (dir.path() / "orbitals-@RGPOT_ORBITAL_KEY@.h5").string();
    return c;
  }
};

struct Water {
  double pos[9] = {0.0, 0.0, 0.1173, 0.0, 0.7572, -0.4692,
                   0.0, -0.7572, -0.4692};
  int numbers[3] = {8, 1, 1};
  double box[9] = {};
  double forces[9] = {};
  rgpot::ForceInput in{3, pos, numbers, box};
  rgpot::ForceOut out{};
  Water() { out.F = forces; }
};

} // namespace

TEST_CASE("QMCPot returns the energy of the last series with its error",
          "[qmc][pot]") {
  Fixture fixture;
  rgpot::QMCPot pot(fixture.config());
  REQUIRE(pot.configured());
  REQUIRE(pot.getType() == rgpot::PotType::QMC);
  REQUIRE_FALSE(pot.caps().stress);
  REQUIRE(pot.caps().reentrancy == rgpot::Reentrancy::PerInstance);
  REQUIRE(fs::path(pot.runDirectory()).parent_path() ==
          fixture.dir.path() / "work");

  Water water;
  pot.selectOrbitals(std::int64_t{42});
  pot.forceImpl(water.in, &water.out);

  const double ev = rgpot::units::HARTREE_TO_EV;
  REQUIRE_THAT(water.out.energy, WithinRel(kMean * ev, 1e-12));
  REQUIRE_THAT(pot.lastUncertainty(), WithinRel(kStandardError * ev, 1e-9));
  REQUIRE_THAT(water.out.variance,
               WithinRel(kStandardError * ev * kStandardError * ev, 1e-9));
  REQUIRE(pot.lastSamples() == kSamples);
  REQUIRE(pot.lastEstimate().equilibration == 1);
  REQUIRE(pot.lastEstimate().blocks == 31);
  REQUIRE_THAT(pot.lastEstimate().mean, WithinRel(kMean, 1e-12));
  // No forces: every entry is a NaN, never a zero.
  for (const double f : water.forces) {
    REQUIRE(std::isnan(f));
  }
  REQUIRE(water.out.has_stress == 0);

  // The deck the run was given: bohr positions in input order, the symbols,
  // the run values and the orbital file of key 42.
  const std::string deck = slurp(fs::path(pot.runDirectory()) / "deck.seen");
  REQUIRE(deck.find("@RGPOT_") == std::string::npos);
  REQUIRE_THAT(deck, ContainsSubstring("size=\"3\""));
  REQUIRE_THAT(deck, ContainsSubstring(">O H H<"));
  REQUIRE_THAT(deck, ContainsSubstring("method=\"dmc\" blocks=\"32\""));
  REQUIRE_THAT(deck, ContainsSubstring("orbitals-42.h5"));
  const auto from = deck.find("<!-- positions -->") + 19;
  std::istringstream rows(deck.substr(from, deck.find("<!-- /positions -->") - from));
  for (const double angstrom : water.pos) {
    double bohr = 0.0;
    REQUIRE(rows >> bohr);
    REQUIRE_THAT(bohr * rgpot::units::BOHR_TO_ANGSTROM,
                 Catch::Matchers::WithinAbs(angstrom, 1e-13));
  }

  // A second call clears the directory and selects another orbital file.
  pot.selectOrbitals(std::int64_t{-3});
  water.out.energy = 0.0;
  pot.forceImpl(water.in, &water.out);
  REQUIRE_THAT(water.out.energy, WithinRel(kMean * ev, 1e-12));
  REQUIRE_THAT(slurp(fs::path(pot.runDirectory()) / "deck.seen"),
               ContainsSubstring("orbitals--3.h5"));

  // The deck asks for an orbital file, so a call without a key is refused
  // before anything runs.
  pot.selectOrbitals(std::nullopt);
  REQUIRE_THROWS_MATCHES(
      pot.forceImpl(water.in, &water.out), std::invalid_argument,
      MessageMatches(ContainsSubstring("carries no orbital key")));
}

TEST_CASE("QMCPot converts the unit the series is written in", "[qmc][pot]") {
  Fixture fixture;
  auto config = fixture.config();
  config.energy_unit = "eV";
  config.equilibration_blocks = 2;
  rgpot::QMCPot pot(config);
  pot.selectOrbitals(std::int64_t{0});
  Water water;
  pot.forceImpl(water.in, &water.out);
  REQUIRE(pot.lastEstimate().equilibration == 2);
  REQUIRE(pot.lastEstimate().blocks == 30);
  // Read as eV, the numbers of the file are the result.
  REQUIRE_THAT(water.out.energy, WithinRel(pot.lastEstimate().mean, 1e-14));
  REQUIRE_THAT(pot.lastUncertainty(),
               WithinRel(pot.lastEstimate().standard_error, 1e-14));
  REQUIRE(water.out.energy < -1.10);
  REQUIRE(water.out.energy > -1.12);
}

TEST_CASE("a failed or missing QMCPACK run is an error, never an energy",
          "[qmc][pot][failure]") {
  Fixture fixture;
  Water water;
  water.out.energy = 123.0;
  const auto fails = [&](const char *mode, const char *why) {
    rgpot::QMCPot pot(fixture.config(mode));
    pot.selectOrbitals(std::int64_t{1});
    REQUIRE_THROWS_MATCHES(pot.forceImpl(water.in, &water.out),
                           rgpot::QMCError,
                           MessageMatches(ContainsSubstring(why)));
    // The slot of the caller is not written.
    REQUIRE(water.out.energy == 123.0);
  };
  fails("fail", "exited with status 3");
  fails("fail", "QMCPACK-STUB-STDERR-MARKER walker population collapsed");
  fails("silent", "without writing a scalar.dat");
  fails("short", "leave fewer than");
  fails("twists", "2 scalar.dat files");

  // An instance without a configuration.
  rgpot::QMCPot bare;
  REQUIRE_FALSE(bare.configured());
  REQUIRE_THROWS_MATCHES(bare.forceImpl(water.in, &water.out), rgpot::QMCError,
                         MessageMatches(ContainsSubstring("no configuration")));
}

TEST_CASE("QMCPot refuses a configuration that cannot run", "[qmc][pot]") {
  Fixture fixture;
  const auto invalid = [&](auto &&change, const char *why) {
    auto config = fixture.config();
    change(config);
    REQUIRE_THROWS_MATCHES(rgpot::QMCPot(config), std::invalid_argument,
                           MessageMatches(ContainsSubstring(why)));
  };
  invalid([](rgpot::QMCConfig &c) { c.command.clear(); }, "command is required");
  invalid([](rgpot::QMCConfig &c) { c.deck_template_path.clear(); },
          "deckTemplatePath is required");
  invalid([](rgpot::QMCConfig &c) { c.method = "afqmc"; }, "not one of vmc, dmc");
  invalid([](rgpot::QMCConfig &c) { c.time_step = -0.01; }, "timeStep");
  invalid([](rgpot::QMCConfig &c) { c.target_energy_uncertainty = -1.0; },
          "targetEnergyUncertainty");
  invalid([](rgpot::QMCConfig &c) { c.energy_unit = "angstrom"; }, "energyUnit");
  {
    const fs::path empty = fixture.dir.path() / "empty.xml";
    std::ofstream(empty) << "<simulation/>\n";
    invalid([&](rgpot::QMCConfig &c) { c.deck_template_path = empty.string(); },
            "no @RGPOT_POSITIONS@");
  }
  auto missing = fixture.config();
  missing.deck_template_path = (fixture.dir.path() / "absent.xml").string();
  REQUIRE_THROWS_MATCHES(rgpot::QMCPot(missing), rgpot::QMCError,
                         MessageMatches(ContainsSubstring("could not read")));
  auto no_exe = fixture.config();
  no_exe.command.front() = "rgpot-no-such-qmcpack";
  REQUIRE_THROWS_MATCHES(rgpot::QMCPot(no_exe), rgpot::QMCError,
                         MessageMatches(ContainsSubstring("no executable")));

  // The fields that shape the run are part of the cache key.
  rgpot::QMCPot a(fixture.config());
  auto other = fixture.config();
  other.equilibration_blocks = 2;
  rgpot::QMCPot b(other);
  REQUIRE(a.paramsKey() != b.paramsKey());
  REQUIRE(a.paramsKey() == rgpot::QMCPot(fixture.config()).paramsKey());
}
