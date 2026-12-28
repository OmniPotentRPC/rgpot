// MIT License
// Copyright 2023--present rgpot developers
//
// QMCPot against CppCore/tests/qmcpackc_fake_engine.cc, a stand-in for
// libqmcpackc that RGPOT_QMCPACKC_ENGINE names. The frontend's work is
// checked here: loading through the profile, the QmcpackParams it sends,
// units, the orbital key, the error bar and its pooling from call to call,
// NaN forces and the engine's failures. The parser, the blocking estimate
// and the QMCPACK launch are the engine's and are tested in its repository;
// QMCPotEngineTest runs this frontend over the real library.

#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

#include <capnp/message.h>
#include <catch2/catch_all.hpp>

#include "TestTempDir.hpp"
#include "rgpot/QMCPot/QMCPot.hpp"
#include "rgpot/rpc/Potentials.capnp.h"
#include "rgpot/rpc/QmcpackConfigure.hpp"
#include "rgpot/units.hpp"

using Catch::Matchers::ContainsSubstring;
using Catch::Matchers::MessageMatches;
using Catch::Matchers::WithinRel;

namespace {

// What the stand-in answers, in hartree.
constexpr double kMean = -1.1103968078553303;
constexpr double kStandardError = 2.3140567996479366e-4;
constexpr std::uint64_t kSamples = 31;

rgpot::QMCConfig config() {
  rgpot::QMCConfig c;
  c.command = {"qmcpack", "@RGPOT_INPUT@"};
  c.system_template_path = "system.xml";
  c.section_template_path = "section.xml";
  c.blocks_per_section = 32;
  return c;
}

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

TEST_CASE("QMCPot returns the engine's energy with its error and no forces",
          "[qmc][pot]") {
  REQUIRE(std::getenv("RGPOT_QMCPACKC_ENGINE") != nullptr);
  rgpot::QMCPot pot(config());
  REQUIRE(pot.configured());
  REQUIRE(pot.getType() == rgpot::PotType::QMC);
  REQUIRE_FALSE(pot.caps().stress);
  REQUIRE(pot.caps().reentrancy == rgpot::Reentrancy::PerInstance);
  REQUIRE(pot.caps().energyOnly);
  REQUIRE(pot.caps().stochasticEnergy);
  REQUIRE(pot.libraryPath() == std::getenv("RGPOT_QMCPACKC_ENGINE"));
  REQUIRE(pot.engineVersion() == "qmcpackc/fake");

  Water water;
  pot.forceImpl(water.in, &water.out);
  const double to_ev = rgpot::units::HARTREE_TO_EV;
  REQUIRE_THAT(water.out.energy, WithinRel(kMean * to_ev, 1e-12));
  REQUIRE_THAT(water.out.variance,
               WithinRel(kStandardError * to_ev * kStandardError * to_ev,
                         1e-12));
  REQUIRE_THAT(pot.lastUncertainty(), WithinRel(kStandardError * to_ev, 1e-12));
  REQUIRE(pot.lastSamples() == kSamples);
  for (const double f : water.forces) {
    REQUIRE(std::isnan(f));
  }
  REQUIRE(water.out.has_stress == 0);
}

TEST_CASE("a repeated geometry pools and another one starts over",
          "[qmc][pot]") {
  rgpot::QMCPot pot(config());
  Water water;
  pot.forceImpl(water.in, &water.out);
  const double first = pot.lastUncertainty();

  pot.forceImpl(water.in, &water.out);
  REQUIRE_THAT(pot.lastUncertainty(), WithinRel(first / std::sqrt(2.0), 1e-12));
  REQUIRE(pot.lastSamples() == 2 * kSamples);
  REQUIRE_THAT(water.out.variance,
               WithinRel(pot.lastUncertainty() * pot.lastUncertainty(), 1e-12));

  water.pos[2] += 0.01;
  pot.forceImpl(water.in, &water.out);
  REQUIRE_THAT(pot.lastUncertainty(), WithinRel(first, 1e-12));
  REQUIRE(pot.lastSamples() == kSamples);
}

TEST_CASE("the cache key tells a template replaced at its path", "[qmc][pot]") {
  const rgpot::tests::TestTempDir folder("rgpot-qmc-template");
  rgpot::QMCConfig c = config();
  const auto check = [&](std::string &path) {
    path = (folder.path() / "template.xml").string();
    std::ofstream(path) << "<first/>";
    const auto of_first = rgpot::QMCPot(c).paramsKey();
    REQUIRE(rgpot::QMCPot(c).paramsKey() == of_first);
    std::ofstream(path) << "<a-second-one/>";
    REQUIRE(rgpot::QMCPot(c).paramsKey() != of_first);
  };
  SECTION("system") { check(c.system_template_path); }
  SECTION("section") { check(c.section_template_path); }
}

TEST_CASE("the orbital key of a call reaches the engine", "[qmc][pot]") {
  rgpot::QMCConfig keyed = config();
  keyed.orbital_file_template = "/orbitals/image-@RGPOT_ORBITAL_KEY@.h5";
  rgpot::QMCPot pot(keyed);
  Water water;
  // A template that needs a key and a call without one.
  REQUIRE_THROWS_MATCHES(
      pot.forceImpl(water.in, &water.out), rgpot::QMCError,
      MessageMatches(ContainsSubstring("carries no orbital key")));

  pot.selectOrbitals(7);
  pot.forceImpl(water.in, &water.out);
  REQUIRE_THAT(water.out.energy,
               WithinRel((kMean + 7.0e-3) * rgpot::units::HARTREE_TO_EV, 1e-12));

  // The key is the request's: dropping it must not reuse the last one.
  pot.selectOrbitals(std::nullopt);
  REQUIRE_THROWS_AS(pot.forceImpl(water.in, &water.out), rgpot::QMCError);
}

TEST_CASE("a failed QMCPACK run is an error, never an energy", "[qmc][pot]") {
  rgpot::QMCConfig failing = config();
  failing.work_dir = "FAKE-RUN-FAIL";
  rgpot::QMCPot pot(failing);
  Water water;
  water.out.energy = 123.0;
  REQUIRE_THROWS_MATCHES(
      pot.forceImpl(water.in, &water.out), rgpot::QMCError,
      MessageMatches(ContainsSubstring("exited with status 3") &&
                     ContainsSubstring("QMCPACKC-FAKE-MARKER")));
  REQUIRE(water.out.energy == 123.0);

  rgpot::QMCPot unconfigured;
  REQUIRE_FALSE(unconfigured.configured());
  REQUIRE(unconfigured.libraryPath().empty());
  REQUIRE_THROWS_MATCHES(
      unconfigured.forceImpl(water.in, &water.out), rgpot::QMCError,
      MessageMatches(ContainsSubstring("no configuration")));
}

TEST_CASE("QMCPot passes the engine's refusal of a configuration on",
          "[qmc][pot]") {
  const auto refused = [](const rgpot::QMCConfig &c, const char *why) {
    REQUIRE_THROWS_MATCHES(rgpot::QMCPot(c), std::invalid_argument,
                           MessageMatches(ContainsSubstring(why)));
  };
  rgpot::QMCConfig c = config();
  c.system_template_path.clear();
  refused(c, "systemTemplatePath is not set");
  c = config();
  c.section_template_path.clear();
  refused(c, "sectionTemplatePath is not set");
  c = config();
  c.method = "afqmc";
  refused(c, "not vmc or dmc");
  c = config();
  c.target_energy_uncertainty = 1e-4;
  refused(c, "maxBlocks is not");

  // A library that is not there is a run-time failure, not a bad config.
  c = config();
  c.engine_path = "/nonexistent/libqmcpackc.so";
  REQUIRE_THROWS_MATCHES(rgpot::QMCPot(c), rgpot::QMCError,
                         MessageMatches(ContainsSubstring("libqmcpackc")));
}

TEST_CASE("QmcpackParams maps onto QMCConfig field for field", "[qmc][rpc]") {
  ::capnp::MallocMessageBuilder message;
  auto cfg = message.initRoot<::PotentialConfig>();
  auto params = cfg.initQmcpack();
  auto command = params.initCommand(3);
  command.set(0, "mpirun");
  command.set(1, "qmcpack");
  command.set(2, "@RGPOT_INPUT@");
  params.setSystemTemplatePath("/decks/system.xml");
  params.setSectionTemplatePath("/decks/section.xml");
  params.setMethod("vmc");
  params.setWalkers(64);
  params.setTimeStep(0.01);
  params.setTargetEnergyUncertainty(2e-4);
  params.setMaxBlocks(4096);
  params.setEquilibrationBlocks(8);
  params.setEnergyUnit("hartree");
  params.setWorkDir("/scratch");
  params.setOrbitalFileTemplate("/orb/@RGPOT_ORBITAL_KEY@.h5");
  params.setBlocksPerSection(128);
  params.setStepsPerBlock(50);

  const rgpot::QMCConfig c = rgpot::rpc::qmcConfigFrom(params.asReader());
  REQUIRE(c.command ==
          std::vector<std::string>{"mpirun", "qmcpack", "@RGPOT_INPUT@"});
  REQUIRE(c.system_template_path == "/decks/system.xml");
  REQUIRE(c.section_template_path == "/decks/section.xml");
  REQUIRE(c.method == "vmc");
  REQUIRE(c.walkers == 64);
  REQUIRE(c.time_step == 0.01);
  REQUIRE(c.target_energy_uncertainty == 2e-4);
  REQUIRE(c.max_blocks == 4096);
  REQUIRE(c.equilibration_blocks == 8);
  REQUIRE(c.energy_unit == "hartree");
  REQUIRE(c.work_dir == "/scratch");
  REQUIRE(c.orbital_file_template == "/orb/@RGPOT_ORBITAL_KEY@.h5");
  REQUIRE(c.blocks_per_section == 128);
  REQUIRE(c.steps_per_block == 50);
  REQUIRE(c.engine_path.empty());

  // The configure path of the server builds a replacement from the arm.
  const auto applied = rgpot::rpc::configureQmcpack(cfg.asReader());
  REQUIRE(applied.ok);
  REQUIRE(applied.replacement != nullptr);
  REQUIRE(applied.replacement->configured());
}
