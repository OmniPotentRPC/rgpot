// MIT License
// Copyright 2023--present rgpot developers
//
// An engine library can return a message with a successful result. Every
// frontend shows it on standard error, once per process for each engine and
// message. Each case uses an engine that no other case uses, except the CPMD
// pair, whose stand-ins return different messages.

#include <array>
#include <cstdio>
#include <cstdlib>
#include <memory>
#include <string>
#include <thread>
#include <unistd.h>
#include <vector>

#include <capnp/message.h>
#include <catch2/catch_test_macros.hpp>

#include "RestoreEnv.hpp"
#include "rgpot/MOPACPot/MOPACPot.hpp"
#include "rgpot/PotentialFactory.hpp"
#include "rgpot/detail/EngineNote.hpp"
#include "rgpot/rpc/Potentials.capnp.h"
#include "rgpot/types/AtomMatrix.hpp"

using rgpot::test_support::RestoreEnv;

namespace {

/// What @p run writes to file descriptor 2.
template <typename Run> std::string stderrOf(Run &&run) {
  std::fflush(stderr);
  std::unique_ptr<std::FILE, int (*)(std::FILE *)> file(std::tmpfile(),
                                                        std::fclose);
  REQUIRE(file != nullptr);
  const int saved = ::dup(2);
  REQUIRE(saved >= 0);
  struct Restore {
    int fd;
    ~Restore() {
      std::fflush(stderr);
      ::dup2(fd, 2);
      ::close(fd);
    }
  };
  {
    const Restore restore{saved};
    ::dup2(::fileno(file.get()), 2);
    run();
  }
  std::string text;
  std::rewind(file.get());
  for (int c = std::fgetc(file.get()); c != EOF; c = std::fgetc(file.get())) {
    text.push_back(static_cast<char>(c));
  }
  return text;
}

void evaluate(rgpot::PotentialBase &pot, int calls) {
  const rgpot::types::AtomMatrix positions{{0.0, 0.0, 0.0}, {0.0, 0.0, 3.0}};
  const std::vector<int> numbers{29, 29};
  const std::array<std::array<double, 3>, 3> box = {
      {{20.0, 0.0, 0.0}, {0.0, 20.0, 0.0}, {0.0, 0.0, 20.0}}};
  for (int call = 0; call < calls; ++call) {
    (void)pot(positions, numbers, box);
  }
}

template <typename Fill>
std::unique_ptr<rgpot::PotentialBase> potential(Fill &&fill) {
  ::capnp::MallocMessageBuilder message;
  auto config = message.initRoot<::PotentialConfig>();
  fill(config);
  return rgpot::makePotential(config.asReader());
}

std::string engine(const char *variable) {
  const char *path = std::getenv(variable);
  INFO(variable);
  REQUIRE(path != nullptr);
  return path;
}

} // namespace

TEST_CASE("a message is shown once for each engine and message", "[note]") {
  using rgpot::detail::noteEngineMessage;
  REQUIRE(stderrOf([] {
            noteEngineMessage("onec", "ok");
            noteEngineMessage("onec", "");
          }).empty());
  REQUIRE(stderrOf([] {
            for (int i = 0; i < 3; ++i) {
              noteEngineMessage("onec", "ok (first)");
              noteEngineMessage("onec", "second");
              noteEngineMessage("twoc", "second");
            }
          }) == "rgpot: onec: ok (first)\n"
                "rgpot: onec: second\n"
                "rgpot: twoc: second\n");
}

TEST_CASE("a message stays on one line and within its array", "[note]") {
  using rgpot::detail::noteEngineMessage;
  const char full[4] = {'a', '\n', 'b', 'c'};
  REQUIRE(stderrOf([&] { noteEngineMessage("fullc", full); }) ==
          "rgpot: fullc: a bc\n");
}

TEST_CASE("threads show a message once between them", "[note]") {
  REQUIRE(stderrOf([] {
            std::vector<std::thread> threads;
            for (int t = 0; t < 8; ++t) {
              threads.emplace_back(
                  [] { rgpot::detail::noteEngineMessage("threadc", "note"); });
            }
            for (auto &thread : threads) {
              thread.join();
            }
          }) == "rgpot: threadc: note\n");
}

TEST_CASE("a scope keeps what engines say, also when it was shown", "[note]") {
  using rgpot::detail::EngineMessages;
  using rgpot::detail::noteEngineMessage;
  const std::string shown = stderrOf([] {
    noteEngineMessage("scopec", "before");
    const EngineMessages outer;
    noteEngineMessage("scopec", "before");
    noteEngineMessage("scopec", "before");
    noteEngineMessage("scopec", "ok");
    {
      const EngineMessages inner;
      noteEngineMessage("scopec", "inner\nline");
      std::thread([] { noteEngineMessage("scopec", "elsewhere"); }).join();
      CHECK(inner.lines() == "scopec: inner line");
    }
    noteEngineMessage("scopec", "after");
    CHECK(outer.lines() == "scopec: before\nscopec: after");
  });
  CHECK(shown == "rgpot: scopec: before\n"
                 "rgpot: scopec: inner line\n"
                 "rgpot: scopec: elsewhere\n"
                 "rgpot: scopec: after\n");
}

TEST_CASE("a kept message is UTF-8", "[note]") {
  const auto kept = [](const std::string &message) {
    std::string lines;
    (void)stderrOf([&] {
      const rgpot::detail::EngineMessages said;
      rgpot::detail::noteEngineMessage("utfc", message);
      lines = said.lines();
    });
    return lines;
  };
  const std::string valid = "\u00e5 \u20ac \U0001F600 \uD7FF \U0010FFFF";
  CHECK(kept(valid) == "utfc: " + valid);
  // Latin-1, a character that the end cuts, a long form, a surrogate and a
  // code point above the last one.
  CHECK(kept("\xE5 a") == "utfc: ? a");
  CHECK(kept("a\xE2\x82") == "utfc: a??");
  CHECK(kept("\xC0\xAF") == "utfc: ??");
  CHECK(kept("\xE0\x80\xAF") == "utfc: ???");
  CHECK(kept("\xED\xA0\x80") == "utfc: ???");
  CHECK(kept("\xF4\x90\x80\x80") == "utfc: ????");
}

TEST_CASE("MOPACPot shows the engine's note once", "[note][mopac]") {
  rgpot::MOPACPot::Config config;
  config.engine_path = engine("RGPOT_NOTE_MOPACC");
  REQUIRE(stderrOf([&] {
            rgpot::MOPACPot first(config);
            evaluate(first, 5);
            rgpot::MOPACPot second(config);
            evaluate(second, 5);
          }) == "rgpot: mopacc: ok model=4\n");
}

TEST_CASE("NWChemPot shows each note once and no plain ok", "[note][nwchem]") {
  auto pot = potential(
      [](::PotentialConfig::Builder &config) { config.initNwchem(); });
  RestoreEnv note("RGPOT_FAKE_ENGINE_NOTE", nullptr);
  REQUIRE(stderrOf([&] { evaluate(*pot, 2); }).empty());
  note.set("ok (state not guarded)");
  REQUIRE(stderrOf([&] { evaluate(*pot, 10); }) ==
          "rgpot: nwchemc: ok (state not guarded)\n");
  note.set("another note");
  REQUIRE(stderrOf([&] { evaluate(*pot, 10); }) ==
          "rgpot: nwchemc: another note\n");
}

TEST_CASE("NWChemPot shows the note of a Hessian once", "[note][nwchem]") {
  auto pot = potential(
      [](::PotentialConfig::Builder &config) { config.initNwchem(); });
  std::array<double, 6> positions{0.0, 0.0, 0.0, 0.0, 0.0, 3.0};
  const std::array<int, 2> numbers{29, 29};
  const std::array<double, 9> box{20.0, 0.0, 0.0, 0.0, 20.0,
                                  0.0,  0.0, 0.0, 20.0};
  std::array<double, 36> matrix{};
  const auto hessians = [&] {
    for (int call = 0; call < 5; ++call) {
      // The Hessian of the last geometry is kept, so move an atom to make the
      // engine calculate it again.
      positions[5] += 0.01;
      pot->hessianImpl(
          {numbers.size(), positions.data(), numbers.data(), box.data()},
          matrix.data());
    }
  };
  RestoreEnv note("RGPOT_FAKE_ENGINE_NOTE", nullptr);
  REQUIRE(stderrOf(hessians).empty());
  note.set("ok (Hessian note)");
  REQUIRE(stderrOf(hessians) == "rgpot: nwchemc: ok (Hessian note)\n");
}

TEST_CASE("CPMDPot shows the note of both its calls once", "[note][cpmd]") {
  const auto cpmd = [](::PotentialConfig::Builder &config) {
    config.initCpmd().setFunctional("BLYP");
  };
  {
    const std::string path = engine("RGPOT_NOTE_CPMDC");
    const RestoreEnv library("RGPOT_CPMD_ENGINE", path.c_str());
    auto session = potential(cpmd);
    REQUIRE(stderrOf([&] { evaluate(*session, 5); }) ==
            "rgpot: cpmdc: session result ok\n");
  }
  const std::string path = engine("RGPOT_NOTE_CPMDC_GRADIENT");
  const RestoreEnv library("RGPOT_CPMD_ENGINE", path.c_str());
  auto gradient = potential(cpmd);
  REQUIRE(stderrOf([&] { evaluate(*gradient, 5); }) ==
          "rgpot: cpmdc: gradient ok\n");
}

TEST_CASE("ORCACPot shows the engine's note once", "[note][orca]") {
  const RestoreEnv note("RGPOT_FAKE_ENGINE_NOTE", "orca note");
  auto pot = potential([](::PotentialConfig::Builder &config) {
    config.initOrca().setMethod("HF");
  });
  REQUIRE(stderrOf([&] { evaluate(*pot, 5); }) == "rgpot: orcac: orca note\n");
}

TEST_CASE("LammpsPot shows the note of lammpc once", "[note][lammps]") {
  auto pot = potential([](::PotentialConfig::Builder &config) {
    auto lammps = config.initLammps();
    lammps.setPairStyle("lj/cut 10.0");
    lammps.initPairCoeffs(1).set(0, "1 1 0.2 2.5");
    lammps.initTypeToAtomicNumber(1).set(0, 29);
    lammps.setBoundary("f f f");
  });
  REQUIRE(stderrOf([&] { evaluate(*pot, 5); }) ==
          "rgpot: lammpc: fake result ok\n");
}

TEST_CASE("QMCPot shows the engine's note once", "[note][qmc]") {
  const RestoreEnv note("RGPOT_FAKE_ENGINE_NOTE", "qmc note");
  auto pot = potential([](::PotentialConfig::Builder &config) {
    auto qmc = config.initQmcpack();
    auto command = qmc.initCommand(2);
    command.set(0, "qmcpack");
    command.set(1, "@RGPOT_INPUT@");
    qmc.setSystemTemplatePath("system.xml");
    qmc.setSectionTemplatePath("section.xml");
    qmc.setBlocksPerSection(32);
  });
  REQUIRE(stderrOf([&] { evaluate(*pot, 5); }) ==
          "rgpot: qmcpackc: qmc note\n");
}
