// MIT License
// Copyright 2023--present rgpot developers

#include "rgpot/NWChemPot/NWChemPot.hpp"
#include "rgpot/NWChemPot/nwchem_c_abi.h"
#include "rgpot/abi/DynLib.hpp"
#include "rgpot/units.hpp"

#include <capnp/message.h>

#include <array>
#include <cstdlib>
#include <stdexcept>
#include <stdlib.h>
#include <string>

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

using Catch::Matchers::WithinAbs;

namespace {

using IntFn = int (*)();
using DoubleFn = double (*)();

std::string engine_from_env(const char *var) {
  const char *path = std::getenv(var);
  REQUIRE(path != nullptr);
  REQUIRE(*path != '\0');
  return path;
}

// Puts an environment variable back when the test section ends, so one
// case does not change the candidate list of the next.
struct EnvSlot {
  EnvSlot(const char *name, const char *value) : name_(name) {
    const char *old = std::getenv(name);
    if (old != nullptr) {
      had_ = true;
      old_ = old;
    }
    set(value);
  }
  ~EnvSlot() { set(had_ ? old_.c_str() : nullptr); }
  EnvSlot(const EnvSlot &) = delete;
  EnvSlot &operator=(const EnvSlot &) = delete;

  const char *name_;
  bool had_ = false;
  std::string old_;

  void set(const char *value) const {
#if defined(_WIN32)
    _putenv_s(name_, value != nullptr ? value : "");
#else
    if (value != nullptr)
      setenv(name_, value, 1);
    else
      unsetenv(name_);
#endif
  }
};

// Holds the library open across the NWChemPot lifetime so the call
// counter survives NWChemPot closing its own handle.
struct GateLib {
  explicit GateLib(const std::string &path) : lib(path) {
    REQUIRE(lib.valid());
    calls = lib.sym_optional<IntFn>("nwchemc_gate_calls");
    energy = lib.sym_optional<DoubleFn>("nwchemc_gate_energy_h");
    REQUIRE(calls != nullptr);
    REQUIRE(energy != nullptr);
  }
  rgpot::DynLib lib;
  IntFn calls = nullptr;
  DoubleFn energy = nullptr;
};

struct ForceRun {
  bool threw = false;
  std::string what;
  double energy = 0.0;
};

ForceRun run_force(const rgpot::NWChemPot &pot) {
  const double pos[3] = {0.0, 0.0, 0.0};
  const int atomic_number = 8;
  std::array<double, 3> forces{};
  rgpot::ForceOut out{};
  out.F = forces.data();
  const rgpot::ForceInput in{
      .nAtoms = 1, .pos = pos, .atmnrs = &atomic_number, .box = nullptr};
  ForceRun run;
  try {
    pot.forceImpl(in, &out);
  } catch (const std::runtime_error &ex) {
    run.threw = true;
    run.what = ex.what();
    return run;
  }
  run.energy = out.energy;
  return run;
}

void require_energy(const ForceRun &run, double hartree) {
  REQUIRE_FALSE(run.threw);
  INFO(run.what);
  REQUIRE_THAT(run.energy,
               WithinAbs(hartree * rgpot::units::HARTREE_TO_EV, 1e-12));
}

int reported_generation(const rgpot::DynLib &lib) {
  const IntFn fn = lib.sym_optional<IntFn>("nwchemc_abi_version");
  REQUIRE(fn != nullptr);
  return fn();
}

} // namespace

TEST_CASE("NWChemPot calls a libnwchemc of the header generation",
          "[nwchem][abi][gate]") {
  const std::string path = engine_from_env("RGPOT_NWCHEMC_GATE_MATCH");
  GateLib gate(path);
  ::capnp::MallocMessageBuilder msg;
  auto params = msg.initRoot<::NWChemParams>();
  params.setEnginePath(path);
  const int before = gate.calls();
  rgpot::NWChemPot pot(params.asReader());
  REQUIRE(reported_generation(gate.lib) == NWCHEMC_ABI_VERSION);
  REQUIRE(pot.available());
  require_energy(run_force(pot), gate.energy());
  REQUIRE(gate.calls() > before);
}

TEST_CASE("NWChemPot refuses a libnwchemc of another generation",
          "[nwchem][abi][gate]") {
  const std::string path = engine_from_env("RGPOT_NWCHEMC_GATE_MISMATCH");
  GateLib gate(path);
  const int reported = reported_generation(gate.lib);
  REQUIRE(reported != NWCHEMC_ABI_VERSION);
  const int before = gate.calls();
  ::capnp::MallocMessageBuilder msg;
  auto params = msg.initRoot<::NWChemParams>();
  params.setEnginePath(path);
  rgpot::NWChemPot pot(params.asReader());
  REQUIRE_FALSE(pot.available());
  const ForceRun run = run_force(pot);
  REQUIRE(run.threw);
  INFO(run.what);
  const std::string sentence = path + " does not speak nwchemc ABI " +
                               std::to_string(NWCHEMC_ABI_VERSION) +
                               ": it reports ABI " + std::to_string(reported);
  REQUIRE(run.what.find(sentence) != std::string::npos);
  REQUIRE(gate.calls() == before);
}

TEST_CASE("NWChemPot calls a libnwchemc that has no generation symbol",
          "[nwchem][abi][gate]") {
  const std::string path = engine_from_env("RGPOT_NWCHEMC_GATE_ABSENT");
  GateLib gate(path);
  REQUIRE(gate.lib.sym_optional<IntFn>("nwchemc_abi_version") == nullptr);
  const int before = gate.calls();
  ::capnp::MallocMessageBuilder msg;
  auto params = msg.initRoot<::NWChemParams>();
  params.setEnginePath(path);
  rgpot::NWChemPot pot(params.asReader());
  REQUIRE(pot.available());
  require_energy(run_force(pot), gate.energy());
  REQUIRE(gate.calls() > before);
}

TEST_CASE("NWChemPot skips a wrong generation and calls the next library",
          "[nwchem][abi][gate]") {
  const std::string wrong = engine_from_env("RGPOT_NWCHEMC_GATE_MISMATCH");
  const std::string right = engine_from_env("RGPOT_NWCHEMC_GATE_MATCH");
  // An explicit path is the only candidate, so the two libraries have to
  // arrive through the environment, in the order the loader already walks.
  EnvSlot first{"NWCHEMC_LIBRARY", wrong.c_str()};
  EnvSlot second{"RGPOT_NWCHEMC_ENGINE", right.c_str()};
  EnvSlot third{"RGPOT_NWCHEM_ENGINE", nullptr};
  GateLib wrong_gate(wrong);
  GateLib right_gate(right);
  const int wrong_before = wrong_gate.calls();
  const int right_before = right_gate.calls();
  rgpot::NWChemPot pot;
  REQUIRE(pot.available());
  REQUIRE(wrong_gate.calls() == wrong_before);
  require_energy(run_force(pot), right_gate.energy());
  REQUIRE(wrong_gate.calls() == wrong_before);
  REQUIRE(right_gate.calls() > right_before);
}

TEST_CASE("NWChemPot has no Hessian from a libnwchemc without the function",
          "[nwchem][abi][gate][hessian]") {
  const std::string path = engine_from_env("RGPOT_NWCHEMC_GATE_MATCH");
  GateLib gate(path);
  ::capnp::MallocMessageBuilder msg;
  auto params = msg.initRoot<::NWChemParams>();
  params.setEnginePath(path);
  rgpot::NWChemPot pot(params.asReader());
  REQUIRE(pot.available());
  REQUIRE_FALSE(pot.caps().analyticHessian);
  REQUIRE_FALSE(pot.caps().analyticHvp);

  const double pos[3] = {0.0, 0.0, 0.0};
  const int atomic_number = 8;
  const rgpot::ForceInput in{
      .nAtoms = 1, .pos = pos, .atmnrs = &atomic_number, .box = nullptr};
  std::array<double, 9> hessian{};
  const int before = gate.calls();
  std::string what;
  try {
    pot.hessianImpl(in, hessian.data());
  } catch (const std::runtime_error &error) {
    what = error.what();
  }
  INFO(what);
  REQUIRE(what.find("a newer nwchemc is needed") != std::string::npos);
  REQUIRE(gate.calls() == before);
}
