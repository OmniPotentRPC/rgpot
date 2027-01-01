// MIT License
// Copyright 2023--present rgpot developers
//
// A potential opened through a link that now names another engine library must
// not answer with the first engine. While that one is loaded, the potential
// says so. Two engines in one process bind to each other's symbols. The
// result-cache key names the engine file, because a stored cache outlives the
// process and the link.

#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>

#include <capnp/message.h>

#include <chrono>
#include <cstdint>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <functional>
#include <memory>
#include <string>
#include <system_error>

#include "rgpot/CPMDPot/CPMDPot.hpp"
#include "rgpot/FileRecord.hpp"
#include "rgpot/MOPACPot/MOPACPot.hpp"
#include "rgpot/NWChemPot/NWChemPot.hpp"
#include "rgpot/abi/DynLib.hpp"
#include "rgpot/abi/EngineDlopen.hpp"
#include "rgpot/rpc/Potentials.capnp.h"
#include "rgpot/units.hpp"

namespace {

namespace fs = std::filesystem;
using Catch::Matchers::ContainsSubstring;
using Catch::Matchers::WithinRel;

using Energy = std::function<double()>;

template <typename Pot> Energy use(std::shared_ptr<Pot> pot) {
  return [pot] {
    const double xyz[6] = {0.0, 0.0, 0.0, 3.0, 0.0, 0.0};
    const int numbers[2] = {1, 1};
    const double box[9] = {10.0, 0.0, 0.0, 0.0, 10.0, 0.0, 0.0, 0.0, 10.0};
    double forces[6] = {};
    rgpot::ForceOut result{};
    result.F = forces;
    pot->forceImpl({.nAtoms = 2, .pos = xyz, .atmnrs = numbers, .box = box},
                   &result);
    return result.energy;
  };
}

Energy cpmd(const std::string &path) {
  ::capnp::MallocMessageBuilder msg;
  auto params = msg.initRoot<::CPMDParams>();
  params.setEnginePath(path);
  return use(std::make_shared<rgpot::CPMDPot>(params.asReader()));
}

Energy nwchem(const std::string &path) {
  ::capnp::MallocMessageBuilder msg;
  auto params = msg.initRoot<::NWChemParams>();
  params.setEnginePath(path);
  return use(std::make_shared<rgpot::NWChemPot>(params.asReader()));
}

Energy mopac(const std::string &path) {
  rgpot::MOPACPot::Config config;
  config.engine_path = path;
  return use(std::make_shared<rgpot::MOPACPot>(config));
}

struct Kind {
  const char *name;
  Energy (*open)(const std::string &);
  const char *first;
  const char *second;
  double first_ev;
  double second_ev;
};

constexpr double kHartree = rgpot::units::HARTREE_TO_EV;

// The CPMD stand-in answers in eV and adds 0.001 eV per Angstrom of the cell
// height. The other two answer in Hartree.
const Kind kKinds[] = {
    {"cpmd", cpmd, "RELINK_CPMD_FIRST", "RELINK_CPMD_SECOND", 0.76, 7.51},
    {"nwchem", nwchem, "RELINK_NWCHEM_FIRST", "RELINK_NWCHEM_SECOND",
     0.25 * kHartree, 2.5 * kHartree},
    {"mopac", mopac, "RELINK_MOPAC_FIRST", "RELINK_MOPAC_SECOND",
     0.25 * kHartree, 2.5 * kHartree},
};

// The parameters stay the same, so only the engine changes the key.
struct KeyKind {
  const char *name;
  std::uint64_t (*key)();
  const char *variable;
  const char *first;
  const char *second;
};

const KeyKind kKeyKinds[] = {
    {"cpmd", [] { return rgpot::CPMDPot().paramsKey(); }, "CPMDC_LIBRARY",
     "RELINK_CPMD_FIRST", "RELINK_CPMD_SECOND"},
    {"nwchem", [] { return rgpot::NWChemPot().paramsKey(); }, "NWCHEMC_LIBRARY",
     "RELINK_NWCHEM_FIRST", "RELINK_NWCHEM_SECOND"},
    {"mopac", [] { return rgpot::MOPACPot().paramsKey(); }, "MOPACC_LIBRARY",
     "RELINK_MOPAC_FIRST", "RELINK_MOPAC_SECOND"},
};

// Sets the variable that names the engine, and removes it at the end.
struct EngineVariable {
  const char *name;
  explicit EngineVariable(const char *variable) : name(variable) {}
  ~EngineVariable() { set(""); }
  EngineVariable(const EngineVariable &) = delete;
  EngineVariable &operator=(const EngineVariable &) = delete;
  void set(const std::string &value) const {
#if defined(_WIN32)
    _putenv_s(name, value.c_str());
#else
    setenv(name, value.c_str(), 1);
#endif
  }
};

struct Folder {
  fs::path path;

  Folder() {
    const auto stamp = std::chrono::steady_clock::now().time_since_epoch();
    path = fs::temp_directory_path() /
           ("rgpot_engine_relink_" + std::to_string(stamp.count()));
    fs::create_directories(path);
    path = fs::canonical(path);
  }
  ~Folder() {
    std::error_code ignored;
    fs::remove_all(path, ignored);
  }
  Folder(const Folder &) = delete;
  Folder &operator=(const Folder &) = delete;

  std::string copy(const char *name, const char *variable) const {
    const char *source = std::getenv(variable);
    REQUIRE(source != nullptr);
    fs::copy_file(source, path / name);
    return (path / name).string();
  }

  // False where the system or the account cannot make a symbolic link.
  bool link(const char *name, const std::string &target) const {
    std::error_code error;
    fs::remove(path / name, error);
    fs::create_symlink(target, path / name, error);
    return !error;
  }
};

} // namespace

TEST_CASE("A re-pointed engine link is refused while the first engine is "
          "loaded",
          "[abi][relink]") {
  const Kind kind = kKinds[GENERATE(0, 1, 2)];
  CAPTURE(kind.name);
  const Folder dir;
  const std::string first = dir.copy("first.so", kind.first);
  const std::string second = dir.copy("second.so", kind.second);
  if (!dir.link("moving.so", first)) {
    SKIP("this system makes no symbolic link");
  }
  const std::string moving = (dir.path / "moving.so").string();

  const auto held = kind.open(moving);
  REQUIRE_THAT(held(), WithinRel(kind.first_ev, 1e-12));

  REQUIRE(dir.link("moving.so", second));
  const auto moved = kind.open(moving);
  REQUIRE_THROWS_WITH(moved(), ContainsSubstring("now names " + second) &&
                                   ContainsSubstring("restart the process"));
  // Another spelling of the same link gets the same answer.
  const auto spelled = kind.open((dir.path / "." / "moving.so").string());
  REQUIRE_THROWS_WITH(spelled(), ContainsSubstring("restart the process"));
  REQUIRE_THAT(held(), WithinRel(kind.first_ev, 1e-12));

  // The second engine answers with another energy, so an answer of the first
  // one would show above.
  REQUIRE_THAT(kind.open(second)(), WithinRel(kind.second_ev, 1e-12));

  REQUIRE(dir.link("moving.so", first));
  REQUIRE_THAT(kind.open(moving)(), WithinRel(kind.first_ev, 1e-12));
}

TEST_CASE("A re-pointed engine link opens the new engine once the first is "
          "unloaded",
          "[abi][relink]") {
  // MOPAC is unloaded with its last potential. NWChem and CPMD stay.
  const Folder dir;
  const std::string first = dir.copy("first.so", "RELINK_MOPAC_FIRST");
  const std::string second = dir.copy("second.so", "RELINK_MOPAC_SECOND");
  if (!dir.link("moving.so", first)) {
    SKIP("this system makes no symbolic link");
  }
  const std::string moving = (dir.path / "moving.so").string();
  REQUIRE_THAT(mopac(moving)(), WithinRel(kKinds[2].first_ev, 1e-12));
  REQUIRE_FALSE(rgpot::DynLib::is_loaded(first));
  REQUIRE(dir.link("moving.so", second));
  REQUIRE_THAT(mopac(moving)(), WithinRel(kKinds[2].second_ev, 1e-12));
}

TEST_CASE("The cache key of an engine names the library file that loaded",
          "[abi][relink][cache]") {
  const KeyKind kind = kKeyKinds[GENERATE(0, 1, 2)];
  CAPTURE(kind.name);
  const Folder dir;
  const std::string first = dir.copy("first.so", kind.first);
  const std::string second = dir.copy("second.so", kind.second);
  const EngineVariable engine(kind.variable);

  engine.set(first);
  const std::uint64_t of_first = kind.key();
  REQUIRE(kind.key() == of_first);
  engine.set(second);
  const std::uint64_t of_second = kind.key();
  REQUIRE(of_second != of_first);

  if (!dir.link("moving.so", first)) {
    SKIP("this system makes no symbolic link");
  }
  engine.set((dir.path / "moving.so").string());
  REQUIRE(kind.key() == of_first);
}

TEST_CASE("An engine that the library search found is known by its file",
          "[abi][relink][cache]") {
  const Folder dir;
  const std::string first = dir.copy("first.so", "RELINK_MOPAC_FIRST");
  const rgpot::DynLib lib(first);
  void *const symbol = lib.sym<void *>("mopacc_energy_gradient");
  REQUIRE(rgpot::abi::engine_file("libmopacc.so", symbol) ==
          rgpot::fileRecord(first));
  // A name with a directory is the file that was opened.
  REQUIRE(rgpot::abi::engine_file("/opt/libmopacc.so", symbol).path ==
          rgpot::fileRecord("/opt/libmopacc.so").path);
}

TEST_CASE("The cache key follows an engine file that is replaced at its path",
          "[abi][relink][cache]") {
  const KeyKind kind = kKeyKinds[GENERATE(0, 1, 2)];
  CAPTURE(kind.name);
  const Folder dir;
  const std::string engine_file = dir.copy("engine.so", kind.first);
  const EngineVariable engine(kind.variable);
  engine.set(engine_file);
  const std::uint64_t of_first = kind.key();

  std::error_code in_use;
  fs::remove(engine_file, in_use);
  if (in_use) {
    SKIP("this system keeps the file of a loaded library");
  }
  dir.copy("engine.so", kind.second);
  // The two copies can fall in one tick of the file system's clock.
  fs::last_write_time(engine_file, fs::last_write_time(engine_file) +
                                       std::chrono::seconds(2));
  // A loaded engine still answers with the old file, so its key stays.
  const bool loaded = rgpot::DynLib::is_loaded(engine_file);
  REQUIRE((kind.key() == of_first) == loaded);
}

TEST_CASE("A file record changes with the size and the time of the file",
          "[abi][relink][cache]") {
  const Folder dir;
  const fs::path model = dir.path / "model.pt2";
  std::ofstream(model) << "first";
  const rgpot::FileRecord first = rgpot::fileRecord(model);
  REQUIRE(first == rgpot::fileRecord(model));
  REQUIRE(first.size == 5);

  const auto written = fs::last_write_time(model);
  std::ofstream(model) << "other";
  fs::last_write_time(model, written + std::chrono::seconds(2));
  REQUIRE_FALSE(first == rgpot::fileRecord(model));

  std::ofstream(model) << "longer";
  fs::last_write_time(model, written);
  REQUIRE_FALSE(first == rgpot::fileRecord(model));

  if (dir.link("model-link.pt2", model.string())) {
    REQUIRE(rgpot::fileRecord(dir.path / "model-link.pt2") ==
            rgpot::fileRecord(model));
  }
  const rgpot::FileRecord missing = rgpot::fileRecord(dir.path / "missing");
  REQUIRE(missing.size == 0);
  REQUIRE_FALSE(missing.path.empty());
}
