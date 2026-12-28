// MIT License
// Copyright 2023--present rgpot developers
//
// A LAMMPS, GROMACS or OpenMM engine stays loaded for the whole process. When
// its path names another file later, the constructor must say so and must not
// answer with the first engine.

#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>

#include <chrono>
#include <cstdint>
#include <cstdlib>
#include <filesystem>
#include <memory>
#include <string>
#include <system_error>

#include "rgpot/ExternalPot/ExternalPot.hpp"
#include "rgpot/ExternalPot/md_units.hpp"

namespace {

namespace fs = std::filesystem;
using Catch::Matchers::ContainsSubstring;
using Catch::Matchers::WithinRel;

using Make = rgpot_external_potential *(*)(const char *, double, double, double,
                                           char *, size_t);

struct Kind {
  const char *name;
  Make make;
  double ev_per_unit;
};

// The two engines answer 1 and 2 in the energy unit of the interface.
constexpr double kFirst = 1.0;
constexpr double kSecond = 2.0;

struct Free {
  void operator()(rgpot_external_potential *pot) const {
    rgpot_external_potential_free(pot);
  }
};
using Handle = std::unique_ptr<rgpot_external_potential, Free>;

Handle open(const Kind &kind, const std::string &path, std::string &error) {
  char err[1024] = {};
  Handle pot(kind.make(path.c_str(), 1.0, 8.0, 1.0, err, sizeof(err)));
  error = err;
  return pot;
}

double energy(const Kind &kind, const Handle &pot) {
  const double xyz[6] = {0.0, 0.0, 0.0, 3.0, 0.0, 0.0};
  const int numbers[2] = {18, 18};
  const double box[9] = {30.0, 0.0, 0.0, 0.0, 30.0, 0.0, 0.0, 0.0, 30.0};
  double forces[6] = {};
  double value = 0.0;
  char err[512] = {};
  const int status = rgpot_external_potential_energy_forces(
      pot.get(), xyz, numbers, 2, box, forces, &value, err, sizeof(err));
  INFO(err);
  REQUIRE(status == 0);
  return value / kind.ev_per_unit;
}

std::string engine(const char *variable) {
  const char *path = std::getenv(variable);
  REQUIRE(path != nullptr);
  return path;
}

// Copies of the engines, because a loaded one is resident until the process
// ends and Windows does not remove it before.
struct Folder {
  fs::path path;

  Folder() {
    const auto stamp = std::chrono::steady_clock::now().time_since_epoch();
    path = fs::temp_directory_path() /
           ("rgpot_external_relink_" + std::to_string(stamp.count()));
    fs::create_directories(path);
  }
  ~Folder() {
    std::error_code ignored;
    fs::remove_all(path, ignored);
  }
  Folder(const Folder &) = delete;
  Folder &operator=(const Folder &) = delete;

  std::string copy(const char *name, const std::string &source) const {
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

const Kind kKinds[] = {
    {"lammps", rgpot_lammps_potential, 1.0},
    {"gromacs", rgpot_gromacs_potential, rgpot::md::kEvPerKj},
    {"openmm", rgpot_openmm_potential, rgpot::md::kEvPerKj},
};

} // namespace

TEST_CASE("A re-pointed engine link is refused while the first engine is "
          "loaded",
          "[external][relink]") {
  const Kind kind = kKinds[GENERATE(0, 1, 2)];
  CAPTURE(kind.name);
  const Folder dir;
  const std::string first =
      dir.copy("first.so", engine("RGPOT_RELINK_ENGINE_FIRST"));
  const std::string second =
      dir.copy("second.so", engine("RGPOT_RELINK_ENGINE_SECOND"));
  if (!dir.link("moving.so", first)) {
    SKIP("this system makes no symbolic link");
  }
  const std::string moving = (dir.path / "moving.so").string();

  std::string error;
  const Handle held = open(kind, moving, error);
  INFO(error);
  REQUIRE(held);
  REQUIRE_THAT(energy(kind, held), WithinRel(kFirst, 1e-14));

  REQUIRE(dir.link("moving.so", second));
  REQUIRE_FALSE(open(kind, moving, error));
  REQUIRE_THAT(error, ContainsSubstring("retargeted"));
  REQUIRE_THAT(error, ContainsSubstring("use a new path"));

  // The message says to use a new path, and that loads the new engine.
  const Handle moved = open(kind, second, error);
  INFO(error);
  REQUIRE(moved);
  REQUIRE_THAT(energy(kind, moved), WithinRel(kSecond, 1e-14));
  REQUIRE_THAT(energy(kind, held), WithinRel(kFirst, 1e-14));

  REQUIRE(dir.link("moving.so", first));
  const Handle restored = open(kind, moving, error);
  INFO(error);
  REQUIRE(restored);
  REQUIRE_THAT(energy(kind, restored), WithinRel(kFirst, 1e-14));
}

TEST_CASE("Another spelling of a re-pointed engine link does not reach the "
          "first engine",
          "[external][relink]") {
  const Kind kind = kKinds[GENERATE(0, 1, 2)];
  CAPTURE(kind.name);
  const Folder dir;
  const std::string first =
      dir.copy("first.so", engine("RGPOT_RELINK_ENGINE_FIRST"));
  const std::string second =
      dir.copy("second.so", engine("RGPOT_RELINK_ENGINE_SECOND"));
  if (!dir.link("moving.so", first)) {
    SKIP("this system makes no symbolic link");
  }
  std::string error;
  const Handle held = open(kind, (dir.path / "moving.so").string(), error);
  INFO(error);
  REQUIRE(held);

  REQUIRE(dir.link("moving.so", second));
  const Handle moved =
      open(kind, (dir.path / "." / "moving.so").string(), error);
  INFO(error);
  REQUIRE(moved);
  REQUIRE_THAT(energy(kind, moved), WithinRel(kSecond, 1e-14));
}

TEST_CASE("An engine file that was replaced after loading is refused",
          "[external][relink]") {
  const Kind kind = kKinds[GENERATE(0, 1, 2)];
  CAPTURE(kind.name);
  const Folder dir;
  const std::string path =
      dir.copy("engine.so", engine("RGPOT_RELINK_ENGINE_FIRST"));
  std::string error;
  const Handle held = open(kind, path, error);
  INFO(error);
  REQUIRE(held);
  const Handle again = open(kind, path, error);
  REQUIRE(again);

  // Windows lets a loaded library be renamed, not overwritten.
  fs::rename(path, dir.path / "old.so");
  (void)dir.copy("engine.so", engine("RGPOT_RELINK_ENGINE_SECOND"));
  REQUIRE_FALSE(open(kind, path, error));
  REQUIRE_THAT(error, ContainsSubstring("was replaced after it was loaded"));
  REQUIRE_THAT(energy(kind, held), WithinRel(kFirst, 1e-14));
}

TEST_CASE("A cache key names the engine file and not the link",
          "[external][relink]") {
  const Folder dir;
  const std::string first =
      dir.copy("first.so", engine("RGPOT_RELINK_ENGINE_FIRST"));
  const std::string second =
      dir.copy("second.so", engine("RGPOT_RELINK_ENGINE_SECOND"));
  if (!dir.link("moving.so", first)) {
    SKIP("this system makes no symbolic link");
  }
  const std::string moving = (dir.path / "moving.so").string();

  const auto check = [&](auto key) {
    const std::uint64_t through_link = key(moving);
    REQUIRE(key(first) == through_link);
    REQUIRE(dir.link("moving.so", second));
    // The loader still knows the first engine by the name of the link.
    REQUIRE(key(first) == through_link);
    REQUIRE(key(second) != through_link);
  };
  const auto config = [](const std::string &path) {
    rgpot::ExternalLjConfig out;
    out.engine_path = path;
    return out;
  };
  SECTION("LAMMPS") {
    check([&](const std::string &path) {
      return rgpot::LammpsPot(config(path)).paramsKey();
    });
  }
  SECTION("GROMACS") {
    check([&](const std::string &path) {
      return rgpot::GromacsPot(config(path)).paramsKey();
    });
  }
  SECTION("OpenMM") {
    check([&](const std::string &path) {
      return rgpot::OpenMMPot(config(path)).paramsKey();
    });
  }
}

TEST_CASE("A cache key tells an engine file replaced at its path",
          "[external][relink]") {
  const Folder dir;
  const std::string second = engine("RGPOT_RELINK_ENGINE_SECOND");
  const std::string path =
      dir.copy("engine.so", engine("RGPOT_RELINK_ENGINE_FIRST"));

  rgpot::ExternalLjConfig config;
  config.engine_path = path;
  const auto check = [&](auto key) {
    const std::uint64_t of_first = key();
    std::error_code in_use;
    fs::remove(path, in_use);
    if (in_use) {
      SKIP("this system keeps the file of a loaded library");
    }
    dir.copy("engine.so", second);
    // This process holds the first engine and refuses the second one, so no
    // energy of the first one is stored for the new file.
    REQUIRE_THROWS_WITH(key(),
                        ContainsSubstring("was replaced after it was loaded"));
    REQUIRE(of_first != 0);
  };
  SECTION("GROMACS") {
    check([&] { return rgpot::GromacsPot(config).paramsKey(); });
  }
  SECTION("OpenMM") {
    check([&] { return rgpot::OpenMMPot(config).paramsKey(); });
  }
}
