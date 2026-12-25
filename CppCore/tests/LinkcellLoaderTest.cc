// MIT License
// Copyright 2023--present rgpot developers
//
// The loader of the linkcell library. [loaded] runs where a library can
// be found and checks the report and a search. [missing] runs with
// RGPOT_LINKCELL_LIBRARY naming a file that does not exist. The
// platform's linkcell library beside this executable is held aside for
// that case. The test checks the one error a search raises then.

#include <array>
#include <cstdlib>
#include <limits>
#include <regex>
#include <stdexcept>
#include <string>
#include <vector>

#include <catch2/catch_all.hpp>

#include "hide_beside.hpp"
#include "rgpot/nlist/Linkcell.hpp"
#include "rgpot/nlist/NeighbourList.hpp"

namespace {

const double kBox[9] = {12, 0, 0, 0, 12, 0, 0, 0, 12};

std::vector<double> points() {
  std::vector<double> pos;
  for (int i = 0; i < 4; ++i) {
    for (int j = 0; j < 4; ++j) {
      for (int k = 0; k < 4; ++k) {
        pos.push_back(3.0 * i + 0.1);
        pos.push_back(3.0 * j + 0.2);
        pos.push_back(3.0 * k + 0.3);
      }
    }
  }
  return pos;
}

std::size_t pairs(const rgpot::nlist::Neighbours &cells, std::size_t n) {
  std::size_t count = 0;
  cells.forHalf(0, static_cast<std::int64_t>(n),
                [&](std::int32_t, std::int32_t, double, double, double, double) { ++count; });
  return count;
}

} // namespace

TEST_CASE("the loaded linkcell library reports a verified ABI stamp", "[loaded]") {
  const std::string status = rgpot::nlist::linkcellStatus();
  INFO(status);
  const std::regex shape("abi library=linkcell header=(\\d+)\\.(\\d+)\\.(\\d+) "
                         "loaded=(\\d+)\\.(\\d+)\\.(\\d+) version=\\S+ path=\\S+ status=verified");
  std::smatch found;
  REQUIRE(std::regex_match(status, found, shape));
  // The library serves the header: the same major and layout revision,
  // and a minor at least the header's.
  CHECK(found[1] == found[4]);
  CHECK(found[3] == found[6]);
  CHECK(std::stoi(found[5]) >= std::stoi(found[2]));
  CHECK(rgpot::nlist::linkcellLoaded());
  // The library in use cannot be replaced under the lists built from it.
  CHECK_THROWS_AS(rgpot::nlist::setLinkcellLibrary("/elsewhere/liblinkcell.so"),
                  std::logic_error);
  CHECK(rgpot::nlist::linkcellStatus() == status);

  const auto pos = points();
  const std::size_t n = pos.size() / 3;
  for (const auto mode : {rgpot::nlist::Mode::Stored, rgpot::nlist::Mode::Stream}) {
    rgpot::nlist::Spec spec;
    spec.cutoff = 3.5;
    spec.mode = mode;
    rgpot::nlist::Neighbours cells;
    cells.update(pos.data(), n, kBox, spec);
    // A simple cubic lattice of spacing 3 has six neighbours inside 3.5.
    CHECK(pairs(cells, n) == 3 * n);
    CHECK(cells.cellCount() > 1);
  }
}

TEST_CASE("a search without a linkcell library names what was tried", "[missing]") {
  // A build may have copied the library beside the loaded librgpot.
  // This case is the search that has no library, so that copy is held
  // aside until the case returns. The name is the one the loader opens.
  const std::string beside = rgpot::test::besideLibraryName("linkcell");
  [[maybe_unused]] const rgpot::test::HideBeside hidden(beside.c_str());
  if (const std::string found = rgpot::test::installedLibrary("linkcell"); !found.empty()) {
    WARN("not checked: an installed rgpot provides " << found);
    return;
  }
  const char *env = std::getenv(rgpot::nlist::kLinkcellLibraryEnv);
  REQUIRE(env != nullptr);
  const std::string named(env);
  CHECK_FALSE(rgpot::nlist::linkcellLoaded());

  const auto pos = points();
  const std::size_t n = pos.size() / 3;
  rgpot::nlist::Spec spec;
  spec.cutoff = 3.5;
  rgpot::nlist::Neighbours cells;
  std::string message;
  try {
    cells.update(pos.data(), n, kBox, spec);
  } catch (const std::runtime_error &err) {
    message = err.what();
  }
  INFO(message);
  REQUIRE_FALSE(message.empty());
  // Every candidate, in order, with its source and its path.
  const auto at_env = message.find(std::string("RGPOT_LINKCELL_LIBRARY: ") + named);
  const auto at_beside = message.find("beside librgpot: ");
  CHECK(at_env != std::string::npos);
  CHECK(at_beside != std::string::npos);
  CHECK(at_env < at_beside);
#ifdef RGPOT_INSTALL_LIBDIR
  const auto at_installed =
      message.find("installed with rgpot: " RGPOT_INSTALL_LIBDIR + beside);
  CHECK(at_installed != std::string::npos);
  CHECK(at_beside < at_installed);
#endif
  CHECK(message.find("setLinkcellLibrary") != std::string::npos);
  // The failed update changed nothing, and it is not remembered: the same
  // call fails the same way, and so does the status.
  CHECK_FALSE(cells.hasGeneration());
  CHECK(cells.slots() == 0);
  CHECK_THROWS_AS(cells.update(pos.data(), n, kBox, spec), std::runtime_error);
  CHECK_THROWS_AS(rgpot::nlist::linkcellStatus(), std::runtime_error);
  CHECK_FALSE(rgpot::nlist::linkcellLoaded());

  // An explicit path is tried first and named first.
  rgpot::nlist::setLinkcellLibrary("/first/liblinkcell.so");
  try {
    cells.update(pos.data(), n, kBox, spec);
    FAIL("the update found a library");
  } catch (const std::runtime_error &err) {
    message = err.what();
  }
  const auto at_set = message.find("setLinkcellLibrary: /first/liblinkcell.so");
  CHECK(at_set != std::string::npos);
  CHECK(at_set < message.find(std::string("RGPOT_LINKCELL_LIBRARY: ") + named));
  rgpot::nlist::setLinkcellLibrary("");

  // What needs no search needs no library: one atom, and an unbounded
  // radius, which takes every pair.
  rgpot::nlist::Neighbours one;
  one.update(pos.data(), 1, kBox, spec);
  CHECK(pairs(one, 1) == 0);
  rgpot::nlist::Spec every = spec;
  every.cutoff = std::numeric_limits<double>::infinity();
  rgpot::nlist::Neighbours all;
  all.update(pos.data(), n, kBox, every);
  CHECK(pairs(all, n) == n * (n - 1) / 2);
  CHECK_FALSE(rgpot::nlist::linkcellLoaded());
}
