// MIT License
// Copyright 2023--present rgpot developers
//
// The loader of the minimage library and the wrap and nearest image
// librgpot exports. [loaded] runs where a library can be found and checks
// the report, the wraps and the nearest images. [missing] runs with RGPOT_MINIMAGE_LIBRARY naming a file
// that does not exist. The platform's minimage library beside this
// executable is held aside for that case. The test checks the one
// error the loader raises then.

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <regex>
#include <stdexcept>
#include <string>

#include <catch2/catch_all.hpp>

#include "hide_beside.hpp"
#include "rgpot/nlist/Minimage.hpp"

using Catch::Matchers::WithinAbs;

namespace {
constexpr std::int32_t kEvery[3] = {1, 1, 1};

/// One lattice written with short and with slanted vectors gives the
/// lengths of the shortest of 9^3 explicit images.
void checkNearestImages() {
  const double cell[9] = {8, 0, 0, 3.1, 7, 0, -2.2, 2.9, 9};
  const double diffs[12] = {4.2, 3.4, 4.4, -5.9, 1.7, 8.8, 21.5, -13.2, 30.1, 0.1, 0.2, -0.3};
  for (const int slant : {0, 1, -2, 7, 1000}) {
    CAPTURE(slant);
    double written[9];
    for (int x = 0; x < 3; ++x) {
      written[x] = cell[x];
      written[3 + x] = cell[3 + x] + slant * cell[x];
      written[6 + x] = cell[6 + x] - slant * cell[3 + x];
    }
    double out[12];
    REQUIRE(rgpot_minimage_nearest(written, kEvery, diffs, 4, out) == 0);
    for (int v = 0; v < 4; ++v) {
      double best = INFINITY;
      double miss = INFINITY;
      for (int i = -9; i <= 9; ++i) {
        for (int j = -9; j <= 9; ++j) {
          for (int k = -9; k <= 9; ++k) {
            double length = 0;
            double off = 0;
            for (int x = 0; x < 3; ++x) {
              const double d =
                  diffs[3 * v + x] + i * cell[x] + j * cell[3 + x] + k * cell[6 + x];
              length += d * d;
              off += (d - out[3 * v + x]) * (d - out[3 * v + x]);
            }
            best = std::min(best, std::sqrt(length));
            miss = std::min(miss, std::sqrt(off));
          }
        }
      }
      CHECK_THAT(std::hypot(out[3 * v], out[3 * v + 1], out[3 * v + 2]), WithinAbs(best, 1e-8));
      CHECK_THAT(miss, WithinAbs(0.0, 1e-8));
    }
  }

  // An open axis keeps its component.
  const std::int32_t slab[3] = {1, 1, 0};
  const double sheared[9] = {10, 0, 0, 92, 10, 0, 0, 0, 10};
  double inplace[3] = {12.5, 10.5, 25};
  REQUIRE(rgpot_minimage_nearest(sheared, slab, inplace, 1, inplace) == 0);
  CHECK_THAT(inplace[0], WithinAbs(0.5, 1e-12));
  CHECK_THAT(inplace[1], WithinAbs(0.5, 1e-12));
  CHECK(inplace[2] == 25);

  // Refused, with `out` left alone.
  const double flat[9] = {10, 0, 0, 10, 0, 0, 0, 0, 10};
  const double nan[6] = {1, 2, 3, 4, NAN, 6};
  double out[6] = {7, 7, 7, 7, 7, 7};
  CHECK(rgpot_minimage_nearest(flat, kEvery, diffs, 1, out) > 0);
  CHECK(rgpot_minimage_nearest(cell, kEvery, nan, 2, out) > 0);
  CHECK(rgpot_minimage_nearest(nullptr, kEvery, diffs, 1, out) < 0);
  CHECK(rgpot_minimage_nearest(cell, kEvery, diffs, 1, nullptr) < 0);
  for (const double v : out) {
    CHECK(v == 7);
  }
}
} // namespace

TEST_CASE("the nearest image does not depend on how the lattice is written", "[loaded]") {
  checkNearestImages();
  CHECK(rgpot::nlist::minimageLoaded());
}

TEST_CASE("the loaded minimage library reports a verified ABI stamp", "[loaded]") {
  const std::string status = rgpot::nlist::minimageStatus();
  INFO(status);
  const std::regex shape("abi library=minimage header=(\\d+)\\.(\\d+)\\.(\\d+) "
                         "loaded=(\\d+)\\.(\\d+)\\.(\\d+) version=\\S+ path=\\S+ status=verified");
  std::smatch found;
  REQUIRE(std::regex_match(status, found, shape));
  // The same major and layout revision; the minor is not compared.
  CHECK(found[1] == found[4]);
  CHECK(found[3] == found[6]);
  CHECK(rgpot::nlist::minimageLoaded());
  CHECK_THROWS_AS(rgpot::nlist::setMinimageLibrary("/elsewhere/libminimage.so"), std::logic_error);
}

TEST_CASE("the wrap folds separations spanning several periodic images", "[loaded]") {
  const double ortho[9] = {10, 0, 0, 0, 10, 0, 0, 0, 10};
  const double diffs[6] = {25, 0, 0, 35, 0, 0};
  double wrapped[6]{};
  REQUIRE(rgpot_minimage_wrap(ortho, kEvery, diffs, 2, wrapped) == 0);
  CHECK(std::abs(wrapped[0]) == 5);
  CHECK(std::abs(wrapped[3]) == 5);
  CHECK(wrapped[1] == 0);
  CHECK(wrapped[2] == 0);
  CHECK(wrapped[4] == 0);
  CHECK(wrapped[5] == 0);

  // 2.6 a + 3.4 b in a cell with b tilted by 2. The wrapped fractional
  // vector is -0.4 a + 0.4 b.
  const double triclinic[9] = {10, 0, 0, 2, 10, 0, 0, 0, 10};
  const double triclinic_diff[3] = {32.8, 34, 0};
  double triclinic_wrapped[3]{};
  REQUIRE(rgpot_minimage_wrap(triclinic, kEvery, triclinic_diff, 1, triclinic_wrapped) == 0);
  CHECK_THAT(triclinic_wrapped[0], WithinAbs(-3.2, 1e-12));
  CHECK_THAT(triclinic_wrapped[1], WithinAbs(4.0, 1e-12));
  CHECK(triclinic_wrapped[2] == 0);

  // A negative edge spans the lattice of its length.
  const double turned[9] = {-10, 0, 0, 0, 10, 0, 0, 0, 10};
  double turned_wrapped[6]{};
  REQUIRE(rgpot_minimage_wrap(turned, kEvery, diffs, 2, turned_wrapped) == 0);
  for (int k = 0; k < 6; ++k) {
    CHECK(turned_wrapped[k] == wrapped[k]);
  }

  // In place.
  double inplace[6] = {25, 0, 0, 35, 0, 0};
  REQUIRE(rgpot_minimage_wrap(ortho, kEvery, inplace, 2, inplace) == 0);
  for (int k = 0; k < 6; ++k) {
    CHECK(inplace[k] == wrapped[k]);
  }
}

TEST_CASE("an open axis is left as it is", "[loaded]") {
  const std::int32_t slab[3] = {1, 1, 0};
  const double ortho[9] = {10, 0, 0, 0, 10, 0, 0, 0, 10};
  const double diffs[3] = {7, -6, 25};
  double out[3]{};
  REQUIRE(rgpot_minimage_wrap(ortho, slab, diffs, 1, out) == 0);
  CHECK(out[0] == -3);
  CHECK(out[1] == 4);
  CHECK(out[2] == 25);

  // A sheared cell with an open axis has no wrap; the nearest image
  // serves it, and the open component stays.
  const double sheared[9] = {10, 0, 0, 2, 10, 0, 0, 0, 10};
  const double sheared_diff[3] = {12.5, 10.5, 25};
  double sheared_out[3]{};
  REQUIRE(rgpot_minimage_wrap(sheared, slab, sheared_diff, 1, sheared_out) == 0);
  CHECK(sheared_out[2] == 25);
  const double len2 = sheared_out[0] * sheared_out[0] + sheared_out[1] * sheared_out[1];
  CHECK(len2 < 12.5 * 12.5 + 10.5 * 10.5);
  CHECK(len2 <= 1.0 + 0.5 * 0.5 + 1e-12);
}

TEST_CASE("a cell minimage refuses is a positive status", "[loaded]") {
  const double flat[9] = {10, 0, 0, 10, 0, 0, 0, 0, 10};
  const double diffs[3] = {1, 2, 3};
  double out[3] = {7, 7, 7};
  CHECK(rgpot_minimage_wrap(flat, kEvery, diffs, 1, out) > 0);
  CHECK(rgpot_minimage_wrap(nullptr, kEvery, diffs, 1, out) < 0);
}

TEST_CASE("a wrap without a minimage library names what was tried", "[missing]") {
  // A build may have copied the library beside the loaded librgpot.
  // This case is the wrap that has no library, so that copy is held
  // aside until the case returns. The name is the one the loader opens.
  const std::string beside = rgpot::test::besideLibraryName("minimage");
  [[maybe_unused]] const rgpot::test::HideBeside hidden(beside.c_str());
  if (const std::string found = rgpot::test::installedLibrary("minimage"); !found.empty()) {
    WARN("not checked: an installed rgpot provides " << found);
    return;
  }
  const char *env = std::getenv(rgpot::nlist::kMinimageLibraryEnv);
  REQUIRE(env != nullptr);
  const std::string named(env);
  CHECK_FALSE(rgpot::nlist::minimageLoaded());

  const double ortho[9] = {10, 0, 0, 0, 10, 0, 0, 0, 10};
  const double diffs[3] = {25, 0, 0};
  double out[3] = {7, 7, 7};
  CHECK(rgpot_minimage_wrap(ortho, kEvery, diffs, 1, out) == -1);
  CHECK(out[0] == 7);
  // The nearest image needs no library.
  checkNearestImages();
  CHECK_FALSE(rgpot::nlist::minimageLoaded());

  std::string message;
  try {
    (void)rgpot::nlist::minimageStatus();
  } catch (const std::runtime_error &err) {
    message = err.what();
  }
  INFO(message);
  REQUIRE_FALSE(message.empty());
  const auto at_env = message.find(std::string("RGPOT_MINIMAGE_LIBRARY: ") + named);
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
  CHECK(message.find("setMinimageLibrary") != std::string::npos);

  // An explicit path is tried first and named first.
  rgpot::nlist::setMinimageLibrary("/first/libminimage.so");
  try {
    (void)rgpot::nlist::minimageStatus();
    FAIL("the loader found a library");
  } catch (const std::runtime_error &err) {
    message = err.what();
  }
  const auto at_set = message.find("setMinimageLibrary: /first/libminimage.so");
  CHECK(at_set != std::string::npos);
  CHECK(at_set < message.find(std::string("RGPOT_MINIMAGE_LIBRARY: ") + named));
  rgpot::nlist::setMinimageLibrary("");
  CHECK_FALSE(rgpot::nlist::minimageLoaded());
}
