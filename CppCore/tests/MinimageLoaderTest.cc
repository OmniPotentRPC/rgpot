// MIT License
// Copyright 2023--present rgpot developers
//
// The loader of the minimage library and the wrap librgpot exports.
// [loaded] runs where a library can be found and checks the report and
// the wraps. [missing] runs with RGPOT_MINIMAGE_LIBRARY naming a file
// that does not exist. The platform's minimage library beside this
// executable is held aside for that case. The test checks the one
// error the loader raises then.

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
} // namespace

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
