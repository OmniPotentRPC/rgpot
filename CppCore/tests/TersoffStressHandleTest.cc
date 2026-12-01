// MIT License
// Copyright 2023--present rgpot developers
//
// TersoffPot behind PotentialHandle::from_impl. A null species tensor is
// rejected before the kernel, with the same message as the force entry.
// The C++ kernel treats a null pointer as all-silicon; this handle does
// not. A request that carries silicon numbers still returns the stress.

#include <array>
#include <string>
#include <vector>

#include <catch2/catch_all.hpp>

#include "rgpot/fortran/FortranPots.hpp"
#include "rgpot/PotentialHandle.hpp"

using rgpot::PotentialHandle;

TEST_CASE("a Tersoff handle rejects a null species tensor",
          "[PotentialHandle][stress][tersoff]") {
  rgpot::fortranpots::TersoffPot pot;
  auto handle = PotentialHandle::from_impl(pot);
  REQUIRE(handle.supports_stress());

  std::vector<double> pos{0.0, 0.0, 0.0, 2.0, 0.0, 0.0};
  std::array<double, 9> box{20.0, 0, 0, 0, 20.0, 0, 0, 0, 20.0};

  rgpot::InputSpec bare(2, pos.data(), nullptr, box.data());
  bare.with_stress();
  try {
    (void)handle.calculate(bare);
    FAIL("the request was served");
  } catch (const rgpot::Error &e) {
    CHECK(e.status() == RGPOT_INVALID_PARAMETER);
    CHECK(std::string(e.what()).find("atomic numbers are null") !=
          std::string::npos);
  }

  std::vector<int> si{14, 14};
  rgpot::InputSpec named(pos, si, box.data());
  named.with_stress();
  const auto result = handle.calculate(named);
  CHECK(result.has_stress());
}
