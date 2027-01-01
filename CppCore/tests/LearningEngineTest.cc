// MIT License
// Copyright 2023--present rgpot developers

// EnginePot over an engine that learns from its calls. Its answers may not
// depend on the calls before them, so each has to come from the oracle.

#include <array>
#include <cstdlib>
#include <fstream>
#include <vector>

#include <catch2/catch_all.hpp>

#include "rgpot/EnginePot/EnginePot.hpp"

#include "TestTempDir.hpp"

TEST_CASE("a learning engine answers every call from its oracle",
          "[learning]") {
  const char *library = std::getenv("RGPOT_LEARNING_ENGINE");
  REQUIRE(library != nullptr);
  rgpot::EnginePot learner({library}, nullptr, 0, "learner");
  const auto key = learner.paramsKey();

  // The pairs are 1, 1 and sqrt(2) Angstrom long. The first two are at their
  // minimum, and the force on the third is (r^2 - 1) r.
  const std::array<double, 9> positions{0, 0, 0, 0, 0, 1, 0, 1, 0};
  const std::array<double, 9> expected{0, 0, 0, 0, 1, -1, 0, -1, 1};
  const std::array<int, 3> numbers{8, 1, 1};
  const std::array<double, 9> box{};

  const std::vector<rgpot::ForceInput> in(
      3, {numbers.size(), positions.data(), numbers.data(), box.data()});
  std::array<std::array<double, 9>, 3> forces{};
  std::array<rgpot::ForceOut, 3> out{};
  for (std::size_t i = 0; i < out.size(); ++i) {
    out[i].F = forces[i].data();
  }
  for (const std::size_t systems : {1, 1, 3, 3, 1}) {
    learner.forceBatch({systems, in.data(), out.data()});
    for (std::size_t i = 0; i < systems; ++i) {
      CHECK(out[i].energy == 0.25);
      CHECK(out[i].variance == 0.0);
      CHECK(forces[i] == expected);
    }
  }
  CHECK(learner.paramsKey() == key);
}

TEST_CASE("the key of an engine follows the content of its model file",
          "[learning][cache]") {
  const char *library = std::getenv("RGPOT_LEARNING_ENGINE");
  REQUIRE(library != nullptr);
  const rgpot::tests::TestTempDir folder("rgpot-engine-model");
  const std::string model = (folder.path() / "model.pt2").string();
  const auto key = [&] {
    return rgpot::EnginePot({library}, nullptr, 0, "learner", model)
        .paramsKey();
  };
  std::ofstream(model) << "first";
  const rgpot::EnginePot held({library}, nullptr, 0, "learner", model);
  const auto of_first = key();
  CHECK(held.paramsKey() == of_first);

  std::ofstream(model) << "a second model";
  CHECK(key() != of_first);
  CHECK(held.paramsKey() == of_first);
}
