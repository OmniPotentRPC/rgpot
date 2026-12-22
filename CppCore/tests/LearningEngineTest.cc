// MIT License
// Copyright 2023--present rgpot developers

// EnginePot over an engine that learns from its calls: the boundary after a
// call or a batch, the key of the result cache, and the system its model
// belongs to.

#include <array>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

#include <catch2/catch_all.hpp>

#include "RestoreEnv.hpp"
#include "learning_engine_fake.hpp"
#include "rgpot/EnginePot/EnginePot.hpp"
#include "rgpot/SumPot/SumPot.hpp"

using Catch::Matchers::ContainsSubstring;
using Catch::Matchers::MessageMatches;
using Catch::Matchers::WithinAbs;
using namespace rgpot::testlearn;

namespace {

std::unique_ptr<rgpot::EnginePot> learner() {
  return std::make_unique<rgpot::EnginePot>(
      std::vector<std::string>{library()}, "a model", 7, "learner");
}

/// The answers of one batch.
std::vector<Answer> askTogether(rgpot::PotentialBase &pot,
                                const std::vector<std::vector<double>> &positions,
                                const std::vector<int> &numbers = kWater) {
  const Cell cell{};
  std::vector<Answer> answers(positions.size());
  std::vector<rgpot::ForceInput> in;
  std::vector<rgpot::ForceOut> out(positions.size());
  for (std::size_t i = 0; i < positions.size(); ++i) {
    answers[i].forces.resize(positions[i].size());
    in.push_back(
        {numbers.size(), positions[i].data(), numbers.data(), cell.data()});
    out[i].F = answers[i].forces.data();
  }
  pot.forceBatch({in.size(), in.data(), out.data()});
  for (std::size_t i = 0; i < answers.size(); ++i) {
    answers[i].energy = out[i].energy;
    answers[i].variance = out[i].variance;
  }
  return answers;
}

} // namespace

TEST_CASE("a learning engine answers from its model once it has a row",
          "[learning]") {
  const auto pot = learner();
  const Answer oracle = ask(*pot, kHere);
  CHECK(oracle.energy == 0.25);
  CHECK(oracle.variance == 0.0);
  // The O-H pairs are at their minimum. The H-H pair, sqrt(2) long, is
  // pushed together with a force of (r^2 - 1) r.
  CHECK(oracle.forces ==
        std::vector<double>{0.0, 0.0, 0.0, 0.0, 1.0, -1.0, 0.0, -1.0, 1.0});

  const Answer model = ask(*pot, kHere);
  CHECK_THAT(model.energy, WithinAbs(0.251, 1e-15));
  CHECK(model.variance == 0.25);

  CHECK(ask(*pot, kThere).variance == 0.0);
  CHECK(ask(*pot, kThere).variance == 0.25);
}

TEST_CASE("one model answers a whole batch", "[learning]") {
  const auto pot = learner();
  const auto empty = pot->paramsKey();
  for (const Answer &answer : askTogether(*pot, {kHere, kHere, kThere})) {
    CHECK(answer.variance == 0.0);
  }
  const auto learned = pot->paramsKey();
  CHECK(learned != empty);
  for (const Answer &answer : askTogether(*pot, {kThere, kHere})) {
    CHECK(answer.variance == 0.25);
  }
  CHECK(pot->paramsKey() == learned);

  const long before = evaluations();
  CHECK_THROWS_AS(askTogether(*pot, {kHere, kThere}, {8, 1, 6}),
                  std::invalid_argument);
  CHECK(evaluations() == before);
}

TEST_CASE("the key of a learning engine follows the rows of its model",
          "[learning]") {
  const auto pot = learner();
  const auto empty = pot->paramsKey();
  CHECK(learner()->paramsKey() == empty);

  ask(*pot, kHere);
  const auto one = pot->paramsKey();
  CHECK(one != empty);
  ask(*pot, kHere);
  CHECK(pot->paramsKey() == one);
  ask(*pot, kThere);
  const auto two = pot->paramsKey();
  CHECK(two != one);

  // Both have taken up two rows. A result of one model may stand for the
  // other only where the rows are the same.
  const auto same = learner();
  ask(*same, kHere);
  ask(*same, kHere);
  ask(*same, kThere);
  CHECK(same->paramsKey() == two);
  const auto other = learner();
  ask(*other, kThere);
  ask(*other, kHere);
  CHECK(other->paramsKey() != two);
}

TEST_CASE("the key of a sum follows a learning term", "[learning]") {
  rgpot::SumPot sum;
  sum.add(learner());
  const auto empty = sum.paramsKey();
  ask(sum, kHere);
  CHECK(sum.paramsKey() != empty);
}

TEST_CASE("the model of a learning engine belongs to one system",
          "[learning]") {
  const auto pot = learner();
  ask(*pot, kHere);
  const long before = evaluations();

  CHECK_THROWS_MATCHES(
      ask(*pot, kHere, {8, 1, 6}), std::invalid_argument,
      MessageMatches(ContainsSubstring(
          "learner: atom 2 has atomic number 6, and the engine learns a "
          "system with 1 there")));
  CHECK_THROWS_MATCHES(
      ask(*pot, {0.0, 0.0, 0.0, 0.0, 0.0, 1.0}, {8, 1}),
      std::invalid_argument,
      MessageMatches(ContainsSubstring(
          "learner: the call has 2 atoms, and the engine learns a system "
          "of 3")));
  CHECK_THROWS_MATCHES(
      ask(*pot, kHere, kWater, {9.0, 0.0, 0.0, 0.0, 9.0, 0.0, 0.0, 0.0, 9.0}),
      std::invalid_argument,
      MessageMatches(ContainsSubstring("learner: the cell changed")));

  CHECK(evaluations() == before);
  CHECK(ask(*pot, kHere).variance == 0.25);
}

TEST_CASE("a boundary that fails is an error of the call", "[learning]") {
  const auto pot = learner();
  const auto empty = pot->paramsKey();
  {
    const rgpot::test_support::RestoreEnv refit("LEARNING_ENGINE_FAKE_REFIT");
    refit.set("fail");
    CHECK_THROWS_MATCHES(
        ask(*pot, kHere), std::runtime_error,
        MessageMatches(ContainsSubstring(
            "learner: rgpot_engine_hint returned 2: the refit failed")));
  }
  // The row waits, and the model and its key are what they were.
  CHECK(pot->paramsKey() == empty);
  CHECK(ask(*pot, kThere).variance == 0.0);
  CHECK(pot->paramsKey() != empty);
  CHECK(ask(*pot, kHere).variance == 0.25);
  CHECK(ask(*pot, kThere).variance == 0.25);
}
