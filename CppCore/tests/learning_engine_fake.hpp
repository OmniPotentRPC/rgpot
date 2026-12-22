#pragma once
// MIT License
// Copyright 2023--present rgpot developers
//
// What the tests see of the library of learning_engine_fake.c.
// RGPOT_LEARNING_ENGINE names it.

#include <array>
#include <cstddef>
#include <cstdlib>
#include <string>
#include <utility>
#include <vector>

#include <catch2/catch_all.hpp>
#include <dlfcn.h>

#include "rgpot/Potential.hpp"

namespace rgpot::testlearn {

using Cell = std::array<double, 9>;

inline const std::vector<int> kWater{8, 1, 1};
/// The pairs are 1, 1 and sqrt(2) Angstrom long: 0.25 eV.
inline const std::vector<double> kHere{0.0, 0.0, 0.0, 0.0, 0.0,
                                       1.0, 0.0, 1.0, 0.0};
inline const std::vector<double> kThere{0.0, 0.0, 0.0, 0.0, 0.0,
                                        1.5, 0.0, 1.5, 0.0};

inline std::string library() {
  const char *path = std::getenv("RGPOT_LEARNING_ENGINE");
  REQUIRE(path != nullptr);
  return path;
}

/// Calls the function @p symbol of the library, which a host has open.
template <class Function, class... Arguments>
auto call(const char *symbol, Arguments... arguments) {
  void *mapped = dlopen(library().c_str(), RTLD_NOW | RTLD_NOLOAD);
  REQUIRE(mapped != nullptr);
  const auto function = reinterpret_cast<Function>(dlsym(mapped, symbol));
  REQUIRE(function != nullptr);
  const auto result = function(arguments...);
  dlclose(mapped);
  return result;
}

/// How often the library was asked for a force.
inline long evaluations() {
  return call<long (*)()>("learning_engine_fake_evaluations");
}

/// The configuration message of the instance created last.
inline std::pair<const void *, std::size_t> configuration() {
  std::size_t size = 0;
  const void *bytes = call<const void *(*)(std::size_t *)>(
      "learning_engine_fake_config", &size);
  return {bytes, size};
}

struct Answer {
  double energy = 0.0;
  double variance = 0.0;
  std::vector<double> forces;
};

/// One force call, past the result cache.
inline Answer ask(PotentialBase &pot, const std::vector<double> &positions,
                  const std::vector<int> &numbers = kWater,
                  const Cell &cell = {}) {
  Answer answer;
  answer.forces.resize(positions.size());
  const ForceInput in{numbers.size(), positions.data(), numbers.data(),
                      cell.data()};
  ForceOut out{};
  out.F = answer.forces.data();
  pot.forceBatch({1, &in, &out});
  answer.energy = out.energy;
  answer.variance = out.variance;
  return answer;
}

} // namespace rgpot::testlearn
