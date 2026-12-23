#pragma once
// MIT License
// Copyright 2023--present rgpot developers
//
// What the tests of GPRPot share beside their rows.

#include <array>
#include <cmath>
#include <cstdlib>
#include <stdexcept>
#include <string>
#include <vector>

#include <catch2/catch_all.hpp>

#include "RestoreEnv.hpp"
#include "TestTempDir.hpp"
#include "gpr_rows.hpp"
#include "gpr_states.hpp"
#include "rgpot/GPRPot/GPRPot.hpp"

namespace rgpot::testgpr {

using test_support::RestoreEnv;

/// GPRPot does not read the cell.
inline constexpr std::array<double, 9> kNoCell{};

inline const char *requiredEnv(const char *name) {
  const char *value = std::getenv(name);
  if (value == nullptr || *value == '\0') {
    FAIL(std::string(name) + " is not set");
  }
  return value;
}

/// A directory that goes with the object.
class Scratch {
public:
  [[nodiscard]] std::string file(const std::string &name) const {
    return (m_dir.path() / name).string();
  }
  /// The trained state @p name under data/gpr, as an archive.
  [[nodiscard]] std::string state(const std::string &name) const {
    const std::string path = file(name + ".npz");
    testio::save_npz(path, payloadsOf(stateOf(name)));
    return path;
  }

private:
  tests::TestTempDir m_dir{"rgpot-gpr"};
};

struct Answer {
  double energy = 0.0;
  double variance = 0.0;
  std::vector<double> forces;
  bool has_stress = false;
};

/// The answers of @p pot to one batch of geometries of one list of atoms.
inline std::vector<Answer>
askAll(const GPRPot &pot, const std::vector<int> &numbers,
       const std::vector<std::vector<double>> &geometries) {
  std::vector<Answer> answers(geometries.size());
  std::vector<ForceInput> in;
  std::vector<ForceOut> out(geometries.size());
  for (std::size_t s = 0; s < geometries.size(); ++s) {
    // NaN shows what the potential leaves unwritten.
    answers[s].forces.assign(geometries[s].size(), std::nan(""));
    out[s].F = answers[s].forces.data();
    out[s].energy = out[s].variance = std::nan("");
    out[s].has_stress = 1;
    in.push_back({numbers.size(), geometries[s].data(), numbers.data(),
                  kNoCell.data()});
  }
  pot.forceBatchImpl({in.size(), in.data(), out.data()});
  for (std::size_t s = 0; s < geometries.size(); ++s) {
    answers[s].energy = out[s].energy;
    answers[s].variance = out[s].variance;
    answers[s].has_stress = out[s].has_stress != 0;
  }
  return answers;
}

inline Answer ask(const GPRPot &pot, const std::vector<int> &numbers,
                  const std::vector<double> &geometry) {
  return askAll(pot, numbers, {geometry}).front();
}

/// The libgpridge that a GPRPot opens by itself. The test case is skipped when
/// there is none, unless GPRIDGE_LIBRARY names one, which has to open.
inline std::string gpridgeLibrary() {
  try {
    return GPRPot(GPRConfig{}, rows(2)).libraryPath();
  } catch (const GPRError &error) {
    const char *named = std::getenv("GPRIDGE_LIBRARY");
    if (error.code() != GPRErrorCode::LibraryNotFound ||
        (named != nullptr && *named != '\0')) {
      throw;
    }
    SKIP("no libgpridge, and GPRIDGE_LIBRARY names none: " << error.what());
  }
  return {};
}

/// The GPRError that @p call throws, which has to have @p code and to name
/// @p why.
template <class Call>
GPRError refused(Call &&call, GPRErrorCode code, const std::string &why) {
  try {
    call();
  } catch (const GPRError &error) {
    INFO(error.what());
    CHECK(error.code() == code);
    CHECK_THAT(error.what(), Catch::Matchers::ContainsSubstring(why));
    return error;
  }
  FAIL("no GPRError, and one was due: " + why);
  throw std::logic_error("unreachable");
}

} // namespace rgpot::testgpr
