#pragma once
// MIT License
// Copyright 2023--present rgpot developers

/**
 * @file units_table.hpp
 * @brief Every unit spelling that the runtime parser reads, with its SI value.
 *
 * Internal to units.cc and to its test, and not installed. A spelling without
 * a row in this table is an unknown unit. The types and the first version of
 * the table are derived from metatomic-torch units.cpp (metatensor/metatomic
 * PR #173).
 */

#include <array>
#include <cmath>
#include <cstddef>
#include <string>
#include <string_view>

#include "rgpot/units.hpp"

namespace rgpot::units::detail {

// ---- Dimensional analysis types ----

enum class DimIndex {
  LENGTH = 0,
  TIME = 1,
  MASS = 2,
  CHARGE = 3,
  TEMPERATURE = 4,
  COUNT = 5
};

struct Dimension {
  std::array<double, 5> exponents = {};

  Dimension operator*(const Dimension &other) const {
    Dimension result;
    for (size_t i = 0; i < static_cast<size_t>(DimIndex::COUNT); ++i) {
      result.exponents[i] = exponents[i] + other.exponents[i];
    }
    return result;
  }

  Dimension operator/(const Dimension &other) const {
    Dimension result;
    for (size_t i = 0; i < static_cast<size_t>(DimIndex::COUNT); ++i) {
      result.exponents[i] = exponents[i] - other.exponents[i];
    }
    return result;
  }

  Dimension pow(double p) const {
    Dimension result;
    for (size_t i = 0; i < static_cast<size_t>(DimIndex::COUNT); ++i) {
      result.exponents[i] = exponents[i] * p;
    }
    return result;
  }

  bool operator==(const Dimension &other) const {
    for (size_t i = 0; i < static_cast<size_t>(DimIndex::COUNT); ++i) {
      if (std::fabs(exponents[i] - other.exponents[i]) > 1e-10) {
        return false;
      }
    }
    return true;
  }

  bool operator!=(const Dimension &other) const { return !(*this == other); }

  std::string to_string() const {
    // Not static: a static of an inline function is a symbol of the library.
    constexpr std::array<std::string_view, 5> names = {"L", "T", "M", "Q",
                                                       "Th"};
    std::string result;
    bool first = true;
    for (size_t i = 0; i < static_cast<size_t>(DimIndex::COUNT); ++i) {
      double v = exponents[i];
      if (std::fabs(v) < 1e-10)
        continue;
      if (!first)
        result += " ";
      first = false;
      result += names[i];
      if (std::fabs(v - 1.0) >= 1e-10 && std::fabs(v + 1.0) >= 1e-10) {
        if (std::fabs(v - std::round(v)) < 1e-10) {
          result += "^" + std::to_string(static_cast<int>(std::round(v)));
        } else {
          result += "^" + std::to_string(v);
        }
      }
      if (std::fabs(v + 1.0) < 1e-10) {
        result += "^-1";
      }
    }
    if (result.empty())
      result = "dimensionless";
    return result;
  }
};

struct UnitValue {
  double factor;
  Dimension dim;
};

//                                  L   T   M   Q   Th
constexpr Dimension DIM_LENGTH = {{1, 0, 0, 0, 0}};
constexpr Dimension DIM_TIME = {{0, 1, 0, 0, 0}};
constexpr Dimension DIM_MASS = {{0, 0, 1, 0, 0}};
constexpr Dimension DIM_CHARGE = {{0, 0, 0, 1, 0}};
constexpr Dimension DIM_ENERGY = {{2, -2, 1, 0, 0}};
constexpr Dimension DIM_ACTION = {{2, -1, 1, 0, 0}};
constexpr Dimension DIM_NONE = {{0, 0, 0, 0, 0}};

// ---- Constants of the table, in SI units (CODATA 2018) ----
// The bohr and the hartree are those of units.hpp, so the parser and the
// compile-time constants give the same conversion.

constexpr double ELECTRONVOLT = 1.602176634e-19;      // exact
constexpr double ELEMENTARY_CHARGE = 1.602176634e-19; // exact
constexpr double AVOGADRO = 6.02214076e23;            // exact
constexpr double BOHR = BOHR_TO_ANGSTROM * 1e-10;
constexpr double HARTREE = HARTREE_TO_EV * ELECTRONVOLT;
constexpr double RYDBERG = 0.5 * HARTREE;
constexpr double ATOMIC_MASS = 1.66053906660e-27;
constexpr double ELECTRON_MASS = 9.1093837015e-31;
// The build of the RPC client bridge is C++17 and has no <numbers>.
constexpr double PI = 3.141592653589793238462643383279502884;
constexpr double HBAR = 6.62607015e-34 / (2.0 * PI);

// ---- Accepted spellings ----

/// How the letter case of a token counts.
enum class LetterCase {
  /// A symbol. Another letter case is another prefix or another unit: `MeV` is
  /// not `meV`, `Nm` is a newton metre, `Ps` a petasecond and `S` a siemens.
  Exact,
  /// A name, or a symbol that no other letter case turns into another unit.
  /// The row holds the text in lower case.
  Any,
};

struct UnitSpelling {
  std::string_view text;
  LetterCase letter_case;
  UnitValue value;
};

constexpr UnitSpelling exact(std::string_view text, double si,
                             const Dimension &dim) {
  return {text, LetterCase::Exact, {si, dim}};
}

constexpr UnitSpelling any_case(std::string_view text, double si,
                                const Dimension &dim) {
  return {text, LetterCase::Any, {si, dim}};
}

constexpr auto UNIT_SPELLINGS = std::array{
    // Length. `a` is the are and the prefix atto.
    any_case("angstrom", 1e-10, DIM_LENGTH),
    exact("A", 1e-10, DIM_LENGTH),
    any_case("bohr", BOHR, DIM_LENGTH),
    any_case("nanometer", 1e-9, DIM_LENGTH),
    exact("nm", 1e-9, DIM_LENGTH),
    any_case("micrometer", 1e-6, DIM_LENGTH),
    exact("um", 1e-6, DIM_LENGTH),
    exact("\xc2\xb5m", 1e-6, DIM_LENGTH), // UTF-8 micro sign
    any_case("millimeter", 1e-3, DIM_LENGTH),
    exact("mm", 1e-3, DIM_LENGTH),
    any_case("centimeter", 1e-2, DIM_LENGTH),
    exact("cm", 1e-2, DIM_LENGTH),
    any_case("meter", 1.0, DIM_LENGTH),
    exact("m", 1.0, DIM_LENGTH),

    // Energy. `kcal` is the thermochemical kilocalorie.
    exact("eV", ELECTRONVOLT, DIM_ENERGY),
    exact("ev", ELECTRONVOLT, DIM_ENERGY),
    exact("meV", 1e-3 * ELECTRONVOLT, DIM_ENERGY),
    exact("mev", 1e-3 * ELECTRONVOLT, DIM_ENERGY),
    exact("MeV", 1e6 * ELECTRONVOLT, DIM_ENERGY),
    any_case("hartree", HARTREE, DIM_ENERGY),
    any_case("rydberg", RYDBERG, DIM_ENERGY),
    any_case("ry", RYDBERG, DIM_ENERGY),
    any_case("joule", 1.0, DIM_ENERGY),
    any_case("j", 1.0, DIM_ENERGY),
    any_case("kj", 1e3, DIM_ENERGY),
    any_case("kcal", 4184.0, DIM_ENERGY),

    // Time
    any_case("second", 1.0, DIM_TIME),
    exact("s", 1.0, DIM_TIME),
    any_case("millisecond", 1e-3, DIM_TIME),
    exact("ms", 1e-3, DIM_TIME),
    any_case("microsecond", 1e-6, DIM_TIME),
    exact("us", 1e-6, DIM_TIME),
    exact("\xc2\xb5s", 1e-6, DIM_TIME), // UTF-8 micro sign
    any_case("nanosecond", 1e-9, DIM_TIME),
    exact("ns", 1e-9, DIM_TIME),
    any_case("picosecond", 1e-12, DIM_TIME),
    exact("ps", 1e-12, DIM_TIME),
    any_case("femtosecond", 1e-15, DIM_TIME),
    exact("fs", 1e-15, DIM_TIME),

    // Mass. `G` is the prefix giga and the gauss.
    any_case("dalton", ATOMIC_MASS, DIM_MASS),
    exact("u", ATOMIC_MASS, DIM_MASS),
    any_case("electron_mass", ELECTRON_MASS, DIM_MASS),
    exact("m_e", ELECTRON_MASS, DIM_MASS),
    any_case("kilogram", 1.0, DIM_MASS),
    exact("kg", 1.0, DIM_MASS),
    any_case("gram", 1e-3, DIM_MASS),
    exact("g", 1e-3, DIM_MASS),

    // Charge
    exact("e", ELEMENTARY_CHARGE, DIM_CHARGE),
    any_case("coulomb", 1.0, DIM_CHARGE),
    exact("C", 1.0, DIM_CHARGE),
    exact("c", 1.0, DIM_CHARGE),

    // Number of entities and action
    any_case("mol", AVOGADRO, DIM_NONE),
    any_case("hbar", HBAR, DIM_ACTION),
};

} // namespace rgpot::units::detail
