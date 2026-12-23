// MIT License
// Copyright 2023--present rgpot developers
//
// Unit expression parser tests. The parser is derived from metatomic-torch
// (metatensor/metatomic PR #173).

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <numbers>
#include <stdexcept>

#include "rgpot/units.hpp"

using Catch::Matchers::WithinRel;

namespace {

/// One unit in SI units, as published.
struct Published {
  const char *unit;
  double si;
  const char *si_unit;
};

// The CODATA 2018 adjustment, https://doi.org/10.1103/RevModPhys.93.025010.
// The electronvolt, the elementary charge, the Avogadro constant and the
// Planck constant are exact in the SI, the other rows are recommended values
// with all their digits.
constexpr Published kCodata2018[] = {
    {"bohr", 5.29177210903e-11, "m"},
    {"hartree", 4.3597447222071e-18, "J"},
    {"rydberg", 2.1798723611035e-18, "J"},
    {"eV", 1.602176634e-19, "J"},
    {"u", 1.66053906660e-27, "kg"},
    {"electron_mass", 9.1093837015e-31, "kg"},
    {"e", 1.602176634e-19, "coulomb"},
    {"mol", 6.02214076e23, "1"},
    {"hbar", 6.62607015e-34 / (2.0 * std::numbers::pi), "J*s"},
};

// The adjustment prints the hartree with 14 digits in eV and with 14 in J.
// Half a unit in the last place is 1.8e-14 of the first and 1.2e-14 of the
// second; for the rydberg in J it is 2.3e-14. The factors come from the
// numbers in eV, so two published values differ by at most 4.1e-14, and the
// few roundings of a conversion add less than 1e-15.
constexpr double kPublishedDigits = 4.2e-14;

} // namespace

TEST_CASE("unit_conversion_factor basic conversions", "[units]") {
  SECTION("identity") {
    REQUIRE(rgpot::units::unit_conversion_factor("angstrom", "angstrom") ==
            1.0);
    REQUIRE(rgpot::units::unit_conversion_factor("eV", "eV") == 1.0);
  }

  SECTION("length") {
    double bohr_to_angstrom =
        rgpot::units::unit_conversion_factor("bohr", "angstrom");
    REQUIRE_THAT(bohr_to_angstrom, WithinRel(0.529177, 1e-4));

    double angstrom_to_nm =
        rgpot::units::unit_conversion_factor("angstrom", "nm");
    REQUIRE_THAT(angstrom_to_nm, WithinRel(0.1, 1e-10));
  }

  SECTION("energy") {
    double hartree_to_ev =
        rgpot::units::unit_conversion_factor("hartree", "eV");
    REQUIRE_THAT(hartree_to_ev, WithinRel(27.2114, 1e-4));

    double kcal_mol_to_ev =
        rgpot::units::unit_conversion_factor("kcal/mol", "eV");
    REQUIRE_THAT(kcal_mol_to_ev, WithinRel(0.04336, 1e-3));
  }

  SECTION("force") {
    double hartree_bohr_to_ev_a =
        rgpot::units::unit_conversion_factor("hartree/bohr", "eV/angstrom");
    REQUIRE_THAT(hartree_bohr_to_ev_a, WithinRel(51.4221, 1e-3));
  }
}

TEST_CASE("unit_conversion_factor compound expressions", "[units]") {
  SECTION("kJ/mol to eV") {
    double factor = rgpot::units::unit_conversion_factor("kJ/mol", "eV");
    REQUIRE_THAT(factor, WithinRel(0.01036, 1e-3));
  }

  SECTION("pressure: eV/A^3 to hartree/bohr^3") {
    double factor =
        rgpot::units::unit_conversion_factor("eV/angstrom^3", "hartree/bohr^3");
    REQUIRE_THAT(factor, WithinRel(0.00544, 1e-2));
  }

  SECTION("whitespace and case are ignored") {
    double a = rgpot::units::unit_conversion_factor("Angstrom", "BOHR");
    double b = rgpot::units::unit_conversion_factor(" angstrom ", " bohr ");
    REQUIRE_THAT(a, WithinRel(b, 1e-12));
  }

  SECTION("power and grouping") {
    // (eV/A) has force dimensions; reciprocal should invert the factor
    double forward =
        rgpot::units::unit_conversion_factor("eV/angstrom", "hartree/bohr");
    double inverse =
        rgpot::units::unit_conversion_factor("hartree/bohr", "eV/angstrom");
    REQUIRE_THAT(forward * inverse, WithinRel(1.0, 1e-10));
  }
}

TEST_CASE("unit_conversion_factor dimension mismatch", "[units]") {
  REQUIRE_THROWS_AS(rgpot::units::unit_conversion_factor("angstrom", "eV"),
                    std::invalid_argument);
}

TEST_CASE("unit_conversion_factor unknown unit", "[units]") {
  REQUIRE_THROWS_AS(
      rgpot::units::unit_conversion_factor("angstrom", "furlongs"),
      std::invalid_argument);
}

TEST_CASE("validate_unit", "[units]") {
  REQUIRE_NOTHROW(rgpot::units::validate_unit("energy", "eV"));
  REQUIRE_NOTHROW(rgpot::units::validate_unit("force", "eV/angstrom"));
  REQUIRE_NOTHROW(rgpot::units::validate_unit("length", "bohr"));
  REQUIRE_NOTHROW(rgpot::units::validate_unit("pressure", "eV/angstrom^3"));

  REQUIRE_THROWS_AS(rgpot::units::validate_unit("energy", "angstrom"),
                    std::invalid_argument);
  REQUIRE_THROWS_AS(rgpot::units::validate_unit("force", "eV"),
                    std::invalid_argument);
}

TEST_CASE("the unit table holds the CODATA 2018 values", "[units][codata]") {
  for (const Published &row : kCodata2018) {
    CAPTURE(row.unit);
    const double factor =
        rgpot::units::unit_conversion_factor(row.unit, row.si_unit);
    CHECK_THAT(factor / row.si, WithinRel(1.0, kPublishedDigits));
  }
}

TEST_CASE("constexpr constants match parser", "[units]") {
  // Both sides start from the same number, so only the roundings of one
  // conversion separate them.
  constexpr double kRoundings = 1e-15;
  double parsed_bohr = rgpot::units::unit_conversion_factor("bohr", "angstrom");
  REQUIRE_THAT(parsed_bohr,
               WithinRel(rgpot::units::BOHR_TO_ANGSTROM, kRoundings));

  double parsed_hartree = rgpot::units::unit_conversion_factor("hartree", "eV");
  REQUIRE_THAT(parsed_hartree,
               WithinRel(rgpot::units::HARTREE_TO_EV, kRoundings));

  double parsed_force =
      rgpot::units::unit_conversion_factor("hartree/bohr", "eV/angstrom");
  REQUIRE_THAT(
      parsed_force,
      WithinRel(rgpot::units::HARTREE_BOHR_TO_EV_ANGSTROM, kRoundings));
}

TEST_CASE("the Boltzmann constant is exact in eV and rounded in hartree",
          "[units][codata]") {
  // k_B is exact in the SI. The adjustment prints k_B in hartree with 14
  // digits: 1.6e-14 of the value, plus 1.8e-14 for the hartree in eV.
  const double joule = rgpot::units::unit_conversion_factor("J", "eV");
  REQUIRE_THAT(rgpot::units::KB_EV, WithinRel(1.380649e-23 * joule, 1e-15));
  REQUIRE_THAT(rgpot::units::KB_HARTREE * rgpot::units::HARTREE_TO_EV,
               WithinRel(rgpot::units::KB_EV, 3.5e-14));
}

TEST_CASE("round-trip conversions are inverses", "[units]") {
  const char *pairs[][2] = {
      {"angstrom", "bohr"},
      {"eV", "hartree"},
      {"eV/angstrom", "hartree/bohr"},
      {"kcal/mol", "eV"},
  };
  for (const auto &pair : pairs) {
    double f = rgpot::units::unit_conversion_factor(pair[0], pair[1]);
    double g = rgpot::units::unit_conversion_factor(pair[1], pair[0]);
    REQUIRE_THAT(f * g, WithinRel(1.0, 1e-10));
  }
}
