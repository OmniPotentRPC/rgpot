// MIT License
// Copyright 2023--present rgpot developers
//
// Unit expression parser tests. The parser is derived from metatomic-torch
// (metatensor/metatomic PR #173).

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_exception.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>

#include <algorithm>
#include <cstddef>
#include <iterator>
#include <locale>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

#include "rgpot/units.hpp"
#include "rgpot/units_table.hpp"

using Catch::Matchers::ContainsSubstring;
using Catch::Matchers::MessageMatches;
using Catch::Matchers::WithinRel;
using rgpot::units::detail::LetterCase;
using rgpot::units::detail::UNIT_SPELLINGS;

namespace {

// The CODATA 2018 adjustment, https://doi.org/10.1103/RevModPhys.93.025010.
// The electronvolt, the elementary charge, the Avogadro constant and the
// Planck constant are exact in the SI, the other values are the recommended
// ones with all their digits.
constexpr double kElectronvolt = 1.602176634e-19;     // J
constexpr double kElementaryCharge = 1.602176634e-19; // C
constexpr double kAvogadro = 6.02214076e23;
constexpr double kPlanck = 6.62607015e-34;         // J s
constexpr double kBohr = 5.29177210903e-11;        // m
constexpr double kHartree = 4.3597447222071e-18;   // J
constexpr double kRydberg = 2.1798723611035e-18;   // J
constexpr double kDalton = 1.66053906660e-27;      // kg
constexpr double kElectronMass = 9.1093837015e-31; // kg
// The client-only build compiles the tests as C++17, without <numbers>.
constexpr double kPi = 3.14159265358979323846;

// The adjustment prints the hartree with 14 digits in eV and with 14 in J.
// Half a unit in the last place is 1.8e-14 of the first and 1.2e-14 of the
// second; for the rydberg in J it is 2.3e-14. The factors come from the
// numbers in eV, so two published values differ by at most 4.1e-14, and the
// few roundings of a conversion add less than 1e-15.
constexpr double kPublishedDigits = 4.2e-14;

/// One accepted spelling and the unit it stands for, written down from the
/// definition of the unit and not from the table of the library.
struct Spelling {
  std::string_view text;
  LetterCase letter_case;
  double si;
  const char *si_unit;
};

constexpr LetterCase kAny = LetterCase::Any;
constexpr LetterCase kExact = LetterCase::Exact;

constexpr Spelling kSpellings[] = {
    {"angstrom", kAny, 1e-10, "m"},
    {"A", kExact, 1e-10, "m"},
    {"bohr", kAny, kBohr, "m"},
    {"nanometer", kAny, 1e-9, "m"},
    {"nm", kExact, 1e-9, "m"},
    {"micrometer", kAny, 1e-6, "m"},
    {"um", kExact, 1e-6, "m"},
    {"\xc2\xb5m", kExact, 1e-6, "m"}, // UTF-8 micro sign
    {"millimeter", kAny, 1e-3, "m"},
    {"mm", kExact, 1e-3, "m"},
    {"centimeter", kAny, 1e-2, "m"},
    {"cm", kExact, 1e-2, "m"},
    {"meter", kAny, 1.0, "m"},
    {"m", kExact, 1.0, "meter"},
    {"eV", kExact, kElectronvolt, "J"},
    {"ev", kExact, kElectronvolt, "J"},
    {"meV", kExact, 1e-3 * kElectronvolt, "J"},
    {"mev", kExact, 1e-3 * kElectronvolt, "J"},
    {"MeV", kExact, 1e6 * kElectronvolt, "J"},
    {"hartree", kAny, kHartree, "J"},
    {"rydberg", kAny, kRydberg, "J"},
    {"ry", kAny, kRydberg, "J"},
    {"joule", kAny, 1.0, "kg*m^2/s^2"},
    {"j", kAny, 1.0, "kg*m^2/s^2"},
    {"kj", kAny, 1e3, "J"},
    {"kcal", kAny, 4184.0, "J"},
    {"second", kAny, 1.0, "s"},
    {"s", kExact, 1.0, "second"},
    {"millisecond", kAny, 1e-3, "s"},
    {"ms", kExact, 1e-3, "s"},
    {"microsecond", kAny, 1e-6, "s"},
    {"us", kExact, 1e-6, "s"},
    {"\xc2\xb5s", kExact, 1e-6, "s"}, // UTF-8 micro sign
    {"nanosecond", kAny, 1e-9, "s"},
    {"ns", kExact, 1e-9, "s"},
    {"picosecond", kAny, 1e-12, "s"},
    {"ps", kExact, 1e-12, "s"},
    {"femtosecond", kAny, 1e-15, "s"},
    {"fs", kExact, 1e-15, "s"},
    {"dalton", kAny, kDalton, "kg"},
    {"u", kExact, kDalton, "kg"},
    {"electron_mass", kAny, kElectronMass, "kg"},
    {"m_e", kExact, kElectronMass, "kg"},
    {"kilogram", kAny, 1.0, "kg"},
    {"kg", kExact, 1.0, "kilogram"},
    {"gram", kAny, 1e-3, "kg"},
    {"g", kExact, 1e-3, "kg"},
    {"e", kExact, kElementaryCharge, "C"},
    {"coulomb", kAny, 1.0, "C"},
    {"C", kExact, 1.0, "coulomb"},
    {"c", kExact, 1.0, "coulomb"},
    {"mol", kAny, kAvogadro, "1"},
    {"hbar", kAny, kPlanck / (2.0 * kPi), "J*s"},
};

/// Every way to write the ASCII letters of @p text in upper and lower case.
std::vector<std::string> letterCases(std::string_view text) {
  std::vector<std::string> out{""};
  for (const char ch : text) {
    const bool lower = ch >= 'a' && ch <= 'z';
    const bool upper = ch >= 'A' && ch <= 'Z';
    std::vector<std::string> next;
    for (const std::string &head : out) {
      next.push_back(head + ch);
      if (lower)
        next.push_back(head + static_cast<char>(ch - 'a' + 'A'));
      if (upper)
        next.push_back(head + static_cast<char>(ch - 'A' + 'a'));
    }
    out = std::move(next);
  }
  return out;
}

bool hasOwnRow(std::string_view text) {
  return std::any_of(
      std::begin(kSpellings), std::end(kSpellings), [&](const Spelling &row) {
        return row.letter_case == LetterCase::Exact && row.text == text;
      });
}

void checkValue(const std::string &text, const Spelling &row) {
  CAPTURE(text, row.si_unit);
  const double factor = rgpot::units::unit_conversion_factor(text, row.si_unit);
  CHECK_THAT(factor / row.si, WithinRel(1.0, kPublishedDigits));
}

} // namespace

TEST_CASE("every accepted unit spelling has its CODATA 2018 value",
          "[units][table]") {
  for (const Spelling &row : kSpellings) {
    checkValue(std::string(row.text), row);
    if (row.letter_case != LetterCase::Any)
      continue;
    std::string upper(row.text);
    for (char &ch : upper) {
      if (ch >= 'a' && ch <= 'z')
        ch = static_cast<char>(ch - 'a' + 'A');
    }
    checkValue(upper, row);
    checkValue(upper.substr(0, 1) + std::string(row.text.substr(1)), row);
  }
}

TEST_CASE("the unit table holds the spellings of this list and no other",
          "[units][table]") {
  REQUIRE(UNIT_SPELLINGS.size() == std::size(kSpellings));
  for (std::size_t i = 0; i < UNIT_SPELLINGS.size(); ++i) {
    const auto &row = UNIT_SPELLINGS[i];
    CAPTURE(std::string(row.text));
    CHECK(std::count_if(std::begin(kSpellings), std::end(kSpellings),
                        [&](const Spelling &other) {
                          return other.text == row.text &&
                                 other.letter_case == row.letter_case;
                        }) == 1);
    for (std::size_t j = 0; j < i; ++j)
      CHECK(UNIT_SPELLINGS[j].text != row.text);
  }
}

TEST_CASE("another letter case of a unit symbol is refused by name",
          "[units][table]") {
  std::size_t refused = 0;
  for (const Spelling &row : kSpellings) {
    if (row.letter_case != LetterCase::Exact)
      continue;
    for (const std::string &text : letterCases(row.text)) {
      if (hasOwnRow(text))
        continue;
      CAPTURE(text);
      CHECK_THROWS_MATCHES(
          rgpot::units::unit_conversion_factor(text, row.si_unit),
          std::invalid_argument,
          MessageMatches(ContainsSubstring("unknown unit '" + text + "'") &&
                         ContainsSubstring("'" + std::string(row.text) + "'")));
      ++refused;
    }
  }
  CHECK(refused > 0);
}

TEST_CASE("the letter case of an SI prefix decides the unit",
          "[units][table]") {
  using rgpot::units::unit_conversion_factor;
  constexpr double kRoundings = 1e-15;
  CHECK_THAT(unit_conversion_factor("MeV", "eV"), WithinRel(1e6, kRoundings));
  CHECK_THAT(unit_conversion_factor("meV", "eV"), WithinRel(1e-3, kRoundings));
  CHECK_THAT(unit_conversion_factor("MeV", "meV"), WithinRel(1e9, kRoundings));
  CHECK_THROWS_WITH(unit_conversion_factor("MEV", "eV"),
                    "unknown unit 'MEV'; the letter case matters, accepted: "
                    "'meV', 'mev', 'MeV'");
  // A newton metre is an energy and no length.
  CHECK_THROWS_WITH(
      unit_conversion_factor("Nm", "angstrom"),
      "unknown unit 'Nm'; the letter case matters, accepted: 'nm'");
  CHECK_THROWS_WITH(unit_conversion_factor("angstrom", "furlongs"),
                    "unknown unit 'furlongs'");
}

TEST_CASE("a number in a unit expression is read as a whole",
          "[units][number]") {
  using rgpot::units::unit_conversion_factor;
  constexpr double kRoundings = 1e-15;
  CHECK_THAT(unit_conversion_factor("2*eV", "eV"), WithinRel(2.0, kRoundings));
  CHECK_THAT(unit_conversion_factor("-0.5*eV", "eV"),
             WithinRel(-0.5, kRoundings));
  CHECK_THAT(unit_conversion_factor("1E3*meV", "eV"),
             WithinRel(1.0, kRoundings));
  CHECK_THAT(unit_conversion_factor("1e-10*m", "angstrom"),
             WithinRel(1.0, kRoundings));
  CHECK_THAT(unit_conversion_factor("(eV^2)^0.5", "eV"),
             WithinRel(1.0, kRoundings));
  for (const std::string text :
       {"2angstrom", "eV/2angstrom", "nanoseconds", "nan", "inf", "Infinity",
        "0x10*eV", "1e*eV", "1.2.3*eV", "--1*eV", "1e999*eV"}) {
    CAPTURE(text);
    CHECK_THROWS_MATCHES(unit_conversion_factor(text, "eV"),
                         std::invalid_argument,
                         MessageMatches(ContainsSubstring("unknown unit '")));
  }
}

TEST_CASE("the decimal sign of a unit expression is a point in every locale",
          "[units][number]") {
  struct DecimalComma : std::numpunct<char> {
    char do_decimal_point() const override { return ','; }
  };
  struct Restore {
    std::locale before;
    ~Restore() { std::locale::global(before); }
  };
  const Restore restore{std::locale::global(
      std::locale(std::locale::classic(), new DecimalComma))};
  CHECK(rgpot::units::unit_conversion_factor("0.5*eV", "eV") == 0.5);
}

TEST_CASE("whitespace does not join two unit symbols", "[units][number]") {
  using rgpot::units::unit_conversion_factor;
  CHECK(unit_conversion_factor("\teV / angstrom ^ 3\n", "eV/angstrom^3") ==
        1.0);
  for (const std::string text : {"m s", "m eV", "c m", "k J", "2 eV"}) {
    CAPTURE(text);
    CHECK_THROWS_AS(unit_conversion_factor(text, text), std::invalid_argument);
  }
}

TEST_CASE("a conversion factor is finite and not zero", "[units][number]") {
  using rgpot::units::unit_conversion_factor;
  CHECK_THROWS_AS(unit_conversion_factor("0*eV", "eV"), std::invalid_argument);
  CHECK_THROWS_AS(unit_conversion_factor("eV", "0*eV"), std::invalid_argument);
  CHECK_THROWS_AS(unit_conversion_factor("1e-400*eV", "eV"),
                  std::invalid_argument);
  CHECK_THROWS_AS(unit_conversion_factor("1e200*m", "1e-200*m"),
                  std::invalid_argument);
}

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

  SECTION("whitespace and the letter case of a name are ignored") {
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
