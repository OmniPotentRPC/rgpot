#pragma once
// MIT License
// Copyright 2023--present rgpot developers

/**
 * @brief Physical constants, unit conversion factors, and runtime unit parser.
 *
 * Compile-time constants use CODATA 2018 recommended values.
 * rgpot's native unit system: energy = eV, length = Angstrom, force =
 * eV/Angstrom.
 *
 * The runtime expression parser (unit_conversion_factor) is derived from
 * metatomic-torch (https://github.com/metatensor/metatomic), specifically
 * PR #173 by Rohit Goswami. Original code: BSD-3-Clause licensed, copyright
 * metatensor developers. The parser uses the Shunting-Yard algorithm for
 * compound unit expressions like "kJ/mol/A^2" or "(eV*u)^(1/2)" with
 * SI-based dimensional analysis.
 */

#include <string>

namespace rgpot::units {

// ---- Compile-time constants (CODATA 2018) ----

// Length
inline constexpr double BOHR_TO_ANGSTROM = 0.529177210903;
inline constexpr double ANGSTROM_TO_BOHR = 1.0 / BOHR_TO_ANGSTROM;

// Energy
inline constexpr double HARTREE_TO_EV = 27.211386245988;
inline constexpr double EV_TO_HARTREE = 1.0 / HARTREE_TO_EV;

// Force / gradient conversion (Hartree/Bohr <-> eV/Angstrom)
inline constexpr double HARTREE_BOHR_TO_EV_ANGSTROM =
    HARTREE_TO_EV / BOHR_TO_ANGSTROM;
// Fused: negate gradient and convert to forces in eV/Angstrom
inline constexpr double NEG_GRAD_TO_FORCE = -HARTREE_BOHR_TO_EV_ANGSTROM;
// Stress: Hartree/Bohr^3 to eV/Angstrom^3. Matches a ForceInput that
// asks for eV and Angstrom (energy factor over length scale cubed).
inline constexpr double HARTREE_PER_BOHR3_TO_EV_PER_ANGSTROM3 =
    HARTREE_TO_EV / (BOHR_TO_ANGSTROM * BOHR_TO_ANGSTROM * BOHR_TO_ANGSTROM);

// Temperature / Boltzmann
inline constexpr double KB_HARTREE = 3.1668115634556e-6; // k_B in Hartree/K
// k_B in eV/K, exact in the SI
inline constexpr double KB_EV = 1.380649e-23 / 1.602176634e-19;

// ---- Runtime unit expression parser ----

/// Get the multiplicative conversion factor from @p from_unit to @p to_unit.
///
/// Both arguments are parsed as compound unit expressions. Operators:
/// `*` (multiply), `/` (divide), `^` (power), `()` (grouping).
/// A factor or an exponent is a decimal number, as in `1e-10*m`. Whitespace
/// around an operator is ignored; it does not join or multiply two units.
///
/// Examples:
/// - `unit_conversion_factor("angstrom", "bohr")` -- length
/// - `unit_conversion_factor("eV/A", "hartree/bohr")` -- force
/// - `unit_conversion_factor("kJ/mol", "eV")` -- energy per particle
/// - `unit_conversion_factor("(eV*u)^(1/2)", "u*A/fs")` -- momentum
///
/// Accepted spellings, and no other. A symbol is read exactly as it is
/// written here, because its letter case tells one SI prefix or unit from
/// another: `meV` is 1e-3 eV, `MeV` is 1e6 eV, and `MEV` is refused.
/// - Length: A, nm, um, mm, cm, m
/// - Energy: eV, ev, meV, mev, MeV
/// - Time: s, ms, us, ns, ps, fs
/// - Mass: u, m_e, kg, g
/// - Charge: e, C, c (coulomb)
///
/// um and us also with the micro sign. In any letter case:
/// - Length: angstrom, bohr, nanometer, micrometer, millimeter, centimeter,
///   meter
/// - Energy: hartree, rydberg, Ry, joule, J, kJ, kcal
/// - Time: second, millisecond, microsecond, nanosecond, picosecond,
///   femtosecond
/// - Mass: dalton, electron_mass, kilogram, gram
/// - Charge: coulomb
/// - Dimensionless: mol
/// - Derived: hbar
///
/// Throws std::invalid_argument on dimension mismatch, on an unknown unit and
/// when the factor would be zero or not finite.
///
/// @note Derived from metatomic-torch (metatensor/metatomic PR #173).
double unit_conversion_factor(const std::string &from_unit,
                              const std::string &to_unit);

/// Check that @p unit is a valid expression with dimensions matching @p
/// quantity. Known quantities: "length", "energy", "force", "pressure",
/// "momentum", "mass", "velocity", "charge".
///
/// Throws std::invalid_argument on mismatch or parse error.
void validate_unit(const std::string &quantity, const std::string &unit);

} // namespace rgpot::units
