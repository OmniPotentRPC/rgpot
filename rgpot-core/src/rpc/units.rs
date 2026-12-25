// MIT License
// Copyright 2023--present rgpot developers

//! The unit strings of `ForceInput`.
//!
//! A request names the unit of its positions and cell in `lengthUnit` and the
//! unit of its answer in `energyUnit`. A potential computes in Angstrom and eV.
//! The spellings, their values and the order of the arithmetic are those of
//! `CppCore/rgpot/units_table.hpp` and `potserv`, so both servers give the same
//! number for the same request.
//!
//! An expression here is a product or quotient of length units, energy units,
//! `mol` and plain numbers. Anything else is refused, so a request never gets
//! an answer in a unit it did not name.

use crate::units::BOHR_TO_ANGSTROM;

const HARTREE_TO_EV: f64 = 27.211_386_245_988;
const ELECTRONVOLT: f64 = 1.602_176_634e-19;
const AVOGADRO: f64 = 6.022_140_76e23;
const HARTREE: f64 = HARTREE_TO_EV * ELECTRONVOLT;

/// A value in SI units and its powers of length and of energy.
#[derive(Clone, Copy)]
struct Value {
    si: f64,
    length: i32,
    energy: i32,
}

const LENGTH: (i32, i32) = (1, 0);
const ENERGY: (i32, i32) = (0, 1);
const NUMBER: (i32, i32) = (0, 0);

/// Symbols whose letter case counts: `MeV` is not `meV`.
fn exact(token: &str) -> Option<(f64, (i32, i32))> {
    Some(match token {
        "A" => (1e-10, LENGTH),
        "nm" => (1e-9, LENGTH),
        "um" | "\u{b5}m" => (1e-6, LENGTH),
        "mm" => (1e-3, LENGTH),
        "cm" => (1e-2, LENGTH),
        "m" => (1.0, LENGTH),
        "eV" | "ev" => (ELECTRONVOLT, ENERGY),
        "meV" | "mev" => (1e-3 * ELECTRONVOLT, ENERGY),
        "MeV" => (1e6 * ELECTRONVOLT, ENERGY),
        _ => return None,
    })
}

/// Names, and symbols that no other letter case turns into another unit.
fn any_case(token: &str) -> Option<(f64, (i32, i32))> {
    Some(match token.to_ascii_lowercase().as_str() {
        "angstrom" => (1e-10, LENGTH),
        "bohr" => (BOHR_TO_ANGSTROM * 1e-10, LENGTH),
        "nanometer" => (1e-9, LENGTH),
        "micrometer" => (1e-6, LENGTH),
        "millimeter" => (1e-3, LENGTH),
        "centimeter" => (1e-2, LENGTH),
        "meter" => (1.0, LENGTH),
        "hartree" => (HARTREE, ENERGY),
        "rydberg" | "ry" => (0.5 * HARTREE, ENERGY),
        "joule" | "j" => (1.0, ENERGY),
        "kj" => (1e3, ENERGY),
        "kcal" => (4184.0, ENERGY),
        "mol" => (AVOGADRO, NUMBER),
        _ => return None,
    })
}

fn number(token: &str) -> Option<(f64, (i32, i32))> {
    if !token
        .bytes()
        .all(|b| b.is_ascii_digit() || b".+-eE".contains(&b))
    {
        return None;
    }
    let value: f64 = token.parse().ok()?;
    value.is_finite().then_some((value, NUMBER))
}

fn value_of(token: &str) -> Result<Value, String> {
    let (si, (length, energy)) = exact(token)
        .or_else(|| any_case(token))
        .or_else(|| number(token))
        .ok_or_else(|| format!("unknown unit '{token}'"))?;
    Ok(Value { si, length, energy })
}

fn parse(expression: &str) -> Result<Value, String> {
    let malformed = || format!("malformed unit expression '{expression}'");
    let spaced = expression.replace('*', " * ").replace('/', " / ");
    let mut tokens = spaced.split_ascii_whitespace();
    let mut total = value_of(tokens.next().ok_or_else(malformed)?)?;
    while let Some(operator) = tokens.next() {
        let sign = match operator {
            "*" => 1,
            "/" => -1,
            _ => return Err(malformed()),
        };
        let next = value_of(tokens.next().ok_or_else(malformed)?)?;
        total.si = if sign > 0 {
            total.si * next.si
        } else {
            total.si / next.si
        };
        total.length += sign * next.length;
        total.energy += sign * next.energy;
    }
    Ok(total)
}

fn factor(from: &str, to: &str) -> Result<f64, String> {
    // `unit_conversion_factor` in units.cc reads an empty unit as no conversion.
    if from.is_empty() || to.is_empty() {
        return Ok(1.0);
    }
    let (a, b) = (parse(from)?, parse(to)?);
    if (a.length, a.energy) != (b.length, b.energy) {
        return Err(format!("dimension mismatch between '{from}' and '{to}'"));
    }
    let ratio = a.si / b.si;
    if !ratio.is_finite() || ratio == 0.0 {
        return Err(format!(
            "no finite conversion factor from '{from}' to '{to}'"
        ));
    }
    Ok(ratio)
}

/// Factors between the units of one request and Angstrom and eV.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct RequestUnits {
    /// Multiplies a caller length to give Angstrom.
    pub length_to_angstrom: f64,
    /// Multiplies an eV value to give the caller's energy.
    pub ev_to_caller: f64,
}

impl RequestUnits {
    /// The units of `fip`, or an error that names the one it cannot convert.
    pub fn read(fip: crate::rpc::schema::force_input::Reader<'_>) -> Result<Self, capnp::Error> {
        let length = fip.get_length_unit()?.to_str()?;
        let energy = fip.get_energy_unit()?.to_str()?;
        Self::new(length, energy).map_err(capnp::Error::failed)
    }

    fn new(length: &str, energy: &str) -> Result<Self, String> {
        Ok(Self {
            length_to_angstrom: factor(length, "angstrom")?,
            ev_to_caller: factor("eV", energy)?,
        })
    }

    /// Multiplies eV/Angstrom to give the caller's force. A Hessian-vector
    /// product whose direction was converted to Angstrom takes the same factor.
    pub fn force_to_caller(self) -> f64 {
        self.ev_to_caller * self.length_to_angstrom
    }

    /// Multiplies eV/Angstrom^3 to give the caller's stress.
    pub fn stress_to_caller(self) -> f64 {
        let l = self.length_to_angstrom;
        self.ev_to_caller * l * l * l
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn default_units_convert_by_exactly_one() {
        let units = RequestUnits::new("angstrom", "eV").unwrap();
        assert_eq!(units.length_to_angstrom, 1.0);
        assert_eq!(units.ev_to_caller, 1.0);
        assert_eq!(units.force_to_caller(), 1.0);
        assert_eq!(units.stress_to_caller(), 1.0);
    }

    #[test]
    fn known_factors() {
        let close = |a: f64, b: f64| assert!((a / b - 1.0).abs() < 1e-15, "{a} {b}");
        close(factor("Bohr", "angstrom").unwrap(), 0.529_177_210_903);
        close(factor("nm", "A").unwrap(), 10.0);
        close(factor("0.5 * nm", "A").unwrap(), 5.0);
        close(factor("eV", "hartree").unwrap(), 1.0 / HARTREE_TO_EV);
        // 1 eV per particle is 96.48533212... kJ/mol and 23.0605478... kcal/mol.
        close(factor("eV", "kJ/mol").unwrap(), 96.485_332_123_310_01);
        close(factor("eV", "kcal / mol").unwrap(), 23.060_547_830_619_026);
        close(factor("eV", "meV").unwrap(), 1e3);
        close(factor("eV", "MeV").unwrap(), 1e-6);
    }

    #[test]
    fn anything_else_is_refused() {
        for (length, energy) in [
            ("furlong", "eV"),
            ("eV", "eV"),
            ("angstrom", "bohr"),
            ("angstrom", "eV/angstrom"),
            ("angstrom", "EV"),
            ("angstrom", "kJ/"),
            ("angstrom", "kJ mol"),
            ("angstrom", "eV^1"),
            ("0*angstrom", "eV"),
            (" ", "eV"),
        ] {
            assert!(
                RequestUnits::new(length, energy).is_err(),
                "{length:?} {energy:?}"
            );
        }
    }
}
