// MIT License
// Copyright 2023--present rgpot developers

//! Zhou, Johnson and Wadley copper, Phys. Rev. B 69, 144113 (2004).
//!
//! The pair and density functions are the analytic forms of that paper,
//! multiplied by a quintic switch between 5.0 and 5.5 Angstrom so the force
//! is zero at the cutoff. [`EamTable::zhou_cu`] samples them, and the
//! embedding function, into a one-element setfl table: 128001 embedding
//! values at a density step of 5e-4 up to 64, and 11001 pair and density
//! values at a radial step of 5e-4 up to the 5.5 Angstrom cutoff. The table
//! goes through the same text reader as a file, so a host that writes the
//! same samples to disk and opens them gets the same potential.

use std::fmt::Write as _;

use super::{EamTable, EamTableError, EamTableFormat};

const RE: f64 = 2.556162;
const FE_DENS: f64 = 1.554485;
const RHO_E: f64 = 21.175871;
const RHO_S: f64 = 21.175395;
const ALPHA: f64 = 8.127620;
const BETA: f64 = 4.334731;
const A_PAIR: f64 = 0.396620;
const B_PAIR: f64 = 0.548085;
const KAPPA: f64 = 0.308782;
const LAMBDA: f64 = 0.756515;
const FN0: f64 = -2.170269;
const FN1: f64 = -0.263788;
const FN2: f64 = 1.088878;
const FN3: f64 = -0.817603;
const F0: f64 = -2.19;
const F1: f64 = 0.0;
const F2: f64 = 0.561830;
const F3: f64 = -2.100595;
const ETA: f64 = 0.310490;
const FE_EMB: f64 = -2.186568;
/// Start of the quintic switch, Angstrom.
const R_IN: f64 = 5.0;
/// Cutoff of the table, Angstrom.
const R_OUT: f64 = 5.5;
/// Copper mass written on the element line, unified atomic mass units.
const COPPER_MASS_U: f64 = 63.546;
/// Radial step of the table, Angstrom.
const DR: f64 = 5.0e-4;
/// Density step of the table.
const DRHO: f64 = 5.0e-4;
/// Largest tabulated density.
const RHOMAX: f64 = 64.0;

/// Switched pair energy `phi(r)` in eV and density `rho(r)`.
///
/// Both are zero at and below 0.2 Angstrom and at and beyond the cutoff.
pub fn zhou_cu_pair(r: f64) -> (f64, f64) {
    // NaN is not greater than 0.2, so it takes the zero branch with the cutoff.
    if r.partial_cmp(&0.2) != Some(std::cmp::Ordering::Greater) || r >= R_OUT {
        return (0.0, 0.0);
    }
    let (phi, density) = raw_pair(r);
    if r <= R_IN {
        return (phi, density);
    }
    let x = (r - R_IN) / (R_OUT - R_IN);
    let s = 1.0 - 10.0 * x.powi(3) + 15.0 * x.powi(4) - 6.0 * x.powi(5);
    (phi * s, density * s)
}

fn raw_pair(r: f64) -> (f64, f64) {
    let x = r / RE;
    let exp_a = (-ALPHA * (x - 1.0)).exp();
    let exp_b = (-BETA * (x - 1.0)).exp();
    let d_kappa = 1.0 + (x - KAPPA).powi(20);
    let d_lambda = 1.0 + (x - LAMBDA).powi(20);
    let phi = A_PAIR * exp_a / d_kappa - B_PAIR * exp_b / d_lambda;
    let density = FE_DENS * exp_b / d_lambda;
    (phi, density)
}

/// Embedding energy `F(rho)` in eV, the three branches of the paper.
pub fn zhou_cu_embedding(rho: f64) -> f64 {
    let rho_n = 0.85 * RHO_E;
    let rho_0 = 1.15 * RHO_E;
    if rho < rho_n {
        let x = if rho_n > 0.0 { rho / rho_n - 1.0 } else { -1.0 };
        FN0 + FN1 * x + FN2 * x * x + FN3 * x * x * x
    } else if rho < rho_0 {
        let y = rho / RHO_E - 1.0;
        F0 + F1 * y + F2 * y * y + F3 * y * y * y
    } else {
        let z = (rho / RHO_S).max(1.0e-30);
        let ln = z.ln();
        FE_EMB * (1.0 - ETA * ln) * z.powf(ETA)
    }
}

/// The setfl text of the sampled copper table.
pub fn zhou_cu_setfl() -> String {
    let nr = (R_OUT / DR).round() as usize + 1;
    let nrho = (RHOMAX / DRHO).round() as usize + 1;
    let mut table = String::with_capacity((nrho + 2 * nr) * 24);
    table.push_str("Zhou, Johnson and Wadley copper\n");
    table.push_str("Tabulated for the canonical rgpot EAM evaluator\n");
    table.push_str("Analytic parameterization sampled without fitted coefficients\n");
    table.push_str("1 Cu\n");
    // Writing to a String cannot fail.
    let _ = writeln!(table, "{nrho} {DRHO:.16e} {nr} {DR:.16e} {R_OUT:.16e}");
    let _ = writeln!(table, "29 {COPPER_MASS_U} 3.615 fcc");
    for index in 0..nrho {
        let _ = writeln!(table, "{:.17e}", zhou_cu_embedding(index as f64 * DRHO));
    }
    for index in 0..nr {
        let _ = writeln!(table, "{:.17e}", zhou_cu_pair(index as f64 * DR).1);
    }
    for index in 0..nr {
        let radius = index as f64 * DR;
        let _ = writeln!(table, "{:.17e}", radius * zhou_cu_pair(radius).0);
    }
    table
}

impl EamTable {
    /// Zhou-Johnson-Wadley copper sampled into a setfl table.
    ///
    /// See [`zhou_cu_setfl`] for the samples. The element is atomic
    /// number 29.
    pub fn zhou_cu() -> Result<Self, EamTableError> {
        Self::from_text(&zhou_cu_setfl(), EamTableFormat::Setfl)
    }
}
