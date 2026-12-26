// MIT License
// Copyright 2023--present rgpot developers

//! Tabulated embedded atom method (EAM) potentials read from DYNAMO tables.
//!
//! This is the evaluation of `CppCore/rgpot/EAMTable/EAMTablePot.cc` for a
//! host that links `rgpot-core` and nothing else: `rgpot-core` never links
//! the C++ kernels, so the table reader, the cubic tables and the pair sums
//! follow that file step by step, and both are checked against the same
//! LAMMPS runs in `CppCore/tests/data/eam_table`.
//!
//! The three layouts are those of the `pair_eam` page of LAMMPS:
//! [`EamTableFormat::Funcfl`] is `pair_style eam` (one element),
//! [`EamTableFormat::Setfl`] is `eam/alloy` and
//! [`EamTableFormat::FinnisSinclair`] is `eam/fs`. The energy is
//!
//! ```text
//! E = sum_i F_a(rho_i) + sum_{i<j} phi_ab(r_ij)
//! rho_i = sum_{j != i} rho_ab(r_ij)
//! ```
//!
//! with `a` the element of atom `i` and `b` that of atom `j`. Lengths are in
//! Angstrom and energies in eV, the units of the LAMMPS `metal` files.
//! Forces are minus the gradient of the energy. An atom picks its element by
//! atomic number, matched against the first field of each element line of the
//! file.
//!
//! The tables go through the steps of `PairEAM` in LAMMPS: a funcfl array is
//! resampled by four-point Lagrange interpolation onto one point fewer than
//! the file lists, the pair term of a funcfl file is `27.2 * 0.529 * Z(r)^2`,
//! each array becomes the seven-coefficient cubic of `PairEAM::interpolate`,
//! and the embedding energy is extended linearly above `rhomax`.
//!
//! A pair counts when `r` is below the cutoff of the file. A periodic
//! evaluation sums every image of every atom inside that cutoff, including
//! an atom and a lattice image of itself. The search is a linked-cell list.
//! An optional skin keeps the list until an atom moves by more than half
//! the skin, or the cell or the elements change.
//!
//! [`EamTable::zhou_cu`] is the Zhou, Johnson and Wadley copper potential,
//! sampled from its analytic forms into a setfl table; see [`zhou`].
//!
//! Failures are [`EamTableError`]. Through the C ABI,
//! `rgpot_potential_new_eam_table` returns NULL with the message in
//! `rgpot_last_error`, and an evaluation that fails returns a status.

use std::ffi::c_void;
use std::fmt;
use std::fs;
use std::os::raw::c_int;
use std::path::Path;
use std::sync::{Mutex, MutexGuard, PoisonError, TryLockError};

use crate::potential::PotentialImpl;
use crate::status::rgpot_status_t;
use crate::stress::StressAccumulator;
use crate::tensor::create_owned_f64_tensor;
#[cfg(test)]
use std::collections::HashMap;
#[cfg(test)]
use std::sync::{Mutex, OnceLock};

pub mod zhou;
pub use zhou::{zhou_cu_embedding, zhou_cu_pair, zhou_cu_setfl};

/// Format code of the C ABI: choose from the suffix of the file name.
/// `.eam.alloy` and `.setfl` are setfl, `.eam.fs` is Finnis-Sinclair and
/// `.eam` is funcfl.
pub const RGPOT_EAM_TABLE_AUTO: c_int = 0;
/// Format code of the C ABI: funcfl, `pair_style eam`, one element.
pub const RGPOT_EAM_TABLE_FUNCFL: c_int = 1;
/// Format code of the C ABI: setfl, `pair_style eam/alloy`.
pub const RGPOT_EAM_TABLE_SETFL: c_int = 2;
/// Format code of the C ABI: Finnis-Sinclair, `pair_style eam/fs`.
pub const RGPOT_EAM_TABLE_FINNIS_SINCLAIR: c_int = 3;

/// Hartree in eV times Bohr in Angstrom, as `pair_eam.cpp` writes it.
const HARTREE_BOHR: f64 = 27.2 * 0.529;

/// Coefficients of one cubic of an interpolation table.
const COEFFICIENTS: usize = 7;

/// Square of 1e-10 Angstrom. An atom and the lattice image of another on its
/// point differ by the rounding of the coordinates, and not by zero, so two
/// atoms this close are on one point.
const SAME_POINT2: f64 = 1.0e-20;

/// Square of 1e-20 Angstrom, far below the rounding of a coordinate. A
/// smaller separation that is not zero was given as such, next to the
/// origin, and has a direction.
const GIVEN_APART2: f64 = 1.0e-40;

/// Relative margin on the reach of the pair search. The search measures
/// folded coordinates and the evaluation the positions as given, so rounding
/// can put one pair on different sides of the cutoff. The margin keeps such a
/// pair in the rows, and the evaluation decides.
const REACH_MARGIN: f64 = 1.0e-8;

/// File layout of a table.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum EamTableFormat {
    /// Choose from the suffix of the file name; see [`RGPOT_EAM_TABLE_AUTO`].
    Auto,
    /// `pair_style eam`: one element with F(rho), Z(r) and rho(r).
    Funcfl,
    /// `pair_style eam/alloy`: F_a(rho), rho_b(r) and r phi_ab(r).
    Setfl,
    /// `pair_style eam/fs`: F_a(rho), rho_ab(r) and r phi_ab(r).
    FinnisSinclair,
}

impl EamTableFormat {
    /// The format of a C ABI format code (`RGPOT_EAM_TABLE_*`).
    pub fn from_code(code: c_int) -> Result<Self, EamTableError> {
        match code {
            RGPOT_EAM_TABLE_AUTO => Ok(Self::Auto),
            RGPOT_EAM_TABLE_FUNCFL => Ok(Self::Funcfl),
            RGPOT_EAM_TABLE_SETFL => Ok(Self::Setfl),
            RGPOT_EAM_TABLE_FINNIS_SINCLAIR => Ok(Self::FinnisSinclair),
            other => Err(EamTableError::Invalid(format!(
                "format code {other} is not one of RGPOT_EAM_TABLE_AUTO, _FUNCFL, _SETFL or _FINNIS_SINCLAIR"
            ))),
        }
    }

    fn layout(self, path: &Path) -> Result<Layout, EamTableError> {
        match self {
            Self::Funcfl => Ok(Layout::Funcfl),
            Self::Setfl => Ok(Layout::Setfl),
            Self::FinnisSinclair => Ok(Layout::FinnisSinclair),
            Self::Auto => {
                let name = path.to_string_lossy().to_ascii_lowercase();
                if name.ends_with(".eam.alloy") || name.ends_with(".setfl") {
                    Ok(Layout::Setfl)
                } else if name.ends_with(".eam.fs") {
                    Ok(Layout::FinnisSinclair)
                } else if name.ends_with(".eam") {
                    Ok(Layout::Funcfl)
                } else {
                    Err(EamTableError::Invalid(format!(
                        "cannot tell the table format of {} from its suffix; give funcfl, setfl or Finnis-Sinclair",
                        path.display()
                    )))
                }
            }
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Layout {
    Funcfl,
    Setfl,
    FinnisSinclair,
}

/// Why a table or an evaluation was refused.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum EamTableError {
    /// An argument is not usable: a NULL or empty path, a format code that
    /// is none of the constants, a format that cannot be chosen.
    Invalid(String),
    /// The table file could not be read.
    Open {
        /// The path that was opened.
        path: String,
        /// The reason the operating system gave.
        reason: String,
    },
    /// The table file is not a table of the format asked for.
    Malformed(String),
    /// The geometry cannot be evaluated: a wrong array length, a
    /// non-finite coordinate, an atomic number the table lacks, or a cell
    /// that has no volume.
    Geometry(String),
    /// The evaluation gave a non-finite energy or force.
    NonFinite,
}

impl EamTableError {
    /// The status the C ABI returns for this failure.
    pub fn status(&self) -> rgpot_status_t {
        match self {
            Self::NonFinite => rgpot_status_t::RGPOT_INTERNAL_ERROR,
            _ => rgpot_status_t::RGPOT_INVALID_PARAMETER,
        }
    }
}

impl fmt::Display for EamTableError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Invalid(why) => write!(f, "EAM table: {why}"),
            Self::Open { path, reason } => write!(f, "EAM table: cannot open {path}: {reason}"),
            Self::Malformed(why) => write!(f, "EAM table: {why}"),
            Self::Geometry(why) => write!(f, "EAM table: {why}"),
            Self::NonFinite => write!(f, "EAM table: the evaluation gave a non-finite value"),
        }
    }
}

impl std::error::Error for EamTableError {}

fn malformed<T>(why: impl Into<String>) -> Result<T, EamTableError> {
    Err(EamTableError::Malformed(why.into()))
}

fn geometry<T>(why: impl Into<String>) -> Result<T, EamTableError> {
    Err(EamTableError::Geometry(why.into()))
}

/// Tabulated functions after the LAMMPS `file2array` step. Entry `m` of an
/// array sits at `m * dr` or `m * drho`.
#[derive(Debug, Clone)]
pub struct EamTable {
    nrho: usize,
    drho: f64,
    nr: usize,
    dr: f64,
    cutoff: f64,
    rhomax: f64,
    /// Atomic number of each element.
    z: Vec<i32>,
    /// F_a, one per element.
    frho: Vec<Vec<f64>>,
    /// rho_ab at index `b * n + a`, the density element b puts at an a site.
    rhor: Vec<Vec<f64>>,
    /// r phi_ab at index `a (a + 1) / 2 + b` for `a >= b`.
    z2r: Vec<Vec<f64>>,
}

impl EamTable {
    /// Read the table file at `path`.
    pub fn open(path: &Path, format: EamTableFormat) -> Result<Self, EamTableError> {
        let layout = format.layout(path)?;
        let text = fs::read_to_string(path).map_err(|why| EamTableError::Open {
            path: path.display().to_string(),
            reason: why.to_string(),
        })?;
        Self::parse(&text, layout)
    }

    /// Read a table from text in the given layout. [`EamTableFormat::Auto`]
    /// has no file name to read, so it is refused.
    pub fn from_text(text: &str, format: EamTableFormat) -> Result<Self, EamTableError> {
        match format {
            EamTableFormat::Auto => Err(EamTableError::Invalid(
                "a table read from text needs funcfl, setfl or Finnis-Sinclair".into(),
            )),
            EamTableFormat::Funcfl => Self::parse(text, Layout::Funcfl),
            EamTableFormat::Setfl => Self::parse(text, Layout::Setfl),
            EamTableFormat::FinnisSinclair => Self::parse(text, Layout::FinnisSinclair),
        }
    }

    /// Radial cutoff of the table, in Angstrom.
    pub fn cutoff(&self) -> f64 {
        self.cutoff
    }

    /// Atomic number of each element of the table, in file order.
    pub fn atomic_numbers(&self) -> &[i32] {
        &self.z
    }

    /// The grid and the arrays laid end to end, in the order of the C++
    /// `EAMTable`. A funcfl table keeps its `rhomax`, which sits one
    /// spacing past its last point and so has no place in a setfl or
    /// Finnis-Sinclair file.
    pub(crate) fn flat(&self) -> FlatEamTable {
        FlatEamTable {
            nrho: self.nrho,
            drho: self.drho,
            nr: self.nr,
            dr: self.dr,
            cutoff: self.cutoff,
            rhomax: self.rhomax,
            z: self.z.clone(),
            frho: self.frho.concat(),
            rhor: self.rhor.concat(),
            z2r: self.z2r.concat(),
        }
    }

    fn parse(text: &str, layout: Layout) -> Result<Self, EamTableError> {
        let mut input = Scanner::new(text);
        if layout == Layout::Funcfl {
            input.skip_line();
            let z = input.element_line()?;
            let grid = input.grid_line()?;
            let f = input.block(grid.nrho)?;
            let zr = input.block(grid.nr)?;
            let rho = input.block(grid.nr)?;
            let rhomax = (grid.nrho - 1) as f64 * grid.drho;
            let nrho = (rhomax / grid.drho).round() as usize;
            let nr = ((grid.nr - 1) as f64 * grid.dr / grid.dr).round() as usize;
            let mut z2 = resample(&zr, grid.dr, nr, grid.dr);
            for v in &mut z2 {
                *v = HARTREE_BOHR * *v * *v;
            }
            return Ok(Self {
                nrho,
                drho: grid.drho,
                nr,
                dr: grid.dr,
                cutoff: grid.cutoff,
                rhomax,
                z: vec![z],
                frho: vec![resample(&f, grid.drho, nrho, grid.drho)],
                rhor: vec![resample(&rho, grid.dr, nr, grid.dr)],
                z2r: vec![z2],
            });
        }

        for _ in 0..3 {
            input.skip_line();
        }
        let nel: i64 = input.number("the element count")?;
        input.skip_line();
        if nel < 1 {
            return malformed("unreadable element count");
        }
        let nel = nel as usize;
        let grid = input.grid_line()?;
        let per_element = if layout == Layout::FinnisSinclair {
            nel
        } else {
            1
        };
        let mut z = Vec::new();
        let mut frho = Vec::new();
        let mut dens = Vec::new();
        for _ in 0..nel {
            z.push(input.element_line()?);
            frho.push(input.block(grid.nrho)?);
            for _ in 0..per_element {
                dens.push(input.block(grid.nr)?);
            }
        }
        let mut z2r = Vec::new();
        for a in 0..nel {
            for _ in 0..=a {
                z2r.push(input.block(grid.nr)?);
            }
        }
        let mut rhor = Vec::new();
        for b in 0..nel {
            for a in 0..nel {
                rhor.push(dens[b * per_element + a % per_element].clone());
            }
        }
        Ok(Self {
            nrho: grid.nrho,
            drho: grid.drho,
            nr: grid.nr,
            dr: grid.dr,
            cutoff: grid.cutoff,
            rhomax: (grid.nrho - 1) as f64 * grid.drho,
            z,
            frho,
            rhor,
            z2r,
        })
    }
}

/// [`EamTable::flat`].
pub(crate) struct FlatEamTable {
    pub(crate) nrho: usize,
    pub(crate) drho: f64,
    pub(crate) nr: usize,
    pub(crate) dr: f64,
    pub(crate) cutoff: f64,
    pub(crate) rhomax: f64,
    pub(crate) z: Vec<i32>,
    pub(crate) frho: Vec<f64>,
    pub(crate) rhor: Vec<f64>,
    pub(crate) z2r: Vec<f64>,
}

struct Grid {
    nrho: usize,
    drho: f64,
    nr: usize,
    dr: f64,
    cutoff: f64,
}

/// Whitespace separated reader that also knows lines, as the stream the
/// LAMMPS reader gives `>>` and `getline`.
struct Scanner<'a> {
    rest: &'a str,
}

impl<'a> Scanner<'a> {
    fn new(text: &'a str) -> Self {
        Self { rest: text }
    }

    /// Drop the rest of the current line, newline included.
    fn skip_line(&mut self) {
        match self.rest.find('\n') {
            Some(at) => self.rest = &self.rest[at + 1..],
            None => self.rest = "",
        }
    }

    fn token(&mut self) -> Option<&'a str> {
        let text = self.rest.trim_start();
        if text.is_empty() {
            self.rest = text;
            return None;
        }
        let (token, rest) = match text.find(char::is_whitespace) {
            Some(end) => text.split_at(end),
            None => (text, ""),
        };
        self.rest = rest;
        Some(token)
    }

    fn number<T: std::str::FromStr>(&mut self, what: &str) -> Result<T, EamTableError> {
        match self.token().map(str::parse::<T>) {
            Some(Ok(value)) => Ok(value),
            _ => malformed(format!("unreadable {what}")),
        }
    }

    /// `z mass ...` and the rest of the line. Gives the atomic number.
    fn element_line(&mut self) -> Result<i32, EamTableError> {
        let z: i32 = self.number("element line")?;
        let _mass: f64 = self.number("element line")?;
        self.skip_line();
        Ok(z)
    }

    /// `nrho drho nr dr cutoff` and the rest of the line.
    fn grid_line(&mut self) -> Result<Grid, EamTableError> {
        let nrho: i64 = self.number("grid line")?;
        let drho: f64 = self.number("grid line")?;
        let nr: i64 = self.number("grid line")?;
        let dr: f64 = self.number("grid line")?;
        let cutoff: f64 = self.number("grid line")?;
        self.skip_line();
        let positive = |v: f64| v > 0.0 && v.is_finite();
        if nrho < 5 || nr < 5 || !positive(drho) || !positive(dr) || !positive(cutoff) {
            return malformed("unreadable grid line");
        }
        Ok(Grid {
            nrho: nrho as usize,
            drho,
            nr: nr as usize,
            dr,
            cutoff,
        })
    }

    /// `n` numbers. The vector grows as numbers arrive, so a count the file
    /// does not back costs nothing.
    fn block(&mut self, n: usize) -> Result<Vec<f64>, EamTableError> {
        let mut values = Vec::new();
        for _ in 0..n {
            let v: f64 = match self.token().map(str::parse::<f64>) {
                Some(Ok(v)) if v.is_finite() => v,
                _ => return malformed("short or unreadable array"),
            };
            values.push(v);
        }
        Ok(values)
    }
}

/// Four-point Lagrange resampling of `f` (spacing `fd`) onto `n` points of
/// spacing `d`, the funcfl step of `PairEAM::file2array`.
fn resample(f: &[f64], fd: f64, n: usize, d: f64) -> Vec<f64> {
    let sixth = 1.0 / 6.0;
    let nf = f.len() as i64;
    let mut out = Vec::with_capacity(n);
    for m in 1..=n {
        let p = (m - 1) as f64 * d / fd + 1.0;
        let k = (p as i64).min(nf - 2).max(2);
        let p = (p - k as f64).min(2.0);
        let c1 = -sixth * p * (p - 1.0) * (p - 2.0);
        let c2 = 0.5 * (p * p - 1.0) * (p - 2.0);
        let c3 = -0.5 * p * (p + 1.0) * (p - 2.0);
        let c4 = sixth * p * (p * p - 1.0);
        let k = k as usize;
        out.push(c1 * f[k - 2] + c2 * f[k - 1] + c3 * f[k] + c4 * f[k + 1]);
    }
    out
}

/// `PairEAM::interpolate`. Knot `m` holds the cubic on `[m, m + 1]` in the
/// local coordinate `p`: `c[3..=6]` for the value and `c[0..=2]` for its
/// derivative in `x`.
fn spline(f: &[f64], delta: f64) -> Vec<f64> {
    let n = f.len();
    let mut s = vec![0.0; COEFFICIENTS * n];
    let at = |m: usize, k: usize| COEFFICIENTS * (m - 1) + k;
    for m in 1..=n {
        s[at(m, 6)] = f[m - 1];
    }
    s[at(1, 5)] = s[at(2, 6)] - s[at(1, 6)];
    s[at(2, 5)] = 0.5 * (s[at(3, 6)] - s[at(1, 6)]);
    s[at(n - 1, 5)] = 0.5 * (s[at(n, 6)] - s[at(n - 2, 6)]);
    s[at(n, 5)] = s[at(n, 6)] - s[at(n - 1, 6)];
    for m in 3..n - 1 {
        s[at(m, 5)] = ((s[at(m - 2, 6)] - s[at(m + 2, 6)])
            + 8.0 * (s[at(m + 1, 6)] - s[at(m - 1, 6)]))
            / 12.0;
    }
    for m in 1..n {
        s[at(m, 4)] = 3.0 * (s[at(m + 1, 6)] - s[at(m, 6)]) - 2.0 * s[at(m, 5)] - s[at(m + 1, 5)];
        s[at(m, 3)] = s[at(m, 5)] + s[at(m + 1, 5)] - 2.0 * (s[at(m + 1, 6)] - s[at(m, 6)]);
    }
    s[at(n, 4)] = 0.0;
    s[at(n, 3)] = 0.0;
    for m in 1..=n {
        s[at(m, 2)] = s[at(m, 5)] / delta;
        s[at(m, 1)] = 2.0 * s[at(m, 4)] / delta;
        s[at(m, 0)] = 3.0 * s[at(m, 3)] / delta;
    }
    s
}

/// Where `x` falls in a table of `n` knots `1 / rdx` apart: the offset of the
/// coefficients of its cubic and the local coordinate in it.
#[derive(Clone, Copy)]
struct Place {
    offset: usize,
    p: f64,
}

fn place(x: f64, rdx: f64, n: usize) -> Place {
    let q = x * rdx + 1.0;
    let m = (q as i64).min(n as i64 - 1).max(1);
    Place {
        offset: COEFFICIENTS * (m as usize - 1),
        p: (q - m as f64).min(1.0),
    }
}

/// The cubic of a table at a [`Place`].
struct Knot<'a> {
    c: &'a [f64],
    p: f64,
}

impl<'a> Knot<'a> {
    fn new(table: &'a [f64], at: Place) -> Self {
        Self {
            c: &table[at.offset..at.offset + COEFFICIENTS],
            p: at.p,
        }
    }

    fn value(&self) -> f64 {
        let c = self.c;
        ((c[3] * self.p + c[4]) * self.p + c[5]) * self.p + c[6]
    }

    fn slope(&self) -> f64 {
        let c = self.c;
        (c[0] * self.p + c[1]) * self.p + c[2]
    }
}

/// A table with its cubics, and the evaluation of a geometry.
///
/// The spline tables are fixed. The pair list is scratch behind a lock. A
/// call that finds another thread at the list searches for itself, so threads
/// can share one instance. A clone starts with an empty list.
pub struct EamTablePotential {
    table: EamTable,
    frho: Vec<Vec<f64>>,
    rhor: Vec<Vec<f64>>,
    z2r: Vec<Vec<f64>>,
    periodic: bool,
    /// Extra reach of a kept pair list. Zero rebuilds after any move.
    skin: f64,
    list: Mutex<ImageList>,
}

impl Clone for EamTablePotential {
    fn clone(&self) -> Self {
        Self {
            table: self.table.clone(),
            frho: self.frho.clone(),
            rhor: self.rhor.clone(),
            z2r: self.z2r.clone(),
            periodic: self.periodic,
            skin: self.skin,
            list: Mutex::new(ImageList::default()),
        }
    }
}

impl fmt::Debug for EamTablePotential {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let list = self.list();
        f.debug_struct("EamTablePotential")
            .field("periodic", &self.periodic)
            .field("skin", &self.skin)
            .field("list_builds", &list.builds)
            .field("list_ready", &list.ready)
            .finish_non_exhaustive()
    }
}

/// Energy in eV and forces in eV/Angstrom of one geometry.
#[derive(Debug, Clone, PartialEq)]
pub struct EamEvaluation {
    /// Potential energy.
    pub energy: f64,
    /// Minus the gradient of the energy, `3 * n_atoms` values.
    pub forces: Vec<f64>,
}

struct Pair {
    i: usize,
    j: usize,
    d: [f64; 3],
    r: f64,
}

impl EamTablePotential {
    /// Read the table at `path` and build the potential. With `periodic`
    /// set, an evaluation sums every image inside the cutoff and needs a
    /// cell; otherwise the cell is ignored.
    pub fn open(
        path: &Path,
        format: EamTableFormat,
        periodic: bool,
    ) -> Result<Self, EamTableError> {
        Self::new(EamTable::open(path, format)?, periodic)
    }

    /// Build the potential of a table already read.
    pub fn new(table: EamTable, periodic: bool) -> Result<Self, EamTableError> {
        let n = table.z.len();
        if n == 0
            || table.frho.len() != n
            || table.rhor.len() != n * n
            || table.z2r.len() != n * (n + 1) / 2
        {
            return malformed("array count does not match");
        }
        if let Some(z) = table.z.iter().find(|&&z| z < 0) {
            return malformed(format!("negative atomic number {z}"));
        }
        let min_knots = 4;
        let sized = |arrays: &[Vec<f64>], len: usize| {
            arrays
                .iter()
                .all(|a| a.len() == len && a.len() >= min_knots)
        };
        if !sized(&table.frho, table.nrho)
            || !sized(&table.rhor, table.nr)
            || !sized(&table.z2r, table.nr)
        {
            return malformed("array length does not match");
        }
        let cubics = |arrays: &[Vec<f64>], delta: f64| -> Vec<Vec<f64>> {
            arrays.iter().map(|a| spline(a, delta)).collect()
        };
        Ok(Self {
            frho: cubics(&table.frho, table.drho),
            rhor: cubics(&table.rhor, table.dr),
            z2r: cubics(&table.z2r, table.dr),
            table,
            periodic,
            skin: 0.0,
            list: Mutex::new(ImageList::default()),
        })
    }

    /// Keep pairs out to the cutoff plus `skin` and reuse them until an atom
    /// moves by more than half of `skin`, or the cell or the elements change.
    ///
    /// `skin` is a length in Angstrom. Zero is the default and rebuilds the
    /// list after any move. A clone starts with an empty list. The skin is
    /// not part of the C ABI.
    pub fn with_skin(mut self, skin: f64) -> Result<Self, EamTableError> {
        if !(skin.is_finite() && skin >= 0.0) {
            return geometry("the skin must be finite and not negative");
        }
        if !(self.table.cutoff + skin).is_finite() {
            return geometry("the cutoff plus the skin is not finite");
        }
        self.skin = skin;
        self.list = Mutex::new(ImageList::default());
        Ok(self)
    }

    /// The skin passed to [`Self::with_skin`], or zero.
    pub fn skin(&self) -> f64 {
        self.skin
    }

    /// How many times this instance has built its pair list. A call that
    /// searched for itself, because another thread held the list, counts
    /// neither here nor in [`Self::list_reuses`].
    pub fn list_builds(&self) -> u64 {
        self.list().builds
    }

    /// How many times this instance has reused its pair list.
    pub fn list_reuses(&self) -> u64 {
        self.list().reuses
    }

    /// Whether the last evaluation reused the pair list.
    pub fn list_reused(&self) -> bool {
        self.list().last_reused
    }

    fn list(&self) -> MutexGuard<'_, ImageList> {
        self.list.lock().unwrap_or_else(PoisonError::into_inner)
    }

    /// The table this potential evaluates.
    pub fn table(&self) -> &EamTable {
        &self.table
    }

    /// Whether an evaluation sums periodic images.
    pub fn periodic(&self) -> bool {
        self.periodic
    }

    fn element_of(&self, z: i32) -> Option<usize> {
        self.table.z.iter().position(|&known| known == z)
    }

    /// F_a(rho) with the linear extension above `rhomax`, and F'_a(rho).
    fn embedding(&self, a: usize, rho: f64) -> (f64, f64) {
        let place = place(rho, 1.0 / self.table.drho, self.table.nrho);
        let knot = Knot::new(&self.frho[a], place);
        let slope = knot.slope();
        let mut energy = knot.value();
        if rho > self.table.rhomax {
            energy += slope * (rho - self.table.rhomax);
        }
        (energy, slope)
    }

    /// The radial tables of a pair of an a atom i and a b atom j: the
    /// density j puts at i, the density i puts at j, and r phi_ab.
    fn couple(&self, a: usize, b: usize) -> (&[f64], &[f64], &[f64]) {
        let n = self.table.z.len();
        let hi = a.max(b);
        (
            &self.rhor[b * n + a],
            &self.rhor[a * n + b],
            &self.z2r[hi * (hi + 1) / 2 + a.min(b)],
        )
    }

    /// Pairs inside the cutoff, each unordered pair once.
    ///
    /// `d` points from the image of `j` to `i`. A row with `i == j` is an
    /// atom and one lattice image of itself. The kept list serves the call
    /// unless [`ImageList::stale`] asks for a new search.
    fn pairs(
        &self,
        positions: &[f64],
        atomic_numbers: &[i32],
        cell: &[f64; 9],
    ) -> Result<Vec<Pair>, EamTableError> {
        let lattice = if self.periodic {
            Some(Lattice::new(cell)?)
        } else {
            None
        };
        let xyz = positions.as_chunks::<3>().0.to_vec();
        if xyz.is_empty() {
            return Ok(Vec::new());
        }
        let mut shared = match self.list.try_lock() {
            Ok(list) => Some(list),
            Err(TryLockError::Poisoned(poison)) => Some(poison.into_inner()),
            Err(TryLockError::WouldBlock) => None,
        };
        let mut own = ImageList::default();
        let list = shared.as_deref_mut().unwrap_or(&mut own);
        if list.stale(&xyz, cell, atomic_numbers, self.skin) {
            let reach = (self.table.cutoff + self.skin) * (1.0 + REACH_MARGIN);
            list.build(&xyz, lattice.as_ref(), cell, atomic_numbers, reach)?;
        } else {
            list.reuses += 1;
            list.last_reused = true;
        }
        let cut2 = self.table.cutoff * self.table.cutoff;
        let mut pairs = Vec::new();
        for row in &list.rows {
            let from = xyz[row.i];
            let to = xyz[row.j];
            let raw = [from[0] - to[0], from[1] - to[1], from[2] - to[2]];
            let d = match &lattice {
                Some(lattice) => lattice.image(raw, row.shift),
                None => raw,
            };
            let r2 = d[0] * d[0] + d[1] * d[1] + d[2] * d[2];
            if r2 <= SAME_POINT2 && !(r2 > 0.0 && r2 < GIVEN_APART2) {
                return geometry(format!(
                    "the force is undefined for coincident atoms ({} and {})",
                    row.i.min(row.j),
                    row.i.max(row.j)
                ));
            }
            if r2 < cut2 {
                pairs.push(Pair {
                    i: row.i,
                    j: row.j,
                    d,
                    r: r2.sqrt(),
                });
            }
        }
        Ok(pairs)
    }

    /// Energy and forces of one geometry.
    ///
    /// `positions` holds `3 * n` Angstrom values, `atomic_numbers` holds `n`
    /// values and `cell` is the lattice vectors as rows. The cell is ignored
    /// for a potential that is not periodic.
    pub fn force(
        &self,
        positions: &[f64],
        atomic_numbers: &[i32],
        cell: &[f64; 9],
    ) -> Result<EamEvaluation, EamTableError> {
        self.evaluate(positions, atomic_numbers, cell, false)
            .map(|(answer, _)| answer)
    }

    /// Energy, forces and, for a periodic cell, the Cauchy stress.
    ///
    /// The stress is `None` for a cluster and for a cell with no positive
    /// finite volume. The arguments are those of [`Self::force`].
    pub fn force_stress(
        &self,
        positions: &[f64],
        atomic_numbers: &[i32],
        cell: &[f64; 9],
    ) -> Result<(EamEvaluation, Option<[f64; 9]>), EamTableError> {
        self.evaluate(positions, atomic_numbers, cell, true)
    }

    fn evaluate(
        &self,
        positions: &[f64],
        atomic_numbers: &[i32],
        cell: &[f64; 9],
        compute_stress: bool,
    ) -> Result<(EamEvaluation, Option<[f64; 9]>), EamTableError> {
        let n = atomic_numbers.len();
        if positions.len() != 3 * n {
            return geometry(format!(
                "{} coordinates for {n} atoms; expected {}",
                positions.len(),
                3 * n
            ));
        }
        if let Some(at) = positions.iter().position(|v| !v.is_finite()) {
            return geometry(format!("non-finite coordinate at element {at}"));
        }
        if self.periodic && cell.iter().any(|v| !v.is_finite()) {
            return geometry("non-finite cell");
        }
        let mut element = Vec::with_capacity(n);
        for &z in atomic_numbers {
            match self.element_of(z) {
                Some(a) => element.push(a),
                None => return geometry(format!("no element for atomic number {z}")),
            }
        }

        let pairs = self.pairs(positions, atomic_numbers, cell)?;
        let mut rho = vec![0.0; n];
        for pair in &pairs {
            let (at_i, at_j, _) = self.couple(element[pair.i], element[pair.j]);
            let at = place(pair.r, 1.0 / self.table.dr, self.table.nr);
            let rho_i = Knot::new(at_i, at).value();
            if pair.i == pair.j {
                // The half list keeps one of the two opposite images.
                rho[pair.i] += 2.0 * rho_i;
            } else {
                rho[pair.i] += rho_i;
                rho[pair.j] += Knot::new(at_j, at).value();
            }
        }

        let mut energy = 0.0;
        let mut fprime = vec![0.0; n];
        for i in 0..n {
            let (embed, slope) = self.embedding(element[i], rho[i]);
            energy += embed;
            fprime[i] = slope;
        }

        let mut forces = vec![0.0; 3 * n];
        let mut stress = StressAccumulator::new(compute_stress && self.periodic);
        for pair in &pairs {
            let (at_i, at_j, z2) = self.couple(element[pair.i], element[pair.j]);
            let at = place(pair.r, 1.0 / self.table.dr, self.table.nr);
            let rhoip = Knot::new(at_j, at).slope();
            let rhojp = Knot::new(at_i, at).slope();
            let z2 = Knot::new(z2, at);
            let recip = 1.0 / pair.r;
            let phi = z2.value() * recip;
            let phip = z2.slope() * recip - phi * recip;
            let fscale = -(fprime[pair.i] * rhojp + fprime[pair.j] * rhoip + phip) * recip;
            energy += phi;
            // An atom and its own image sit a lattice vector apart, which
            // does not depend on the atom's coordinate, so the force is zero.
            // The energy and the virial still count that image.
            if pair.i != pair.j {
                for k in 0..3 {
                    forces[3 * pair.i + k] += fscale * pair.d[k];
                    forces[3 * pair.j + k] -= fscale * pair.d[k];
                }
            }
            stress.pair_force(fscale, pair.d);
        }

        if !energy.is_finite() || forces.iter().any(|f| !f.is_finite()) {
            return Err(EamTableError::NonFinite);
        }
        Ok((EamEvaluation { energy, forces }, stress.publish(cell)))
    }

    /// The potential as a [`PotentialImpl`], the handle the rest of the crate
    /// evaluates through. The handle owns the potential.
    pub fn into_potential(self) -> PotentialImpl {
        let potential = PotentialImpl::new(
            eam_table_callback,
            Box::into_raw(Box::new(self)).cast::<c_void>(),
            Some(drop_eam_table),
        );
        potential.set_stress_callback(Some(eam_table_stress_callback));
        potential
    }
}

/// One row of the kept half list: atoms `i` and `j` and the lattice image
/// of `j`. The Cartesian vector is recomputed from the current positions.
struct ImageRow {
    i: usize,
    j: usize,
    shift: [i32; 3],
}

#[derive(Default)]
struct ImageList {
    ready: bool,
    rows: Vec<ImageRow>,
    reference: Vec<[f64; 3]>,
    cell: [f64; 9],
    elements: Vec<i32>,
    builds: u64,
    reuses: u64,
    last_reused: bool,
}

impl ImageList {
    /// Whether the rows no longer hold every pair of this geometry: there are
    /// none, the atom count, the cell or the elements differ, or an atom has
    /// moved by more than half the skin from the positions of the last build.
    ///
    /// The move is the raw Cartesian displacement. A coordinate wrapped back
    /// into the cell therefore rebuilds the rows, whose shifts belong to the
    /// positions as they were given.
    fn stale(&self, xyz: &[[f64; 3]], cell: &[f64; 9], elements: &[i32], skin: f64) -> bool {
        if !self.ready
            || self.reference.len() != xyz.len()
            || self.cell != *cell
            || self.elements != elements
        {
            return true;
        }
        // A zero skin rebuilds on any position that compares unequal. Squaring
        // a subnormal displacement underflows, so a squared test would keep
        // the list after a real move.
        if skin == 0.0 {
            return xyz != self.reference;
        }
        let half = skin * 0.5;
        let limit2 = half * half;
        if !limit2.is_finite() {
            return true;
        }
        for (point, reference) in xyz.iter().zip(&self.reference) {
            let d2 = (point[0] - reference[0]).powi(2)
                + (point[1] - reference[1]).powi(2)
                + (point[2] - reference[2]).powi(2);
            if d2.is_nan() || d2 > limit2 {
                return true;
            }
        }
        false
    }

    /// Search every image within `reach` and keep the geometry it belongs to.
    fn build(
        &mut self,
        xyz: &[[f64; 3]],
        lattice: Option<&Lattice>,
        cell: &[f64; 9],
        elements: &[i32],
        reach: f64,
    ) -> Result<(), EamTableError> {
        self.ready = false;
        self.rows = image_rows(xyz, lattice, reach)?;
        self.reference = xyz.to_vec();
        self.cell = *cell;
        self.elements = elements.to_vec();
        self.ready = true;
        self.builds += 1;
        self.last_reused = false;
        Ok(())
    }
}

/// The half list of every image within `reach`. The rows are sorted by atoms
/// and image, so one geometry has one order of summation.
fn image_rows(
    xyz: &[[f64; 3]],
    lattice: Option<&Lattice>,
    reach: f64,
) -> Result<Vec<ImageRow>, EamTableError> {
    let found = match lattice {
        Some(lattice) => {
            lattice.check_images(reach)?;
            let edge = bin_edge(lattice.link.widths(), xyz.len(), reach);
            linkcell::pairs_within(xyz, &lattice.link, reach, None, edge, true)
        }
        None => {
            // Coordinates are taken from the lower corner of the cluster, so
            // the bin numbers stay small wherever the cluster is.
            let (low, extent) = bounds(xyz);
            let edge = bin_edge(extent, xyz.len(), reach);
            let local: Vec<[f64; 3]> = xyz
                .iter()
                .map(|point| [point[0] - low[0], point[1] - low[1], point[2] - low[2]])
                .collect();
            linkcell::pairs_open(&local, reach, edge)
        }
    };
    let mut rows: Vec<ImageRow> = found
        .map_err(link_failure)?
        .into_iter()
        .map(|row| ImageRow {
            i: row.i,
            j: row.j,
            shift: row.shift,
        })
        .collect();
    rows.sort_unstable_by_key(|row| (row.i, row.j, row.shift));
    Ok(rows)
}

/// The lower corner of the points and the lengths of their bounding box.
fn bounds(xyz: &[[f64; 3]]) -> ([f64; 3], [f64; 3]) {
    let mut low = [f64::INFINITY; 3];
    let mut high = [f64::NEG_INFINITY; 3];
    for point in xyz {
        for k in 0..3 {
            low[k] = low[k].min(point[k]);
            high[k] = high[k].max(point[k]);
        }
    }
    (low, [high[0] - low[0], high[1] - low[1], high[2] - low[2]])
}

/// How many bins of `edge` a box with these face widths holds.
fn bin_count(widths: [f64; 3], edge: f64) -> f64 {
    widths
        .iter()
        .map(|width| (width / edge).floor().max(1.0))
        .product()
}

/// The bin edge of a search out to `reach` in a box with these face widths,
/// or `None` for the edge the search chooses.
///
/// The search stores every bin with the bins around it, whether or not they
/// hold an atom. Bins of one reach are right for a filled box. In a wide box
/// with few atoms they would cost time and memory for the empty space, so the
/// edge grows until the bins do not outnumber the atoms.
fn bin_edge(widths: [f64; 3], atoms: usize, reach: f64) -> Option<f64> {
    let most = atoms.max(1) as f64;
    let mut edge = reach;
    while bin_count(widths, edge) > most {
        edge *= 1.25;
    }
    (edge > reach).then_some(edge)
}

/// Most lattice images one pair may have within the search radius. The C++
/// image sum has the same limit.
const MAX_IMAGES: f64 = 262_144.0;

/// The cell of a periodic evaluation: the shortest vectors of the caller's
/// lattice, their inverse, and the search built on them. Everything that
/// leaves an evaluation is Cartesian, so no image is mapped back.
struct Lattice {
    link: linkcell::Cell,
    cell: [f64; 9],
    inverse: [f64; 9],
}

impl Lattice {
    fn new(given: &[f64; 9]) -> Result<Self, EamTableError> {
        cell_inverse(given)?;
        let cell = shortest_vectors(given)?;
        let link = linkcell::Cell::from_vectors(
            [cell[0], cell[1], cell[2]],
            [cell[3], cell[4], cell[5]],
            [cell[6], cell[7], cell[8]],
            [0.0, 0.0, 0.0],
        )
        .map_err(|err| link_failure(linkcell::Error::from(err)))?;
        Ok(Self {
            link,
            cell,
            inverse: cell_inverse(&cell)?,
        })
    }

    /// Refuses a cell so thin that the images within `reach` would take the
    /// memory of the machine.
    fn check_images(&self, reach: f64) -> Result<(), EamTableError> {
        let images: f64 = self
            .link
            .widths()
            .iter()
            .map(|width| 2.0 * (reach / width).ceil() + 1.0)
            .product();
        if images <= MAX_IMAGES {
            Ok(())
        } else {
            geometry(format!(
                "a pair has about {images:.0} periodic images within the cutoff, and the limit \
                 is {MAX_IMAGES}; use a larger cell"
            ))
        }
    }

    /// The displacement `raw` seen from the image `shift` of the partner.
    ///
    /// `shift` counts the vectors the search stores. A diagonal cell with a
    /// negative edge is stored with a positive one, so the shift becomes a
    /// Cartesian vector before it is compared in the cell. The
    /// nearest image goes through rounded fractional coordinates, and every
    /// other image subtracts its lattice vector.
    fn image(&self, raw: [f64; 3], shift: [i32; 3]) -> [f64; 3] {
        let vector = self.link.lattice_shift(shift[0], shift[1], shift[2]);
        if rounded_shift(vector, &self.inverse) == rounded_shift(raw, &self.inverse) {
            nearest_image(raw, &self.cell, &self.inverse)
        } else {
            [raw[0] - vector[0], raw[1] - vector[1], raw[2] - vector[2]]
        }
    }
}

/// `n[0] a + n[1] b + n[2] c` for the columns of `cell`, with the rounding of
/// each product and sum carried along: a slanted cell cancels nearly all of
/// every term.
fn combine(n: [f64; 3], cell: &[f64; 9]) -> [f64; 3] {
    let mut out = [0.0; 3];
    for (c, slot) in out.iter_mut().enumerate() {
        let (mut sum, mut error) = (0.0_f64, 0.0_f64);
        for k in 0..3 {
            let x = cell[3 * k + c];
            let product = n[k] * x;
            let next = sum + product;
            let back = next - sum;
            error += n[k].mul_add(x, -product) + ((sum - (next - back)) + (product - back));
            sum = next;
        }
        *slot = sum + error;
    }
    out
}

/// The shortest vectors of the lattice of `cell`, as rows: no row gets
/// shorter by adding whole multiples of the others (Minkowski's conditions).
///
/// A search counts images by the face widths of its cell, and a slanted cell
/// is thin between its faces however wide the lattice is. A cell whose
/// vectors are already that short comes back as it is. One whose vectors are
/// so long that rounding hides the short ones is refused.
fn shortest_vectors(cell: &[f64; 9]) -> Result<[f64; 9], EamTableError> {
    // A step has to gain more than rounding does, or equal lengths swap for
    // ever.
    const GAIN: f64 = 1.0 - 1e-9;
    const STEPS: usize = 10_000;
    let dot = |a: [f64; 3], b: [f64; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    let scale = cell.iter().fold(0.0_f64, |m, v| m.max(v.abs()));
    let unit = cell.map(|v| v / scale);
    let mut change = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    let mut rows = change.map(|n| combine(n, &unit));
    let mut moved = false;
    'reduce: for step in 0.. {
        if step == STEPS {
            return geometry(SLANTED);
        }
        for r in 0..3 {
            let (s, t) = ((r + 1) % 3, (r + 2) % 3);
            let length2 = dot(rows[r], rows[r]);
            let along = |k: usize| -(dot(rows[r], rows[k]) / dot(rows[k], rows[k])).round();
            let tries = [
                (along(s), 0.0),
                (0.0, along(t)),
                (1.0, 1.0),
                (1.0, -1.0),
                (-1.0, 1.0),
                (-1.0, -1.0),
            ];
            for (x, y) in tries {
                let mut n = change[r];
                for (k, slot) in n.iter_mut().enumerate() {
                    *slot += x * change[s][k] + y * change[t][k];
                }
                if n.iter().any(|v| v.is_nan() || v.abs() >= 2.0_f64.powi(30)) {
                    return geometry(SLANTED);
                }
                let row = combine(n, &unit);
                if dot(row, row) < GAIN * length2 {
                    change[r] = n;
                    rows[r] = row;
                    moved = true;
                    continue 'reduce;
                }
            }
        }
        break;
    }
    if !moved {
        return Ok(*cell);
    }
    // The caller's vectors carry a relative rounding of `EPSILON`, and each
    // one enters a short row as often as `change` says.
    let shortest = rows
        .iter()
        .map(|row| dot(*row, *row).sqrt())
        .fold(f64::INFINITY, f64::min);
    let length = |k: usize| (0..3).map(|c| unit[3 * k + c].powi(2)).sum::<f64>().sqrt();
    let rounding = change
        .iter()
        .map(|n| (0..3).map(|k| n[k].abs() * length(k)).sum::<f64>() * f64::EPSILON)
        .fold(0.0, f64::max);
    if rounding > f64::EPSILON.sqrt() * shortest {
        return geometry(SLANTED);
    }
    let mut out = [0.0; 9];
    for (r, n) in change.iter().enumerate() {
        out[3 * r..3 * r + 3].copy_from_slice(&combine(*n, cell));
    }
    Ok(out)
}

const SLANTED: &str = "the vectors of the cell are so slanted that rounding hides the short \
                       vectors of the lattice; write the cell with shorter vectors";

/// Inverse of a row-major cell. A zero or non-finite volume is refused.
fn cell_inverse(cell: &[f64; 9]) -> Result<[f64; 9], EamTableError> {
    let row = |k: usize| [cell[3 * k], cell[3 * k + 1], cell[3 * k + 2]];
    let cross = |u: [f64; 3], v: [f64; 3]| {
        [
            u[1] * v[2] - u[2] * v[1],
            u[2] * v[0] - u[0] * v[2],
            u[0] * v[1] - u[1] * v[0],
        ]
    };
    let normals: Vec<[f64; 3]> = (0..3)
        .map(|k| cross(row((k + 1) % 3), row((k + 2) % 3)))
        .collect();
    let a = row(0);
    let det = a[0] * normals[0][0] + a[1] * normals[0][1] + a[2] * normals[0][2];
    let volume = det.abs();
    if volume <= 0.0 || !volume.is_finite() {
        return geometry("periodic evaluation needs a cell");
    }
    // Columns of the inverse are the cross products of the other rows
    // over the determinant: inverse[m][k] = normals[k][m] / det.
    let mut inverse = [0.0; 9];
    for m in 0..3 {
        for k in 0..3 {
            inverse[3 * m + k] = normals[k][m] / det;
        }
    }
    Ok(inverse)
}

/// Integer cell counts of `d` in the caller basis, rounded to the nearest.
fn rounded_shift(d: [f64; 3], inverse: &[f64; 9]) -> [i32; 3] {
    let mut shift = [0; 3];
    for (k, slot) in shift.iter_mut().enumerate() {
        let fractional = d[0] * inverse[k] + d[1] * inverse[3 + k] + d[2] * inverse[6 + k];
        *slot = fractional.round() as i32;
    }
    shift
}

/// The nearest image of the displacement `d` in the cell of lattice vectors
/// `cell` (rows) with inverse `inverse`: the fractional coordinates are
/// rounded to the nearest whole cell.
fn nearest_image(d: [f64; 3], cell: &[f64; 9], inverse: &[f64; 9]) -> [f64; 3] {
    let mut s = [0.0; 3];
    for (k, v) in s.iter_mut().enumerate() {
        let fractional = d[0] * inverse[k] + d[1] * inverse[3 + k] + d[2] * inverse[6 + k];
        *v = fractional - fractional.round();
    }
    let mut out = [0.0; 3];
    for (k, v) in out.iter_mut().enumerate() {
        *v = s[0] * cell[k] + s[1] * cell[3 + k] + s[2] * cell[6 + k];
    }
    out
}

fn link_failure(err: linkcell::Error) -> EamTableError {
    let why = match err {
        linkcell::Error::BadBox | linkcell::Error::Degenerate => {
            "periodic evaluation needs a cell".to_owned()
        }
        other => other.to_string(),
    };
    EamTableError::Geometry(why)
}

/// Drops the `Box<T>` behind `user_data`. A panic in the drop is caught and
/// recorded in the last-error slot: the entry points that return a status
/// have the same guard, and a free function has no status to carry it.
///
/// # Safety
///
/// `user_data` is null, or it came from `Box::<T>::into_raw` and has not
/// been freed.
unsafe fn drop_boxed<T>(user_data: *mut c_void) {
    use crate::status::catch_unwind;

    if user_data.is_null() {
        return;
    }
    let _ = catch_unwind(std::panic::AssertUnwindSafe(|| {
        drop(unsafe { Box::from_raw(user_data.cast::<T>()) });
        rgpot_status_t::RGPOT_SUCCESS
    }));
}

/// Frees the potential of [`EamTablePotential::into_potential`] and of
/// `rgpot_potential_new_eam_table`.
pub(crate) unsafe extern "C" fn drop_eam_table(user_data: *mut c_void) {
    #[cfg(test)]
    if !user_data.is_null() {
        let seen = DROP_SEEN.get_or_init(|| Mutex::new(HashMap::new()));
        let key = user_data as usize;
        let mut map = seen.lock().expect("drop map lock");
        *map.entry(key).or_insert(0) += 1;
    }
    unsafe { drop_boxed::<EamTablePotential>(user_data) };
}

/// The `PotentialCallback` of a handle made from an [`EamTablePotential`].
pub(crate) unsafe extern "C" fn eam_table_callback(
    user_data: *mut c_void,
    input: *const crate::types::rgpot_force_input_t,
    output: *mut crate::types::rgpot_force_out_t,
) -> rgpot_status_t {
    unsafe { eam_table_run(user_data, input, output, std::ptr::null_mut()) }
}

/// The `PotentialStressCallback` of a handle made from an
/// [`EamTablePotential`]. A cluster has no cell volume, so its block keeps
/// `has_stress` at zero.
pub(crate) unsafe extern "C" fn eam_table_stress_callback(
    user_data: *mut c_void,
    input: *const crate::types::rgpot_force_input_t,
    output: *mut crate::types::rgpot_force_out_t,
    stress: *mut crate::types::rgpot_stress_out_t,
) -> rgpot_status_t {
    unsafe { eam_table_run(user_data, input, output, stress) }
}

/// Evaluate once. A null `stress_out` is the force-only path.
unsafe fn eam_table_run(
    user_data: *mut c_void,
    input: *const crate::types::rgpot_force_input_t,
    output: *mut crate::types::rgpot_force_out_t,
    stress_out: *mut crate::types::rgpot_stress_out_t,
) -> rgpot_status_t {
    use crate::status::{catch_unwind, set_last_error};
    use crate::tensor::{copy_f64_tensor, copy_i32_tensor};

    catch_unwind(std::panic::AssertUnwindSafe(|| {
        if user_data.is_null() || input.is_null() || output.is_null() {
            set_last_error("EAM table potential: null user data, input or output");
            return rgpot_status_t::RGPOT_INVALID_PARAMETER;
        }
        let potential = unsafe { &*user_data.cast::<EamTablePotential>() };
        let input = unsafe { &*input };
        let Some(n_atoms) = (unsafe { input.n_atoms() }) else {
            set_last_error("EAM table potential: positions tensor has no shape");
            return rgpot_status_t::RGPOT_INVALID_PARAMETER;
        };
        let positions = copy_f64_tensor(input.positions, "positions", 3 * n_atoms, true);
        let numbers = copy_i32_tensor(input.atomic_numbers, "atomic_numbers", n_atoms);
        let cell = if potential.periodic {
            copy_f64_tensor(input.box_matrix, "box_matrix", 9, true)
        } else {
            Ok(vec![0.0; 9])
        };
        let (positions, numbers, cell) = match (positions, numbers, cell) {
            (Ok(positions), Ok(numbers), Ok(cell)) => (positions, numbers, cell),
            (Err(why), _, _) | (_, Err(why), _) | (_, _, Err(why)) => {
                set_last_error(&why);
                return rgpot_status_t::RGPOT_INVALID_PARAMETER;
            }
        };
        let mut matrix = [0.0; 9];
        matrix.copy_from_slice(&cell);
        match potential.evaluate(&positions, &numbers, &matrix, !stress_out.is_null()) {
            Ok((answer, stress)) => {
                let forces = create_owned_f64_tensor(answer.forces, vec![n_atoms as i64, 3]);
                unsafe {
                    (*output).forces = forces;
                    (*output).energy = answer.energy;
                    (*output).variance = 0.0;
                    if let (Some(stress), false) = (stress, stress_out.is_null()) {
                        (*stress_out).stress = stress;
                        (*stress_out).has_stress = 1;
                    }
                }
                rgpot_status_t::RGPOT_SUCCESS
            }
            Err(why) => {
                set_last_error(&why.to_string());
                why.status()
            }
        }
    }))
}

#[cfg(test)]
static DROP_SEEN: OnceLock<Mutex<HashMap<usize, usize>>> = OnceLock::new();

#[cfg(test)]
mod tests {
    use super::*;
    use crate::c_api::potential::rgpot_potential_calculate;
    use crate::c_api::types::{rgpot_force_input_create, rgpot_force_input_free};
    use crate::types::{rgpot_force_input_t, rgpot_force_out_t};

    /// Two-element eam/fs table of constants: F_A = -rho, F_B = -2 rho, no
    /// pair term, rho_AA = 1, rho_BA = 3, rho_AB = 5, rho_BB = 7, with
    /// rho_ab the density a b neighbor puts at an a site. The same table as
    /// `two_element_fs` of `CppCore/tests/EAMTablePotTest.cc`.
    pub(super) fn two_element_fs() -> String {
        let row = |f: &dyn Fn(usize) -> f64| {
            let mut line: String = (0..11).map(|m| format!("{} ", f(m))).collect();
            line.push('\n');
            line
        };
        let mut s = String::from("c\nc\nc\n2 A B\n11 1.0 11 0.5 4.0\n");
        s += "13 1.0 1.0 fcc\n";
        s += &row(&|m| -(m as f64));
        s += &row(&|_| 1.0);
        s += &row(&|_| 3.0);
        s += "28 1.0 1.0 fcc\n";
        s += &row(&|m| -2.0 * m as f64);
        s += &row(&|_| 5.0);
        s += &row(&|_| 7.0);
        for _ in 0..3 {
            s += &row(&|_| 0.0);
        }
        s
    }

    fn dimer(pot: &EamTablePotential, z: [i32; 2]) -> f64 {
        let positions = [0.0, 0.0, 0.0, 2.0, 0.0, 0.0];
        pot.force(&positions, &z, &[0.0; 9]).unwrap().energy
    }

    #[test]
    fn finnis_sinclair_density_blocks_follow_the_lammps_order() {
        let table = EamTable::from_text(&two_element_fs(), EamTableFormat::FinnisSinclair).unwrap();
        assert_eq!(table.atomic_numbers(), &[13, 28]);
        let pot = EamTablePotential::new(table, false).unwrap();
        assert_eq!(dimer(&pot, [13, 13]), -2.0);
        assert_eq!(dimer(&pot, [13, 28]), -5.0 - 2.0 * 3.0);
        assert_eq!(dimer(&pot, [28, 28]), -28.0);
    }

    #[test]
    fn a_format_code_outside_the_constants_is_refused() {
        assert!(matches!(
            EamTableFormat::from_code(9),
            Err(EamTableError::Invalid(_))
        ));
        assert_eq!(
            EamTableFormat::from_code(RGPOT_EAM_TABLE_SETFL),
            Ok(EamTableFormat::Setfl)
        );
    }

    #[test]
    fn auto_reads_the_format_from_the_suffix() {
        let pick = |name: &str| EamTableFormat::Auto.layout(Path::new(name));
        assert_eq!(pick("Cu_u3.eam"), Ok(Layout::Funcfl));
        assert_eq!(pick("CuNi.EAM.ALLOY"), Ok(Layout::Setfl));
        assert_eq!(pick("x.setfl"), Ok(Layout::Setfl));
        assert_eq!(pick("x.eam.fs"), Ok(Layout::FinnisSinclair));
        assert!(matches!(pick("x.dat"), Err(EamTableError::Invalid(_))));
    }

    #[test]
    fn a_short_array_is_malformed() {
        let mut text = two_element_fs();
        text.truncate(text.len() - 20);
        assert!(matches!(
            EamTable::from_text(&text, EamTableFormat::FinnisSinclair),
            Err(EamTableError::Malformed(_))
        ));
    }

    #[test]
    fn a_grid_count_the_file_does_not_back_is_malformed_without_allocating_it() {
        let text = "c\nc\nc\n1 A\n2000000000 1.0 11 0.5 4.0\n13 1.0 1.0 fcc\n1.0 2.0\n";
        assert!(matches!(
            EamTable::from_text(text, EamTableFormat::Setfl),
            Err(EamTableError::Malformed(_))
        ));
    }

    #[test]
    fn an_unknown_atomic_number_is_a_geometry_error() {
        let table = EamTable::from_text(&two_element_fs(), EamTableFormat::FinnisSinclair).unwrap();
        let pot = EamTablePotential::new(table, false).unwrap();
        let positions = [0.0, 0.0, 0.0, 2.0, 0.0, 0.0];
        let err = pot.force(&positions, &[13, 29], &[0.0; 9]).unwrap_err();
        assert!(matches!(err, EamTableError::Geometry(_)), "{err}");
        assert!(err.to_string().contains("29"));
    }

    #[test]
    fn a_flat_cell_is_refused_and_a_small_cell_is_not() {
        let table = EamTable::from_text(&two_element_fs(), EamTableFormat::FinnisSinclair).unwrap();
        let pot = EamTablePotential::new(table, true).unwrap();
        // Face translations of this cube lie inside the cutoff and edge
        // translations lie outside it. Each face adds density 1 and F = -rho.
        let edge = 3.0;
        let cutoff = pot.table().cutoff();
        assert!(edge < cutoff && edge * 2.0_f64.sqrt() > cutoff);
        let small = [edge, 0.0, 0.0, 0.0, edge, 0.0, 0.0, 0.0, edge];
        let got = pot.force(&[0.0, 0.0, 0.0], &[13], &small).unwrap();
        assert_eq!(got.energy, -6.0);
        assert_eq!(got.forces, vec![0.0, 0.0, 0.0]);
        let flat = [0.0; 9];
        let err = pot.force(&[0.0, 0.0, 0.0], &[13], &flat).unwrap_err();
        assert!(err.to_string().contains("needs a cell"), "{err}");
    }

    struct PanicsOnDrop;

    impl Drop for PanicsOnDrop {
        fn drop(&mut self) {
            panic!("drop panicked");
        }
    }

    fn last_error() -> String {
        let ptr = unsafe { crate::status::rgpot_last_error() };
        unsafe { std::ffi::CStr::from_ptr(ptr) }
            .to_str()
            .unwrap()
            .to_owned()
    }

    #[test]
    fn a_panic_in_the_drop_is_caught_and_recorded() {
        crate::status::set_last_error("");
        let user_data = Box::into_raw(Box::new(PanicsOnDrop)).cast::<c_void>();
        unsafe { drop_boxed::<PanicsOnDrop>(user_data) };
        assert_eq!(last_error(), "drop panicked");
    }

    #[test]
    fn freeing_null_or_a_potential_does_not_touch_the_error() {
        crate::status::set_last_error("untouched");
        unsafe { drop_eam_table(std::ptr::null_mut()) };
        let table = EamTable::from_text(&two_element_fs(), EamTableFormat::FinnisSinclair).unwrap();
        let pot = EamTablePotential::new(table, false).unwrap();
        let user_data = Box::into_raw(Box::new(pot)).cast::<c_void>();
        unsafe { drop_eam_table(user_data) };
        assert_eq!(last_error(), "untouched");
    }

    #[test]
    fn the_nearest_image_folds_a_displacement_across_the_cell() {
        let table = EamTable::from_text(&two_element_fs(), EamTableFormat::FinnisSinclair).unwrap();
        let pot = EamTablePotential::new(table, true).unwrap();
        let cell = [10.0, 0.0, 0.0, 1.0, 10.0, 0.0, 0.0, 0.5, 10.0];
        let near = [0.0, 0.0, 0.0, 2.0, 0.0, 0.0];
        let wrapped = [10.0, 0.0, 0.0, 12.0, 0.0, 0.0];
        let direct = pot.force(&near, &[13, 28], &cell).unwrap();
        let folded = pot.force(&wrapped, &[13, 28], &cell).unwrap();
        assert_eq!(direct.energy, folded.energy);
        // The second atom sits one cell vector from its image, not two.
        let across = [0.0, 0.0, 0.0, 9.0, 0.0, 0.0];
        let pairs = pot.pairs(&across, &[13, 28], &cell).unwrap();
        assert_eq!(pairs.len(), 1);
        assert!((pairs[0].r - 1.0).abs() < f64::EPSILON * 16.0);
    }

    #[test]
    fn minimal_funcfl_drops_the_last_point_and_keeps_rhomax() {
        let text = concat!(
            "minimal funcfl\n",
            "29 63.546 3.615 fcc\n",
            "5 0.5 5 0.25 1.0\n",
            "0.0 1.0 2.0 3.0 4.0\n",
            "1.0 1.0 1.0 1.0 1.0\n",
            "0.0 0.0 0.0 0.0 0.0\n",
        );
        let table = EamTable::from_text(text, EamTableFormat::Funcfl).unwrap();
        assert_eq!(table.nrho, 4);
        assert_eq!(table.nr, 4);
        assert_eq!(table.rhomax, 2.0);
        assert_eq!(table.frho[0], [0.0, 1.0, 2.0, 3.0]);
        assert_eq!(table.rhor[0].len(), 4);
        assert_eq!(table.z2r[0].len(), 4);

        let flat = table.flat();
        assert_eq!((flat.nrho, flat.nr), (4, 4));
        assert_eq!(flat.rhomax, 2.0);
        assert_eq!(flat.frho, table.frho[0]);
        assert_eq!(flat.rhor, table.rhor[0]);
        assert_eq!(flat.z2r, table.z2r[0]);
    }

    fn handle_drop_count(ptr: *mut c_void) -> usize {
        let seen = DROP_SEEN.get_or_init(|| Mutex::new(HashMap::new()));
        seen.lock()
            .expect("drop map lock")
            .get(&(ptr as usize))
            .copied()
            .unwrap_or(0)
    }

    #[test]
    fn into_potential_frees_user_data_once() {
        let table = EamTable::from_text(&two_element_fs(), EamTableFormat::FinnisSinclair).unwrap();
        let potential = EamTablePotential::new(table, false)
            .unwrap()
            .into_potential();
        let user_data = potential.as_handle().pot_user_data;
        let drops_before = handle_drop_count(user_data);

        let mut pos = [0.0, 0.0, 0.0, 2.0, 0.0, 0.0];
        let mut z = [13_i32, 28_i32];
        let mut cell = [0.0_f64; 9];
        let mut input: rgpot_force_input_t = unsafe {
            rgpot_force_input_create(2, pos.as_mut_ptr(), z.as_mut_ptr(), cell.as_mut_ptr())
        };
        let mut output = rgpot_force_out_t {
            forces: std::ptr::null_mut(),
            energy: 0.0,
            variance: 0.0,
        };
        let status =
            unsafe { rgpot_potential_calculate(potential.as_handle(), &input, &mut output) };
        assert_eq!(status, rgpot_status_t::RGPOT_SUCCESS);
        unsafe {
            crate::tensor::rgpot_tensor_free(output.forces);
            rgpot_force_input_free(&mut input);
        }
        drop(potential);
        assert_eq!(handle_drop_count(user_data), drops_before + 1);
    }
}

#[cfg(test)]
#[path = "eam_table_images.rs"]
mod image_tests;
