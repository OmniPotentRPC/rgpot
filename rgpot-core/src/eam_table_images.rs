// MIT License
// Copyright 2023--present rgpot developers

//! Image sums, a kept pair list, and central differences for the table.

use std::path::Path;

use super::{EamEvaluation, EamTable, EamTableFormat, EamTablePotential};
use super::{Lattice, bin_count, bin_edge, shortest_vectors};

/// Bound on a brute-force gap. One missed image moves the constant-table
/// energy by a whole density, so this only absorbs rounding.
const IMAGE_GAP: f64 = 1.0e-9;
/// Step and relative bound of the central differences already used for the
/// stress of a wide cell in `tests/eam_table.rs`.
const DIFFERENCE_STEP: f64 = 1.0e-5;
const DIFFERENCE_BOUND: f64 = 1.0e-6;

fn fs_table() -> EamTable {
    EamTable::from_text(
        &super::tests::two_element_fs(),
        EamTableFormat::FinnisSinclair,
    )
    .expect("constant table")
}

fn fs(periodic: bool) -> EamTablePotential {
    EamTablePotential::new(fs_table(), periodic).expect("potential")
}

fn copper() -> EamTablePotential {
    copper_with(true)
}

fn copper_with(periodic: bool) -> EamTablePotential {
    let path =
        Path::new(env!("CARGO_MANIFEST_DIR")).join("../CppCore/tests/data/eam_table/Cu_u3.eam");
    EamTablePotential::open(&path, EamTableFormat::Funcfl, periodic).expect("copper table")
}

fn cube(edge: f64) -> [f64; 9] {
    [edge, 0.0, 0.0, 0.0, edge, 0.0, 0.0, 0.0, edge]
}

fn row(cell: &[f64; 9], k: usize) -> [f64; 3] {
    [cell[3 * k], cell[3 * k + 1], cell[3 * k + 2]]
}

fn cross(u: [f64; 3], v: [f64; 3]) -> [f64; 3] {
    [
        u[1] * v[2] - u[2] * v[1],
        u[2] * v[0] - u[0] * v[2],
        u[0] * v[1] - u[1] * v[0],
    ]
}

fn dot(u: [f64; 3], v: [f64; 3]) -> f64 {
    u[0] * v[0] + u[1] * v[1] + u[2] * v[2]
}

fn face_spacings(cell: &[f64; 9]) -> Option<[f64; 3]> {
    let a = row(cell, 0);
    let b = row(cell, 1);
    let c = row(cell, 2);
    let normals = [cross(b, c), cross(c, a), cross(a, b)];
    let volume = dot(a, normals[0]).abs();
    if !volume.is_finite() || volume <= 0.0 {
        return None;
    }
    let mut spacing = [0.0; 3];
    for (slot, normal) in spacing.iter_mut().zip(normals) {
        let area = dot(normal, normal).sqrt();
        *slot = volume / area;
    }
    if spacing.iter().all(|s| s.is_finite() && *s > 0.0) {
        Some(spacing)
    } else {
        None
    }
}

fn det(cell: &[f64; 9]) -> f64 {
    dot(row(cell, 0), cross(row(cell, 1), row(cell, 2)))
}

fn publish(strain: [f64; 6], cell: &[f64; 9]) -> [f64; 9] {
    let volume = det(cell).abs();
    let inv = 1.0 / volume;
    let [xx, yy, zz, yz, xz, xy] = strain.map(|v| v * inv);
    [xx, xy, xz, xy, yy, yz, xz, yz, zz]
}

/// Every directed image with `0 < r < cutoff`, summed with the same radial
/// tables the potential uses. This is the reference the linked-cell list
/// has to match.
fn brute(
    pot: &EamTablePotential,
    positions: &[f64],
    z: &[i32],
    cell: &[f64; 9],
) -> (f64, Vec<f64>, [f64; 9]) {
    let n = z.len();
    let cutoff = pot.table.cutoff;
    let cut2 = cutoff * cutoff;
    let spacing = face_spacings(cell).expect("cell");
    let min_spacing = spacing.into_iter().fold(f64::INFINITY, f64::min);
    let reach = (cutoff / min_spacing).ceil() as i32 + 2;
    let element: Vec<usize> = z.iter().map(|&z| pot.element_of(z).unwrap()).collect();
    let rows = [row(cell, 0), row(cell, 1), row(cell, 2)];
    let mut images = Vec::new();
    for i in 0..n {
        for j in 0..n {
            for h in -reach..=reach {
                for k in -reach..=reach {
                    for l in -reach..=reach {
                        let shift = [
                            h as f64 * rows[0][0] + k as f64 * rows[1][0] + l as f64 * rows[2][0],
                            h as f64 * rows[0][1] + k as f64 * rows[1][1] + l as f64 * rows[2][1],
                            h as f64 * rows[0][2] + k as f64 * rows[1][2] + l as f64 * rows[2][2],
                        ];
                        let d = [
                            positions[3 * i] - positions[3 * j] - shift[0],
                            positions[3 * i + 1] - positions[3 * j + 1] - shift[1],
                            positions[3 * i + 2] - positions[3 * j + 2] - shift[2],
                        ];
                        let r2 = dot(d, d);
                        if r2 > 0.0 && r2 < cut2 {
                            images.push((i, j, d, r2.sqrt()));
                        }
                    }
                }
            }
        }
    }
    let inv_dr = 1.0 / pot.table.dr;
    let mut rho = vec![0.0; n];
    for &(i, j, _, r) in &images {
        let (at_i, _, _) = pot.couple(element[i], element[j]);
        rho[i] += super::Knot::new(at_i, super::place(r, inv_dr, pot.table.nr)).value();
    }
    let mut energy = 0.0;
    let mut fprime = vec![0.0; n];
    for i in 0..n {
        let (embed, slope) = pot.embedding(element[i], rho[i]);
        energy += embed;
        fprime[i] = slope;
    }
    let mut forces = vec![0.0; 3 * n];
    let mut strain = [0.0; 6];
    for &(i, j, d, r) in &images {
        let (at_i, at_j, z2) = pot.couple(element[i], element[j]);
        let at = super::place(r, inv_dr, pot.table.nr);
        let rho_at_i = super::Knot::new(at_i, at).slope();
        let rho_at_j = super::Knot::new(at_j, at).slope();
        let z2 = super::Knot::new(z2, at);
        let recip = 1.0 / r;
        let phi = z2.value() * recip;
        let phip = z2.slope() * recip - phi * recip;
        let scale = -(fprime[i] * rho_at_i + fprime[j] * rho_at_j + phip) * recip;
        energy += 0.5 * phi;
        for c in 0..3 {
            forces[3 * i + c] += scale * d[c];
        }
        let weight = -0.5 * scale;
        strain[0] += weight * d[0] * d[0];
        strain[1] += weight * d[1] * d[1];
        strain[2] += weight * d[2] * d[2];
        strain[3] += weight * d[1] * d[2];
        strain[4] += weight * d[0] * d[2];
        strain[5] += weight * d[0] * d[1];
    }
    (energy, forces, publish(strain, cell))
}

fn gap(got: &EamEvaluation, stress: Option<[f64; 9]>, want: (f64, Vec<f64>, [f64; 9])) -> f64 {
    let (energy, forces, tensor) = want;
    let mut worst = (got.energy - energy).abs();
    for (got, want) in got.forces.iter().zip(&forces) {
        worst = worst.max((got - want).abs());
    }
    for (got, want) in stress.unwrap().iter().zip(&tensor) {
        worst = worst.max((got - want).abs());
    }
    worst
}

struct Mix(u64);

impl Mix {
    fn next_u64(&mut self) -> u64 {
        let mut x = self.0;
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        self.0 = x;
        x
    }

    fn unit(&mut self) -> f64 {
        (self.next_u64() >> 11) as f64 / ((1u64 << 53) as f64)
    }

    fn below(&mut self, n: usize) -> usize {
        (self.next_u64() as usize) % n
    }
}

fn in_range(cell: &[f64; 9], cutoff: f64) -> bool {
    match face_spacings(cell) {
        Some(spacing) => spacing
            .into_iter()
            .all(|s| s >= 0.3 * cutoff && s <= 6.0 * cutoff),
        None => false,
    }
}

fn random_cell(rng: &mut Mix, cutoff: f64, kind: u8) -> [f64; 9] {
    for _ in 0..1000 {
        let edge = |rng: &mut Mix| 0.3 * cutoff + rng.unit() * (6.0 - 0.3) * cutoff;
        let ax = edge(rng);
        let by = edge(rng);
        let cz = edge(rng);
        let cell = if kind == 0 {
            cube_axes(ax, by, cz)
        } else {
            let shear = |rng: &mut Mix, scale: f64| (rng.unit() - 0.5) * 0.4 * scale;
            [
                ax,
                shear(rng, ax),
                shear(rng, ax),
                shear(rng, by),
                by,
                shear(rng, by),
                shear(rng, cz),
                shear(rng, cz),
                cz,
            ]
        };
        let cell = if kind == 2 {
            let mut left = cell;
            left[0] = -left[0];
            left[1] = -left[1];
            left[2] = -left[2];
            left
        } else {
            cell
        };
        if in_range(&cell, cutoff) && (kind != 2 || det(&cell) < 0.0) {
            return cell;
        }
    }
    panic!("no cell in the requested spacing range");
}

fn cube_axes(ax: f64, by: f64, cz: f64) -> [f64; 9] {
    [ax, 0.0, 0.0, 0.0, by, 0.0, 0.0, 0.0, cz]
}

fn random_positions(rng: &mut Mix, n: usize, cell: &[f64; 9]) -> Vec<f64> {
    let mut positions = Vec::with_capacity(3 * n);
    for _ in 0..n {
        let s = [rng.unit(), rng.unit(), rng.unit()];
        for c in 0..3 {
            positions.push(s[0] * cell[c] + s[1] * cell[3 + c] + s[2] * cell[6 + c]);
        }
    }
    positions
}

#[test]
fn one_atom_in_a_short_cube_counts_six_faces() {
    let pot = fs(true);
    let edge = 3.0;
    let cutoff = pot.table.cutoff;
    assert!(edge < cutoff && edge * 2.0_f64.sqrt() > cutoff);
    let cell = cube(edge);
    let (eval, stress) = pot.force_stress(&[0.0; 3], &[13], &cell).unwrap();
    assert_eq!(eval.energy, -6.0);
    assert_eq!(eval.forces, vec![0.0; 3]);
    let (want_energy, want_forces, want_stress) = brute(&pot, &[0.0; 3], &[13], &cell);
    assert_eq!(want_energy, -6.0);
    assert_eq!(eval.forces, want_forces);
    assert_eq!(stress.unwrap()[0], want_stress[0]);
    let nickel = pot.force(&[0.0; 3], &[28], &cell).unwrap();
    // The same six faces. Element B's constant density and F_B = -2 rho.
    let (nickel_energy, nickel_forces, _) = brute(&pot, &[0.0; 3], &[28], &cell);
    assert_eq!(nickel_energy, -2.0 * 7.0 * 6.0);
    assert_eq!(nickel.energy, nickel_energy);
    assert_eq!(nickel.forces, nickel_forces);
}

#[test]
fn random_cells_match_a_sum_over_every_image() {
    let pot = fs(true);
    let cutoff = pot.table.cutoff;
    let mut rng = Mix(0x5eed_1234_abcd);
    let mut worst: f64 = 0.0;
    let mut cases = 0_u32;
    for kind in 0..3 {
        for n in [1_usize, 2, 7, 60] {
            for elements in [1, 2] {
                let cell = random_cell(&mut rng, cutoff, kind);
                let positions = random_positions(&mut rng, n, &cell);
                let z: Vec<i32> = (0..n)
                    .map(|_| {
                        if elements == 1 || rng.below(2) == 0 {
                            13
                        } else {
                            28
                        }
                    })
                    .collect();
                let (eval, stress) = pot.force_stress(&positions, &z, &cell).unwrap();
                let want = brute(&pot, &positions, &z, &cell);
                let gap = gap(&eval, stress, want);
                worst = worst.max(gap);
                cases += 1;
                assert!(
                    eval.forces.iter().all(|f| *f == 0.0),
                    "kind {kind} n {n} force {eval:?}"
                );
            }
        }
    }
    eprintln!("constant-table image sweep: {cases} cases, largest gap {worst:.12e}");
    assert!(worst < IMAGE_GAP, "largest gap {worst}");
}

#[test]
fn a_long_cell_with_two_short_edges_matches_the_image_sum() {
    let pot = fs(true);
    let cutoff = pot.table.cutoff;
    let cell = cube_axes(0.4 * cutoff, 0.4 * cutoff, 30.0 * cutoff);
    let spacing = face_spacings(&cell).unwrap();
    assert!(spacing[0] < cutoff && spacing[1] < cutoff && spacing[2] > 2.0 * cutoff);
    let positions = [0.0, 0.0, 0.1, 0.05, 0.02, 2.0];
    let z = [13, 28];
    let (eval, stress) = pot.force_stress(&positions, &z, &cell).unwrap();
    let want = brute(&pot, &positions, &z, &cell);
    let gap = gap(&eval, stress, want);
    eprintln!("long cell image gap {gap:.12e}");
    assert!(gap < IMAGE_GAP, "gap {gap}");
    assert_eq!(eval.forces, vec![0.0; 6]);
}

#[test]
fn an_open_cluster_ignores_the_cell() {
    let pot = fs(false);
    let positions = [0.0, 0.0, 0.0, 2.0, 0.0, 0.0];
    let z = [13, 13];
    let small = pot.force(&positions, &z, &cube(3.0)).unwrap();
    let wide = pot.force(&positions, &z, &cube(40.0)).unwrap();
    assert_eq!(small.energy, -2.0);
    assert_eq!(small, wide);
    let alone = pot.force(&[0.0; 3], &[13], &cube(3.0)).unwrap();
    assert_eq!(alone.energy, 0.0);
    assert_eq!(alone.forces, vec![0.0; 3]);
}

#[test]
fn two_atoms_on_one_point_are_refused_and_named() {
    let z = [13, 28, 13];
    let apart = [0.0, 0.0, 0.0, 2.0, 0.0, 0.0, 0.0, 2.1, 0.3];
    let cell = cube(6.0);
    for periodic in [false, true] {
        let pot = fs(periodic);
        let want = pot.force(&apart, &z, &cell).unwrap();
        for shift in [0.0, 6.0, -12.0] {
            if shift != 0.0 && !periodic {
                continue;
            }
            let mut together = apart;
            together[6] = 2.0 + shift;
            together[7] = 0.0;
            together[8] = 0.0;
            for _ in 0..2 {
                let failure = pot.force(&together, &z, &cell).unwrap_err().to_string();
                assert!(failure.contains("coincident atoms (1 and 2)"), "{failure}");
            }
        }
        assert_eq!(pot.force(&apart, &z, &cell).unwrap(), want);
    }
}

#[test]
fn copper_forces_and_stress_match_central_differences() {
    let pot = copper();
    let cutoff = pot.table().cutoff();
    let cell = [
        0.5 * cutoff,
        0.1 * cutoff,
        0.0,
        0.0,
        0.45 * cutoff,
        0.05 * cutoff,
        0.02 * cutoff,
        -0.03 * cutoff,
        0.55 * cutoff,
    ];
    assert!(
        face_spacings(&cell)
            .unwrap()
            .iter()
            .any(|s| *s <= 2.0 * cutoff)
    );
    let positions = [0.1, 0.2, 0.05, 0.4, -0.1, 0.2];
    let z = [29, 29];
    let (eval, stress) = pot.force_stress(&positions, &z, &cell).unwrap();
    let stress = stress.unwrap();
    let h = DIFFERENCE_STEP;
    let mut worst_force: f64 = 0.0;
    for i in 0..2 {
        for k in 0..3 {
            let mut plus = positions;
            let mut minus = positions;
            plus[3 * i + k] += h;
            minus[3 * i + k] -= h;
            let ep = pot.force(&plus, &z, &cell).unwrap().energy;
            let em = pot.force(&minus, &z, &cell).unwrap().energy;
            let numeric = -(ep - em) / (2.0 * h);
            let analytic = eval.forces[3 * i + k];
            let relative =
                (analytic - numeric).abs() / analytic.abs().max(numeric.abs()).max(1.0e-8);
            worst_force = worst_force.max(relative);
        }
    }
    eprintln!("copper image force FD worst relative {worst_force:.12e}");
    assert!(worst_force < DIFFERENCE_BOUND, "force {worst_force}");

    let one = [0.2, -0.1, 0.05];
    let (alone, alone_stress) = pot.force_stress(&one, &[29], &cell).unwrap();
    assert_eq!(alone.forces, vec![0.0; 3]);
    let alone_stress = alone_stress.unwrap();
    assert!(alone_stress.iter().any(|s| s.abs() > 0.0));
    let volume = det(&cell).abs();
    let mut worst_stress: f64 = 0.0;
    for (a, b) in [(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)] {
        let plus = strain_state(&one, &cell, a, b, h);
        let minus = strain_state(&one, &cell, a, b, -h);
        let ep = pot.force(&plus.0, &[29], &plus.1).unwrap().energy;
        let em = pot.force(&minus.0, &[29], &minus.1).unwrap().energy;
        let finite_difference = (ep - em) / (2.0 * h);
        let multiplicity = if a == b { 1.0 } else { 2.0 };
        let analytic = volume * multiplicity * alone_stress[3 * a + b];
        let relative = (analytic - finite_difference).abs()
            / analytic.abs().max(finite_difference.abs()).max(1.0e-8);
        worst_stress = worst_stress.max(relative);
    }
    eprintln!("copper self-image stress FD worst relative {worst_stress:.12e}");
    assert!(worst_stress < DIFFERENCE_BOUND, "stress {worst_stress}");
    let _ = stress;
}

fn strain_state(
    positions: &[f64],
    cell: &[f64; 9],
    a: usize,
    b: usize,
    amount: f64,
) -> (Vec<f64>, [f64; 9]) {
    let mut moved = positions.to_vec();
    for r in moved.as_chunks_mut::<3>().0 {
        let old = [r[0], r[1], r[2]];
        r[a] += amount * old[b];
        if a != b {
            r[b] += amount * old[a];
        }
    }
    let mut next = *cell;
    for row in next.as_chunks_mut::<3>().0 {
        let old = [row[0], row[1], row[2]];
        row[a] += amount * old[b];
        if a != b {
            row[b] += amount * old[a];
        }
    }
    (moved, next)
}

#[test]
fn one_copper_atom_matches_a_five_supercell() {
    let path =
        Path::new(env!("CARGO_MANIFEST_DIR")).join("../CppCore/tests/data/eam_table/Cu_u3.eam");
    let table = EamTable::open(&path, EamTableFormat::Funcfl).unwrap();
    let cutoff = table.cutoff();
    // `LATTICE` in `CppCore/tests/data/eam_table/make_vacancy_ref.py`.
    let lattice = 3.615;
    let half = lattice * 0.5;
    let primitive = [0.0, half, half, half, 0.0, half, half, half, 0.0];
    let repeats = 5_usize;
    let mut supercell = [0.0; 9];
    for (slot, value) in supercell.iter_mut().zip(primitive) {
        *slot = value * repeats as f64;
    }
    let small = face_spacings(&primitive).unwrap();
    let large = face_spacings(&supercell).unwrap();
    assert!(small.iter().any(|s| *s <= 2.0 * cutoff));
    assert!(large.iter().all(|s| *s > 2.0 * cutoff));
    let one = EamTablePotential::new(table.clone(), true).unwrap();
    let (single, single_stress) = one.force_stress(&[0.0; 3], &[29], &primitive).unwrap();
    assert_eq!(single.forces, vec![0.0; 3]);
    let mut positions = Vec::new();
    let mut z = Vec::new();
    for i in 0..repeats {
        for j in 0..repeats {
            for k in 0..repeats {
                for c in 0..3 {
                    positions.push(
                        i as f64 * primitive[c]
                            + j as f64 * primitive[3 + c]
                            + k as f64 * primitive[6 + c],
                    );
                }
                z.push(29);
            }
        }
    }
    let many = EamTablePotential::new(table, true).unwrap();
    let (eval, stress) = many.force_stress(&positions, &z, &supercell).unwrap();
    let scale = (repeats * repeats * repeats) as f64;
    let energy_gap = (eval.energy - scale * single.energy).abs();
    let mut stress_gap: f64 = 0.0;
    for (got, want) in stress.unwrap().iter().zip(single_stress.unwrap()) {
        stress_gap = stress_gap.max((got - want).abs());
    }
    let force_gap = eval
        .forces
        .iter()
        .fold(0.0_f64, |worst, f| worst.max(f.abs()));
    eprintln!(
        "fcc 1 vs 5x5x5 energy gap {energy_gap:.12e} stress gap {stress_gap:.12e} force gap {force_gap:.12e}"
    );
    assert!(energy_gap < IMAGE_GAP, "energy {energy_gap}");
    assert!(stress_gap < IMAGE_GAP, "stress {stress_gap}");
    assert!(force_gap < IMAGE_GAP, "force {force_gap}");
}

#[test]
fn a_skin_rebuilds_only_past_half_of_itself() {
    let cell = cube(3.0);
    let positions = [0.0, 0.0, 0.0, 1.0, 0.2, 0.1];
    let z = [13, 28];
    let bare = fs(true);
    let kept = fs(true).with_skin(1.0).unwrap();
    assert_eq!(kept.skin(), 1.0);
    let first = kept.force_stress(&positions, &z, &cell).unwrap();
    let plain = bare.force_stress(&positions, &z, &cell).unwrap();
    assert_eq!(first, plain);
    assert_eq!(kept.list_builds(), 1);
    assert!(!kept.list_reused());
    let second = kept.force(&positions, &z, &cell).unwrap();
    assert_eq!(second, first.0);
    assert_eq!(kept.list_builds(), 1);
    assert!(kept.list_reused());
    assert_eq!(kept.list_reuses(), 1);

    let half = 0.5;
    let mut on_the_limit = positions;
    on_the_limit[0] += half;
    let limited = kept.force(&on_the_limit, &z, &cell).unwrap();
    let fresh = fs(true).force(&on_the_limit, &z, &cell).unwrap();
    assert_eq!(limited, fresh);
    assert!(kept.list_reused());
    assert_eq!(kept.list_builds(), 1);

    let mut past = positions;
    past[0] += f64::from_bits(half.to_bits() + 1);
    let rebuilt = kept.force(&past, &z, &cell).unwrap();
    let fresh = fs(true).force(&past, &z, &cell).unwrap();
    assert_eq!(rebuilt, fresh);
    assert!(!kept.list_reused());
    assert_eq!(kept.list_builds(), 2);
}

#[test]
fn a_skin_of_zero_rebuilds_when_an_atom_moves() {
    let pot = fs(true).with_skin(0.0).unwrap();
    let cell = cube(3.0);
    let positions = [0.0, 0.0, 0.0, 1.0, 0.0, 0.0];
    let z = [13, 13];
    pot.force(&positions, &z, &cell).unwrap();
    pot.force(&positions, &z, &cell).unwrap();
    assert_eq!(pot.list_builds(), 1);
    assert!(pot.list_reused());
    let mut moved = positions;
    moved[0] = f64::from_bits(moved[0].to_bits() + 1);
    pot.force(&moved, &z, &cell).unwrap();
    assert!(!pot.list_reused());
    assert_eq!(pot.list_builds(), 2);
}

#[test]
fn a_new_cell_or_a_new_element_rebuilds_the_list() {
    let pot = fs(true).with_skin(1.0).unwrap();
    let positions = [0.0, 0.0, 0.0, 1.0, 0.2, 0.0];
    let cell = cube(3.0);
    pot.force(&positions, &[13, 13], &cell).unwrap();
    let mut other = cell;
    other[0] = f64::from_bits(other[0].to_bits() + 1);
    let changed = pot.force_stress(&positions, &[13, 13], &other).unwrap();
    let fresh = fs(true)
        .force_stress(&positions, &[13, 13], &other)
        .unwrap();
    assert_eq!(changed, fresh);
    assert!(!pot.list_reused());
    assert_eq!(pot.list_builds(), 2);
    let swapped = pot.force_stress(&positions, &[13, 28], &other).unwrap();
    let fresh = fs(true)
        .force_stress(&positions, &[13, 28], &other)
        .unwrap();
    assert_eq!(swapped, fresh);
    assert!(!pot.list_reused());
    assert_eq!(pot.list_builds(), 3);
}

#[test]
fn a_clone_starts_with_an_empty_list() {
    let pot = fs(true).with_skin(0.4).unwrap();
    let cell = cube(3.0);
    let positions = [0.0, 0.0, 0.0, 1.0, 0.0, 0.0];
    pot.force(&positions, &[13, 13], &cell).unwrap();
    let clone = pot.clone();
    assert_eq!(clone.skin(), 0.4);
    assert_eq!(clone.list_builds(), 0);
    assert_eq!(clone.list_reuses(), 0);
    assert!(!clone.list_reused());
    let answer = clone.force(&positions, &[13, 13], &cell).unwrap();
    assert_eq!(answer, pot.force(&positions, &[13, 13], &cell).unwrap());
    assert_eq!(clone.list_builds(), 1);
    assert_eq!(pot.list_builds(), 1);
}

#[test]
fn with_skin_drops_the_list_and_refuses_a_bad_length() {
    let pot = fs(false).with_skin(0.2).unwrap();
    let positions = [0.0, 0.0, 0.0, 2.0, 0.0, 0.0];
    pot.force(&positions, &[13, 13], &[0.0; 9]).unwrap();
    assert_eq!(pot.list_builds(), 1);
    let reset = pot.clone().with_skin(0.5).unwrap();
    assert_eq!(reset.list_builds(), 0);
    assert!(fs(false).with_skin(-1.0).is_err());
    assert!(fs(false).with_skin(f64::NAN).is_err());
    let answer = reset.force(&positions, &[13, 13], &[0.0; 9]).unwrap();
    assert_eq!(answer.energy, -2.0);
}

#[test]
fn a_skin_and_no_skin_agree_after_a_short_move() {
    let cell = [5.0, 0.2, 0.0, -0.3, 4.5, 0.1, 0.0, -0.2, 6.0];
    let positions = [0.2, 0.1, 0.0, 1.4, 0.3, 0.2, 2.0, 1.0, 0.4];
    let z = [13, 28, 13];
    let bare = fs(true);
    let kept = fs(true).with_skin(0.8).unwrap();
    assert_eq!(
        kept.force_stress(&positions, &z, &cell).unwrap(),
        bare.force_stress(&positions, &z, &cell).unwrap()
    );
    let mut moved = positions;
    moved[1] += 0.2;
    moved[5] -= 0.1;
    let kept_answer = kept.force_stress(&moved, &z, &cell).unwrap();
    let bare_answer = bare.force_stress(&moved, &z, &cell).unwrap();
    assert_eq!(kept_answer, bare_answer);
    assert!(kept.list_reused());
}

#[test]
fn empty_space_adds_no_bins() {
    let reach = 5.0;
    let wide = [
        ([300.0; 3], 32),
        ([3.0e3; 3], 4),
        ([1.0e9; 3], 1),
        ([10.0, 10.0, 3.0e3], 8),
        ([f64::MAX; 3], 2),
    ];
    for (widths, atoms) in wide {
        let edge = bin_edge(widths, atoms, reach).expect("more bins of one reach than atoms");
        assert!(edge > reach);
        assert!(bin_count(widths, edge) <= atoms as f64);
    }
    // The search picks the edge where the atoms fill the box, and where the
    // box has no extent.
    assert_eq!(bin_edge([50.0; 3], 1000, reach), None);
    assert_eq!(bin_edge([0.0; 3], 2, reach), None);
}

#[test]
fn a_few_atoms_keep_their_energy_in_a_wide_cell() {
    let pot = copper();
    let positions = [0.1, 0.2, 0.3, 2.4, 0.1, 0.4, 0.3, 2.6, 0.2, 1.9, 1.8, 2.1];
    let z = [29; 4];
    let near = pot.force(&positions, &z, &cube(30.0)).unwrap();
    for edge in [300.0, 3.0e3, 3.0e6] {
        let wide = pot.force(&positions, &z, &cube(edge)).unwrap();
        assert!(
            (wide.energy - near.energy).abs() < IMAGE_GAP,
            "edge {edge}: {} for {}",
            wide.energy,
            near.energy
        );
        for (got, want) in wide.forces.iter().zip(&near.forces) {
            assert!((got - want).abs() < IMAGE_GAP, "edge {edge}");
        }
    }
}

#[test]
fn a_far_atom_leaves_a_cluster_alone() {
    let pot = copper_with(false);
    let positions = [0.0, 0.0, 0.0, 2.5, 0.0, 0.0, 0.25, 2.25, 0.5];
    let near = pot.force(&positions, &[29; 3], &[0.0; 9]).unwrap();
    let alone = pot.force(&[0.0; 3], &[29], &[0.0; 9]).unwrap();
    for far in [1.0e2, 1.0e4, 1.0e9] {
        let mut all = positions.to_vec();
        all.extend([far, -far, far]);
        let got = pot.force(&all, &[29; 4], &[0.0; 9]).unwrap();
        assert!((got.energy - near.energy - alone.energy).abs() < IMAGE_GAP);
        assert_eq!(got.forces[..9], near.forces[..]);
        assert_eq!(got.forces[9..], [0.0; 3]);
    }
}

#[test]
fn a_cluster_keeps_its_bits_far_from_the_origin() {
    // Every coordinate is a multiple of 1/4 below 2^41, so the shift and the
    // differences are exact.
    let pot = copper_with(false);
    let positions = [0.0, 0.0, 0.0, 2.5, 0.0, 0.0, 0.25, 2.25, 0.5];
    let near = pot.force(&positions, &[29; 3], &[0.0; 9]).unwrap();
    let away = 2.0_f64.powi(40);
    let moved = positions.map(|x| x + away);
    assert_eq!(pot.force(&moved, &[29; 3], &[0.0; 9]).unwrap(), near);
}

#[test]
fn a_lattice_translation_of_an_atom_changes_nothing() {
    let pot = copper();
    let cutoff = pot.table().cutoff();
    let mut rng = Mix(0x0051_de0f_1e75);
    for kind in 0..3 {
        let cell = random_cell(&mut rng, 0.5 * cutoff, kind);
        let n = 5;
        let positions = random_positions(&mut rng, n, &cell);
        let z = vec![29; n];
        let (home, home_stress) = pot.force_stress(&positions, &z, &cell).unwrap();
        let mut moved = positions.clone();
        for atom in moved.as_chunks_mut::<3>().0 {
            for k in 0..3 {
                let steps = rng.below(5) as f64 - 2.0;
                for (x, edge) in atom.iter_mut().zip(row(&cell, k)) {
                    *x += steps * edge;
                }
            }
        }
        let (away, away_stress) = pot.force_stress(&moved, &z, &cell).unwrap();
        // Close random pairs carry energies far above one eV, so the bound is
        // relative to the largest number of the answer.
        let scale = home
            .forces
            .iter()
            .fold(home.energy.abs().max(1.0), |most, f| most.max(f.abs()));
        let want = (home.energy, home.forces, home_stress.unwrap());
        let gap = gap(&away, away_stress, want) / scale;
        eprintln!("kind {kind}: relative gap after translations {gap:.3e}, scale {scale:.3e}");
        assert!(gap < IMAGE_GAP, "kind {kind}: {gap}");
    }
}

/// The search and the evaluation round differently. The density of the
/// constant table is whole up to the cutoff, so one pair on the wrong side
/// changes the energy by a whole number.
#[test]
fn a_pair_at_the_cutoff_follows_the_evaluated_distance() {
    let pot = fs(true);
    let cutoff = pot.table.cutoff;
    let cell = [9.3, 0.4, 0.0, -0.3, 8.7, 0.2, 0.1, -0.2, 9.1];
    let lattice = Lattice::new(&cell).unwrap();
    let mut rng = Mix(0xc07_0ff);
    let (mut inside, mut outside) = (0, 0);
    for _ in 0..4000 {
        let from: Vec<f64> = (0..3).map(|_| 40.0 * (rng.unit() - 0.5)).collect();
        let mut way = [0.0; 3].map(|_| rng.unit() - 0.5);
        let length = dot(way, way).sqrt();
        let step = (rng.below(7) as f64 - 3.0) * f64::EPSILON;
        for v in &mut way {
            *v *= cutoff * (1.0 + step) / length;
        }
        let to = [from[0] + way[0], from[1] + way[1], from[2] + way[2]];
        let raw = [from[0] - to[0], from[1] - to[1], from[2] - to[2]];
        let mut want = 0;
        for h in -5..=5 {
            for k in -5..=5 {
                for l in -5..=5 {
                    let d = lattice.image(raw, [h, k, l]);
                    want += usize::from(dot(d, d) < cutoff * cutoff);
                }
            }
        }
        if want > 0 {
            inside += 1;
        } else {
            outside += 1;
        }
        let positions = [from[0], from[1], from[2], to[0], to[1], to[2]];
        let pairs = pot.pairs(&positions, &[13, 13], &cell).unwrap();
        assert_eq!(pairs.len(), want, "{positions:?}");
    }
    assert!(inside > 1000 && outside > 1000, "{inside} {outside}");
}

#[test]
fn a_call_that_finds_the_list_in_use_searches_for_itself() {
    let pot = copper();
    let cell = cube(6.0);
    let positions = [0.0, 0.0, 0.0, 2.5, 0.1, 0.0, 0.2, 2.6, 0.3];
    let want = copper().force(&positions, &[29; 3], &cell).unwrap();
    let held = pot.list();
    assert_eq!(pot.force(&positions, &[29; 3], &cell).unwrap(), want);
    assert_eq!((held.builds, held.reuses), (0, 0));
}

#[test]
fn threads_that_share_an_instance_get_their_own_answers() {
    let pot = copper().with_skin(0.3).unwrap();
    let cell = cube(6.0);
    let z = [29; 3];
    let geometry = |k: usize| {
        let x = 0.2 * k as f64;
        [0.0, 0.0, 0.0, 2.5 + x, 0.1, 0.0, 0.2, 2.6, 0.3 + x]
    };
    let want: Vec<EamEvaluation> = (0..4)
        .map(|k| copper().force(&geometry(k), &z, &cell).unwrap())
        .collect();
    std::thread::scope(|scope| {
        for (k, want) in want.iter().enumerate() {
            let pot = &pot;
            let positions = geometry(k);
            scope.spawn(move || {
                for _ in 0..200 {
                    assert_eq!(&pot.force(&positions, &z, &cell).unwrap(), want);
                }
            });
        }
    });
}

/// The rows of `change` times the rows of `cell`.
fn written_as(change: [[f64; 3]; 3], cell: &[f64; 9]) -> [f64; 9] {
    let mut out = [0.0; 9];
    for (r, n) in change.iter().enumerate() {
        for c in 0..3 {
            out[3 * r + c] = n[0] * cell[c] + n[1] * cell[3 + c] + n[2] * cell[6 + c];
        }
    }
    out
}

#[test]
fn a_slanted_cell_gives_the_result_of_its_short_vectors() {
    let pot = copper();
    let mut rng = Mix(0x51a7);
    let forms = [
        [[1.0, 0.0, 0.0], [2.0, 1.0, 0.0], [-1.0, 3.0, 1.0]],
        [[1.0, 0.0, 0.0], [17.0, 1.0, 0.0], [5.0, -11.0, 1.0]],
        [[0.0, 1.0, 0.0], [0.0, 40.0, 1.0], [1.0, 7.0, -3.0]],
        [[-1.0, 0.0, 0.0], [900.0, 1.0, 0.0], [31.0, -650.0, -1.0]],
    ];
    for _ in 0..20 {
        let mut short = [0.0; 9];
        for (k, v) in short.iter_mut().enumerate() {
            *v = 2.0 * (rng.unit() - 0.5) + if k % 4 == 0 { 4.5 + rng.unit() } else { 0.0 };
        }
        let positions: Vec<f64> = (0..4)
            .flat_map(|m| {
                let s = [
                    0.5 * f64::from(m & 1) + 0.1 * rng.unit(),
                    0.5 * f64::from(m >> 1) + 0.1 * rng.unit(),
                    0.5 * f64::from((m & 1) ^ (m >> 1)) + 0.1 * rng.unit(),
                ];
                [0, 1, 2].map(|c| s[0] * short[c] + s[1] * short[3 + c] + s[2] * short[6 + c])
            })
            .collect();
        let (want, stress) = pot.force_stress(&positions, &[29; 4], &short).unwrap();
        for form in forms {
            let cell = written_as(form, &short);
            let (got, got_stress) = pot.force_stress(&positions, &[29; 4], &cell).unwrap();
            assert!((got.energy - want.energy).abs() < 1e-7, "{form:?}");
            for (g, w) in got.forces.iter().zip(&want.forces) {
                assert!((g - w).abs() < 1e-6, "{form:?}: {g} {w}");
            }
            for (g, w) in got_stress.iter().flatten().zip(stress.iter().flatten()) {
                assert!((g - w).abs() < 1e-7, "{form:?}: {g} {w}");
            }
        }
    }
}

#[test]
fn a_cell_of_short_vectors_is_kept_as_written() {
    let half = 3.0_f64.sqrt() / 2.0;
    for cell in [
        [4.0, 0.0, 0.0, 2.0, 4.0 * half, 0.0, 0.0, 0.0, 6.5],
        [0.0, 1.8, 1.8, 1.8, 0.0, 1.8, 1.8, 1.8, 0.0],
        [9.3, 0.4, 0.0, -0.3, 8.7, 0.2, 0.1, -0.2, 9.1],
    ] {
        assert_eq!(shortest_vectors(&cell).unwrap(), cell);
    }
}

#[test]
fn a_cell_no_search_can_hold_is_refused() {
    let pot = copper();
    let refused = |cell: [f64; 9]| {
        pot.force(&[0.0, 0.0, 0.0], &[29], &cell)
            .unwrap_err()
            .to_string()
    };
    let mut cell = cube(4.0);
    cell[3] = 4.0e12;
    let why = refused(cell);
    assert!(why.contains("so slanted"), "{why}");
    let why = refused([1e-5, 0.0, 0.0, 0.0, 4.0, 0.0, 0.0, 0.0, 4.0]);
    assert!(why.contains("periodic images within the cutoff"), "{why}");
}
