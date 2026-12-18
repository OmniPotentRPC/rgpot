// MIT License
// Copyright 2023--present rgpot developers

//! Zhou-Johnson-Wadley copper sampled into a setfl table.
//!
//! The pinned energies and forces are those of the analytic copper
//! evaluator of amsel on a 4 x 4 x 4 fcc cell at 3.615 Angstrom, its
//! vacancy, and a `<100>` dumbbell interstitial. Each force component agrees
//! with that evaluator to 7e-8 eV/Angstrom.

use rgpot_core::eam_table::{
    zhou_cu_embedding, zhou_cu_pair, zhou_cu_setfl, EamTable, EamTableFormat, EamTablePotential,
};

const A0: f64 = 3.615;

/// `n x n x n` conventional fcc cells, four atoms each, in the order the
/// pinned indices use: cells by x, then y, then z, and the basis in the
/// order (0,0,0), (1/2,1/2,0), (1/2,0,1/2), (0,1/2,1/2).
fn fcc(n: usize) -> (Vec<[f64; 3]>, [f64; 3]) {
    let cell = [n as f64 * A0; 3];
    let basis = [
        [0.0, 0.0, 0.0],
        [0.5, 0.5, 0.0],
        [0.5, 0.0, 0.5],
        [0.0, 0.5, 0.5],
    ];
    let mut positions = Vec::with_capacity(4 * n * n * n);
    for ix in 0..n {
        for iy in 0..n {
            for iz in 0..n {
                for b in &basis {
                    positions.push([
                        (ix as f64 + b[0]) * A0,
                        (iy as f64 + b[1]) * A0,
                        (iz as f64 + b[2]) * A0,
                    ]);
                }
            }
        }
    }
    (positions, cell)
}

fn potential() -> EamTablePotential {
    EamTablePotential::new(EamTable::zhou_cu().unwrap(), true).unwrap()
}

fn evaluate(
    potential: &EamTablePotential,
    positions: &[[f64; 3]],
    cell: [f64; 3],
) -> (f64, Vec<[f64; 3]>) {
    let flat: Vec<f64> = positions.iter().flatten().copied().collect();
    let z = vec![29; positions.len()];
    let box_matrix = [cell[0], 0.0, 0.0, 0.0, cell[1], 0.0, 0.0, 0.0, cell[2]];
    let answer = potential.force(&flat, &z, &box_matrix).unwrap();
    let forces = answer
        .forces
        .as_chunks::<3>()
        .0
        .iter()
        .map(|f| [f[0], f[1], f[2]])
        .collect();
    (answer.energy, forces)
}

fn force_square_sum(forces: &[[f64; 3]]) -> f64 {
    forces
        .iter()
        .flatten()
        .map(|component| component * component)
        .sum()
}

fn assert_force(force: [f64; 3], reference: [f64; 3]) {
    for axis in 0..3 {
        assert!(
            (force[axis] - reference[axis]).abs() < 7.0e-8,
            "force {force:?} differs from the analytic reference {reference:?}"
        );
    }
}

#[test]
fn the_table_is_one_copper_element_with_the_switch_cutoff() {
    let table = EamTable::zhou_cu().unwrap();
    assert_eq!(table.atomic_numbers(), &[29]);
    assert_eq!(table.cutoff(), 5.5);
    let text = zhou_cu_setfl();
    assert_eq!(
        EamTable::from_text(&text, EamTableFormat::Setfl)
            .unwrap()
            .cutoff(),
        5.5
    );
}

#[test]
fn the_switch_closes_the_pair_and_density_at_the_cutoff() {
    assert_eq!(zhou_cu_pair(0.2), (0.0, 0.0));
    assert_eq!(zhou_cu_pair(5.5), (0.0, 0.0));
    assert_eq!(zhou_cu_pair(f64::NAN), (0.0, 0.0));
    for r in [f64::NEG_INFINITY, -1.0, 0.0, 0.1, f64::INFINITY] {
        assert_eq!(zhou_cu_pair(r), (0.0, 0.0), "{r}");
    }
    let (phi_low, rho_low) = zhou_cu_pair(0.2 + 1.0e-9);
    assert!(phi_low.is_finite() && phi_low != 0.0 && rho_low > 0.0);
    let (phi, rho) = zhou_cu_pair(5.0);
    let (phi_in, rho_in) = zhou_cu_pair(5.0 - 1.0e-12);
    assert!((phi - phi_in).abs() < 1.0e-12 && (rho - rho_in).abs() < 1.0e-12);
    let (phi_end, rho_end) = zhou_cu_pair(5.5 - 1.0e-6);
    assert!(phi_end.abs() < 1.0e-12 && rho_end.abs() < 1.0e-12);
    // The embedding is continuous where its branches meet.
    for rho in [0.85 * 21.175871, 1.15 * 21.175871] {
        let below = zhou_cu_embedding(rho - 1.0e-9);
        let at = zhou_cu_embedding(rho);
        assert!((below - at).abs() < 1.0e-6, "{rho}: {below} {at}");
    }
}

#[test]
fn the_force_matches_a_finite_difference() {
    let (mut positions, cell) = fcc(4);
    positions[3][0] += 0.04;
    positions[7][1] -= 0.03;
    let potential = potential();
    let (_, forces) = evaluate(&potential, &positions, cell);
    let eps = 1.0e-5;
    let (atom, axis) = (3, 0);
    let mut plus = positions.clone();
    let mut minus = positions.clone();
    plus[atom][axis] += eps;
    minus[atom][axis] -= eps;
    let e_plus = evaluate(&potential, &plus, cell).0;
    let e_minus = evaluate(&potential, &minus, cell).0;
    let fd = -(e_plus - e_minus) / (2.0 * eps);
    assert!(
        (forces[atom][axis] - fd).abs() < 1.0e-4,
        "analytic {} finite-difference {fd}",
        forces[atom][axis]
    );
}

#[test]
fn bulk_vacancy_and_dumbbell_match_the_analytic_evaluator() {
    let (bulk, cell) = fcc(4);
    let potential = potential();
    let host = 168;

    let (bulk_energy, bulk_forces) = evaluate(&potential, &bulk, cell);
    assert!((bulk_energy - -906.224_573_285_796_5).abs() < 1.0e-7);
    let per_atom = bulk_energy / bulk.len() as f64;
    assert!((-3.62..-3.40).contains(&per_atom), "{per_atom}");
    assert!(
        bulk_forces
            .iter()
            .flatten()
            .map(|component| component.abs())
            .fold(0.0, f64::max)
            < 1.0e-7
    );

    let mut vacancy = bulk.clone();
    vacancy.remove(host);
    let (vacancy_energy, vacancy_forces) = evaluate(&potential, &vacancy, cell);
    assert!((vacancy_energy - -901.287_709_244_308).abs() < 1.0e-7);
    assert!((force_square_sum(&vacancy_forces) - 1.602_902_327_536_986_5).abs() < 1.0e-7);
    assert_force(
        vacancy_forces[168],
        [-0.250_863_014_041_313_5, -0.250_863_014_041_313_8, 0.0],
    );

    let mut dumbbell = bulk.clone();
    let site = dumbbell.remove(host);
    let half = 0.30 * A0;
    dumbbell.push([site[0] - half, site[1], site[2]]);
    dumbbell.push([site[0] + half, site[1], site[2]]);
    let (dumbbell_energy, dumbbell_forces) = evaluate(&potential, &dumbbell, cell);
    assert!((dumbbell_energy - -900.355_797_681_221_6).abs() < 1.0e-7);
    assert!((force_square_sum(&dumbbell_forces) - 362.936_776_581_140_6).abs() < 1.0e-7);
    assert_force(dumbbell_forces[255], [6.923_925_274_334_498, 0.0, 0.0]);
    assert_force(dumbbell_forces[256], [-6.923_925_274_334_496, 0.0, 0.0]);
}
