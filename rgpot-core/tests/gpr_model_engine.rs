// MIT License
// Copyright 2023--present rgpot developers

//! The fixed Gaussian-process model of a `GprParams` message through the
//! generic engine loader.
//!
//! The meson test `gpr_model_engine_rust_loader` runs these with `--ignored`
//! over the stand-in for libgpridge of the C++ tests. Every check holds for
//! gpridge itself too, so `GPRIDGE_LIBRARY` may name that library instead.

#![cfg(unix)]

use std::path::{Path, PathBuf};

use rgpot_core::c_api::types::{rgpot_force_input_create, rgpot_force_input_free};
use rgpot_core::engine::{EngineError, EnginePotential, EngineRequest, RgpotEngineAbiStamp};
use rgpot_core::status::rgpot_status_t;
use rgpot_core::tensor::{rgpot_tensor_data, rgpot_tensor_free};
use rgpot_core::types::rgpot_force_out_t;
use rgpot_core::Potentials_capnp::gpr_params;

const NUMBERS: [i32; 3] = [8, 1, 6];
const BASE: [f64; 9] = [0.0, 0.0, 0.0, 1.1, 0.2, 0.0, -0.4, 1.3, 0.1];
const CELL: [f64; 9] = [20.0, 0.0, 0.0, 0.0, 20.0, 0.0, 0.0, 0.0, 20.0];

/// `BASE` with every coordinate moved by up to 0.1 Angstrom. No two values of
/// `seed` give the same geometry.
fn displaced(seed: usize) -> [f64; 9] {
    std::array::from_fn(|k| {
        BASE[k] + 0.1 * rgsafemath_core::sin_certified(1.7 * (9 * seed + k) as f64)
    })
}

/// Three atoms joined by springs: the energy in eV, 2 (r - 1.2)^2 for every
/// pair at distance r, and dE/dR.
fn springs(x: &[f64; 9]) -> (f64, [f64; 9]) {
    let mut energy = 0.0;
    let mut gradient = [0.0; 9];
    for (i, j) in [(0, 1), (0, 2), (1, 2)] {
        let apart: [f64; 3] = std::array::from_fn(|axis| x[3 * i + axis] - x[3 * j + axis]);
        let r = apart.iter().map(|d| d * d).sum::<f64>().sqrt();
        energy += 2.0 * (r - 1.2).powi(2);
        for (axis, d) in apart.into_iter().enumerate() {
            let part = 4.0 * (r - 1.2) * d / r;
            gradient[3 * i + axis] += part;
            gradient[3 * j + axis] -= part;
        }
    }
    (energy, gradient)
}

/// A NumPy array file, format version 1.0.
fn npy(kind: &str, shape: &str, values: impl IntoIterator<Item = [u8; 8]>) -> Vec<u8> {
    let mut header = format!("{{'descr': '{kind}', 'fortran_order': False, 'shape': {shape}, }}");
    // The data start at a multiple of 64 bytes, after ten bytes of prefix.
    let length = (header.len() + 11).next_multiple_of(64) - 10;
    header.push_str(&" ".repeat(length - header.len() - 1));
    header.push('\n');
    let mut out = b"\x93NUMPY\x01\x00".to_vec();
    out.extend((length as u16).to_le_bytes());
    out.extend(header.bytes());
    out.extend(values.into_iter().flatten());
    out
}

/// The checksum of ZIP, bit by bit.
fn crc32(bytes: &[u8]) -> u32 {
    !bytes.iter().fold(u32::MAX, |crc, &byte| {
        (0..8).fold(crc ^ u32::from(byte), |crc, _| {
            (crc >> 1) ^ (0xedb8_8320 * (crc & 1))
        })
    })
}

/// A ZIP archive of stored members, as `numpy.savez` writes it.
fn npz(members: &[(&str, Vec<u8>)]) -> Vec<u8> {
    let mut out = Vec::new();
    let mut directory = Vec::new();
    for (name, data) in members {
        let name = format!("{name}.npy");
        let start = out.len() as u32;
        // What a member's own header and its directory entry share: version,
        // flags, method, time, date, checksum, both sizes, both name lengths.
        let mut shared = Vec::new();
        for field in [20_u16, 0, 0, 0, 0x21] {
            shared.extend(field.to_le_bytes());
        }
        for field in [crc32(data), data.len() as u32, data.len() as u32] {
            shared.extend(field.to_le_bytes());
        }
        for field in [name.len() as u16, 0] {
            shared.extend(field.to_le_bytes());
        }
        out.extend(b"PK\x03\x04");
        out.extend(&shared);
        out.extend(name.bytes());
        out.extend(data);
        directory.extend(b"PK\x01\x02\x14\x00");
        directory.extend(&shared);
        // No comment, disk 0, no attributes.
        directory.extend([0; 10]);
        directory.extend(start.to_le_bytes());
        directory.extend(name.bytes());
    }
    let start = out.len() as u32;
    out.extend(&directory);
    out.extend(b"PK\x05\x06\0\0\0\0");
    for field in [members.len() as u16; 2] {
        out.extend(field.to_le_bytes());
    }
    for field in [directory.len() as u32, start] {
        out.extend(field.to_le_bytes());
    }
    out.extend([0; 2]);
    out
}

/// Writes `count` rows of `springs` as a training archive.
fn write_rows(path: &Path, count: usize) {
    let rows: Vec<_> = (0..count).map(displaced).collect();
    let (energies, gradients): (Vec<_>, Vec<_>) = rows.iter().map(springs).unzip();
    let bytes = |values: &[[f64; 9]]| -> Vec<[u8; 8]> {
        values.iter().flatten().map(|x| x.to_le_bytes()).collect()
    };
    let matrix = format!("({count}, 9)");
    let archive = npz(&[
        ("R", npy("<f8", &matrix, bytes(&rows))),
        (
            "E",
            npy(
                "<f8",
                &format!("({count},)"),
                energies.iter().map(|x| x.to_le_bytes()),
            ),
        ),
        ("G", npy("<f8", &matrix, bytes(&gradients))),
        (
            "atomic_numbers",
            npy("<i8", "(3,)", NUMBERS.map(|z| i64::from(z).to_le_bytes())),
        ),
    ]);
    std::fs::write(path, archive).expect("write the training archive");
}

/// The engine library over a `GprParams` message. The message names no
/// library, so the engine finds the one of `GPRIDGE_LIBRARY`.
fn load(fill: impl FnOnce(gpr_params::Builder<'_>)) -> Result<EnginePotential, EngineError> {
    let library = std::env::var_os("RGPOT_TEST_GPR_MODEL_ENGINE")
        .map(PathBuf::from)
        .expect("RGPOT_TEST_GPR_MODEL_ENGINE names a built libgpr_model_engine");
    let mut message = capnp::message::Builder::new_default();
    fill(message.init_root::<gpr_params::Builder>());
    let words = capnp::serialize::write_message_to_words(&message);
    unsafe { EnginePotential::load(&library, &words) }
}

fn at<'a>(positions: &'a [f64], atomic_numbers: &'a [i32]) -> EngineRequest<'a> {
    EngineRequest {
        positions,
        atomic_numbers,
        box_matrix: &CELL,
    }
}

#[test]
#[ignore = "needs RGPOT_TEST_GPR_MODEL_ENGINE and GPRIDGE_LIBRARY"]
fn a_model_fitted_to_an_archive_answers_through_the_rust_loader() {
    let scratch = tempfile::tempdir().expect("scratch directory");
    let rows = scratch.path().join("rows.npz");
    write_rows(&rows, 6);
    let mut engine = load(|params| {
        params
            .init_model()
            .set_training_path(rows.to_str().expect("path is text"));
    })
    .expect("the host loads the model");
    assert_eq!(engine.abi_stamp(), RgpotEngineAbiStamp::HOST);
    let caps = engine.caps().expect("caps");
    assert!(caps.analytic_hvp && caps.batched && !caps.periodic);

    let queries = [displaced(6), displaced(7)];
    let answers = queries.map(|x| {
        let answer = engine
            .force_with_variance(&at(&x, &NUMBERS), None)
            .expect("energy, forces and variance");
        assert!(answer.variance > 0.0, "variance {}", answer.variance);
        let plain = engine.force(&at(&x, &NUMBERS)).expect("force");
        assert_eq!(
            (plain.energy, &plain.forces),
            (answer.energy, &answer.forces)
        );
        answer
    });
    assert_ne!(answers[0].variance, answers[1].variance);
    let batch = engine
        .force_batch_with_variance(&NUMBERS, &queries.concat(), &[CELL; 2].concat(), None)
        .expect("batch");
    assert_eq!(batch, answers);

    // The error of a central difference grows with the square of its step, so
    // the quotients over h and 2h differ by three times the error of the
    // first. Half of that leaves room for the next order of h, and the last
    // term for energies that rounding moves by 1e-11 eV.
    let step = 0.02;
    for (k, force) in answers[0].forces.iter().enumerate() {
        let mut quotient = |h: f64| {
            let mut energy = |offset: f64| {
                let mut x = queries[0];
                x[k] += offset;
                engine
                    .force(&at(&x, &NUMBERS))
                    .expect("near geometry")
                    .energy
            };
            (energy(h) - energy(-h)) / (2.0 * h)
        };
        let (fine, coarse) = (quotient(step), quotient(2.0 * step));
        assert!(
            (force + fine).abs() <= 0.5 * (coarse - fine).abs() + 1e-11 / step,
            "force {k} is {force}, and dE/dx is {fine} over {step} and {coarse} over twice that"
        );
    }

    // An element the rows do not hold is an error, and not a number.
    let error = engine.force(&at(&queries[0], &[8, 1, 7])).unwrap_err();
    assert!(
        matches!(&error, EngineError::Recoverable { message, .. }
            if message.contains("atom 2 is N, which is not in the training set")),
        "{error}"
    );

    let potential = engine.into_potential();
    let (mut x, mut numbers, mut cell) = (queries[0], NUMBERS, CELL);
    let mut input = unsafe {
        rgpot_force_input_create(
            numbers.len(),
            x.as_mut_ptr(),
            numbers.as_mut_ptr(),
            cell.as_mut_ptr(),
        )
    };
    let mut output = rgpot_force_out_t::default();
    let status = unsafe { potential.calculate(&input, &mut output) };
    assert_eq!(status, rgpot_status_t::RGPOT_SUCCESS);
    let forces =
        unsafe { std::slice::from_raw_parts(rgpot_tensor_data(output.forces).cast::<f64>(), 9) };
    assert_eq!(
        (output.energy, output.variance, forces),
        (
            answers[0].energy,
            answers[0].variance,
            &answers[0].forces[..]
        )
    );
    unsafe {
        rgpot_tensor_free(output.forces);
        rgpot_force_input_free(&mut input);
    }
}

#[test]
#[ignore = "needs RGPOT_TEST_GPR_MODEL_ENGINE"]
fn a_message_that_names_an_oracle_gets_no_engine() {
    let error = load(|params| {
        params.init_oracle().init_builtin().set_name("morse");
    })
    .err()
    .expect("the engine serves a fixed model");
    assert!(
        matches!(&error, EngineError::Create(why)
            if why.contains("the gpr arm sets oracle, and rgpot serves the fixed model")),
        "{error}"
    );
}
