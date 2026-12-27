// MIT License
// Copyright 2023--present rgpot developers

//! What an engine library said with a result, at the RPC client: with every
//! kind of calculation, for each geometry of a batch, and nothing of an
//! earlier calculation.

mod rpc_echo;

use std::ffi::CStr;

use rgpot_core::c_api::rpc::rgpot_rpc_engine_message;
use rgpot_core::rpc::engine_message::engine_message;
use rgpot_core::tensor::rgpot_tensor_free;
use rgpot_core::types::{rgpot_force_input_t, rgpot_force_out_t, rgpot_stress_out_t};
use rpc_echo::{call, empty_output, geometry, Running, FAIL, SAID, SAY};

fn in_c(geometry: usize) -> String {
    unsafe { CStr::from_ptr(rgpot_rpc_engine_message(geometry)) }
        .to_str()
        .expect("UTF-8")
        .to_owned()
}

#[test]
fn a_result_brings_the_message_of_its_engine() {
    let server = Running::start();
    let client = server.client();
    assert_eq!(engine_message(0), "");

    call(&client, SAY).expect("forces");
    assert_eq!(engine_message(0), SAID);
    assert_eq!(in_c(0), SAID);
    assert_eq!(engine_message(1), "");
    std::thread::spawn(|| assert_eq!(engine_message(0), ""))
        .join()
        .expect("another thread has none");

    // Neither an answer without a message nor a failure leaves the old one.
    call(&client, 1.0).expect("forces");
    assert_eq!(in_c(0), "");
    call(&client, SAY).expect("forces");
    call(&client, FAIL).expect_err("no answer");
    assert_eq!(engine_message(0), "");
}

#[test]
fn every_kind_of_result_brings_the_message() {
    let server = Running::start();
    let client = server.client();
    let geometry = geometry(SAY);

    client.calculate_energy(&geometry.input).expect("energy");
    assert_eq!(engine_message(0), SAID);

    client
        .calculate_hvp(&geometry.input, &[1.0; 6])
        .expect("product");
    assert_eq!(engine_message(0), "", "a product has no message");

    client.calculate_hessian(&geometry.input).expect("Hessian");
    assert_eq!(engine_message(0), SAID);
    client
        .calculate_hvp_batch(&[], &[])
        .expect("an empty batch");
    assert_eq!(engine_message(0), "");

    let mut output = empty_output();
    let mut stress = rgpot_stress_out_t::default();
    client
        .calculate_stress(&geometry.input, &mut output, &mut stress)
        .expect("stress");
    unsafe { rgpot_tensor_free(output.forces) };
    assert_eq!(engine_message(0), SAID);
}

#[test]
fn a_batch_keeps_the_message_of_each_geometry() {
    let server = Running::start();
    let client = server.client();
    let geometries: Vec<_> = [1.0, SAY, 2.0, SAY].map(geometry).into();
    let inputs: Vec<rgpot_force_input_t> = geometries
        .iter()
        .map(|g| rgpot_force_input_t {
            positions: g.input.positions,
            atomic_numbers: g.input.atomic_numbers,
            box_matrix: g.input.box_matrix,
        })
        .collect();
    let mut outputs: Vec<rgpot_force_out_t> = inputs.iter().map(|_| empty_output()).collect();
    client
        .calculate_batch(&inputs, &mut outputs)
        .expect("batch");
    for output in &outputs {
        unsafe { rgpot_tensor_free(output.forces) };
    }
    let messages: Vec<String> = (0..5).map(engine_message).collect();
    assert_eq!(messages, ["", SAID, "", SAID, ""]);
}
