// MIT License
// Copyright 2023--present rgpot developers

//! How `RpcClient` uses its connections.
//!
//! Calls that follow each other share a connection and its capability check.
//! A server that restarted, or closed an idle connection, costs a new
//! connection and no error. A server that goes away during a call fails that
//! call only. Threads that share one client each get the answer to their own
//! geometry.

mod rpc_echo;

use std::sync::atomic::Ordering;

use rgpot_core::tensor::rgpot_tensor_free;
use rgpot_core::types::rgpot_stress_out_t;
use rpc_echo::{call, empty_output, geometry, Running, FAIL, STOP};

#[test]
fn calls_share_one_connection_and_one_check() {
    let server = Running::start();
    let client = server.client();
    assert_eq!(server.counts.read(), (0, 0, 0));
    for i in 0..50 {
        call(&client, f64::from(i)).expect("call");
    }
    assert_eq!(server.counts.read(), (1, 1, 50));
}

#[test]
fn an_operation_is_checked_before_its_first_use_on_a_connection() {
    let server = Running::start();
    let client = server.client();
    let geometry = geometry(1.0);
    call(&client, 1.0).expect("forces");
    client.calculate_energy(&geometry.input).expect("energy");
    assert_eq!(server.counts.read(), (1, 1, 2));

    for _ in 0..2 {
        let mut output = empty_output();
        let mut stress = rgpot_stress_out_t::default();
        client
            .calculate_stress(&geometry.input, &mut output, &mut stress)
            .expect("stress");
        unsafe { rgpot_tensor_free(output.forces) };
        assert_eq!(stress.stress, [0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0]);
    }
    assert_eq!(server.counts.read(), (1, 2, 4));

    for _ in 0..2 {
        let product = client
            .calculate_hvp(&geometry.input, &[1.0, 2.0, 3.0, 4.0, 5.0, 6.0])
            .expect("product");
        assert_eq!(product, [3.0, 6.0, 9.0, 12.0, 15.0, 18.0]);
    }
    assert_eq!(server.counts.read(), (1, 3, 4));

    client.select_orbitals(40);
    let estimate = client.calculate_energy(&geometry.input).expect("energy");
    assert_eq!(
        estimate.energy,
        geometry.positions.iter().sum::<f64>() + 40.0
    );
    let product = client
        .calculate_hvp(&geometry.input, &[1.0; 6])
        .expect("product");
    assert_eq!(product, [43.0; 6]);
    let products = client
        .calculate_hvp_batch(std::slice::from_ref(&geometry.input), &[1.0; 6])
        .expect("batch of products");
    assert_eq!(products, product);
    assert_eq!(server.counts.connections.load(Ordering::SeqCst), 1);
}

#[test]
fn a_restarted_server_is_found_again() {
    let server = Running::start();
    let port = server.port;
    let client = server.client();
    call(&client, 1.0).expect("first server");
    drop(server);

    let error = call(&client, 2.0).expect_err("no server");
    assert!(error.contains("connection failed"), "{error}");

    let server = Running::on(port);
    for i in 0..3 {
        call(&client, f64::from(i)).expect("second server");
    }
    assert_eq!(server.counts.read(), (1, 1, 3));
}

#[test]
fn a_restart_between_two_calls_is_no_error() {
    let server = Running::start();
    let port = server.port;
    let client = server.client();
    call(&client, 1.0).expect("first server");
    drop(server);
    let server = Running::on(port);
    call(&client, 2.0).expect("second server");
    assert_eq!(server.counts.read(), (1, 1, 1));
}

#[test]
fn a_server_that_stops_during_a_call_fails_that_call_only() {
    let mut server = Running::start();
    let port = server.port;
    let client = server.client();
    call(&client, 1.0).expect("before");
    let error = call(&client, STOP).expect_err("the server stopped");
    assert!(error.contains("RPC call failed"), "{error}");
    server.wait();
    assert_eq!(server.counts.read(), (1, 1, 2), "the call is not repeated");

    let server = Running::on(port);
    call(&client, 2.0).expect("after");
    assert_eq!(server.counts.read(), (1, 1, 1));
}

#[test]
fn an_error_of_the_potential_leaves_the_client_usable() {
    let server = Running::start();
    let client = server.client();
    for i in 0..3 {
        let error = call(&client, FAIL).expect_err("the potential fails");
        assert!(error.contains("no answer for this geometry"), "{error}");
        call(&client, f64::from(i)).expect("next call");
    }
}

#[test]
fn threads_share_a_client() {
    const THREADS: usize = 8;
    const CALLS: usize = 200;
    let server = Running::start();
    let client = server.client();
    std::thread::scope(|scope| {
        for thread in 0..THREADS {
            let client = &client;
            scope.spawn(move || {
                for i in 0..CALLS {
                    call(client, (thread * CALLS + i) as f64).expect("call");
                }
            });
        }
    });
    let (connections, checks, calls) = server.counts.read();
    assert_eq!(calls, THREADS * CALLS);
    assert!(connections <= THREADS, "{connections} connections");
    assert_eq!(checks, connections);
}
