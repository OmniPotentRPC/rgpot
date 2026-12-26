// MIT License
// Copyright 2023--present rgpot developers

//! Many geometries, or many Hessian products, in one call of the RPC
//! client. The answers are those of single calls in the order of the inputs,
//! over one connection, and a batch that fails names the geometry and writes
//! nothing.

mod rpc_echo;

use std::ffi::{CStr, CString};

use rgpot_core::c_api::rpc::{
    rgpot_rpc_calculate, rgpot_rpc_calculate_batch, rgpot_rpc_calculate_hvp,
    rgpot_rpc_calculate_hvp_batch, rgpot_rpc_client_free, rgpot_rpc_client_new, rgpot_rpc_client_t,
};
use rgpot_core::c_api::types::{rgpot_force_input_create, rgpot_force_input_free};
use rgpot_core::status::{rgpot_last_error, rgpot_status_t};
use rgpot_core::tensor::{rgpot_tensor_data, rgpot_tensor_free};
use rgpot_core::types::{rgpot_force_input_t, rgpot_force_out_t};
use rpc_echo::{Running, FAIL, STOP};

/// Geometries of one to seven atoms, more than a batch keeps in flight.
struct Systems {
    inputs: Vec<rgpot_force_input_t>,
    sizes: Vec<usize>,
    _storage: Vec<(Vec<f64>, Vec<i32>, Vec<f64>)>,
}

impl Systems {
    fn new(count: usize) -> Self {
        Self::with(count, |i| i as f64 + 1.0 / 3.0)
    }

    fn with(count: usize, first: impl Fn(usize) -> f64) -> Self {
        let mut systems = Self {
            inputs: Vec::new(),
            sizes: Vec::new(),
            _storage: Vec::new(),
        };
        for i in 0..count {
            let n = 1 + i % 7;
            let mut positions: Vec<f64> = (0..3 * n).map(|k| (i * 31 + k) as f64 / 7.0).collect();
            positions[0] = first(i);
            let mut numbers = vec![1; n];
            let mut cell = vec![9.0, 0.0, 0.0, 0.0, 9.0, 0.0, 0.0, 0.0, 9.0];
            systems.inputs.push(unsafe {
                rgpot_force_input_create(
                    n,
                    positions.as_mut_ptr(),
                    numbers.as_mut_ptr(),
                    cell.as_mut_ptr(),
                )
            });
            systems.sizes.push(n);
            systems._storage.push((positions, numbers, cell));
        }
        systems
    }

    fn directions(&self) -> Vec<f64> {
        let total: usize = self.sizes.iter().sum();
        (0..3 * total).map(|k| k as f64 / 11.0).collect()
    }
}

impl Drop for Systems {
    fn drop(&mut self) {
        for input in &mut self.inputs {
            unsafe { rgpot_force_input_free(input) };
        }
    }
}

struct Client(*mut rgpot_rpc_client_t);

impl Client {
    fn of(server: &Running) -> Self {
        let host = CString::new("127.0.0.1").unwrap();
        let client = unsafe { rgpot_rpc_client_new(host.as_ptr(), server.port) };
        assert!(!client.is_null());
        Self(client)
    }

    fn batch(&self, systems: &Systems, outputs: &mut [rgpot_force_out_t]) -> rgpot_status_t {
        unsafe {
            rgpot_rpc_calculate_batch(
                self.0,
                systems.inputs.as_ptr(),
                outputs.as_mut_ptr(),
                systems.inputs.len(),
            )
        }
    }
}

impl Drop for Client {
    fn drop(&mut self) {
        unsafe { rgpot_rpc_client_free(self.0) };
    }
}

fn empty(count: usize) -> Vec<rgpot_force_out_t> {
    (0..count).map(|_| rgpot_force_out_t::default()).collect()
}

fn take_forces(output: &rgpot_force_out_t, n: usize) -> Vec<f64> {
    let data = unsafe { rgpot_tensor_data(output.forces) } as *const f64;
    let forces = unsafe { std::slice::from_raw_parts(data, 3 * n) }.to_vec();
    unsafe { rgpot_tensor_free(output.forces) };
    forces
}

fn last_error() -> String {
    unsafe { CStr::from_ptr(rgpot_last_error()) }
        .to_string_lossy()
        .into_owned()
}

#[test]
fn a_batch_returns_what_single_calls_return() {
    let server = Running::start();
    let client = Client::of(&server);
    let systems = Systems::new(200);
    let mut outputs = empty(200);
    assert_eq!(
        client.batch(&systems, &mut outputs),
        rgpot_status_t::RGPOT_SUCCESS,
        "{}",
        last_error()
    );
    for (i, output) in outputs.iter().enumerate() {
        let mut single = rgpot_force_out_t::default();
        let status = unsafe { rgpot_rpc_calculate(client.0, &systems.inputs[i], &mut single) };
        assert_eq!(status, rgpot_status_t::RGPOT_SUCCESS);
        assert_eq!(output.energy.to_bits(), single.energy.to_bits());
        let n = systems.sizes[i];
        assert_eq!(take_forces(output, n), take_forces(&single, n));
    }
    assert_eq!(server.counts.read(), (1, 1, 400));
}

#[test]
fn a_batch_of_products_returns_what_single_products_return() {
    let server = Running::start();
    let client = Client::of(&server);
    let systems = Systems::new(150);
    let directions = systems.directions();
    let mut products = vec![0.0; directions.len()];
    let status = unsafe {
        rgpot_rpc_calculate_hvp_batch(
            client.0,
            systems.inputs.as_ptr(),
            directions.as_ptr(),
            products.as_mut_ptr(),
            systems.inputs.len(),
        )
    };
    assert_eq!(status, rgpot_status_t::RGPOT_SUCCESS, "{}", last_error());
    let mut start = 0;
    for (input, n) in systems.inputs.iter().zip(&systems.sizes) {
        let mut single = vec![0.0; 3 * n];
        let status = unsafe {
            rgpot_rpc_calculate_hvp(
                client.0,
                input,
                directions[start..].as_ptr(),
                single.as_mut_ptr(),
            )
        };
        assert_eq!(status, rgpot_status_t::RGPOT_SUCCESS);
        assert_eq!(products[start..start + 3 * n], single);
        start += 3 * n;
    }
    assert_eq!(server.counts.read().0, 1);
}

#[test]
fn a_failed_batch_names_the_geometry_and_writes_nothing() {
    let mut server = Running::start();
    let client = Client::of(&server);
    for (first, reason) in [
        (FAIL, "no answer for this geometry"),
        (STOP, "RPC call failed"),
    ] {
        let systems = Systems::with(100, |i| if i == 70 { first } else { 1.0 });
        let mut outputs = empty(100);
        assert_eq!(
            client.batch(&systems, &mut outputs),
            rgpot_status_t::RGPOT_RPC_ERROR
        );
        let error = last_error();
        assert!(
            error.starts_with("rgpot_rpc_calculate_batch: geometry "),
            "{error}"
        );
        assert!(error.contains(reason), "{error}");
        if first == FAIL {
            assert!(error.contains("geometry 70:"), "{error}");
            // The client still works.
            let systems = Systems::new(3);
            let mut outputs = empty(3);
            assert_eq!(
                client.batch(&systems, &mut outputs),
                rgpot_status_t::RGPOT_SUCCESS
            );
            for (output, n) in outputs.iter().zip(&systems.sizes) {
                take_forces(output, *n);
            }
        }
        assert!(outputs
            .iter()
            .all(|output| output.energy == 0.0 && output.forces.is_null()));
    }
    server.wait();
}

#[test]
fn a_malformed_batch_is_refused_without_a_connection() {
    let server = Running::start();
    let client = Client::of(&server);
    let mut systems = Systems::new(2);

    // Nothing to do.
    unsafe {
        assert_eq!(
            rgpot_rpc_calculate_batch(client.0, std::ptr::null(), std::ptr::null_mut(), 0),
            rgpot_status_t::RGPOT_SUCCESS
        );
        assert_eq!(
            rgpot_rpc_calculate_batch(client.0, systems.inputs.as_ptr(), std::ptr::null_mut(), 2),
            rgpot_status_t::RGPOT_INVALID_PARAMETER
        );
        assert_eq!(
            rgpot_rpc_calculate_hvp_batch(
                client.0,
                systems.inputs.as_ptr(),
                std::ptr::null(),
                std::ptr::null_mut(),
                2
            ),
            rgpot_status_t::RGPOT_INVALID_PARAMETER
        );
    }

    unsafe { rgpot_tensor_free(systems.inputs[1].atomic_numbers) };
    systems.inputs[1].atomic_numbers = std::ptr::null_mut();
    let mut outputs = empty(2);
    assert_eq!(
        client.batch(&systems, &mut outputs),
        rgpot_status_t::RGPOT_RPC_ERROR
    );
    let error = last_error();
    assert!(error.contains("geometry 1:"), "{error}");
    assert_eq!(server.counts.read(), (0, 0, 0));
}
