// MIT License
// Copyright 2023--present rgpot developers

//! A stochastic energy over the schema and the RPC client.
//!
//! `PotentialResult` carries one standard error of the energy, the effective
//! sample count behind it and a flag for a backend that returns no forces;
//! `Capabilities` says whether the energy is an estimate at all. A message
//! written before those members existed decodes to the defaults, and a
//! server that answers as the QMCPACK backend of potserv does is read by
//! `RpcClient::calculate_energy` and refused by the force call. One that
//! states an uncertainty beside its forces, as the Gaussian-process backend
//! does, is read by the force call.

use std::net::TcpListener;
use std::time::{Duration, Instant};

use capnp::capability::Promise;
use capnp::message::{Builder, ReaderOptions};
use capnp::serialize;
use capnp_rpc::{rpc_twoparty_capnp, twoparty, RpcSystem};
use futures::AsyncReadExt;
use rgpot_core::c_api::types::{rgpot_force_input_create, rgpot_force_input_free};
use rgpot_core::compat::{energy_is_stochastic, fill_compatibility, EnergyEstimate};
use rgpot_core::rpc::client::RpcClient;
use rgpot_core::tensor::rgpot_tensor_free;
use rgpot_core::types::{rgpot_force_input_t, rgpot_force_out_t};
use rgpot_core::Potentials_capnp::capabilities::Operation;
use rgpot_core::Potentials_capnp::{capabilities, potential, potential_result};

/// `(energy = -17.25, forces = [0.5, -0.25, 0.125])` encoded by the capnp
/// tool against CppCore/tests/fixtures/Potentials.pre-build-identity.capnp,
/// whose PotentialResult ends at ordinal 27.
const OLD_RESULT: [u8; 232] = [
    0x00, 0x00, 0x00, 0x00, 0x1c, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x07, 0x00, 0x11, 0x00,
    0x00, 0x00, 0x00, 0x00, 0x00, 0x40, 0x31, 0xc0, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
    0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
    0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
    0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x41, 0x00, 0x00, 0x00, 0x1d, 0x00, 0x00, 0x00,
    0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
    0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
    0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
    0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
    0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
    0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
    0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
    0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
    0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0xe0, 0x3f, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0xd0, 0xbf,
    0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0xc0, 0x3f,
];

/// `(backendName = "rgpot", available = true, operations = [energy,
/// forces])` encoded against the same older schema, whose Capabilities ends
/// at ordinal 17.
const OLD_CAPABILITIES: [u8; 128] = [
    0x00, 0x00, 0x00, 0x00, 0x0f, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x04, 0x00, 0x08, 0x00,
    0x00, 0x00, 0x00, 0x00, 0x01, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
    0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
    0x1d, 0x00, 0x00, 0x00, 0x32, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
    0x19, 0x00, 0x00, 0x00, 0x13, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
    0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
    0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
    0x72, 0x67, 0x70, 0x6f, 0x74, 0x00, 0x00, 0x00, 0x00, 0x00, 0x01, 0x00, 0x00, 0x00, 0x00, 0x00,
];

#[test]
fn a_result_without_the_new_fields_decodes_with_the_defaults() {
    let mut bytes = &OLD_RESULT[..];
    let message = serialize::read_message_from_flat_slice(&mut bytes, ReaderOptions::new())
        .expect("older PotentialResult");
    let result = message
        .get_root::<potential_result::Reader>()
        .expect("PotentialResult root");
    let forces = result.get_forces().expect("forces");
    assert_eq!(forces.iter().collect::<Vec<f64>>(), vec![0.5, -0.25, 0.125]);
    assert_eq!(result.get_engine_message().expect("message").len(), 0);
    assert_eq!(
        EnergyEstimate::from_result(result),
        EnergyEstimate {
            energy: -17.25,
            uncertainty: 0.0,
            samples: 0,
            forces_valid: true,
        }
    );
}

#[test]
fn capabilities_without_the_new_field_are_a_deterministic_backend() {
    let mut bytes = &OLD_CAPABILITIES[..];
    let message = serialize::read_message_from_flat_slice(&mut bytes, ReaderOptions::new())
        .expect("older Capabilities");
    let caps = message
        .get_root::<capabilities::Reader>()
        .expect("Capabilities root");
    assert_eq!(caps.get_backend_name().unwrap().to_str().unwrap(), "rgpot");
    assert_eq!(caps.get_operations().unwrap().len(), 2);
    assert!(!energy_is_stochastic(caps));
}

#[test]
fn the_new_fields_round_trip() {
    let mut message = Builder::new_default();
    {
        let mut result = message.init_root::<potential_result::Builder>();
        result.set_energy(-30.2125);
        result.set_energy_uncertainty(0.0063);
        result.set_energy_samples(31);
        result.set_forces_valid(false);
    }
    let encoded = serialize::write_message_to_words(&message);
    let mut bytes = encoded.as_slice();
    let reader = serialize::read_message_from_flat_slice(&mut bytes, ReaderOptions::new())
        .expect("read PotentialResult");
    let result = reader
        .get_root::<potential_result::Reader>()
        .expect("PotentialResult root");
    assert_eq!(result.get_forces().expect("forces").len(), 0);
    assert_eq!(
        EnergyEstimate::from_result(result),
        EnergyEstimate {
            energy: -30.2125,
            uncertainty: 0.0063,
            samples: 31,
            forces_valid: false,
        }
    );

    let mut message = Builder::new_default();
    message
        .init_root::<capabilities::Builder>()
        .set_energy_stochastic(true);
    let caps = message
        .get_root_as_reader::<capabilities::Reader>()
        .expect("Capabilities root");
    assert!(energy_is_stochastic(caps));
}

/// Answers as potserv does for the QMCPACK backend: the energy operation
/// only, a stochastic energy, and a result without forces.
#[derive(Clone)]
struct Noisy;

impl potential::Server for Noisy {
    fn get_capabilities(
        &mut self,
        _params: potential::GetCapabilitiesParams,
        mut results: potential::GetCapabilitiesResults,
    ) -> Promise<(), capnp::Error> {
        let mut caps = results.get().init_capabilities();
        caps.set_backend_name("rgpot");
        caps.set_available(true);
        caps.reborrow().init_operations(1).set(0, Operation::Energy);
        caps.set_energy_stochastic(true);
        fill_compatibility(caps);
        Promise::ok(())
    }

    fn calculate(
        &mut self,
        _params: potential::CalculateParams,
        mut results: potential::CalculateResults,
    ) -> Promise<(), capnp::Error> {
        let mut result = results.get().init_result();
        result.set_energy(-30.2125);
        result.set_energy_uncertainty(0.0063);
        result.set_energy_samples(31);
        result.set_forces_valid(false);
        Promise::ok(())
    }
}

/// Answers as potserv does for a Gaussian-process model: energy, forces and
/// the standard deviation of the energy.
#[derive(Clone)]
struct Fitted {
    deviation: f64,
}

impl potential::Server for Fitted {
    fn get_capabilities(
        &mut self,
        _params: potential::GetCapabilitiesParams,
        mut results: potential::GetCapabilitiesResults,
    ) -> Promise<(), capnp::Error> {
        let mut caps = results.get().init_capabilities();
        caps.set_backend_name("rgpot");
        caps.set_available(true);
        let mut operations = caps.reborrow().init_operations(2);
        operations.set(0, Operation::Energy);
        operations.set(1, Operation::Forces);
        fill_compatibility(caps);
        Promise::ok(())
    }

    fn calculate(
        &mut self,
        _params: potential::CalculateParams,
        mut results: potential::CalculateResults,
    ) -> Promise<(), capnp::Error> {
        let mut result = results.get().init_result();
        result.set_energy(-4.5);
        result.set_energy_uncertainty(self.deviation);
        result.init_forces(6);
        Promise::ok(())
    }
}

fn serve<S>(server: S) -> u16
where
    S: potential::Server + Clone + Send + 'static,
{
    let port = TcpListener::bind("127.0.0.1:0")
        .expect("bind")
        .local_addr()
        .expect("addr")
        .port();
    std::thread::spawn(move || {
        let runtime = tokio::runtime::Builder::new_current_thread()
            .enable_all()
            .build()
            .unwrap();
        let local = tokio::task::LocalSet::new();
        local.block_on(&runtime, async move {
            let listener = tokio::net::TcpListener::bind(("127.0.0.1", port))
                .await
                .unwrap();
            loop {
                let (stream, _) = listener.accept().await.unwrap();
                let _ = stream.set_nodelay(true);
                let (reader, writer) =
                    tokio_util::compat::TokioAsyncReadCompatExt::compat(stream).split();
                let network = twoparty::VatNetwork::new(
                    futures::io::BufReader::new(reader),
                    futures::io::BufWriter::new(writer),
                    rpc_twoparty_capnp::Side::Server,
                    Default::default(),
                );
                let client = capnp_rpc::new_client::<potential::Client, _>(server.clone());
                let system = RpcSystem::new(Box::new(network), Some(client.client));
                tokio::task::spawn_local(system);
            }
        });
    });
    let deadline = Instant::now() + Duration::from_secs(10);
    while std::net::TcpStream::connect(("127.0.0.1", port)).is_err() {
        assert!(Instant::now() < deadline, "server did not start");
        std::thread::sleep(Duration::from_millis(20));
    }
    port
}

/// Hands two hydrogen atoms in a cubic cell to `body`.
fn with_hydrogen(body: impl FnOnce(&rgpot_force_input_t)) {
    let mut positions = [0.0, 0.0, 0.0, 0.0, 0.0, 0.74];
    let mut numbers = [1, 1];
    let mut cell = [9.0, 0.0, 0.0, 0.0, 9.0, 0.0, 0.0, 0.0, 9.0];
    let mut input = unsafe {
        rgpot_force_input_create(
            numbers.len(),
            positions.as_mut_ptr(),
            numbers.as_mut_ptr(),
            cell.as_mut_ptr(),
        )
    };
    body(&input);
    unsafe { rgpot_force_input_free(&mut input) };
}

#[test]
fn the_client_reads_the_error_bar_of_an_energy_only_server() {
    let client = RpcClient::new("127.0.0.1", serve(Noisy)).expect("client");
    with_hydrogen(|input| {
        let estimate = client.calculate_energy(input).expect("energy");
        assert_eq!(
            estimate,
            EnergyEstimate {
                energy: -30.2125,
                uncertainty: 0.0063,
                samples: 31,
                forces_valid: false,
            }
        );

        // The force call requires the forces operation, which this server
        // does not serve, so it is refused before any calculate.
        let mut output = rgpot_force_out_t::default();
        let refused = client.calculate(input, &mut output).unwrap_err();
        assert!(
            refused.contains("operation Forces is not served"),
            "{refused}"
        );
        assert!(output.forces.is_null());
    });
}

#[test]
fn a_force_call_returns_the_square_of_the_stated_deviation() {
    for (deviation, variance) in [(0.25, 0.0625), (0.0, 0.0)] {
        let server = serve(Fitted { deviation });
        let client = RpcClient::new("127.0.0.1", server).expect("client");
        with_hydrogen(|input| {
            // The storage of the caller holds the variance of another call.
            let mut output = rgpot_force_out_t {
                variance: 7.0,
                ..Default::default()
            };
            client.calculate(input, &mut output).expect("forces");
            assert_eq!((output.energy, output.variance), (-4.5, variance));
            unsafe { rgpot_tensor_free(output.forces) };
        });
    }
}

#[test]
fn a_deviation_that_no_energy_can_have_fails_the_force_call() {
    for deviation in [f64::NAN, f64::INFINITY, -0.25] {
        let server = serve(Fitted { deviation });
        let client = RpcClient::new("127.0.0.1", server).expect("client");
        with_hydrogen(|input| {
            let mut output = rgpot_force_out_t::default();
            let refused = client.calculate(input, &mut output).unwrap_err();
            assert!(
                refused.contains(&format!("energy uncertainty of {deviation}")),
                "{refused}"
            );
            assert!(output.forces.is_null());
        });
    }
}
