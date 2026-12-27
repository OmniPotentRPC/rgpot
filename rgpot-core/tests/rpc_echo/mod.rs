// MIT License
// Copyright 2023--present rgpot developers

//! A server for the tests of the RPC client's connections. It counts what
//! reaches it and can be stopped, from outside or by a call.

#![allow(dead_code)]

use std::cell::RefCell;
use std::net::TcpListener;
use std::rc::Rc;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Arc;
use std::thread::JoinHandle;

use capnp::capability::Promise;
use capnp_rpc::{pry, rpc_twoparty_capnp, twoparty, RpcSystem};
use futures::AsyncReadExt;
use rgpot_core::c_api::types::{rgpot_force_input_create, rgpot_force_input_free};
use rgpot_core::rpc::client::RpcClient;
use rgpot_core::tensor::{rgpot_tensor_data, rgpot_tensor_free};
use rgpot_core::types::{rgpot_force_input_t, rgpot_force_out_t};
use rgpot_core::Potentials_capnp::capabilities::Operation;
use rgpot_core::Potentials_capnp::{force_input, potential, potential_result};
use tokio::sync::oneshot;

/// A first coordinate that makes the server stop in the middle of the call.
pub const STOP: f64 = -1000.0;
/// A first coordinate that makes the call fail.
pub const FAIL: f64 = -2000.0;
/// A first coordinate whose result carries [`SAID`].
pub const SAY: f64 = 3000.0;
/// What the engines of this server say.
pub const SAID: &str = "onec: ok (state not guarded)\ntwoc: second";

#[derive(Default)]
pub struct Counts {
    pub connections: AtomicUsize,
    pub checks: AtomicUsize,
    pub calls: AtomicUsize,
}

impl Counts {
    pub fn read(&self) -> (usize, usize, usize) {
        (
            self.connections.load(Ordering::SeqCst),
            self.checks.load(Ordering::SeqCst),
            self.calls.load(Ordering::SeqCst),
        )
    }
}

pub type Stop = Rc<RefCell<Option<oneshot::Sender<()>>>>;

/// The energy is the sum of the coordinates plus the orbital key, and each
/// force is twice the coordinate. A Hessian product is three times the
/// direction plus the orbital key.
#[derive(Clone)]
pub struct Echo {
    counts: Arc<Counts>,
    stop: Stop,
}

impl Echo {
    fn answer(
        &self,
        fip: force_input::Reader<'_>,
        mut result: potential_result::Builder<'_>,
    ) -> Promise<(), capnp::Error> {
        self.counts.calls.fetch_add(1, Ordering::SeqCst);
        let positions: Vec<f64> = pry!(fip.get_pos()).iter().collect();
        if positions[0] == STOP {
            if let Some(stop) = self.stop.borrow_mut().take() {
                let _ = stop.send(());
            }
            return Promise::from_future(std::future::pending());
        }
        if positions[0] == FAIL {
            return Promise::err(capnp::Error::failed("no answer for this geometry".into()));
        }
        result.set_energy(positions.iter().sum::<f64>() + fip.get_orbital_key() as f64);
        if positions[0] == SAY {
            result.set_engine_message(SAID);
        }
        let mut forces = result.reborrow().init_forces(positions.len() as u32);
        for (i, x) in positions.iter().enumerate() {
            forces.set(i as u32, 2.0 * x);
        }
        if fip.get_want_stress() {
            let mut stress = result.init_stress(9);
            for i in 0..9 {
                stress.set(i, f64::from(i));
            }
        }
        Promise::ok(())
    }
}

impl potential::Server for Echo {
    fn get_capabilities(
        &mut self,
        _: potential::GetCapabilitiesParams,
        mut results: potential::GetCapabilitiesResults,
    ) -> Promise<(), capnp::Error> {
        self.counts.checks.fetch_add(1, Ordering::SeqCst);
        rgpot_core::compat::describe_server_serving(
            results.get().init_capabilities(),
            &[
                Operation::HessianVector,
                Operation::Stress,
                Operation::Hessian,
            ],
        );
        Promise::ok(())
    }

    fn calculate(
        &mut self,
        params: potential::CalculateParams,
        mut results: potential::CalculateResults,
    ) -> Promise<(), capnp::Error> {
        let fip = pry!(pry!(params.get()).get_fip());
        self.answer(fip, results.get().init_result())
    }

    fn calculate_hessian(
        &mut self,
        params: potential::CalculateHessianParams,
        mut results: potential::CalculateHessianResults,
    ) -> Promise<(), capnp::Error> {
        let fip = pry!(pry!(params.get()).get_fip());
        let dimension = pry!(fip.get_pos()).len();
        let mut result = results.get().init_result();
        result.reborrow().init_hessian(dimension * dimension);
        self.answer(fip, result)
    }

    fn calculate_hvp(
        &mut self,
        params: potential::CalculateHvpParams,
        mut results: potential::CalculateHvpResults,
    ) -> Promise<(), capnp::Error> {
        let params = pry!(params.get());
        let direction = pry!(params.get_direction());
        let key = pry!(params.get_fip()).get_orbital_key() as f64;
        let mut product = results.get().init_product(direction.len());
        for (i, x) in direction.iter().enumerate() {
            product.set(i as u32, 3.0 * x + key);
        }
        Promise::ok(())
    }
}

/// A server on a thread of its own. Stopping it closes its connections.
pub struct Running {
    pub port: u16,
    pub counts: Arc<Counts>,
    stop: Option<oneshot::Sender<()>>,
    thread: Option<JoinHandle<()>>,
}

impl Running {
    pub fn start() -> Self {
        Self::on(0)
    }

    pub fn on(port: u16) -> Self {
        let listener = TcpListener::bind(("127.0.0.1", port)).expect("bind");
        listener.set_nonblocking(true).expect("nonblocking");
        let port = listener.local_addr().expect("address").port();
        let counts = Arc::new(Counts::default());
        let (stop, stopped) = oneshot::channel();
        let seen = counts.clone();
        let thread = std::thread::spawn(move || {
            let runtime = tokio::runtime::Builder::new_current_thread()
                .enable_all()
                .build()
                .expect("runtime");
            let (from_call, stopped_by_call) = oneshot::channel();
            let echo = Echo {
                counts: seen,
                stop: Rc::new(RefCell::new(Some(from_call))),
            };
            tokio::task::LocalSet::new().block_on(&runtime, async move {
                let listener = tokio::net::TcpListener::from_std(listener).expect("listener");
                let accept = async {
                    loop {
                        let (stream, _) = listener.accept().await.expect("accept");
                        echo.counts.connections.fetch_add(1, Ordering::SeqCst);
                        stream.set_nodelay(true).expect("nodelay");
                        let (reader, writer) =
                            tokio_util::compat::TokioAsyncReadCompatExt::compat(stream).split();
                        let network = twoparty::VatNetwork::new(
                            futures::io::BufReader::new(reader),
                            futures::io::BufWriter::new(writer),
                            rpc_twoparty_capnp::Side::Server,
                            Default::default(),
                        );
                        let server: potential::Client = capnp_rpc::new_client(echo.clone());
                        tokio::task::spawn_local(RpcSystem::new(
                            Box::new(network),
                            Some(server.client),
                        ));
                    }
                };
                tokio::select! {
                    () = accept => {}
                    _ = stopped => {}
                    _ = stopped_by_call => {}
                }
            });
        });
        Self {
            port,
            counts,
            stop: Some(stop),
            thread: Some(thread),
        }
    }

    pub fn client(&self) -> RpcClient {
        RpcClient::new("127.0.0.1", self.port).expect("client")
    }

    pub fn wait(&mut self) {
        if let Some(thread) = self.thread.take() {
            thread.join().expect("server thread");
        }
    }
}

impl Drop for Running {
    fn drop(&mut self) {
        if let Some(stop) = self.stop.take() {
            let _ = stop.send(());
        }
        self.wait();
    }
}

pub struct Geometry {
    pub positions: [f64; 6],
    numbers: [i32; 2],
    cell: [f64; 9],
    pub input: rgpot_force_input_t,
}

pub fn geometry(first: f64) -> Box<Geometry> {
    let mut geometry = Box::new(Geometry {
        positions: [first, 0.5, 0.25, 1.5, -2.0, 3.0],
        numbers: [1, 1],
        cell: [9.0, 0.0, 0.0, 0.0, 9.0, 0.0, 0.0, 0.0, 9.0],
        input: rgpot_force_input_t {
            positions: std::ptr::null_mut(),
            atomic_numbers: std::ptr::null_mut(),
            box_matrix: std::ptr::null_mut(),
        },
    });
    geometry.input = unsafe {
        rgpot_force_input_create(
            2,
            geometry.positions.as_mut_ptr(),
            geometry.numbers.as_mut_ptr(),
            geometry.cell.as_mut_ptr(),
        )
    };
    geometry
}

impl Drop for Geometry {
    fn drop(&mut self) {
        unsafe { rgpot_force_input_free(&mut self.input) };
    }
}

pub fn empty_output() -> rgpot_force_out_t {
    rgpot_force_out_t::default()
}

/// Call the server and check that the answer belongs to this geometry.
pub fn call(client: &RpcClient, first: f64) -> Result<(), String> {
    let geometry = geometry(first);
    let mut output = empty_output();
    client.calculate(&geometry.input, &mut output)?;
    assert_eq!(output.energy, geometry.positions.iter().sum::<f64>());
    let forces = unsafe {
        std::slice::from_raw_parts(rgpot_tensor_data(output.forces) as *const f64, 6).to_vec()
    };
    unsafe { rgpot_tensor_free(output.forces) };
    assert_eq!(forces, geometry.positions.map(|x| 2.0 * x));
    Ok(())
}
