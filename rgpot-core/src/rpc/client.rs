// MIT License
// Copyright 2023--present rgpot developers

//! Blocking RPC client for the Cap'n Proto `Potential` interface.
//!
//! The client is called synchronously, from Rust and through the C API. It
//! keeps its connections between calls (see `connection.rs`), and
//! several threads may call one client at the same time.
//!
//! ## DLPack Integration
//!
//! Input tensors are read from `DLManagedTensorVersioned` pointers (CPU only
//! for RPC — GPU tensors would need a device-to-host copy first).  The
//! response forces are wrapped in an **owning** DLPack tensor so the caller
//! can free them via `rgpot_tensor_free`.

use std::future::Future;
use std::sync::{Mutex, PoisonError};
use std::task::Poll;

use capnp::Error as CapnpError;
use dlpk::sys::DLDeviceType;
use futures::stream::{self, StreamExt, TryStreamExt};

use crate::compat::{EnergyEstimate, Expectation};
use crate::rpc::connection::{CallError, Pool};
use crate::rpc::engine_message;
use crate::rpc::schema::capabilities::Operation;
use crate::rpc::schema::{force_input, potential};
use crate::tensor::{copy_f64_tensor, copy_i32_tensor, create_owned_f64_tensor};
use crate::types::{rgpot_force_input_t, rgpot_force_out_t, rgpot_stress_out_t};

/// RPC client of a remote rgpot server.
///
/// A connection is opened by the first call and serves the calls after it. A
/// call that finds the connection closed, as after a restart of the server,
/// opens a new one. A connection that breaks during a call fails that call.
///
/// The server's capabilities are checked once on each connection.
///
/// Threads may share a client: calls that overlap use separate connections.
pub struct RpcClient {
    pool: Pool,
    orbital_key: Mutex<Option<i64>>,
}

impl RpcClient {
    /// Create a new RPC client targeting `host:port`.
    ///
    /// The connection is established lazily on the first `calculate` call.
    pub fn new(host: &str, port: u16) -> Result<Self, String> {
        Ok(Self {
            pool: Pool::new(format!("{host}:{port}")),
            orbital_key: Mutex::new(None),
        })
    }

    /// Select the image or bead whose orbitals following calls should use.
    ///
    /// The selection belongs to the client, so threads that need different
    /// keys at the same time need a client each.
    pub fn select_orbitals(&self, key: i64) {
        *self
            .orbital_key
            .lock()
            .unwrap_or_else(PoisonError::into_inner) = Some(key);
    }

    fn orbital_key(&self) -> Option<i64> {
        *self
            .orbital_key
            .lock()
            .unwrap_or_else(PoisonError::into_inner)
    }

    /// Perform a synchronous RPC calculation.
    ///
    /// What the engine of the server said with the result is
    /// [`engine_message`](engine_message::engine_message), also after the
    /// other calculations of this client.
    ///
    /// `output.variance` is the square of the standard error that the server
    /// states for the energy, 0 when it states none.
    ///
    /// The request is force-only. A server that answers with a stress
    /// anyway, as an older server may, is ignored: a stress nobody asked for
    /// never reaches the caller.
    pub fn calculate(
        &self,
        input: &rgpot_force_input_t,
        output: &mut rgpot_force_out_t,
    ) -> Result<(), String> {
        self.evaluate(input, output, false).map(|_| ())
    }

    /// Like [`calculate`](Self::calculate), but ask the server for the Cauchy
    /// stress and write it to `stress`.
    ///
    /// `stress.has_stress` is set only when the server returned all nine
    /// components. A server that cannot compute stress fails the call.
    pub fn calculate_stress(
        &self,
        input: &rgpot_force_input_t,
        output: &mut rgpot_force_out_t,
        stress: &mut rgpot_stress_out_t,
    ) -> Result<(), String> {
        let Some(values) = self.evaluate(input, output, true)? else {
            return Err("stress was requested and the reply has none".to_string());
        };
        stress.stress = values;
        stress.has_stress = 1;
        Ok(())
    }

    fn evaluate(
        &self,
        input: &rgpot_force_input_t,
        output: &mut rgpot_force_out_t,
        want_stress: bool,
    ) -> Result<Option<[f64; 9]>, String> {
        engine_message::begin();
        let geometry = unsafe { Geometry::read(input)? };
        let orbital_key = self.orbital_key();

        let mut want = crate::compat::force_input_expectation(orbital_key.is_some());
        if want_stress {
            want.required_operations.push(Operation::Stress);
            if want.protocol_minor_min < crate::compat::STRESS_PROTOCOL_MINOR {
                want.protocol_minor_min = crate::compat::STRESS_PROTOCOL_MINOR;
            }
        }

        let mut answer = self
            .pool
            .call(&want, |server| async move {
                request_forces(&server, &geometry, orbital_key, want_stress).await
            })
            .map_err(|error| explain(error, orbital_key))?;
        engine_message::keep([std::mem::take(&mut answer.message)]);
        Ok(answer.write(output))
    }

    /// Calculate many geometries in one call.
    ///
    /// `outputs[i]` receives what [`calculate`](Self::calculate) returns for
    /// `inputs[i]`; the geometries may differ in size. The requests go to the
    /// server without waiting for the replies before them, so the round trip
    /// is paid once and not once a geometry. Any server that serves
    /// `calculate` serves a batch.
    ///
    /// The batch succeeds as a whole. After an error, which names the first
    /// geometry that failed, no output is written.
    pub fn calculate_batch(
        &self,
        inputs: &[rgpot_force_input_t],
        outputs: &mut [rgpot_force_out_t],
    ) -> Result<(), String> {
        engine_message::begin();
        if inputs.len() != outputs.len() {
            return Err(format!(
                "batch size mismatch: {} inputs and {} outputs",
                inputs.len(),
                outputs.len()
            ));
        }
        let geometries = read_all(inputs)?;
        if geometries.is_empty() {
            return Ok(());
        }
        let orbital_key = self.orbital_key();
        let want = crate::compat::force_input_expectation(orbital_key.is_some());
        let mut answers = self
            .pool
            .call(&want, |server| async move {
                in_flight(&geometries, |_, geometry| {
                    request_forces(&server, geometry, orbital_key, false)
                })
                .await
            })
            .map_err(|error| explain(error, orbital_key))?;
        engine_message::keep(answers.iter_mut().map(|a| std::mem::take(&mut a.message)));
        for (answer, output) in answers.into_iter().zip(outputs) {
            answer.write(output);
        }
        Ok(())
    }

    /// Ask the server for the energy and its statistical error.
    ///
    /// Only the energy operation is required of the server, so this is the
    /// call for a backend that returns no forces, such as QMCPACK. Forces a
    /// server does return are not read. The uncertainty and the sample count
    /// are zero for a server whose energy is not sampled.
    pub fn calculate_energy(&self, input: &rgpot_force_input_t) -> Result<EnergyEstimate, String> {
        engine_message::begin();
        let geometry = unsafe { Geometry::read(input)? };
        let orbital_key = self.orbital_key();
        let mut want = crate::compat::force_input_expectation(orbital_key.is_some());
        want.required_operations = vec![Operation::Energy];
        let (estimate, message) = self.pool.call(&want, |server| async move {
            let mut request = server.calculate_request();
            geometry.write(request.get().init_fip(), orbital_key);
            let response = request
                .send()
                .promise
                .await
                .map_err(|e: CapnpError| format!("RPC call failed: {e}"))?;
            let result = response
                .get()
                .map_err(|e| format!("failed to read response: {e}"))?
                .get_result()
                .map_err(|e| format!("failed to get result: {e}"))?;
            Ok((
                EnergyEstimate::from_result(result),
                engine_message::read(result),
            ))
        })?;
        engine_message::keep([message]);
        Ok(estimate)
    }

    /// Compute the server's analytic Cartesian energy-Hessian product.
    pub fn calculate_hvp(
        &self,
        input: &rgpot_force_input_t,
        direction: &[f64],
    ) -> Result<Vec<f64>, String> {
        engine_message::begin();
        let n = unsafe { input.n_atoms() }
            .ok_or_else(|| "cannot determine n_atoms from input tensors".to_string())?;
        let dimension = n
            .checked_mul(3)
            .ok_or_else(|| "n_atoms * 3 overflows".to_string())?;
        if direction.len() != dimension {
            return Err(format!(
                "direction size mismatch: expected {dimension}, got {}",
                direction.len()
            ));
        }
        let geometry = unsafe { Geometry::read(input)? };
        let orbital_key = self.orbital_key();
        let want = hvp_expectation(orbital_key.is_some());
        let product = self
            .pool
            .call(&want, |server| async move {
                request_hvp(&server, &geometry, orbital_key, direction).await
            })
            .map_err(|error| explain(error, orbital_key))?;
        Ok(product)
    }

    /// Compute the server's analytic dense Hessian, row-major with
    /// `(3 * n_atoms)^2` values in eV/Angstrom^2.
    ///
    /// A server that does not advertise `Operation::Hessian` is refused.
    /// The answer never comes from differences of forces.
    pub fn calculate_hessian(&self, input: &rgpot_force_input_t) -> Result<Vec<f64>, String> {
        engine_message::begin();
        let geometry = unsafe { Geometry::read(input)? };
        let orbital_key = self.orbital_key();
        let want = hessian_expectation(orbital_key.is_some());
        let (hessian, message) = self
            .pool
            .call(&want, |server| async move {
                request_hessian(&server, &geometry, orbital_key).await
            })
            .map_err(|error| explain(error, orbital_key))?;
        engine_message::keep([message]);
        Ok(hessian)
    }

    /// Compute many analytic Hessian products in one call.
    ///
    /// `directions` holds one direction for each input, one after the other,
    /// and the products are returned in the same order. Give the same input
    /// several times for several directions at one geometry. Requests and
    /// errors are those of [`calculate_batch`](Self::calculate_batch).
    pub fn calculate_hvp_batch(
        &self,
        inputs: &[rgpot_force_input_t],
        directions: &[f64],
    ) -> Result<Vec<f64>, String> {
        engine_message::begin();
        let geometries = read_all(inputs)?;
        let mut rest = directions;
        let mut each = Vec::with_capacity(geometries.len());
        for geometry in &geometries {
            let Some((direction, after)) = rest.split_at_checked(geometry.positions.len()) else {
                break;
            };
            each.push(direction);
            rest = after;
        }
        if each.len() != geometries.len() || !rest.is_empty() {
            return Err(format!(
                "direction size mismatch: expected {}, got {}",
                geometries.iter().map(|g| g.positions.len()).sum::<usize>(),
                directions.len()
            ));
        }
        if geometries.is_empty() {
            return Ok(Vec::new());
        }
        let orbital_key = self.orbital_key();
        let want = hvp_expectation(orbital_key.is_some());
        let products = self
            .pool
            .call(&want, |server| async move {
                in_flight(&geometries, |i, geometry| {
                    request_hvp(&server, geometry, orbital_key, each[i])
                })
                .await
            })
            .map_err(|error| explain(error, orbital_key))?;
        Ok(products.concat())
    }
}

/// The most requests of a batch that wait for their replies at one time.
const MAX_IN_FLIGHT: usize = 64;
/// The most data in those requests, unless a single geometry holds more. A
/// server keeps every request it has not answered in memory.
const MAX_BYTES_IN_FLIGHT: usize = 8 << 20;

/// The requests that go to the server at one time. It works on them while the
/// client writes the next ones.
const SENT_TOGETHER: usize = 8;

/// Run `request` for every geometry, several at a time, and return the
/// answers in the order of the geometries.
async fn in_flight<'g, T, F, Fut>(geometries: &'g [Geometry], request: F) -> Result<Vec<T>, String>
where
    F: Fn(usize, &'g Geometry) -> Fut,
    Fut: Future<Output = Result<T, String>>,
{
    let largest = geometries.iter().map(Geometry::bytes).max().unwrap_or(1);
    let window = (MAX_BYTES_IN_FLIGHT / largest).clamp(1, MAX_IN_FLIGHT);
    let mut next = 0;
    let mut paused = true;
    // A pause of the source lets the connection send what was written.
    let source = stream::poll_fn(move |cx| {
        if next % SENT_TOGETHER == 0 && !paused {
            paused = true;
            cx.waker().wake_by_ref();
            return Poll::Pending;
        }
        paused = false;
        let item = geometries.get(next).map(|geometry| (next, geometry));
        next += 1;
        Poll::Ready(item)
    });
    source
        .map(|(i, geometry)| {
            let answer = request(i, geometry);
            async move { answer.await.map_err(|why| format!("geometry {i}: {why}")) }
        })
        .buffered(window)
        .try_collect()
        .await
}

fn read_all(inputs: &[rgpot_force_input_t]) -> Result<Vec<Geometry>, String> {
    inputs
        .iter()
        .enumerate()
        .map(|(i, input)| {
            unsafe { Geometry::read(input) }.map_err(|why| format!("geometry {i}: {why}"))
        })
        .collect()
}

fn hvp_expectation(uses_orbital_key: bool) -> Expectation {
    Expectation {
        required_operations: vec![
            Operation::Energy,
            Operation::Forces,
            Operation::HessianVector,
        ],
        ..crate::compat::force_input_expectation(uses_orbital_key)
    }
}

fn hessian_expectation(uses_orbital_key: bool) -> Expectation {
    Expectation {
        required_operations: vec![Operation::Hessian],
        ..crate::compat::force_input_expectation(uses_orbital_key)
    }
}

/// The error text of a failed call.
fn explain(error: CallError, orbital_key: Option<i64>) -> String {
    match error {
        CallError::Refused(why) if orbital_key.is_some() && why.contains("protocol minor") => {
            format!(
                "ForceInput orbital key requires RPC protocol minor {}: {why}",
                crate::compat::ORBITAL_KEY_INTRODUCED_MINOR
            )
        }
        other => other.into(),
    }
}

async fn request_forces(
    server: &potential::Client,
    geometry: &Geometry,
    orbital_key: Option<i64>,
    want_stress: bool,
) -> Result<Answer, String> {
    let mut request = server.calculate_request();
    let mut fip = request.get().init_fip();
    geometry.write(fip.reborrow(), orbital_key);
    fip.set_want_stress(want_stress);
    let response = request
        .send()
        .promise
        .await
        .map_err(|e: CapnpError| format!("RPC call failed: {e}"))?;
    let result = response
        .get()
        .map_err(|e| format!("failed to read response: {e}"))?
        .get_result()
        .map_err(|e| format!("failed to get result: {e}"))?;
    Answer::read(result, geometry.atmnrs.len(), want_stress)
}

async fn request_hvp(
    server: &potential::Client,
    geometry: &Geometry,
    orbital_key: Option<i64>,
    direction: &[f64],
) -> Result<Vec<f64>, String> {
    let mut request = server.calculate_hvp_request();
    {
        let mut root = request.get();
        geometry.write(root.reborrow().init_fip(), orbital_key);
        let mut direction_builder = root.init_direction(direction.len() as u32);
        for (i, &value) in direction.iter().enumerate() {
            direction_builder.set(i as u32, value);
        }
    }
    let response = request
        .send()
        .promise
        .await
        .map_err(|e: CapnpError| format!("RPC HVP call failed: {e}"))?;
    let product = response
        .get()
        .map_err(|e| format!("failed to read HVP response: {e}"))?
        .get_product()
        .map_err(|e| format!("failed to read HVP product: {e}"))?;
    if product.len() as usize != direction.len() {
        return Err(format!(
            "HVP size mismatch: expected {}, got {}",
            direction.len(),
            product.len()
        ));
    }
    Ok(product.iter().collect())
}

async fn request_hessian(
    server: &potential::Client,
    geometry: &Geometry,
    orbital_key: Option<i64>,
) -> Result<(Vec<f64>, String), String> {
    let dim = geometry.positions.len();
    let entries = dim
        .checked_mul(dim)
        .ok_or_else(|| "(3 * n_atoms)^2 overflows".to_string())?;
    let mut request = server.calculate_hessian_request();
    geometry.write(request.get().init_fip(), orbital_key);
    let response = request
        .send()
        .promise
        .await
        .map_err(|e: CapnpError| format!("RPC Hessian call failed: {e}"))?;
    let result = response
        .get()
        .map_err(|e| format!("failed to read Hessian response: {e}"))?
        .get_result()
        .map_err(|e| format!("failed to get Hessian result: {e}"))?;
    let hessian = result
        .get_hessian()
        .map_err(|e| format!("failed to read Hessian: {e}"))?;
    if hessian.len() as usize != entries {
        return Err(format!(
            "Hessian size mismatch: expected {entries}, got {}",
            hessian.len()
        ));
    }
    Ok((hessian.iter().collect(), engine_message::read(result)))
}

/// What a `calculate` reply carries.
struct Answer {
    energy: f64,
    variance: f64,
    forces: Vec<f64>,
    stress: Option<[f64; 9]>,
    message: String,
}

impl Answer {
    fn read(
        result: crate::rpc::schema::potential_result::Reader<'_>,
        n: usize,
        want_stress: bool,
    ) -> Result<Self, String> {
        let forces = result
            .get_forces()
            .map_err(|e| format!("failed to read forces: {e}"))?;
        if forces.len() as usize != n * 3 {
            return Err(format!(
                "force array size mismatch: expected {}, got {}",
                n * 3,
                forces.len()
            ));
        }

        let stress_list = result
            .get_stress()
            .map_err(|e| format!("failed to read stress: {e}"))?;
        let stress = match (want_stress, stress_list.len()) {
            (true, 0) => {
                return Err("stress was requested and the reply has none".to_string());
            }
            (false, _) => None,
            (true, 9) => {
                let mut values = [0.0; 9];
                for (i, value) in values.iter_mut().enumerate() {
                    *value = stress_list.get(i as u32);
                }
                Some(values)
            }
            (true, other) => {
                return Err(format!(
                    "stress array size mismatch: expected 9, got {other}"
                ));
            }
        };

        // A NaN compares false with every threshold and the square of a
        // negative number looks like a variance, so neither reaches the
        // caller.
        let uncertainty = result.get_energy_uncertainty();
        if !uncertainty.is_finite() || uncertainty < 0.0 {
            return Err(format!(
                "the reply states an energy uncertainty of {uncertainty}"
            ));
        }

        Ok(Self {
            energy: result.get_energy(),
            variance: uncertainty * uncertainty,
            forces: forces.iter().collect(),
            stress,
            message: engine_message::read(result),
        })
    }

    /// Hand the energy and the forces to the caller and return the stress.
    fn write(self, output: &mut rgpot_force_out_t) -> Option<[f64; 9]> {
        let n = (self.forces.len() / 3) as i64;
        output.energy = self.energy;
        output.variance = self.variance;
        output.forces = create_owned_f64_tensor(self.forces, vec![n, 3]);
        self.stress
    }
}

/// One geometry copied out of the caller's tensors.
struct Geometry {
    positions: Vec<f64>,
    atmnrs: Vec<i32>,
    box_matrix: Vec<f64>,
}

impl Geometry {
    /// # Safety
    /// All tensor pointers in `input` must be valid DLPack tensors.
    unsafe fn read(input: &rgpot_force_input_t) -> Result<Self, String> {
        let n = unsafe { input.n_atoms() }
            .ok_or_else(|| "cannot determine n_atoms from input tensors".to_string())?;
        let (positions, atmnrs, box_matrix) = unsafe { extract_cpu_input(input, n)? };
        Ok(Self {
            positions,
            atmnrs,
            box_matrix,
        })
    }

    /// The size of the geometry in a request, without the few fixed words.
    fn bytes(&self) -> usize {
        8 * self.positions.len() + 4 * self.atmnrs.len() + 72
    }

    fn write(&self, mut fip: force_input::Builder<'_>, orbital_key: Option<i64>) {
        let mut pos_builder = fip.reborrow().init_pos(self.positions.len() as u32);
        for (i, &value) in self.positions.iter().enumerate() {
            pos_builder.set(i as u32, value);
        }
        let mut atm_builder = fip.reborrow().init_atmnrs(self.atmnrs.len() as u32);
        for (i, &value) in self.atmnrs.iter().enumerate() {
            atm_builder.set(i as u32, value);
        }
        let mut box_builder = fip.reborrow().init_box(9);
        for (i, &value) in self.box_matrix.iter().enumerate() {
            box_builder.set(i as u32, value);
        }
        if let Some(key) = orbital_key {
            fip.set_has_orbital_key(true);
            fip.set_orbital_key(key);
        }
    }
}

type CpuInput = (Vec<f64>, Vec<i32>, Vec<f64>);

/// Extract CPU data slices from DLPack input tensors.
///
/// # Safety
/// All tensor pointers in `input` must be valid DLPack tensors on kDLCPU.
unsafe fn extract_cpu_input(input: &rgpot_force_input_t, n: usize) -> Result<CpuInput, String> {
    let pos_len = n
        .checked_mul(3)
        .ok_or_else(|| "n_atoms * 3 overflows".to_string())?;

    // Positions
    if input.positions.is_null() {
        return Err("positions tensor is NULL".into());
    }
    let pos_t = unsafe { &(*input.positions).dl_tensor };
    if pos_t.device.device_type != DLDeviceType::kDLCPU {
        return Err("RPC requires CPU tensors; positions is not on CPU".into());
    }
    if pos_t.data.is_null() {
        return Err("positions data is NULL".into());
    }
    let positions = copy_f64_tensor(input.positions, "positions", pos_len, false)?;

    // Atomic numbers
    if input.atomic_numbers.is_null() {
        return Err("atomic_numbers tensor is NULL".into());
    }
    let atm_t = unsafe { &(*input.atomic_numbers).dl_tensor };
    if atm_t.device.device_type != DLDeviceType::kDLCPU {
        return Err("RPC requires CPU tensors; atomic_numbers is not on CPU".into());
    }
    if atm_t.data.is_null() {
        return Err("atomic_numbers data is NULL".into());
    }
    let atmnrs = copy_i32_tensor(input.atomic_numbers, "atomic_numbers", n)?;

    // Box matrix
    if input.box_matrix.is_null() {
        return Err("box_matrix tensor is NULL".into());
    }
    let box_t = unsafe { &(*input.box_matrix).dl_tensor };
    if box_t.device.device_type != DLDeviceType::kDLCPU {
        return Err("RPC requires CPU tensors; box_matrix is not on CPU".into());
    }
    if box_t.data.is_null() {
        return Err("box_matrix data is NULL".into());
    }
    let box_data = copy_f64_tensor(input.box_matrix, "box_matrix", 9, false)?;
    Ok((positions, atmnrs, box_data))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::tensor::{
        rgpot_tensor_cpu_f64_2d, rgpot_tensor_cpu_f64_matrix3, rgpot_tensor_cpu_i32_1d,
        rgpot_tensor_free,
    };
    use dlpk::sys::DLManagedTensorVersioned;

    struct TestInput {
        input: rgpot_force_input_t,
        pos_t: *mut DLManagedTensorVersioned,
        atm_t: *mut DLManagedTensorVersioned,
        box_t: *mut DLManagedTensorVersioned,
        _pos: Vec<f64>,
        _atm: Vec<i32>,
        _cell: Vec<f64>,
    }

    impl Drop for TestInput {
        fn drop(&mut self) {
            unsafe {
                (*self.pos_t).dl_tensor.device.device_type = DLDeviceType::kDLCPU;
                (*self.atm_t).dl_tensor.device.device_type = DLDeviceType::kDLCPU;
                (*self.box_t).dl_tensor.device.device_type = DLDeviceType::kDLCPU;
                rgpot_tensor_free(self.pos_t);
                rgpot_tensor_free(self.atm_t);
                rgpot_tensor_free(self.box_t);
            }
        }
    }

    fn make_input(n: usize) -> TestInput {
        let mut pos: Vec<f64> = (0..n * 3).map(|i| i as f64 * 0.5).collect();
        let mut atm: Vec<i32> = (0..n).map(|i| i as i32 + 1).collect();
        let mut cell = vec![10.0, 0.0, 0.0, 0.0, 10.0, 0.0, 0.0, 0.0, 10.0];
        let pos_t = unsafe { rgpot_tensor_cpu_f64_2d(pos.as_mut_ptr(), n as i64, 3) };
        let atm_t = unsafe { rgpot_tensor_cpu_i32_1d(atm.as_mut_ptr(), n as i64) };
        let box_t = unsafe { rgpot_tensor_cpu_f64_matrix3(cell.as_mut_ptr()) };
        let input = rgpot_force_input_t {
            positions: pos_t,
            atomic_numbers: atm_t,
            box_matrix: box_t,
        };
        TestInput {
            input,
            pos_t,
            atm_t,
            box_t,
            _pos: pos,
            _atm: atm,
            _cell: cell,
        }
    }

    #[test]
    fn extract_cpu_input_rejects_null_positions() {
        let input = rgpot_force_input_t {
            positions: std::ptr::null_mut(),
            atomic_numbers: std::ptr::null_mut(),
            box_matrix: std::ptr::null_mut(),
        };
        let err = unsafe { extract_cpu_input(&input, 1) }.unwrap_err();
        assert_eq!(err, "positions tensor is NULL");
    }

    #[test]
    fn extract_cpu_input_rejects_an_overflowing_positions_length() {
        let guard = make_input(1);
        let n = usize::MAX / 3 + 1;
        let err = unsafe { extract_cpu_input(&guard.input, n) }.unwrap_err();
        assert_eq!(err, "n_atoms * 3 overflows");
    }

    #[test]
    fn extract_cpu_input_rejects_null_atomic_numbers() {
        let guard = make_input(1);
        let input = rgpot_force_input_t {
            positions: guard.input.positions,
            atomic_numbers: std::ptr::null_mut(),
            box_matrix: std::ptr::null_mut(),
        };
        let err = unsafe { extract_cpu_input(&input, 1) }.unwrap_err();
        assert_eq!(err, "atomic_numbers tensor is NULL");
    }

    #[test]
    fn extract_cpu_input_rejects_null_box_matrix() {
        let guard = make_input(1);
        let input = rgpot_force_input_t {
            positions: guard.input.positions,
            atomic_numbers: guard.input.atomic_numbers,
            box_matrix: std::ptr::null_mut(),
        };
        let err = unsafe { extract_cpu_input(&input, 1) }.unwrap_err();
        assert_eq!(err, "box_matrix tensor is NULL");
    }

    #[test]
    fn extract_cpu_input_rejects_non_cpu_positions() {
        let guard = make_input(1);
        unsafe {
            (*guard.input.positions).dl_tensor.device.device_type = DLDeviceType::kDLCUDA;
        }
        let err = unsafe { extract_cpu_input(&guard.input, 1) }.unwrap_err();
        assert_eq!(err, "RPC requires CPU tensors; positions is not on CPU");
    }

    #[test]
    fn extract_cpu_input_rejects_non_cpu_atomic_numbers() {
        let guard = make_input(1);
        unsafe {
            (*guard.input.atomic_numbers).dl_tensor.device.device_type = DLDeviceType::kDLCUDA;
        }
        let err = unsafe { extract_cpu_input(&guard.input, 1) }.unwrap_err();
        assert_eq!(
            err,
            "RPC requires CPU tensors; atomic_numbers is not on CPU"
        );
    }

    #[test]
    fn extract_cpu_input_rejects_non_cpu_box_matrix() {
        let guard = make_input(1);
        unsafe {
            (*guard.input.box_matrix).dl_tensor.device.device_type = DLDeviceType::kDLCUDA;
        }
        let err = unsafe { extract_cpu_input(&guard.input, 1) }.unwrap_err();
        assert_eq!(err, "RPC requires CPU tensors; box_matrix is not on CPU");
    }

    #[test]
    fn extract_cpu_input_succeeds_for_well_formed_tensors() {
        let guard = make_input(2);
        let (positions, atmnrs, box_data) = unsafe { extract_cpu_input(&guard.input, 2) }.unwrap();
        assert_eq!(positions, &[0.0, 0.5, 1.0, 1.5, 2.0, 2.5]);
        assert_eq!(atmnrs, &[1, 2]);
        assert_eq!(box_data, &[10.0, 0.0, 0.0, 0.0, 10.0, 0.0, 0.0, 0.0, 10.0]);
    }

    #[test]
    fn new_defers_port_zero_failure_to_calculate() {
        // Construction never connects; port 0 fails only on `calculate`.
        let client = RpcClient::new("127.0.0.1", 0);
        assert!(client.is_ok());
        let client = client.unwrap();
        let guard = make_input(1);
        let mut output = rgpot_force_out_t {
            forces: std::ptr::null_mut(),
            energy: 0.0,
            variance: 0.0,
        };
        let err = client.calculate(&guard.input, &mut output).unwrap_err();
        assert!(err.contains("connection failed"), "{err}");
    }

    #[test]
    fn calculate_reports_connection_failure_for_an_unbound_port() {
        let client = RpcClient::new("127.0.0.1", 1).unwrap();
        let guard = make_input(1);
        let mut output = rgpot_force_out_t {
            forces: std::ptr::null_mut(),
            energy: 0.0,
            variance: 0.0,
        };
        let err = client.calculate(&guard.input, &mut output).unwrap_err();
        assert!(err.contains("connection failed"), "{err}");
    }
}
