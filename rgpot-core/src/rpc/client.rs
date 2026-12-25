// MIT License
// Copyright 2023--present rgpot developers

//! Async RPC client wrapping Cap'n Proto `Potential.calculate()`.
//!
//! The client owns a tokio runtime so that the C API can call it
//! synchronously.
//!
//! ## DLPack Integration
//!
//! Input tensors are read from `DLManagedTensorVersioned` pointers (CPU only
//! for RPC — GPU tensors would need a device-to-host copy first).  The
//! response forces are wrapped in an **owning** DLPack tensor so the caller
//! can free them via `rgpot_tensor_free`.

use capnp::Error as CapnpError;
use capnp_rpc::{rpc_twoparty_capnp, twoparty, RpcSystem};
use dlpk::sys::DLDeviceType;
use futures::AsyncReadExt;
use tokio::runtime::Runtime;

use crate::rpc::schema::capabilities::Operation;
use crate::rpc::schema::potential;
use crate::tensor::{copy_f64_tensor, copy_i32_tensor, create_owned_f64_tensor};
use crate::types::{rgpot_force_input_t, rgpot_force_out_t, rgpot_stress_out_t};

/// RPC client that connects to a remote rgpot server.
pub struct RpcClient {
    runtime: Runtime,
    addr: String,
    orbital_key: Option<i64>,
}

impl RpcClient {
    /// Create a new RPC client targeting `host:port`.
    ///
    /// The connection is established lazily on the first `calculate` call.
    pub fn new(host: &str, port: u16) -> Result<Self, String> {
        let runtime = Runtime::new().map_err(|e| format!("failed to create tokio runtime: {e}"))?;
        Ok(Self {
            runtime,
            addr: format!("{host}:{port}"),
            orbital_key: None,
        })
    }

    /// Select the image or bead whose orbitals following calls should use.
    pub fn select_orbitals(&mut self, key: i64) {
        self.orbital_key = Some(key);
    }

    /// Perform a synchronous RPC calculation.
    ///
    /// Internally this blocks on the tokio runtime with a `LocalSet`
    /// (required because `capnp_rpc::RpcSystem` is `!Send`).
    ///
    /// `output.variance` is the square of the standard error that the server
    /// states for the energy, 0 when it states none.
    ///
    /// The request is force-only. A server that answers with a stress
    /// anyway, as an older server may, is ignored: a stress nobody asked for
    /// never reaches the caller.
    pub fn calculate(
        &mut self,
        input: &rgpot_force_input_t,
        output: &mut rgpot_force_out_t,
    ) -> Result<(), String> {
        let local = tokio::task::LocalSet::new();
        local
            .block_on(&self.runtime, self.calculate_async(input, output, false))
            .map(|_| ())
    }

    /// Like [`calculate`](Self::calculate), but ask the server for the Cauchy
    /// stress and write it to `stress`.
    ///
    /// `stress.has_stress` is set only when the server returned all nine
    /// components. A server that cannot compute stress fails the call.
    pub fn calculate_stress(
        &mut self,
        input: &rgpot_force_input_t,
        output: &mut rgpot_force_out_t,
        stress: &mut rgpot_stress_out_t,
    ) -> Result<(), String> {
        let local = tokio::task::LocalSet::new();
        let answer = local.block_on(&self.runtime, self.calculate_async(input, output, true))?;
        let Some(values) = answer else {
            return Err("stress was requested and the reply has none".to_string());
        };
        stress.stress = values;
        stress.has_stress = 1;
        Ok(())
    }

    /// Ask the server for the energy and its statistical error.
    ///
    /// Only the energy operation is required of the server, so this is the
    /// call for a backend that returns no forces, such as QMCPACK. Forces a
    /// server does return are not read. The uncertainty and the sample count
    /// are zero for a server whose energy is not sampled.
    pub fn calculate_energy(
        &mut self,
        input: &rgpot_force_input_t,
    ) -> Result<crate::compat::EnergyEstimate, String> {
        let local = tokio::task::LocalSet::new();
        local.block_on(&self.runtime, self.calculate_energy_async(input))
    }

    /// Compute the server's analytic Cartesian energy-Hessian product.
    pub fn calculate_hvp(
        &mut self,
        input: &rgpot_force_input_t,
        direction: &[f64],
    ) -> Result<Vec<f64>, String> {
        let local = tokio::task::LocalSet::new();
        local.block_on(&self.runtime, self.calculate_hvp_async(input, direction))
    }

    /// Compute the server's analytic dense Hessian, row-major with
    /// `(3 * n_atoms)^2` values in eV/Angstrom^2.
    ///
    /// A server that does not advertise `Operation::Hessian` is refused.
    /// The answer never comes from differences of forces.
    pub fn calculate_hessian(&mut self, input: &rgpot_force_input_t) -> Result<Vec<f64>, String> {
        let local = tokio::task::LocalSet::new();
        local.block_on(&self.runtime, self.calculate_hessian_async(input))
    }

    async fn calculate_async(
        &self,
        input: &rgpot_force_input_t,
        output: &mut rgpot_force_out_t,
        want_stress: bool,
    ) -> Result<Option<[f64; 9]>, String> {
        // --- Extract data from DLPack tensors (CPU only) ---
        let n = unsafe { input.n_atoms() }
            .ok_or_else(|| "cannot determine n_atoms from input tensors".to_string())?;

        let (positions, atmnrs, box_data) = unsafe { extract_cpu_input(input, n)? };

        // --- Connect ---
        let stream = tokio::net::TcpStream::connect(&self.addr)
            .await
            .map_err(|e| format!("connection failed: {e}"))?;
        stream
            .set_nodelay(true)
            .map_err(|e| format!("set_nodelay failed: {e}"))?;

        let (reader, writer) = tokio_util::compat::TokioAsyncReadCompatExt::compat(stream).split();

        let network = twoparty::VatNetwork::new(
            futures::io::BufReader::new(reader),
            futures::io::BufWriter::new(writer),
            rpc_twoparty_capnp::Side::Client,
            Default::default(),
        );

        let mut rpc_system = RpcSystem::new(Box::new(network), None);
        let potential_client: potential::Client =
            rpc_system.bootstrap(rpc_twoparty_capnp::Side::Server);

        tokio::task::spawn_local(rpc_system);

        // --- Refuse an incompatible or outdated server before any work ---
        let mut expectation = crate::compat::force_input_expectation(self.orbital_key.is_some());
        if want_stress {
            expectation.required_operations.push(Operation::Stress);
            if expectation.protocol_minor_min < crate::compat::STRESS_PROTOCOL_MINOR {
                expectation.protocol_minor_min = crate::compat::STRESS_PROTOCOL_MINOR;
            }
        }
        crate::compat::check_server(&potential_client, &expectation)
            .await
            .map_err(|why| {
                if self.orbital_key.is_some() && why.contains("protocol minor") {
                    format!(
                        "ForceInput orbital key requires RPC protocol minor {}: {why}",
                        crate::compat::ORBITAL_KEY_INTRODUCED_MINOR
                    )
                } else {
                    why
                }
            })?;

        // --- Build capnp request ---
        let mut request = potential_client.calculate_request();
        {
            let mut fip = request.get().init_fip();

            let mut pos_builder = fip.reborrow().init_pos(positions.len() as u32);
            for (i, &val) in positions.iter().enumerate() {
                pos_builder.set(i as u32, val);
            }

            let mut atm_builder = fip.reborrow().init_atmnrs(atmnrs.len() as u32);
            for (i, &val) in atmnrs.iter().enumerate() {
                atm_builder.set(i as u32, val);
            }

            fip.set_want_stress(want_stress);
            let mut box_builder = fip.reborrow().init_box(9);
            for (i, &val) in box_data.iter().enumerate() {
                box_builder.set(i as u32, val);
            }
            if let Some(key) = self.orbital_key {
                fip.set_has_orbital_key(true);
                fip.set_orbital_key(key);
            }
        }

        // --- Send and receive ---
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

        output.energy = result.get_energy();
        output.variance = uncertainty * uncertainty;
        // Create an owning DLPack tensor for the forces
        let forces_vec: Vec<f64> = (0..forces.len()).map(|i| forces.get(i)).collect();
        output.forces = create_owned_f64_tensor(forces_vec, vec![n as i64, 3]);

        Ok(stress)
    }

    async fn calculate_energy_async(
        &self,
        input: &rgpot_force_input_t,
    ) -> Result<crate::compat::EnergyEstimate, String> {
        let n = unsafe { input.n_atoms() }
            .ok_or_else(|| "cannot determine n_atoms from input tensors".to_string())?;
        let (positions, atmnrs, box_data) = unsafe { extract_cpu_input(input, n)? };
        let stream = tokio::net::TcpStream::connect(&self.addr)
            .await
            .map_err(|e| format!("connection failed: {e}"))?;
        stream
            .set_nodelay(true)
            .map_err(|e| format!("set_nodelay failed: {e}"))?;
        let (reader, writer) = tokio_util::compat::TokioAsyncReadCompatExt::compat(stream).split();
        let network = twoparty::VatNetwork::new(
            futures::io::BufReader::new(reader),
            futures::io::BufWriter::new(writer),
            rpc_twoparty_capnp::Side::Client,
            Default::default(),
        );
        let mut rpc_system = RpcSystem::new(Box::new(network), None);
        let potential_client: potential::Client =
            rpc_system.bootstrap(rpc_twoparty_capnp::Side::Server);
        tokio::task::spawn_local(rpc_system);

        let mut expectation = crate::compat::force_input_expectation(self.orbital_key.is_some());
        expectation.required_operations = vec![Operation::Energy];
        crate::compat::check_server(&potential_client, &expectation).await?;

        let mut request = potential_client.calculate_request();
        {
            let mut fip = request.get().init_fip();
            let mut pos_builder = fip.reborrow().init_pos(positions.len() as u32);
            for (i, &value) in positions.iter().enumerate() {
                pos_builder.set(i as u32, value);
            }
            let mut atom_builder = fip.reborrow().init_atmnrs(atmnrs.len() as u32);
            for (i, &value) in atmnrs.iter().enumerate() {
                atom_builder.set(i as u32, value);
            }
            let mut box_builder = fip.reborrow().init_box(9);
            for (i, &value) in box_data.iter().enumerate() {
                box_builder.set(i as u32, value);
            }
            if let Some(key) = self.orbital_key {
                fip.set_has_orbital_key(true);
                fip.set_orbital_key(key);
            }
        }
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
        Ok(crate::compat::EnergyEstimate::from_result(result))
    }

    async fn calculate_hessian_async(
        &self,
        input: &rgpot_force_input_t,
    ) -> Result<Vec<f64>, String> {
        let n = unsafe { input.n_atoms() }
            .ok_or_else(|| "cannot determine n_atoms from input tensors".to_string())?;
        let entries = n
            .checked_mul(3)
            .and_then(|dim| dim.checked_mul(dim))
            .ok_or_else(|| "(n_atoms * 3)^2 overflows".to_string())?;
        let (positions, atmnrs, box_data) = unsafe { extract_cpu_input(input, n)? };
        let stream = tokio::net::TcpStream::connect(&self.addr)
            .await
            .map_err(|e| format!("connection failed: {e}"))?;
        stream
            .set_nodelay(true)
            .map_err(|e| format!("set_nodelay failed: {e}"))?;
        let (reader, writer) = tokio_util::compat::TokioAsyncReadCompatExt::compat(stream).split();
        let network = twoparty::VatNetwork::new(
            futures::io::BufReader::new(reader),
            futures::io::BufWriter::new(writer),
            rpc_twoparty_capnp::Side::Client,
            Default::default(),
        );
        let mut rpc_system = RpcSystem::new(Box::new(network), None);
        let potential_client: potential::Client =
            rpc_system.bootstrap(rpc_twoparty_capnp::Side::Server);
        tokio::task::spawn_local(rpc_system);

        let mut expectation = crate::compat::Expectation::default();
        expectation.required_operations.push(Operation::Hessian);
        crate::compat::check_server(&potential_client, &expectation).await?;

        let mut request = potential_client.calculate_hessian_request();
        {
            let mut fip = request.get().init_fip();
            let mut pos_builder = fip.reborrow().init_pos(positions.len() as u32);
            for (i, &value) in positions.iter().enumerate() {
                pos_builder.set(i as u32, value);
            }
            let mut atom_builder = fip.reborrow().init_atmnrs(atmnrs.len() as u32);
            for (i, &value) in atmnrs.iter().enumerate() {
                atom_builder.set(i as u32, value);
            }
            let mut box_builder = fip.init_box(9);
            for (i, &value) in box_data.iter().enumerate() {
                box_builder.set(i as u32, value);
            }
        }
        let response = request
            .send()
            .promise
            .await
            .map_err(|e: CapnpError| format!("RPC Hessian call failed: {e}"))?;
        let hessian = response
            .get()
            .map_err(|e| format!("failed to read Hessian response: {e}"))?
            .get_result()
            .map_err(|e| format!("failed to get Hessian result: {e}"))?
            .get_hessian()
            .map_err(|e| format!("failed to read Hessian: {e}"))?;
        if hessian.len() as usize != entries {
            return Err(format!(
                "Hessian size mismatch: expected {entries}, got {}",
                hessian.len()
            ));
        }
        Ok(hessian.iter().collect())
    }

    async fn calculate_hvp_async(
        &self,
        input: &rgpot_force_input_t,
        direction: &[f64],
    ) -> Result<Vec<f64>, String> {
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
        let (positions, atmnrs, box_data) = unsafe { extract_cpu_input(input, n)? };
        let stream = tokio::net::TcpStream::connect(&self.addr)
            .await
            .map_err(|e| format!("connection failed: {e}"))?;
        stream
            .set_nodelay(true)
            .map_err(|e| format!("set_nodelay failed: {e}"))?;
        let (reader, writer) = tokio_util::compat::TokioAsyncReadCompatExt::compat(stream).split();
        let network = twoparty::VatNetwork::new(
            futures::io::BufReader::new(reader),
            futures::io::BufWriter::new(writer),
            rpc_twoparty_capnp::Side::Client,
            Default::default(),
        );
        let mut rpc_system = RpcSystem::new(Box::new(network), None);
        let potential_client: potential::Client =
            rpc_system.bootstrap(rpc_twoparty_capnp::Side::Server);
        tokio::task::spawn_local(rpc_system);

        let mut expectation = crate::compat::Expectation::default();
        expectation
            .required_operations
            .push(Operation::HessianVector);
        crate::compat::check_server(&potential_client, &expectation).await?;

        let mut request = potential_client.calculate_hvp_request();
        {
            let mut root = request.get();
            let mut fip = root.reborrow().init_fip();
            let mut pos_builder = fip.reborrow().init_pos(positions.len() as u32);
            for (i, &value) in positions.iter().enumerate() {
                pos_builder.set(i as u32, value);
            }
            let mut atom_builder = fip.reborrow().init_atmnrs(atmnrs.len() as u32);
            for (i, &value) in atmnrs.iter().enumerate() {
                atom_builder.set(i as u32, value);
            }
            let mut box_builder = fip.init_box(9);
            for (i, &value) in box_data.iter().enumerate() {
                box_builder.set(i as u32, value);
            }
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
        if product.len() as usize != dimension {
            return Err(format!(
                "HVP size mismatch: expected {dimension}, got {}",
                product.len()
            ));
        }
        Ok((0..product.len()).map(|i| product.get(i)).collect())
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
        let mut client = client.unwrap();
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
        let mut client = RpcClient::new("127.0.0.1", 1).unwrap();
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
