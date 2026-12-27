// MIT License
// Copyright 2023--present rgpot developers

//! C API for the RPC client.
//!
//! Provides `rgpot_rpc_client_t` — an opaque handle wrapping the async
//! Cap'n Proto RPC client — and functions to connect, calculate, and
//! disconnect.

#[cfg(feature = "rpc")]
use std::os::raw::c_char;

#[cfg(feature = "rpc")]
use crate::rpc::client::RpcClient;
#[cfg(feature = "rpc")]
use crate::status::{catch_unwind, rgpot_status_t, set_last_error};
#[cfg(feature = "rpc")]
use crate::types::{rgpot_force_input_t, rgpot_force_out_t, rgpot_stress_out_t};

/// Opaque RPC client handle.
#[cfg(feature = "rpc")]
pub type rgpot_rpc_client_t = RpcClient;

/// Create a new RPC client of the server at `host:port`.
///
/// Returns a heap-allocated handle, or `NULL` on failure. The first
/// calculation opens the connection.
/// The caller must eventually call `rgpot_rpc_client_free`.
///
/// # Safety
///
/// `host` must be null or a valid NUL-terminated string. A non-null return
/// is owned by the caller and freed with `rgpot_rpc_client_free`.
#[cfg(feature = "rpc")]
#[no_mangle]
pub unsafe extern "C" fn rgpot_rpc_client_new(
    host: *const c_char,
    port: u16,
) -> *mut rgpot_rpc_client_t {
    match std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
        if host.is_null() {
            set_last_error("rgpot_rpc_client_new: host is NULL");
            return std::ptr::null_mut();
        }
        let host_str = match unsafe { std::ffi::CStr::from_ptr(host) }.to_str() {
            Ok(s) => s.to_owned(),
            Err(e) => {
                set_last_error(&format!("rgpot_rpc_client_new: invalid host string: {e}"));
                return std::ptr::null_mut();
            }
        };
        match RpcClient::new(&host_str, port) {
            Ok(client) => Box::into_raw(Box::new(client)),
            Err(e) => {
                set_last_error(&format!("rgpot_rpc_client_new: {e}"));
                std::ptr::null_mut()
            }
        }
    })) {
        Ok(client) => client,
        Err(_) => {
            set_last_error("rgpot_rpc_client_new: panic");
            std::ptr::null_mut()
        }
    }
}

/// Perform a remote force/energy calculation.
///
/// Several threads may use one client at the same time.
///
/// Returns `RGPOT_SUCCESS` on success, or an error status code.
///
/// # Safety
///
/// `client` must be null or a pointer from `rgpot_rpc_client_new`. `input`
/// and `output` must be null or point at live structs whose tensors, when
/// non-null, stay valid for the call.
#[cfg(feature = "rpc")]
#[no_mangle]
pub unsafe extern "C" fn rgpot_rpc_calculate(
    client: *mut rgpot_rpc_client_t,
    input: *const rgpot_force_input_t,
    output: *mut rgpot_force_out_t,
) -> rgpot_status_t {
    catch_unwind(std::panic::AssertUnwindSafe(|| {
        if client.is_null() {
            set_last_error("rgpot_rpc_calculate: client is NULL");
            return rgpot_status_t::RGPOT_INVALID_PARAMETER;
        }
        if input.is_null() {
            set_last_error("rgpot_rpc_calculate: input is NULL");
            return rgpot_status_t::RGPOT_INVALID_PARAMETER;
        }
        if output.is_null() {
            set_last_error("rgpot_rpc_calculate: output is NULL");
            return rgpot_status_t::RGPOT_INVALID_PARAMETER;
        }

        let client_ref = unsafe { &*client };
        let inp = unsafe { &*input };
        let out = unsafe { &mut *output };

        match client_ref.calculate(inp, out) {
            Ok(()) => rgpot_status_t::RGPOT_SUCCESS,
            Err(e) => {
                set_last_error(&format!("rgpot_rpc_calculate: {e}"));
                rgpot_status_t::RGPOT_RPC_ERROR
            }
        }
    }))
}

/// Perform a remote force/energy calculation that also returns the Cauchy
/// stress.
///
/// This is `rgpot_rpc_calculate` plus the stress block of
/// `rgpot_potential_calculate_stress`; `stress->struct_size` is checked the
/// same way. The request asks the server for stress. A server that does not
/// advertise the stress operation, or whose potential cannot compute it,
/// fails the call with `RGPOT_RPC_ERROR` and a message; the block stays
/// zero. `stress->has_stress` is nonzero only when the reply carried all nine
/// components.
///
/// # Safety
///
/// As for `rgpot_rpc_calculate`, and `stress` must point to writable storage
/// of `stress->struct_size` bytes.
#[cfg(feature = "rpc")]
#[no_mangle]
pub unsafe extern "C" fn rgpot_rpc_calculate_stress(
    client: *mut rgpot_rpc_client_t,
    input: *const rgpot_force_input_t,
    output: *mut rgpot_force_out_t,
    stress: *mut rgpot_stress_out_t,
) -> rgpot_status_t {
    catch_unwind(std::panic::AssertUnwindSafe(|| {
        if client.is_null() || input.is_null() || output.is_null() || stress.is_null() {
            set_last_error("rgpot_rpc_calculate_stress: NULL argument");
            return rgpot_status_t::RGPOT_INVALID_PARAMETER;
        }
        let size = unsafe { std::ptr::addr_of!((*stress).struct_size).read() };
        if size < rgpot_stress_out_t::SIZE {
            set_last_error(&format!(
                "rgpot_rpc_calculate_stress: stress block of {size} bytes is smaller than the \
                 {} bytes this library writes; set struct_size = sizeof(rgpot_stress_out_t)",
                rgpot_stress_out_t::SIZE
            ));
            return rgpot_status_t::RGPOT_INVALID_PARAMETER;
        }
        let block = unsafe { &mut *stress };
        block.has_stress = 0;
        block.stress = [0.0; 9];
        match unsafe { &*client }.calculate_stress(
            unsafe { &*input },
            unsafe { &mut *output },
            block,
        ) {
            Ok(()) => rgpot_status_t::RGPOT_SUCCESS,
            Err(e) => {
                set_last_error(&format!("rgpot_rpc_calculate_stress: {e}"));
                rgpot_status_t::RGPOT_RPC_ERROR
            }
        }
    }))
}

/// Compute an analytic Hessian-vector product through the remote potential.
///
/// `direction` and `product` each hold `3 * n_atoms` doubles.
///
/// # Safety
///
/// `client` must be a live pointer from `rgpot_rpc_client_new`.
/// `input` must point to a valid `rgpot_force_input_t`.
/// `direction` and `product` must each point to arrays of at least
/// `3 * n_atoms` doubles, where `n_atoms` comes from `input`.
#[cfg(feature = "rpc")]
#[no_mangle]
pub unsafe extern "C" fn rgpot_rpc_calculate_hvp(
    client: *mut rgpot_rpc_client_t,
    input: *const rgpot_force_input_t,
    direction: *const f64,
    product: *mut f64,
) -> rgpot_status_t {
    catch_unwind(std::panic::AssertUnwindSafe(|| {
        if client.is_null() || input.is_null() || direction.is_null() || product.is_null() {
            set_last_error("rgpot_rpc_calculate_hvp: NULL argument");
            return rgpot_status_t::RGPOT_INVALID_PARAMETER;
        }
        let inp = unsafe { &*input };
        let Some(dimension) = unsafe { inp.n_atoms() }.and_then(|n| n.checked_mul(3)) else {
            set_last_error("rgpot_rpc_calculate_hvp: invalid positions tensor");
            return rgpot_status_t::RGPOT_INVALID_PARAMETER;
        };
        let direction = unsafe { std::slice::from_raw_parts(direction, dimension) };
        match unsafe { &*client }.calculate_hvp(inp, direction) {
            Ok(values) => {
                unsafe {
                    std::ptr::copy_nonoverlapping(values.as_ptr(), product, dimension);
                }
                rgpot_status_t::RGPOT_SUCCESS
            }
            Err(error) => {
                set_last_error(&format!("rgpot_rpc_calculate_hvp: {error}"));
                rgpot_status_t::RGPOT_RPC_ERROR
            }
        }
    }))
}

/// Calculate `n` geometries in one call.
///
/// `outputs[i]` receives what `rgpot_rpc_calculate` returns for `inputs[i]`,
/// and the geometries may differ in size. The requests go to the server
/// without waiting for the replies before them, so many cheap calculations
/// pay for one round trip. Any server that serves `rgpot_rpc_calculate`
/// serves a batch.
///
/// The batch succeeds as a whole: after an error, which names the first
/// geometry that failed, counted from 0, no output is written. `n` may be 0.
///
/// # Safety
///
/// `client` must be null or a pointer from `rgpot_rpc_client_new`. `inputs`
/// and `outputs` must be null or point at arrays of `n` structs, and the
/// tensors of the inputs must stay valid for the call.
#[cfg(feature = "rpc")]
#[no_mangle]
pub unsafe extern "C" fn rgpot_rpc_calculate_batch(
    client: *mut rgpot_rpc_client_t,
    inputs: *const rgpot_force_input_t,
    outputs: *mut rgpot_force_out_t,
    n: usize,
) -> rgpot_status_t {
    catch_unwind(std::panic::AssertUnwindSafe(|| {
        if client.is_null() || (n > 0 && (inputs.is_null() || outputs.is_null())) {
            set_last_error("rgpot_rpc_calculate_batch: NULL argument");
            return rgpot_status_t::RGPOT_INVALID_PARAMETER;
        }
        if n == 0 {
            return rgpot_status_t::RGPOT_SUCCESS;
        }
        let inputs = unsafe { std::slice::from_raw_parts(inputs, n) };
        let outputs = unsafe { std::slice::from_raw_parts_mut(outputs, n) };
        match unsafe { &*client }.calculate_batch(inputs, outputs) {
            Ok(()) => rgpot_status_t::RGPOT_SUCCESS,
            Err(error) => {
                set_last_error(&format!("rgpot_rpc_calculate_batch: {error}"));
                rgpot_status_t::RGPOT_RPC_ERROR
            }
        }
    }))
}

/// Compute `n` analytic Hessian-vector products in one call.
///
/// `directions` holds one direction for each input, one after the other, and
/// `products` receives the products in the same order. Give the same input
/// several times for several directions at one geometry. The requests and the
/// errors are those of `rgpot_rpc_calculate_batch`.
///
/// # Safety
///
/// `client` must be null or a pointer from `rgpot_rpc_client_new`. `inputs`
/// must be null or point at `n` structs whose tensors stay valid for the
/// call. `directions` and `products` must each be null or point to three
/// doubles for every atom of all inputs together.
#[cfg(feature = "rpc")]
#[no_mangle]
pub unsafe extern "C" fn rgpot_rpc_calculate_hvp_batch(
    client: *mut rgpot_rpc_client_t,
    inputs: *const rgpot_force_input_t,
    directions: *const f64,
    products: *mut f64,
    n: usize,
) -> rgpot_status_t {
    catch_unwind(std::panic::AssertUnwindSafe(|| {
        if client.is_null()
            || (n > 0 && (inputs.is_null() || directions.is_null() || products.is_null()))
        {
            set_last_error("rgpot_rpc_calculate_hvp_batch: NULL argument");
            return rgpot_status_t::RGPOT_INVALID_PARAMETER;
        }
        if n == 0 {
            return rgpot_status_t::RGPOT_SUCCESS;
        }
        let inputs = unsafe { std::slice::from_raw_parts(inputs, n) };
        let mut dimension = 0_usize;
        for (i, input) in inputs.iter().enumerate() {
            let sum = unsafe { input.n_atoms() }
                .and_then(|n| n.checked_mul(3))
                .and_then(|size| dimension.checked_add(size));
            let Some(sum) = sum else {
                set_last_error(&format!(
                    "rgpot_rpc_calculate_hvp_batch: geometry {i}: invalid positions tensor"
                ));
                return rgpot_status_t::RGPOT_INVALID_PARAMETER;
            };
            dimension = sum;
        }
        let directions = unsafe { std::slice::from_raw_parts(directions, dimension) };
        match unsafe { &*client }.calculate_hvp_batch(inputs, directions) {
            Ok(values) => {
                unsafe {
                    std::ptr::copy_nonoverlapping(values.as_ptr(), products, dimension);
                }
                rgpot_status_t::RGPOT_SUCCESS
            }
            Err(error) => {
                set_last_error(&format!("rgpot_rpc_calculate_hvp_batch: {error}"));
                rgpot_status_t::RGPOT_RPC_ERROR
            }
        }
    }))
}

/// What an engine library said with a result of the last `rgpot_rpc_*`
/// calculation of this thread, such as that the result may belong to a
/// higher state than the ground state.
///
/// `geometry` counts the inputs of a batch from 0, and is 0 for a single
/// calculation. The text has one line `<engine>: <message>` for each message.
/// It is empty, never NULL, when the engine said nothing, when the server is
/// too old to tell, after a calculation that failed and for a `geometry` out
/// of range. The first time that a process gets a line it also goes to
/// standard error.
///
/// The pointer is valid until the next `rgpot_rpc_*` calculation of this
/// thread. Never free it.
#[cfg(feature = "rpc")]
#[no_mangle]
pub extern "C" fn rgpot_rpc_engine_message(geometry: usize) -> *const c_char {
    crate::rpc::engine_message::with(geometry, std::ffi::CStr::as_ptr)
}

/// Select the image or bead whose keyed orbitals following calls should use.
///
/// # Safety
///
/// `client` must be null or a pointer from `rgpot_rpc_client_new`.
#[cfg(feature = "rpc")]
#[no_mangle]
pub unsafe extern "C" fn rgpot_rpc_client_select_orbitals(
    client: *mut rgpot_rpc_client_t,
    key: i64,
) -> rgpot_status_t {
    catch_unwind(std::panic::AssertUnwindSafe(|| {
        if client.is_null() {
            set_last_error("rgpot_rpc_client_select_orbitals: client is NULL");
            return rgpot_status_t::RGPOT_INVALID_PARAMETER;
        }
        unsafe { &*client }.select_orbitals(key);
        rgpot_status_t::RGPOT_SUCCESS
    }))
}

/// Free an RPC client handle.
///
/// If `client` is `NULL`, this is a no-op.
///
/// # Safety
///
/// `client` must be null or a pointer from `rgpot_rpc_client_new` that has
/// not already been freed.
#[cfg(feature = "rpc")]
#[no_mangle]
pub unsafe extern "C" fn rgpot_rpc_client_free(client: *mut rgpot_rpc_client_t) {
    let _ = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
        if !client.is_null() {
            drop(unsafe { Box::from_raw(client) });
        }
    }))
    .map_err(|_| {
        set_last_error("rgpot_rpc_client_free: panic");
    });
}

#[cfg(all(test, feature = "rpc"))]
mod tests {
    use super::*;
    use crate::rpc::schema::potential;
    use crate::tensor::{
        rgpot_tensor_cpu_f64_2d, rgpot_tensor_cpu_f64_matrix3, rgpot_tensor_cpu_i32_1d,
        rgpot_tensor_free,
    };
    use capnp::Error as CapnpError;
    use capnp_rpc::{RpcSystem, rpc_twoparty_capnp, twoparty};
    use futures::AsyncReadExt;
    use std::ffi::CString;
    use std::io::Write;
    use std::net::{TcpListener, TcpStream};
    use std::thread;
    use std::time::Duration;

    struct InputGuard {
        input: rgpot_force_input_t,
        pos_t: *mut dlpk::sys::DLManagedTensorVersioned,
        atm_t: *mut dlpk::sys::DLManagedTensorVersioned,
        box_t: *mut dlpk::sys::DLManagedTensorVersioned,
        _pos: Vec<f64>,
        _atm: Vec<i32>,
        _box: Vec<f64>,
    }

    impl Drop for InputGuard {
        fn drop(&mut self) {
            unsafe {
                rgpot_tensor_free(self.pos_t);
                rgpot_tensor_free(self.atm_t);
                rgpot_tensor_free(self.box_t);
            }
        }
    }

    fn last_error() -> String {
        let ptr = unsafe { crate::status::rgpot_last_error() };
        unsafe { std::ffi::CStr::from_ptr(ptr) }
            .to_string_lossy()
            .into_owned()
    }

    fn make_input(n: usize) -> InputGuard {
        let mut pos = vec![0.0; 3 * n];
        if n > 1 {
            pos[3] = 1.0;
        }
        let mut atm = vec![1_i32; n];
        let mut cell = vec![10.0, 0.0, 0.0, 0.0, 10.0, 0.0, 0.0, 0.0, 10.0];
        let pos_t = unsafe { rgpot_tensor_cpu_f64_2d(pos.as_mut_ptr(), n as i64, 3) };
        let atm_t = unsafe { rgpot_tensor_cpu_i32_1d(atm.as_mut_ptr(), n as i64) };
        let box_t = unsafe { rgpot_tensor_cpu_f64_matrix3(cell.as_mut_ptr()) };
        InputGuard {
            input: rgpot_force_input_t {
                positions: pos_t,
                atomic_numbers: atm_t,
                box_matrix: box_t,
            },
            pos_t,
            atm_t,
            box_t,
            _pos: pos,
            _atm: atm,
            _box: cell,
        }
    }

    fn host_for() -> CString {
        CString::new("127.0.0.1").unwrap_or_else(|_| panic!("host CString"))
    }

    #[test]
    fn new_rejects_null_host() {
        let client = unsafe { rgpot_rpc_client_new(std::ptr::null(), 9090) };
        assert!(client.is_null());
        assert!(last_error().contains("host is NULL"), "{}", last_error());
    }

    #[test]
    fn new_rejects_invalid_utf8_host() {
        // A byte sequence that is a valid C string (no interior NUL) but not
        // valid UTF-8: a lone continuation byte.
        let bytes = [0x68u8, 0x80, 0x00];
        let host = CString::from_vec_with_nul(bytes.to_vec()).unwrap();
        let client = unsafe { rgpot_rpc_client_new(host.as_ptr(), 9090) };
        assert!(client.is_null());
        assert!(
            last_error().contains("invalid host string"),
            "{}",
            last_error()
        );
    }

    #[test]
    fn new_succeeds_for_a_well_formed_host() {
        // Connection happens lazily: construction never touches the network.
        let host = CString::new("127.0.0.1").unwrap();
        let client = unsafe { rgpot_rpc_client_new(host.as_ptr(), 9090) };
        assert!(!client.is_null());
        unsafe { rgpot_rpc_client_free(client) };
    }

    #[test]
    fn client_free_null_is_noop() {
        unsafe { rgpot_rpc_client_free(std::ptr::null_mut()) };
    }

    fn make_output() -> rgpot_force_out_t {
        rgpot_force_out_t {
            forces: std::ptr::null_mut(),
            energy: 0.0,
            variance: 0.0,
        }
    }

    #[test]
    fn calculate_rejects_null_client() {
        let input = rgpot_force_input_t {
            positions: std::ptr::null_mut(),
            atomic_numbers: std::ptr::null_mut(),
            box_matrix: std::ptr::null_mut(),
        };
        let mut output = make_output();
        let status = unsafe { rgpot_rpc_calculate(std::ptr::null_mut(), &input, &mut output) };
        assert_eq!(
            status,
            crate::status::rgpot_status_t::RGPOT_INVALID_PARAMETER
        );
        assert!(last_error().contains("client is NULL"), "{}", last_error());
    }

    #[test]
    fn calculate_rejects_null_input() {
        let host = CString::new("127.0.0.1").unwrap();
        let client = unsafe { rgpot_rpc_client_new(host.as_ptr(), 9090) };
        let mut output = make_output();
        let status = unsafe { rgpot_rpc_calculate(client, std::ptr::null(), &mut output) };
        assert_eq!(
            status,
            crate::status::rgpot_status_t::RGPOT_INVALID_PARAMETER
        );
        assert!(last_error().contains("input is NULL"), "{}", last_error());
        unsafe { rgpot_rpc_client_free(client) };
    }

    #[test]
    fn calculate_rejects_null_output() {
        let host = CString::new("127.0.0.1").unwrap();
        let client = unsafe { rgpot_rpc_client_new(host.as_ptr(), 9090) };
        let input = rgpot_force_input_t {
            positions: std::ptr::null_mut(),
            atomic_numbers: std::ptr::null_mut(),
            box_matrix: std::ptr::null_mut(),
        };
        let status = unsafe { rgpot_rpc_calculate(client, &input, std::ptr::null_mut()) };
        assert_eq!(
            status,
            crate::status::rgpot_status_t::RGPOT_INVALID_PARAMETER
        );
        assert!(last_error().contains("output is NULL"), "{}", last_error());
        unsafe { rgpot_rpc_client_free(client) };
    }

    #[test]
    fn calculate_rejects_missing_positions_tensor_before_connecting() {
        // No listener is bound on this port: a positions-tensor failure
        // must be detected (and reported) before any socket is touched,
        // or this test would hang or flake on the connection instead.
        let host = CString::new("127.0.0.1").unwrap();
        let client = unsafe { rgpot_rpc_client_new(host.as_ptr(), 1) };
        assert!(!client.is_null());
        let input = rgpot_force_input_t {
            positions: std::ptr::null_mut(),
            atomic_numbers: std::ptr::null_mut(),
            box_matrix: std::ptr::null_mut(),
        };
        let mut output = make_output();
        let status = unsafe { rgpot_rpc_calculate(client, &input, &mut output) };
        assert_eq!(status, crate::status::rgpot_status_t::RGPOT_RPC_ERROR);
        assert!(
            last_error().contains("cannot determine n_atoms"),
            "{}",
            last_error()
        );
        unsafe { rgpot_rpc_client_free(client) };
    }

    #[test]
    fn calculate_rejects_missing_atomic_numbers_tensor_before_connecting() {
        let host = CString::new("127.0.0.1").unwrap();
        let client = unsafe { rgpot_rpc_client_new(host.as_ptr(), 1) };
        let mut pos = [0.0_f64; 3];
        let pos_t = unsafe { rgpot_tensor_cpu_f64_2d(pos.as_mut_ptr(), 1, 3) };
        let input = rgpot_force_input_t {
            positions: pos_t,
            atomic_numbers: std::ptr::null_mut(),
            box_matrix: std::ptr::null_mut(),
        };
        let mut output = make_output();
        let status = unsafe { rgpot_rpc_calculate(client, &input, &mut output) };
        assert_eq!(status, crate::status::rgpot_status_t::RGPOT_RPC_ERROR);
        assert!(
            last_error().contains("atomic_numbers tensor is NULL"),
            "{}",
            last_error()
        );
        unsafe {
            rgpot_tensor_free(pos_t);
            rgpot_rpc_client_free(client);
        }
    }

    #[test]
    fn calculate_rejects_null_positions_data_without_aborting() {
        let host = CString::new("127.0.0.1").unwrap();
        let client = unsafe { rgpot_rpc_client_new(host.as_ptr(), 1) };
        let pos_t = unsafe { rgpot_tensor_cpu_f64_2d(std::ptr::null_mut(), 1, 3) };
        let mut atm = [1_i32];
        let mut cell = [10.0, 0.0, 0.0, 0.0, 10.0, 0.0, 0.0, 0.0, 10.0];
        let atm_t = unsafe { rgpot_tensor_cpu_i32_1d(atm.as_mut_ptr(), 1) };
        let box_t = unsafe { rgpot_tensor_cpu_f64_matrix3(cell.as_mut_ptr()) };
        let input = rgpot_force_input_t {
            positions: pos_t,
            atomic_numbers: atm_t,
            box_matrix: box_t,
        };
        let mut output = make_output();
        let status = unsafe { rgpot_rpc_calculate(client, &input, &mut output) };
        assert_eq!(status, crate::status::rgpot_status_t::RGPOT_RPC_ERROR);
        assert!(
            last_error().contains("positions data is NULL"),
            "{}",
            last_error()
        );
        unsafe {
            rgpot_tensor_free(pos_t);
            rgpot_tensor_free(atm_t);
            rgpot_tensor_free(box_t);
            rgpot_rpc_client_free(client);
        }
    }

    #[test]
    fn calculate_rejects_missing_box_tensor_before_connecting() {
        let host = CString::new("127.0.0.1").unwrap();
        let client = unsafe { rgpot_rpc_client_new(host.as_ptr(), 1) };
        let mut pos = [0.0_f64; 3];
        let mut atm = [1_i32];
        let pos_t = unsafe { rgpot_tensor_cpu_f64_2d(pos.as_mut_ptr(), 1, 3) };
        let atm_t = unsafe { crate::tensor::rgpot_tensor_cpu_i32_1d(atm.as_mut_ptr(), 1) };
        let input = rgpot_force_input_t {
            positions: pos_t,
            atomic_numbers: atm_t,
            box_matrix: std::ptr::null_mut(),
        };
        let mut output = make_output();
        let status = unsafe { rgpot_rpc_calculate(client, &input, &mut output) };
        assert_eq!(status, crate::status::rgpot_status_t::RGPOT_RPC_ERROR);
        assert!(
            last_error().contains("box_matrix tensor is NULL"),
            "{}",
            last_error()
        );
        unsafe {
            rgpot_tensor_free(pos_t);
            rgpot_tensor_free(atm_t);
            rgpot_rpc_client_free(client);
        }
    }

    #[test]
    fn calculate_fails_when_nothing_listens_on_the_port() {
        // Port 1 is a privileged, normally-unbound port: connecting there
        // refuses immediately instead of timing out, so this exercises the
        // real `TcpStream::connect` failure path end to end with
        // well-formed tensors.
        let host = CString::new("127.0.0.1").unwrap();
        let client = unsafe { rgpot_rpc_client_new(host.as_ptr(), 1) };
        let mut pos = [0.0_f64, 0.0, 0.0, 1.0, 0.0, 0.0];
        let mut atm = [1_i32, 1];
        let mut cell = [10.0, 0.0, 0.0, 0.0, 10.0, 0.0, 0.0, 0.0, 10.0];
        let pos_t = unsafe { rgpot_tensor_cpu_f64_2d(pos.as_mut_ptr(), 2, 3) };
        let atm_t = unsafe { crate::tensor::rgpot_tensor_cpu_i32_1d(atm.as_mut_ptr(), 2) };
        let box_t = unsafe { rgpot_tensor_cpu_f64_matrix3(cell.as_mut_ptr()) };
        let input = rgpot_force_input_t {
            positions: pos_t,
            atomic_numbers: atm_t,
            box_matrix: box_t,
        };
        let mut output = make_output();
        let status = unsafe { rgpot_rpc_calculate(client, &input, &mut output) };
        assert_eq!(status, crate::status::rgpot_status_t::RGPOT_RPC_ERROR);
        assert!(
            last_error().contains("connection failed"),
            "{}",
            last_error()
        );
        unsafe {
            rgpot_tensor_free(pos_t);
            rgpot_tensor_free(atm_t);
            rgpot_tensor_free(box_t);
            rgpot_rpc_client_free(client);
        }
    }

    fn one_shot_tcp_server<F>(handler: F) -> (u16, thread::JoinHandle<()>)
    where
        F: FnOnce(TcpStream) + Send + 'static,
    {
        let listener = TcpListener::bind("127.0.0.1:0").unwrap_or_else(|e| panic!("{e}"));
        let port = listener
            .local_addr()
            .unwrap_or_else(|e| panic!("{e}"))
            .port();
        let join = thread::spawn(move || {
            if let Ok((stream, _)) = listener.accept() {
                handler(stream);
            }
        });
        (port, join)
    }

    #[test]
    fn calculate_reports_a_closed_peer_as_rpc_error() {
        let (port, join) = one_shot_tcp_server(|stream| {
            let _ = stream.shutdown(std::net::Shutdown::Both);
        });
        let host = host_for();
        let client = unsafe { rgpot_rpc_client_new(host.as_ptr(), port) };
        let input = make_input(2);
        let mut output = make_output();
        let status = unsafe { rgpot_rpc_calculate(client, &input.input, &mut output) };
        assert_eq!(status, crate::status::rgpot_status_t::RGPOT_RPC_ERROR);
        assert!(
            last_error().contains("capabilities request failed"),
            "{}",
            last_error()
        );
        unsafe { rgpot_rpc_client_free(client) };
        let _ = join.join();
    }

    #[test]
    fn calculate_reports_a_truncated_reply_as_rpc_error() {
        let (port, join) = one_shot_tcp_server(|mut stream| {
            let _ = stream.write_all(&[0, 0, 0, 0, 0, 0, 0, 0]);
            let _ = stream.flush();
            thread::sleep(Duration::from_millis(10));
        });
        let host = host_for();
        let client = unsafe { rgpot_rpc_client_new(host.as_ptr(), port) };
        let input = make_input(2);
        let mut output = make_output();
        let status = unsafe { rgpot_rpc_calculate(client, &input.input, &mut output) };
        assert_eq!(status, crate::status::rgpot_status_t::RGPOT_RPC_ERROR);
        let msg = last_error();
        assert!(
            msg.contains("capabilities request failed")
                || msg.contains("RPC call failed")
                || msg.contains("failed to read response"),
            "{msg}"
        );
        unsafe { rgpot_rpc_client_free(client) };
        let _ = join.join();
    }

    struct FailingPotential;

    impl potential::Server for FailingPotential {
        fn get_capabilities(
            &mut self,
            _params: potential::GetCapabilitiesParams,
            mut results: potential::GetCapabilitiesResults,
        ) -> capnp::capability::Promise<(), CapnpError> {
            crate::compat::describe_server(results.get().init_capabilities(), false);
            capnp::capability::Promise::ok(())
        }

        fn calculate(
            &mut self,
            _params: potential::CalculateParams,
            _results: potential::CalculateResults,
        ) -> capnp::capability::Promise<(), CapnpError> {
            capnp::capability::Promise::err(CapnpError::failed(
                "intentional server exception".to_string(),
            ))
        }
    }

    fn start_failing_capnp_server() -> (u16, thread::JoinHandle<()>) {
        let listener = TcpListener::bind("127.0.0.1:0").unwrap_or_else(|e| panic!("{e}"));
        let port = listener
            .local_addr()
            .unwrap_or_else(|e| panic!("{e}"))
            .port();
        let join = thread::spawn(move || {
            let runtime = tokio::runtime::Runtime::new().unwrap_or_else(|e| panic!("{e}"));
            runtime.block_on(async move {
                listener
                    .set_nonblocking(true)
                    .unwrap_or_else(|e| panic!("{e}"));
                let tokio_listener =
                    tokio::net::TcpListener::from_std(listener).unwrap_or_else(|e| panic!("{e}"));
                let (stream, _) = tokio_listener
                    .accept()
                    .await
                    .unwrap_or_else(|e| panic!("{e}"));
                let capability = capnp_rpc::new_client::<potential::Client, _>(FailingPotential);
                let (reader, writer) =
                    tokio_util::compat::TokioAsyncReadCompatExt::compat(stream).split();
                let network = twoparty::VatNetwork::new(
                    futures::io::BufReader::new(reader),
                    futures::io::BufWriter::new(writer),
                    rpc_twoparty_capnp::Side::Server,
                    Default::default(),
                );
                let rpc_system = RpcSystem::new(Box::new(network), Some(capability.client));
                let _ = rpc_system.await;
            });
        });
        (port, join)
    }

    #[test]
    fn calculate_reports_server_exceptions_as_rpc_error() {
        let (port, join) = start_failing_capnp_server();
        let host = host_for();
        let client = unsafe { rgpot_rpc_client_new(host.as_ptr(), port) };
        let input = make_input(2);
        let mut output = make_output();
        let status = unsafe { rgpot_rpc_calculate(client, &input.input, &mut output) };
        assert_eq!(status, crate::status::rgpot_status_t::RGPOT_RPC_ERROR);
        let msg = last_error();
        assert!(msg.contains("intentional server exception"), "{msg}");
        unsafe { rgpot_rpc_client_free(client) };
        let _ = join.join();
    }
}
