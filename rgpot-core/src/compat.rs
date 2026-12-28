// MIT License
// Copyright 2023--present rgpot developers

//! Capability handshake: decide from a backend's `Capabilities` message
//! whether this build can drive it, before any work is dispatched.
//!
//! The host states what it speaks as an [`Expectation`]. A backend that
//! declares an incompatible protocol family or major, a lower protocol minor
//! than required, a different schema identity, an incompatible DLPack
//! revision, or that lacks a required operation is refused with a message
//! naming the first mismatch. Metadata a backend leaves unset (empty family,
//! zero DLPack major) is not a declaration and is not checked.
//!
//! The eindir bridge fields are neither stated nor compared. They describe a
//! struct in memory, and only Cap'n Proto messages pass between a host and an
//! engine library or between a client and a server. A program that hands over an
//! `eindir_objective_t` calls `rgpot_eindir_abi_compatible`. Hosts and clients
//! from 3.5.0 to 4.0.0 compare the fields, but accept a peer that leaves them
//! unset.

use crate::Potentials_capnp::capabilities::{Builder, Operation, Reader};

/// Protocol family this build speaks.
pub const PROTOCOL_FAMILY: &str = "rgpot.potentials";
/// Wire-incompatible protocol revision.
pub const PROTOCOL_MAJOR: u16 = 1;
/// Additive protocol revision.
/// Minor 2's schema carries `ForceInput.wantStress`. A minor-1 peer never sets it
/// and never reads it, so the stress is treated as not requested.
pub const PROTOCOL_MINOR: u16 = 2;
/// Protocol minor that introduced the orbital-key ForceInput fields.
/// It is fixed and does not follow later bumps of `PROTOCOL_MINOR`.
pub const ORBITAL_KEY_INTRODUCED_MINOR: u16 = 2;
/// First protocol minor whose servers honour `ForceInput.wantStress`.
/// A client that asks for stress requires at least this minor.
pub const STRESS_PROTOCOL_MINOR: u16 = 2;
/// Cap'n Proto identity of `Potentials.capnp`.
pub const SCHEMA_ID: &str = "0xbd1f89fa17369103";

/// What the host requires of a backend.
#[derive(Debug, Clone)]
pub struct Expectation {
    pub family: &'static str,
    pub protocol_major: u16,
    /// Lowest protocol minor the host accepts.
    pub protocol_minor_min: u16,
    pub schema_id: &'static str,
    /// The eindir bridge of this build. Without effect: no peer is compared
    /// with it, and the field stays so that code which sets it compiles.
    pub bridge_abi_major: u16,
    /// As `bridge_abi_major`, without effect.
    pub bridge_abi_minor_max: u16,
    /// As `bridge_abi_major`, without effect.
    pub bridge_layout: u32,
    pub dlpack_major: u16,
    /// Highest DLPack minor the host can consume.
    pub dlpack_minor_max: u16,
    /// As `bridge_abi_major`, without effect.
    pub bridge_features: u64,
    pub required_operations: Vec<Operation>,
}

impl Expectation {
    /// Whether a server that meets `self` also meets `other`, for two
    /// expectations of this build. They differ only in the lowest protocol
    /// minor and in the required operations.
    #[cfg(feature = "rpc")]
    pub(crate) fn covers(&self, other: &Self) -> bool {
        self.protocol_minor_min >= other.protocol_minor_min
            && other
                .required_operations
                .iter()
                .all(|operation| self.required_operations.contains(operation))
    }
}

/// Expectation for a request that sets the orbital-key `ForceInput` fields.
pub fn force_input_expectation(uses_orbital_key: bool) -> Expectation {
    Expectation {
        protocol_minor_min: if uses_orbital_key {
            ORBITAL_KEY_INTRODUCED_MINOR
        } else {
            0
        },
        ..Expectation::default()
    }
}

impl Default for Expectation {
    fn default() -> Self {
        let stamp = eindir_core::ffi::eindir_core_abi_stamp();
        Self {
            family: PROTOCOL_FAMILY,
            protocol_major: PROTOCOL_MAJOR,
            protocol_minor_min: 0,
            schema_id: SCHEMA_ID,
            bridge_abi_major: stamp.abi_major as u16,
            bridge_abi_minor_max: stamp.abi_minor as u16,
            bridge_layout: stamp.objective_layout,
            dlpack_major: stamp.dlpack_major as u16,
            dlpack_minor_max: stamp.dlpack_minor as u16,
            bridge_features: stamp.features,
            required_operations: vec![Operation::Energy, Operation::Forces],
        }
    }
}

/// One leading `0x`, in either case, is not part of the hex digits.
fn without_hex_prefix(id: &str) -> &str {
    let bytes = id.as_bytes();
    if bytes.len() >= 2 && bytes[0] == b'0' && (bytes[1] == b'x' || bytes[1] == b'X') {
        &id[2..]
    } else {
        id
    }
}

/// Cap'n Proto file ids match after an optional `0x` prefix and ASCII case.
fn schema_ids_match(reported: &str, expected: &str) -> bool {
    without_hex_prefix(reported).eq_ignore_ascii_case(without_hex_prefix(expected))
}

fn text(result: capnp::Result<capnp::text::Reader<'_>>, field: &str) -> Result<String, String> {
    result
        .map_err(|e| format!("capabilities.{field} unreadable: {e}"))?
        .to_string()
        .map_err(|e| format!("capabilities.{field} is not UTF-8: {e}"))
}

/// Check `caps` against `want`; the error names the first incompatibility.
pub fn check_capabilities(caps: Reader<'_>, want: &Expectation) -> Result<(), String> {
    let family = text(caps.get_protocol_family(), "protocolFamily")?;
    if !family.is_empty() {
        if family != want.family {
            return Err(format!(
                "protocol family {family:?} is not {:?}",
                want.family
            ));
        }
        if caps.get_protocol_major() != want.protocol_major {
            return Err(format!(
                "protocol major {} is not {}",
                caps.get_protocol_major(),
                want.protocol_major
            ));
        }
        if caps.get_protocol_minor() < want.protocol_minor_min {
            return Err(format!(
                "protocol minor {} is below the required {}",
                caps.get_protocol_minor(),
                want.protocol_minor_min
            ));
        }
    }
    let schema_id = text(caps.get_schema_id(), "schemaId")?;
    if !schema_id.is_empty() && !schema_ids_match(&schema_id, want.schema_id) {
        return Err(format!("schema id {schema_id} is not {}", want.schema_id));
    }
    if caps.get_dlpack_major() != 0 {
        if caps.get_dlpack_major() != want.dlpack_major {
            return Err(format!(
                "DLPack major {} is not {}",
                caps.get_dlpack_major(),
                want.dlpack_major
            ));
        }
        if caps.get_dlpack_minor() > want.dlpack_minor_max {
            return Err(format!(
                "DLPack minor {} exceeds the supported {}",
                caps.get_dlpack_minor(),
                want.dlpack_minor_max
            ));
        }
    }
    let ops = caps
        .get_operations()
        .map_err(|e| format!("capabilities.operations unreadable: {e}"))?;
    let served: Vec<Operation> = ops.iter().filter_map(Result::ok).collect();
    for required in &want.required_operations {
        if !served.contains(required) {
            return Err(format!("operation {required:?} is not served"));
        }
    }
    Ok(())
}

/// An energy and its statistical error, as a `PotentialResult` carries them.
///
/// `uncertainty` is one standard error of `energy` in the unit of `energy`,
/// and `samples` the effective independent samples behind it. A result
/// written by a server that predates these fields decodes to zero
/// uncertainty, zero samples and valid forces.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct EnergyEstimate {
    pub energy: f64,
    /// One standard error of `energy`; zero when the energy is not sampled.
    pub uncertainty: f64,
    /// Effective independent samples; zero when the energy is not sampled.
    pub samples: u64,
    /// False when the backend returned no forces and `forces` is empty.
    pub forces_valid: bool,
}

impl EnergyEstimate {
    /// Read the energy fields of `result`.
    pub fn from_result(result: crate::Potentials_capnp::potential_result::Reader<'_>) -> Self {
        Self {
            energy: result.get_energy(),
            uncertainty: result.get_energy_uncertainty(),
            samples: result.get_energy_samples(),
            forces_valid: result.get_forces_valid(),
        }
    }
}

/// Whether a backend declares its energy a statistical estimate. A
/// `Capabilities` message that predates the field reads as false.
pub fn energy_is_stochastic(caps: Reader<'_>) -> bool {
    caps.get_energy_stochastic()
}

/// Decode a flat `Capabilities` message held as aligned words and check it.
pub fn check_capabilities_words(words: &[u64], want: &Expectation) -> Result<(), String> {
    let bytes = unsafe { std::slice::from_raw_parts(words.as_ptr().cast::<u8>(), words.len() * 8) };
    let mut cursor = bytes;
    let message = capnp::serialize::read_message_from_flat_slice(
        &mut cursor,
        capnp::message::ReaderOptions::new(),
    )
    .map_err(|e| format!("capabilities unreadable: {e}"))?;
    let caps = message
        .get_root::<Reader<'_>>()
        .map_err(|e| format!("capabilities unreadable: {e}"))?;
    check_capabilities(caps, want)
}

/// Fill the compatibility fields of `caps` with what this build speaks. The
/// eindir bridge and DLPack fields stay unset, because released peers refuse
/// a revision above their own.
pub fn fill_compatibility(mut caps: Builder<'_>) {
    caps.set_protocol_family(PROTOCOL_FAMILY);
    caps.set_protocol_major(PROTOCOL_MAJOR);
    caps.set_protocol_minor(PROTOCOL_MINOR);
    caps.set_schema_id(SCHEMA_ID);
    #[cfg(rgpot_schema_build_identity)]
    {
        caps.set_build_version(env!("CARGO_PKG_VERSION"));
        caps.set_build_revision(env!("RGPOT_SOURCE_REVISION"));
    }
}

/// Fill `caps` as the self-description of an rgpot RPC server.
pub fn describe_server(caps: Builder<'_>, analytic_hvp: bool) {
    describe_server_with(caps, analytic_hvp, false);
}

/// Like [`describe_server`], and also advertises `Operation::Stress` when
/// `stress` is true, that is when the potential behind the server computes
/// Cauchy stress.
pub fn describe_server_with(caps: Builder<'_>, analytic_hvp: bool, stress: bool) {
    let mut derivatives = Vec::new();
    if analytic_hvp {
        derivatives.push(Operation::HessianVector);
    }
    if stress {
        derivatives.push(Operation::Stress);
    }
    describe_server_serving(caps, &derivatives);
}

/// Like [`describe_server`], for a server that serves `derivatives` besides
/// `Operation::Energy` and `Operation::Forces`.
pub fn describe_server_serving(mut caps: Builder<'_>, derivatives: &[Operation]) {
    caps.set_backend_name("rgpot");
    caps.set_backend_version(env!("CARGO_PKG_VERSION"));
    caps.set_available(true);
    let mut served = vec![Operation::Energy, Operation::Forces];
    served.extend_from_slice(derivatives);
    let mut ops = caps.reborrow().init_operations(served.len() as u32);
    for (i, op) in served.into_iter().enumerate() {
        ops.set(i as u32, op);
    }
    fill_compatibility(caps);
}

/// Ask a connected server for its `Capabilities` and refuse it when they are
/// incompatible. A server that predates `Potential.getCapabilities` answers
/// UNIMPLEMENTED, which is reported as a missing call with the upgrade path.
#[cfg(feature = "rpc")]
pub async fn check_server(
    server: &crate::Potentials_capnp::potential::Client,
    want: &Expectation,
) -> Result<(), String> {
    let response = match server.get_capabilities_request().send().promise.await {
        Ok(response) => response,
        Err(e) if e.kind == capnp::ErrorKind::Unimplemented => {
            return Err("the server does not implement Potential.getCapabilities; \
                        upgrade the server to an rgpot release whose Potentials.capnp \
                        carries it"
                .to_string());
        }
        Err(e) => return Err(format!("capabilities request failed: {e}")),
    };
    let caps = response
        .get()
        .and_then(|r| r.get_capabilities())
        .map_err(|e| format!("capabilities unreadable: {e}"))?;
    check_capabilities(caps, want).map_err(|why| format!("server refused: {why}"))
}

/// The eindir bridge and DLPack fields of `caps`. A peer from 3.5.0 to 4.0.0
/// skips them when they are zero.
#[cfg(test)]
pub(crate) fn stated_revisions(caps: Reader<'_>) -> [u64; 6] {
    [
        caps.get_bridge_abi_major().into(),
        caps.get_bridge_abi_minor().into(),
        caps.get_bridge_layout().into(),
        caps.get_bridge_features(),
        caps.get_dlpack_major().into(),
        caps.get_dlpack_minor().into(),
    ]
}

#[cfg(test)]
mod tests {
    use super::*;
    use capnp::message::Builder as Message;

    fn message(edit: impl FnOnce(&mut Builder<'_>)) -> Message<capnp::message::HeapAllocator> {
        let mut msg = Message::new_default();
        {
            let mut caps = msg.init_root::<Builder<'_>>();
            fill_compatibility(caps.reborrow());
            let mut ops = caps.reborrow().init_operations(2);
            ops.set(0, Operation::Energy);
            ops.set(1, Operation::Forces);
            edit(&mut caps);
        }
        msg
    }

    fn verdict(edit: impl FnOnce(&mut Builder<'_>), want: &Expectation) -> Result<(), String> {
        let msg = message(edit);
        check_capabilities(msg.get_root_as_reader::<Reader<'_>>().unwrap(), want)
    }

    #[test]
    fn matching_metadata_is_accepted() {
        assert_eq!(verdict(|_| {}, &Expectation::default()), Ok(()));
    }

    #[test]
    fn unstated_metadata_is_not_a_declaration() {
        let mut msg = Message::new_default();
        {
            let mut caps = msg.init_root::<Builder<'_>>();
            let mut ops = caps.reborrow().init_operations(2);
            ops.set(0, Operation::Energy);
            ops.set(1, Operation::Forces);
        }
        let reader = msg.get_root_as_reader::<Reader<'_>>().unwrap();
        assert_eq!(check_capabilities(reader, &Expectation::default()), Ok(()));
    }

    #[test]
    fn rejection_matrix() {
        let want = Expectation::default();
        type Edit = Box<dyn FnOnce(&mut Builder<'_>)>;
        let cases: Vec<(&str, Edit, &str)> = vec![
            (
                "family",
                Box::new(|c| c.set_protocol_family("other.family")),
                "protocol family",
            ),
            (
                "major",
                Box::new(|c| c.set_protocol_major(2)),
                "protocol major",
            ),
            (
                "schema",
                Box::new(|c| c.set_schema_id("0xdeadbeef")),
                "schema id",
            ),
            (
                "dlpack major",
                Box::new(|c| c.set_dlpack_major(2)),
                "DLPack major",
            ),
            (
                "dlpack minor",
                Box::new(|c| {
                    c.set_dlpack_major(1);
                    c.set_dlpack_minor(9);
                }),
                "DLPack minor",
            ),
            (
                "operation",
                Box::new(|c| {
                    let mut ops = c.reborrow().init_operations(1);
                    ops.set(0, Operation::Energy);
                }),
                "Forces",
            ),
        ];
        for (name, edit, needle) in cases {
            let err = verdict(edit, &want).expect_err(name);
            assert!(err.contains(needle), "{name}: {err}");
        }
    }

    #[cfg(rgpot_schema_build_identity)]
    #[test]
    fn producer_reports_the_build_identity() {
        let msg = message(|_| {});
        let caps = msg.get_root_as_reader::<Reader<'_>>().unwrap();
        assert_eq!(
            caps.get_build_version().unwrap().to_str().unwrap(),
            env!("CARGO_PKG_VERSION")
        );
        assert_eq!(
            caps.get_build_revision().unwrap().to_str().unwrap(),
            env!("RGPOT_SOURCE_REVISION")
        );
    }

    #[test]
    fn eindir_bridge_fields_are_not_compared() {
        type Edit = fn(&mut Builder<'_>);
        let released_engine: Edit = |c| {
            c.set_bridge_abi_major(1);
            c.set_bridge_layout(1);
        };
        let later: Edit = |c| {
            c.set_bridge_abi_major(2);
            c.set_bridge_abi_minor(9);
            c.set_bridge_layout(7);
            c.set_bridge_features(1 << 40);
        };
        for edit in [released_engine, later] {
            assert_eq!(verdict(edit, &Expectation::default()), Ok(()));
        }
    }

    #[test]
    fn this_build_states_no_eindir_or_dlpack_revision() {
        let msg = message(|_| {});
        let caps = msg.get_root_as_reader::<Reader<'_>>().unwrap();
        assert_eq!(stated_revisions(caps), [0; 6]);
    }

    #[test]
    fn expectation_default_tracks_the_dlpack_revision_of_eindir() {
        let want = Expectation::default();
        assert_eq!(
            (want.dlpack_major, want.dlpack_minor_max),
            (1, 0),
            "update Expectation in CppCore/rgpot/abi/Handshake.hpp with these"
        );
    }

    #[test]
    fn schema_id_ignores_an_optional_0x_prefix_and_case() {
        let want = Expectation::default();
        let bare = SCHEMA_ID
            .strip_prefix("0x")
            .expect("the stored file id has an 0x prefix");
        assert_ne!(bare, want.schema_id);
        assert_eq!(verdict(|caps| caps.set_schema_id(bare), &want), Ok(()));
        let upper = bare.to_ascii_uppercase();
        assert_eq!(
            verdict(|caps| caps.set_schema_id(upper.as_str()), &want),
            Ok(())
        );
        let prefixed = format!("0X{upper}");
        assert_eq!(
            verdict(|caps| caps.set_schema_id(prefixed.as_str()), &want),
            Ok(())
        );
        let err = verdict(|caps| caps.set_schema_id("deadbeef"), &want).unwrap_err();
        assert!(err.contains("schema id"), "{err}");
    }

    #[test]
    fn protocol_minor_below_requirement_is_rejected() {
        let want = Expectation {
            protocol_minor_min: PROTOCOL_MINOR + 1,
            ..Expectation::default()
        };
        let err = verdict(|c| c.set_protocol_minor(1), &want).unwrap_err();
        assert!(err.contains("protocol minor"), "{err}");
        assert_eq!(
            verdict(|c| c.set_protocol_minor(PROTOCOL_MINOR + 1), &want),
            Ok(())
        );
    }

    #[test]
    fn this_build_speaks_protocol_minor_2() {
        assert_eq!(PROTOCOL_MINOR, 2);
        assert_eq!(STRESS_PROTOCOL_MINOR, 2);
        let msg = message(|_| {});
        let caps = msg.get_root_as_reader::<Reader<'_>>().unwrap();
        assert_eq!(caps.get_protocol_minor(), 2);
    }

    #[test]
    fn minor_1_and_minor_2_peers_differ_only_when_stress_is_requested() {
        let force_only = Expectation::default();
        let stress = Expectation {
            protocol_minor_min: STRESS_PROTOCOL_MINOR,
            ..Expectation::default()
        };
        assert_eq!(verdict(|c| c.set_protocol_minor(1), &force_only), Ok(()));
        assert_eq!(verdict(|c| c.set_protocol_minor(2), &force_only), Ok(()));
        assert_eq!(verdict(|c| c.set_protocol_minor(2), &stress), Ok(()));
        let err = verdict(|c| c.set_protocol_minor(1), &stress).unwrap_err();
        assert_eq!(err, "protocol minor 1 is below the required 2");
    }

    #[test]
    fn orbital_key_requires_its_introduction_minor() {
        assert_eq!(force_input_expectation(false).protocol_minor_min, 0);
        assert_eq!(
            force_input_expectation(true).protocol_minor_min,
            ORBITAL_KEY_INTRODUCED_MINOR
        );
    }
}

#[cfg(all(test, feature = "rpc"))]
mod server_tests {
    use super::*;
    use crate::Potentials_capnp::potential;
    use capnp::capability::Promise;

    /// Predates getCapabilities: relies on the generated default, UNIMPLEMENTED.
    struct Old;
    impl potential::Server for Old {}

    struct Current;
    impl potential::Server for Current {
        fn get_capabilities(
            &mut self,
            _p: potential::GetCapabilitiesParams,
            mut r: potential::GetCapabilitiesResults,
        ) -> Promise<(), capnp::Error> {
            describe_server(r.get().init_capabilities(), false);
            Promise::ok(())
        }
    }

    struct OtherFamily;
    impl potential::Server for OtherFamily {
        fn get_capabilities(
            &mut self,
            _p: potential::GetCapabilitiesParams,
            mut r: potential::GetCapabilitiesResults,
        ) -> Promise<(), capnp::Error> {
            let mut caps = r.get().init_capabilities();
            describe_server(caps.reborrow(), false);
            caps.set_protocol_family("other.family");
            Promise::ok(())
        }
    }

    /// The `Capabilities` that a server of rgpot 4.0.0 answered, as a flat
    /// Cap'n Proto message in hex.
    const SERVER_4_0_0: &str = concat!(
        "000000001a0000000000000004000a0000000000010001000200010000000100",
        "0100000000000000030000000000000025000000320000002500000032000000",
        "2500000013000000000000000000000000000000000000000000000000000000",
        "190000008a000000210000009a0000002900000032000000290000000a000000",
        "7267706f74000000342e302e3000000000000100000000007267706f742e706f",
        "74656e7469616c73000000000000000030786264316638396661313733363931",
        "3033000000000000342e302e300000000000000000000000",
    );

    struct Released;
    impl potential::Server for Released {
        fn get_capabilities(
            &mut self,
            _p: potential::GetCapabilitiesParams,
            mut r: potential::GetCapabilitiesResults,
        ) -> Promise<(), capnp::Error> {
            let bytes: Vec<u8> = (0..SERVER_4_0_0.len())
                .step_by(2)
                .map(|at| u8::from_str_radix(&SERVER_4_0_0[at..at + 2], 16).unwrap())
                .collect();
            let message =
                capnp::serialize::read_message(bytes.as_slice(), Default::default()).unwrap();
            let caps = message.get_root::<Reader<'_>>().unwrap();
            assert_eq!(caps.get_backend_version().unwrap(), "4.0.0");
            assert_eq!(stated_revisions(caps), [1, 0, 1, 3, 1, 0]);
            r.get().set_capabilities(caps).unwrap();
            Promise::ok(())
        }
    }

    fn verdict<S: potential::Server + 'static>(server: S) -> Result<(), String> {
        let rt = tokio::runtime::Builder::new_current_thread()
            .build()
            .unwrap();
        let local = tokio::task::LocalSet::new();
        local.block_on(&rt, async {
            let client: potential::Client = capnp_rpc::new_client(server);
            check_server(&client, &Expectation::default()).await
        })
    }

    #[test]
    fn current_server_is_accepted() {
        assert_eq!(verdict(Current), Ok(()));
    }

    #[test]
    fn server_of_4_0_0_is_accepted() {
        assert_eq!(verdict(Released), Ok(()));
    }

    #[test]
    fn server_without_get_capabilities_is_refused_naming_the_call() {
        let err = verdict(Old).unwrap_err();
        assert!(err.contains("Potential.getCapabilities"), "{err}");
        assert!(err.contains("upgrade the server"), "{err}");
    }

    #[test]
    fn server_with_another_protocol_family_is_refused() {
        let err = verdict(OtherFamily).unwrap_err();
        assert!(err.contains("server refused: protocol family"), "{err}");
    }
}
