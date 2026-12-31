// MIT License
// Copyright 2023--present rgpot developers

//! Version of the loaded library, for callers to check against the header
//! they compiled with.
//!
//! `rgpot.h` stamps `RGPOT_VERSION` and `RGPOT_VERSION_MAJOR` / `_MINOR` /
//! `_PATCH` at generation time; these functions report the same numbers
//! from the shared object actually loaded. The C ABI follows semver: a
//! caller built against major M runs on any library of major M whose minor
//! is at least the header's.
//!
//! The ABI stamp is separate from the crate version: see
//! `rgpot_abi_stamp()` and `rgpot_abi_compatible()`.
//!
//! ```c
//! if (rgpot_version_major() != RGPOT_VERSION_MAJOR ||
//!     rgpot_version_minor() < RGPOT_VERSION_MINOR) {
//!   fprintf(stderr, "rgpot %s loaded, built against %s\n",
//!           rgpot_version(), RGPOT_VERSION);
//!   abort();
//! }
//! ```

use std::os::raw::c_char;

/// Compatibility identity of the rgpot-core C ABI.
///
/// The numbers move with the layout of the exported structs and the
/// signatures of the exported functions, not with the crate version.
#[repr(C)]
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[allow(non_camel_case_types)]
pub struct rgpot_abi_stamp_t {
    /// Incompatible changes increment this value.
    pub abi_major: u16,
    /// Additive compatible changes increment this value.
    pub abi_minor: u16,
    /// Struct and function-layout revision for this ABI major.
    pub layout_revision: u16,
}

/// ABI major of this build.
pub const RGPOT_ABI_VERSION_MAJOR: u16 = 1;
/// ABI minor of this build.
pub const RGPOT_ABI_VERSION_MINOR: u16 = 14;
/// Layout revision of this build.
///
/// Revision 2 is the eindir-core 0.8.1 objective. `eindir_objective_t` appends
/// `descriptor`, so `rgpot_potential_t` is larger and every field after `base`
/// moved.
pub const RGPOT_ABI_LAYOUT_REVISION: u16 = 2;

static VERSION: &str = concat!(env!("CARGO_PKG_VERSION"), "\0");

/// Full version string of the loaded library, as `MAJOR.MINOR.PATCH`.
///
/// The pointer refers to static storage: never free it.
#[no_mangle]
pub extern "C" fn rgpot_version() -> *const c_char {
    VERSION.as_ptr().cast()
}

static REVISION: &str = concat!(env!("RGPOT_SOURCE_REVISION"), "\0");

/// Source revision the loaded library was built from (a git short hash), or
/// an empty string when the build had no revision to record.
///
/// The pointer refers to static storage: never free it.
#[no_mangle]
pub extern "C" fn rgpot_source_revision() -> *const c_char {
    REVISION.as_ptr().cast()
}

/// Major version of the loaded library.
#[no_mangle]
pub extern "C" fn rgpot_version_major() -> u32 {
    parse(env!("CARGO_PKG_VERSION_MAJOR"))
}

/// Minor version of the loaded library.
#[no_mangle]
pub extern "C" fn rgpot_version_minor() -> u32 {
    parse(env!("CARGO_PKG_VERSION_MINOR"))
}

/// Patch version of the loaded library.
#[no_mangle]
pub extern "C" fn rgpot_version_patch() -> u32 {
    parse(env!("CARGO_PKG_VERSION_PATCH"))
}

/// Compatibility identity of the loaded library.
///
/// Compare it with the `RGPOT_ABI_*` macros of the header the caller
/// compiled with, or pass the caller's own stamp to
/// [`rgpot_abi_compatible`].
#[no_mangle]
pub extern "C" fn rgpot_abi_stamp() -> rgpot_abi_stamp_t {
    rgpot_abi_stamp_t {
        abi_major: RGPOT_ABI_VERSION_MAJOR,
        abi_minor: RGPOT_ABI_VERSION_MINOR,
        layout_revision: RGPOT_ABI_LAYOUT_REVISION,
    }
}

/// Return nonzero when the loaded library can serve a caller built with
/// `stamp`: equal major, equal layout revision, and a library minor at least
/// the caller's. A null `stamp` is not compatible.
///
/// # Safety
///
/// `stamp` must be null or point to a readable `rgpot_abi_stamp_t`.
#[no_mangle]
pub unsafe extern "C" fn rgpot_abi_compatible(stamp: *const rgpot_abi_stamp_t) -> i32 {
    if stamp.is_null() {
        return 0;
    }
    i32::from(accepts(rgpot_abi_stamp(), unsafe { *stamp }))
}

/// Whether `library` can serve a caller built with `caller`.
const fn accepts(library: rgpot_abi_stamp_t, caller: rgpot_abi_stamp_t) -> bool {
    caller.abi_major == library.abi_major
        && caller.layout_revision == library.layout_revision
        && caller.abi_minor <= library.abi_minor
}

const fn parse(s: &str) -> u32 {
    let b = s.as_bytes();
    let mut v = 0u32;
    let mut i = 0;
    while i < b.len() {
        v = v * 10 + (b[i] - b'0') as u32;
        i += 1;
    }
    v
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::ffi::CStr;

    #[test]
    fn version_string_matches_the_crate() {
        let s = unsafe { CStr::from_ptr(rgpot_version()) };
        assert_eq!(s.to_str().unwrap(), env!("CARGO_PKG_VERSION"));
        let joined = format!(
            "{}.{}.{}",
            rgpot_version_major(),
            rgpot_version_minor(),
            rgpot_version_patch()
        );
        assert!(env!("CARGO_PKG_VERSION").starts_with(&joined));
    }

    #[test]
    fn stamp_equals_the_macros() {
        assert_eq!(
            rgpot_abi_stamp(),
            stamp(
                RGPOT_ABI_VERSION_MAJOR,
                RGPOT_ABI_VERSION_MINOR,
                RGPOT_ABI_LAYOUT_REVISION
            )
        );
        let stamp = rgpot_abi_stamp();
        assert_eq!(unsafe { rgpot_abi_compatible(&stamp) }, 1);
    }

    /// The engine and RPC Hessian-vector exports are additive, so the
    /// minor moves to 5 after the Taylor jet exports.
    #[test]
    fn the_minor_counts_the_engine_and_rpc_hvp_exports() {
        assert_eq!(RGPOT_ABI_VERSION_MAJOR, 1);
        assert_eq!(rgpot_abi_stamp().abi_minor, RGPOT_ABI_VERSION_MINOR);
        assert_eq!(
            unsafe {
                rgpot_abi_compatible(&stamp(
                    1,
                    RGPOT_ABI_VERSION_MINOR - 1,
                    RGPOT_ABI_LAYOUT_REVISION,
                ))
            },
            1
        );
        assert_eq!(
            unsafe { rgpot_abi_compatible(&stamp(1, 2, RGPOT_ABI_LAYOUT_REVISION)) },
            1
        );
        assert_eq!(
            unsafe {
                rgpot_abi_compatible(&stamp(
                    1,
                    RGPOT_ABI_VERSION_MINOR + 1,
                    RGPOT_ABI_LAYOUT_REVISION,
                ))
            },
            0
        );
    }

    /// The dense Hessian, the dual-number callbacks, the resolved product,
    /// and the derivative capabilities and counts are additive, and the two
    /// new HVP scheme values extend an enum the product takes as an `int`,
    /// so minor 8 still serves every earlier minor of this layout.
    #[test]
    fn the_minor_counts_the_hessian_exports() {
        assert_eq!(RGPOT_ABI_VERSION_MAJOR, 1);
        assert_eq!(
            unsafe { rgpot_abi_compatible(&stamp(1, 8, RGPOT_ABI_LAYOUT_REVISION)) },
            1
        );
        assert_eq!(RGPOT_ABI_LAYOUT_REVISION, 2);
        for earlier in 0..RGPOT_ABI_VERSION_MINOR {
            assert_eq!(
                unsafe { rgpot_abi_compatible(&stamp(1, earlier, RGPOT_ABI_LAYOUT_REVISION)) },
                1
            );
        }
    }

    /// `rgpot_mdi_server_start` is an additive C ABI export for the optional
    /// MDI frontend, exported by every build, so the minor moves to 9 and
    /// every earlier minor of this layout still matches.
    #[test]
    fn the_minor_counts_the_mdi_export() {
        assert_eq!(RGPOT_ABI_VERSION_MAJOR, 1);
        assert_eq!(
            unsafe { rgpot_abi_compatible(&stamp(1, 9, RGPOT_ABI_LAYOUT_REVISION)) },
            1
        );
        assert_eq!(RGPOT_ABI_LAYOUT_REVISION, 2);
        for earlier in 0..RGPOT_ABI_VERSION_MINOR {
            assert_eq!(
                unsafe { rgpot_abi_compatible(&stamp(1, earlier, RGPOT_ABI_LAYOUT_REVISION)) },
                1
            );
        }
    }

    /// `rgpot_rpc_client_select_orbitals` is additive behind `RGPOT_HAS_RPC`,
    /// so minor 10 and every earlier minor of this layout still match.
    #[test]
    fn the_minor_counts_the_rpc_orbital_selection_export() {
        assert_eq!(RGPOT_ABI_VERSION_MAJOR, 1);
        assert_eq!(
            unsafe { rgpot_abi_compatible(&stamp(1, 10, RGPOT_ABI_LAYOUT_REVISION)) },
            1
        );
        assert_eq!(RGPOT_ABI_LAYOUT_REVISION, 2);
        for earlier in 0..10 {
            assert_eq!(
                unsafe { rgpot_abi_compatible(&stamp(1, earlier, RGPOT_ABI_LAYOUT_REVISION)) },
                1
            );
        }
    }

    /// The opt-in stress entry points are additive, so the minor moves to 11.
    /// Every earlier minor of this layout still matches. Layout revision 2
    /// is the embedded eindir objective with a descriptor, so a caller built
    /// against layout 1 does not.
    #[test]
    fn the_minor_counts_the_stress_entry_points() {
        assert_eq!(RGPOT_ABI_VERSION_MAJOR, 1);
        assert_eq!(
            unsafe { rgpot_abi_compatible(&stamp(1, 11, RGPOT_ABI_LAYOUT_REVISION)) },
            1
        );
        assert_eq!(RGPOT_ABI_LAYOUT_REVISION, 2);
        for earlier in 0..=11 {
            assert_eq!(
                unsafe { rgpot_abi_compatible(&stamp(1, earlier, RGPOT_ABI_LAYOUT_REVISION)) },
                1
            );
        }
        assert_eq!(unsafe { rgpot_abi_compatible(&stamp(1, 11, 1)) }, 0);
    }

    /// The batch calls of the RPC client are additive behind
    /// `RGPOT_HAS_RPC`, so the minor moves to 12 and every earlier caller
    /// of this layout still matches.
    #[test]
    fn the_minor_counts_the_rpc_batch_exports() {
        assert_eq!(RGPOT_ABI_VERSION_MAJOR, 1);
        const { assert!(RGPOT_ABI_VERSION_MINOR >= 12) };
        assert_eq!(rgpot_abi_stamp().abi_minor, RGPOT_ABI_VERSION_MINOR);
        assert_eq!(RGPOT_ABI_LAYOUT_REVISION, 2);
        for earlier in 0..RGPOT_ABI_VERSION_MINOR {
            assert_eq!(
                unsafe { rgpot_abi_compatible(&stamp(1, earlier, RGPOT_ABI_LAYOUT_REVISION)) },
                1
            );
        }
        assert_eq!(
            unsafe {
                rgpot_abi_compatible(&stamp(
                    1,
                    RGPOT_ABI_VERSION_MINOR + 1,
                    RGPOT_ABI_LAYOUT_REVISION,
                ))
            },
            0
        );
    }

    /// `rgpot_potential_set_neutral` is additive, so the minor moves to 13
    /// and every earlier caller of this layout still matches.
    #[test]
    fn the_minor_counts_the_neutral_declaration() {
        assert_eq!(RGPOT_ABI_VERSION_MAJOR, 1);
        const { assert!(RGPOT_ABI_VERSION_MINOR >= 13) };
        assert_eq!(rgpot_abi_stamp().abi_minor, RGPOT_ABI_VERSION_MINOR);
        assert_eq!(RGPOT_ABI_LAYOUT_REVISION, 2);
        for earlier in 0..RGPOT_ABI_VERSION_MINOR {
            assert_eq!(
                unsafe { rgpot_abi_compatible(&stamp(1, earlier, RGPOT_ABI_LAYOUT_REVISION)) },
                1
            );
        }
        assert_eq!(
            unsafe {
                rgpot_abi_compatible(&stamp(
                    1,
                    RGPOT_ABI_VERSION_MINOR + 1,
                    RGPOT_ABI_LAYOUT_REVISION,
                ))
            },
            0
        );
        assert_eq!(
            unsafe { rgpot_abi_compatible(&stamp(1, RGPOT_ABI_VERSION_MINOR, 1)) },
            0
        );
    }

    /// `rgpot_rpc_engine_message` is additive behind `RGPOT_HAS_RPC`, so the
    /// minor moves to 14.
    #[test]
    fn the_minor_counts_the_engine_message() {
        assert_eq!(RGPOT_ABI_VERSION_MINOR, 14);
        assert_eq!(rgpot_abi_stamp().abi_minor, 14);
        assert_eq!(RGPOT_ABI_LAYOUT_REVISION, 2);
        assert_eq!(
            unsafe { rgpot_abi_compatible(&stamp(1, 13, RGPOT_ABI_LAYOUT_REVISION)) },
            1
        );
    }

    fn stamp(major: u16, minor: u16, layout: u16) -> rgpot_abi_stamp_t {
        rgpot_abi_stamp_t {
            abi_major: major,
            abi_minor: minor,
            layout_revision: layout,
        }
    }

    #[test]
    fn a_lower_caller_minor_is_accepted() {
        let library = stamp(2, 3, 5);
        assert!(accepts(library, stamp(2, 2, 5)));
        assert!(accepts(library, stamp(2, 0, 5)));
        assert!(accepts(library, stamp(2, 3, 5)));
    }

    #[test]
    fn a_higher_caller_minor_is_refused() {
        assert!(!accepts(stamp(2, 3, 5), stamp(2, 4, 5)));
    }

    #[test]
    fn a_different_major_is_refused() {
        assert!(!accepts(stamp(2, 3, 5), stamp(1, 3, 5)));
        assert!(!accepts(stamp(2, 3, 5), stamp(3, 3, 5)));
    }

    #[test]
    fn a_different_layout_revision_is_refused() {
        assert!(!accepts(stamp(2, 3, 5), stamp(2, 3, 4)));
        assert!(!accepts(stamp(2, 3, 5), stamp(2, 3, 6)));
    }

    #[test]
    fn the_exported_check_refuses_a_foreign_layout() {
        let mut foreign = rgpot_abi_stamp();
        foreign.layout_revision += 1;
        assert_eq!(unsafe { rgpot_abi_compatible(&foreign) }, 0);
        let mut ahead = rgpot_abi_stamp();
        ahead.abi_minor += 1;
        assert_eq!(unsafe { rgpot_abi_compatible(&ahead) }, 0);
    }

    #[test]
    fn a_null_stamp_is_refused() {
        assert_eq!(unsafe { rgpot_abi_compatible(std::ptr::null()) }, 0);
    }

    /// The committed header must carry this crate's version: cbindgen
    /// stamps it only on regeneration and a release bump stamps it with
    /// potctl, so drift means one of the two was skipped.
    #[test]
    fn source_revision_is_a_c_string_of_the_build_revision() {
        let got = unsafe { std::ffi::CStr::from_ptr(rgpot_source_revision()) }
            .to_str()
            .unwrap();
        assert_eq!(got, env!("RGPOT_SOURCE_REVISION"));
        assert!(got.bytes().all(|b| b.is_ascii_alphanumeric()), "{got:?}");
    }

    #[test]
    fn committed_header_matches_the_crate() {
        let header =
            std::fs::read_to_string(concat!(env!("CARGO_MANIFEST_DIR"), "/include/rgpot.h"))
                .unwrap();
        let flat = header
            .split_whitespace()
            .collect::<Vec<_>>()
            .join(" ")
            .replace("( ", "(");
        let want = format!("#define RGPOT_VERSION \"{}\"", env!("CARGO_PKG_VERSION"));
        assert!(header.contains(&want), "rgpot.h lacks {want}");
        for (name, value) in [
            ("RGPOT_ABI_VERSION_MAJOR", RGPOT_ABI_VERSION_MAJOR),
            ("RGPOT_ABI_VERSION_MINOR", RGPOT_ABI_VERSION_MINOR),
            ("RGPOT_ABI_LAYOUT_REVISION", RGPOT_ABI_LAYOUT_REVISION),
        ] {
            let want = format!("#define {name} {value}");
            assert!(header.contains(&want), "rgpot.h lacks {want}");
        }
        for f in [
            "rgpot_version(void)",
            "rgpot_version_major(void)",
            "rgpot_version_minor(void)",
            "rgpot_version_patch(void)",
            "rgpot_abi_stamp(void)",
            "rgpot_abi_compatible(const struct rgpot_abi_stamp_t *stamp)",
            "rgpot_potential_hvp(const struct rgpot_potential_t *pot,",
            "rgpot_potential_hvp_centre(const struct rgpot_potential_t *pot,",
            "rgpot_potential_set_hvp_callback(const struct rgpot_potential_t *pot,",
            "rgpot_potential_hvp_invalidate(const struct rgpot_potential_t *pot)",
            "rgpot_potential_set_taylor_jet(const struct rgpot_potential_t *pot,",
            "rgpot_potential_taylor_jet(const struct rgpot_potential_t *pot,",
            "(*rgpot_taylor_jet_fn)(void *user_data,",
            "rgpot_ch5_2008_taylor_jet(void *user_data,",
            "typedef struct rgpot_interval_t {",
            "RGPOT_NO_JET = 6,",
            "RGPOT_JET_BRANCH = 7,",
            "RGPOT_JET_DOMAIN = 8,",
            "rgpot_potential_hvp_counts(const struct rgpot_potential_t *pot,",
            "rgpot_potential_reset_hvp_counts(const struct rgpot_potential_t *pot)",
            "(*HessianVectorCallback)(void *user_data,",
            "typedef enum rgpot_hvp_scheme_t {",
            "typedef struct rgpot_hvp_counts_t {",
            "typedef enum rgpot_fused_error_kind_t {",
            "typedef struct rgpot_fused_settings_t {",
            "rgpot_fused_settings_default(struct rgpot_fused_settings_t *out)",
            "rgpot_potential_set_fused_settings(",
            "rgpot_potential_fused_error_kind(const struct rgpot_potential_t *pot)",
            "rgpot_set_last_error(const char *msg)",
            "RGPOT_SCC_NOT_CONVERGED = 5",
            "rgpot_potential_new_eam_table(const char *path, int format, bool periodic)",
            "#define RGPOT_EAM_TABLE_AUTO 0",
            "#define RGPOT_EAM_TABLE_FUNCFL 1",
            "#define RGPOT_EAM_TABLE_SETFL 2",
            "#define RGPOT_EAM_TABLE_FINNIS_SINCLAIR 3",
            "RGPOT_HVP_AD = 4,",
            "RGPOT_HVP_EXACT = 5,",
            "rgpot_potential_hvp_resolved(const struct rgpot_potential_t *pot,",
            "rgpot_potential_set_ad_hvp_callback(const struct rgpot_potential_t *pot,",
            "typedef enum rgpot_hessian_scheme_t {",
            "RGPOT_HESSIAN_CENTRAL = 2,",
            "RGPOT_HESSIAN_ANALYTIC = 3,",
            "RGPOT_HESSIAN_AD = 4,",
            "RGPOT_HESSIAN_EXACT = 5,",
            "(*HessianCallback)(void *user_data,",
            "rgpot_potential_set_hessian_callback(const struct rgpot_potential_t *pot,",
            "rgpot_potential_set_ad_hessian_callback(const struct rgpot_potential_t *pot,",
            "rgpot_potential_hessian(const struct rgpot_potential_t *pot,",
            "typedef struct rgpot_derivative_caps_t {",
            "typedef struct rgpot_derivative_counts_t {",
            "rgpot_potential_derivative_caps(const struct rgpot_potential_t *pot,",
            "rgpot_potential_derivative_counts(const struct rgpot_potential_t *pot,",
            "rgpot_rpc_client_select_orbitals(rgpot_rpc_client_t *client,",
        ] {
            assert!(flat.contains(f), "rgpot.h lacks {f}");
        }
        assert!(
            header.contains("#define ENGINE_ERR_UNSUPPORTED 3"),
            "rgpot.h lacks ENGINE_ERR_UNSUPPORTED 3"
        );
        #[cfg(feature = "engine")]
        assert_eq!(crate::engine::ENGINE_ERR_UNSUPPORTED, 3);
        let default_step = format!(
            "#define RGPOT_HVP_DEFAULT_STEP {:.1e}",
            crate::hvp::RGPOT_HVP_DEFAULT_STEP
        );
        assert!(
            header.contains(&default_step),
            "rgpot.h lacks {default_step}"
        );
    }

    /// The value of `#define name value` in `header`.
    fn define_value(header: &str, name: &str) -> u32 {
        header
            .lines()
            .find_map(|line| {
                let mut words = line.split_whitespace();
                (words.next() == Some("#define") && words.next() == Some(name))
                    .then(|| words.next())
                    .flatten()
            })
            .unwrap_or_else(|| panic!("header lacks #define {name}"))
            .parse()
            .unwrap_or_else(|why| panic!("#define {name} is not a number: {why}"))
    }

    /// The engine ABI identity of the loader and of the generated `rgpot.h`
    /// is the one `engine_c_abi.h` declares. The numbers are read from that
    /// header, so a bump there that the loader or `rgpot.h` missed fails
    /// here whichever features this build has.
    #[test]
    fn engine_abi_identity_is_the_engine_header_identity() {
        let root = env!("CARGO_MANIFEST_DIR");
        let Ok(engine_header) =
            std::fs::read_to_string(format!("{root}/../CppCore/rgpot/engine_c_abi.h"))
        else {
            // A packaged crate carries rgpot.h but not the repository headers.
            return;
        };
        let generated = std::fs::read_to_string(format!("{root}/include/rgpot.h")).unwrap();
        for (declared, mirrored) in [
            ("RGPOT_ENGINE_ABI_VERSION", "ENGINE_ABI_VERSION"),
            ("RGPOT_ENGINE_ABI_MINOR", "ENGINE_ABI_MINOR"),
            (
                "RGPOT_ENGINE_ABI_LAYOUT_REVISION",
                "ENGINE_ABI_LAYOUT_REVISION",
            ),
            ("RGPOT_ENGINE_UNLOAD_RESIDENT", "ENGINE_UNLOAD_RESIDENT"),
            ("RGPOT_ENGINE_UNLOAD_SAFE", "ENGINE_UNLOAD_SAFE"),
        ] {
            assert_eq!(
                define_value(&generated, mirrored),
                define_value(&engine_header, declared),
                "rgpot.h {mirrored} differs from {declared} of engine_c_abi.h"
            );
        }
        #[cfg(feature = "engine")]
        {
            use crate::engine::{ENGINE_ABI_LAYOUT_REVISION, ENGINE_ABI_MINOR, ENGINE_ABI_VERSION};
            assert_eq!(
                ENGINE_ABI_VERSION as u32,
                define_value(&engine_header, "RGPOT_ENGINE_ABI_VERSION")
            );
            assert_eq!(
                u32::from(ENGINE_ABI_MINOR),
                define_value(&engine_header, "RGPOT_ENGINE_ABI_MINOR")
            );
            assert_eq!(
                u32::from(ENGINE_ABI_LAYOUT_REVISION),
                define_value(&engine_header, "RGPOT_ENGINE_ABI_LAYOUT_REVISION")
            );
        }
    }

    /// Every name in the rgpot-core ABI baseline is still declared by the
    /// committed header. The meson test `abi_core_symbols` checks the same
    /// list against the symbols the shared library exports.
    #[test]
    fn the_abi_baseline_is_declared_by_the_header() {
        let root = env!("CARGO_MANIFEST_DIR");
        let header = std::fs::read_to_string(format!("{root}/include/rgpot.h")).unwrap();
        let Ok(baseline) =
            std::fs::read_to_string(format!("{root}/../scripts/abi_core_baseline.txt"))
        else {
            // A packaged crate carries the header but not the repository scripts.
            return;
        };
        for name in baseline.lines().filter(|l| !l.is_empty()) {
            assert!(header.contains(&format!("{name}(")), "rgpot.h lacks {name}");
        }
        for name in [
            "rgpot_potential_hvp",
            "rgpot_potential_hvp_centre",
            "rgpot_potential_set_hvp_callback",
            "rgpot_potential_hvp_invalidate",
            "rgpot_potential_hvp_counts",
            "rgpot_potential_reset_hvp_counts",
            "rgpot_set_last_error",
            "rgpot_fused_settings_default",
            "rgpot_potential_set_fused_settings",
            "rgpot_potential_fused_error_kind",
            "rgpot_potential_set_taylor_jet",
            "rgpot_potential_taylor_jet",
            "rgpot_ch5_2008_taylor_jet",
            "rgpot_potential_hvp_resolved",
            "rgpot_potential_set_ad_hvp_callback",
            "rgpot_potential_set_hessian_callback",
            "rgpot_potential_set_ad_hessian_callback",
            "rgpot_potential_hessian",
            "rgpot_potential_derivative_caps",
            "rgpot_potential_derivative_counts",
            "rgpot_mdi_server_start",
        ] {
            assert!(baseline.lines().any(|l| l == name), "baseline lacks {name}");
        }
    }

    /// Minor 9 promises `rgpot_mdi_server_start` to every library, so the
    /// header declares it with no feature guard and no `mdi` define exists.
    #[test]
    fn the_mdi_export_is_declared_in_every_build() {
        let root = env!("CARGO_MANIFEST_DIR");
        let header = std::fs::read_to_string(format!("{root}/include/rgpot.h")).unwrap();
        assert!(header.contains("rgpot_mdi_server_start("));
        assert!(
            !header.contains("RGPOT_HAS_MDI"),
            "rgpot_mdi_server_start must not depend on a build feature"
        );
    }

    /// A library built without the schema feature lacks these names, so the
    /// header declares them only when RGPOT_HAS_SCHEMA is defined.
    #[test]
    fn schema_only_names_are_behind_rgpot_has_schema() {
        let root = env!("CARGO_MANIFEST_DIR");
        let header = std::fs::read_to_string(format!("{root}/include/rgpot.h")).unwrap();
        for needle in [
            "#define PROTOCOL_MAJOR ",
            "#define PROTOCOL_MINOR ",
            "rgpot_potential_set_peer_capabilities(",
        ] {
            let name = needle.trim_end_matches([' ', '(']);
            let at = header
                .find(needle)
                .unwrap_or_else(|| panic!("rgpot.h lacks {name}"));
            let open = header[..at].rfind("#if").unwrap_or(0);
            assert!(
                header[open..].starts_with("#if defined(RGPOT_HAS_SCHEMA)")
                    && !header[open..at].contains("#endif"),
                "{name} is not behind #if defined(RGPOT_HAS_SCHEMA)"
            );
        }
    }
}
