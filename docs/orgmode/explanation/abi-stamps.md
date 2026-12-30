# ABI stamps

## ABI stamps

rgpot carries compatibility numbers that are separate from its package version. This page explains what each one covers and why it exists. The functions and macros are listed in the [C ABI reference](../reference/c_abi.md). The steps to change each number are in [Bump the ABI numbers](../contributing/developer/abi-bump.md).

### The C ABI stamp

`rgpot-core/include/rgpot.h` carries two identities. The package version (`RGPOT_VERSION` and its parts) follows the crate. The ABI stamp (`RGPOT_ABI_VERSION_MAJOR`, `RGPOT_ABI_VERSION_MINOR`, `RGPOT_ABI_LAYOUT_REVISION`) follows the layout of the exported structs and the signatures of the exported functions. A release that changes no exported symbol leaves the stamp where it is.

A consumer that loads the library at run time compares the stamp it compiled against with `rgpot_abi_stamp()` of the library it loaded, or passes its own stamp to `rgpot_abi_compatible()`. The major number moves for a change an old caller cannot survive. The minor number moves for an addition that leaves every old call valid, so a library with a higher minor still serves an older caller. The layout revision moves when an exported struct changes size, field order or field type; callers and libraries with different layout revisions never match.

The stamp is not an ELF soversion. In a Meson build with `with_rust_core`, a shared `librgpot` on Linux or macOS exports the public C ABI of `rgpot-core` and nothing else of its archive. On macOS ld64 makes the object (`-r`, `-force_load` and an `-exported_symbols_list` from the same baselines); a Windows DLL keeps its export mechanism and links the archive as it is. The build partial-links every member of `librgpot_core.a` into one object and makes every global of it local except the names in `scripts/abi_core_baseline.txt`, and those in `scripts/abi_core_rpc_baseline.txt` when rpc is on (`scripts/rust_core_public_object.py`). That link also dissolves the COMDAT groups of the C++ code in the archive. The final link then keeps the inline functions that `librgpot` refers to. `librgpot` links that object, so it exports 134 `rgpot_*` symbols, or 142 with rpc: the 80 of the C++ side and the 54 (or 62) of the core. Two of the C++ side's are `rgpot_builtin_muller_brown_new` and `rgpot_muller_brown_config_default`, three are `rgpot_leps_collinear_config_historical`, `rgpot_builtin_leps_collinear_new` and `rgpot_builtin_leps_collinear_eval`, 22 are the `rgpot_md_session_*` entry points. `rgpot_lammpc_potential`, `rgpot_minimage_wrap`, `rgpot_minimage_nearest` and `rgpot_meam_energy_forces` are among the rest. No other name of the archive is exported: not the Rust standard library, and not the C ABI of `eindir-core`, which a Rust consumer links through its own dependency. A static `librgpot` leaves the archive to the consumer, which links it from `rgpot_dep`. The Meson test `abi_core_symbols` checks the archive itself, and `rgpot_so_exports` checks the exported set of the shared library: the baseline names, the count, and no Rust-mangled, `eindir_*`, `lc_*`, `minimage_*` or `rgpot_fast_*` name.

### Scope

The C ABI stamp covers `rgpot.h` only. Other interfaces carry their own numbers:

- the C++ classes that cross the `librgpot` boundary: the layout stamp below and the soversion `kCxxSoversion`;
- the eindir objective that `rgpot_potential_t` embeds: `rgpot_eindir_abi_stamp()` and `rgpot_eindir_abi_compatible()`, which report and check the stamp of the `eindir-core` compiled into the library;
- the neighbour query: `RGPOT_NLIST_ABI` in `CppCore/rgpot/nlist/rgpot_nlist.h`;
- the plugin interface: `RGPOT_PLUGIN_API_VERSION` in `include/rgpot/plugin.h`;
- the engine libraries: `RGPOT_ENGINE_ABI_VERSION` in `CppCore/rgpot/engine_c_abi.h`;
- `librgpot_mpi`: `RGPOT_MPI_ABI_VERSION` in `CppCore/rgpot/calculator_mpi_abi.h`, with its own soversion 3.

The engine plugins (for example `libclassical_engine.so` and `libmopac_engine.so`) are built without a soversion and opened by those unversioned names. Each plugin reports `RgpotEngineAbiStamp` (`RGPOT_ENGINE_ABI_VERSION`, `RGPOT_ENGINE_ABI_MINOR`, `RGPOT_ENGINE_ABI_LAYOUT_REVISION`) through `rgpot_engine_abi_stamp`, or is minor 0, layout 1 when that symbol is absent. Because engine minor bumps add optional exports that the host probes with `dlsym` (such as `rgpot_engine_last_components` and `rgpot_engine_component_name` in minor 5, `rgpot_engine_unload_policy` in minor 7, `rgpot_engine_taylor_jet` in minor 11, `rgpot_engine_set_periodic` in minor 12, `rgpot_engine_hessian` in minor 13, and `rgpot_engine_last_eval_flags`, `rgpot_engine_set_scc_rescue` and `rgpot_engine_source_revision` in minor 14), the Rust loader's `RgpotEngineAbiStamp::serves(host)` accepts any plugin with the same major and layout revision whose minor is at most the host's (`ENGINE_ABI_MINOR`), resolving optional exports only when present and reporting them as absent otherwise, while rejecting plugins whose minor is newer than the host's. Minor 8 adds the negative code `RGPOT_ENGINE_ERR_LOCK` (-2) for a failed engine or handle lock. It exports no new symbol and changes no struct, so the layout revision stays at 1. The meson test `engine_abi_stamps` opens every standalone engine plugin of the build, `libpotlibc_engine` included when `with_potlibc` is enabled, and compares its stamp with the header.

### The C++ layout stamp

The header-only C++ classes are a second boundary. A consumer compiles `Potential`, the force structures and the pair potentials from the headers, and the library supplies their out-of-line members. A library built from another revision of those headers, or with another value of `RGPOT_HAS_CACHE`, has the same C stamp and still runs with the wrong member offsets or the wrong vtable. `CppCore/rgpot/abi/CxxLayout.hpp` stamps that boundary. It needs neither `rgpot.h` nor the Rust core.

The stamp is the C struct `rgpot_cxx_layout_stamp_t` with `revision` (`kCxxLayoutRevision`), `features` and a 64-bit `hash`. `rgpot::abi::header_stamp()` is a `constexpr` of the header: the stamp the consumer compiled against. `rgpot::abi::library_stamp()` calls the exported `rgpot_cxx_layout_stamp()`: the stamp of the loaded library. `rgpot::abi::layout_compatible()` is true when revision, feature bits and hash are equal; `rgpot_cxx_layout_compatible()` is the same check for a caller that holds only the C struct, and returns 0 for NULL.

``` cpp
#include <cstdio>

#include "rgpot/abi/CxxLayout.hpp"

int main() {
  if (!rgpot::abi::layout_compatible()) {
    std::fprintf(stderr, "librgpot was built from other C++ layouts\n");
    return 1;
  }
  return 0;
}
```

The hash folds `kCxxLayoutRevision`, the feature bits, the sizes of `void *` and `std::size_t`, and the `sizeof` and `alignof` of each covered type. For the plain structures it also folds the `offsetof` of each field, and for the enumerations the values consumers switch on. For the polymorphic classes it folds the number of virtual functions, because a vtable change does not show in `sizeof`. Feature bit 0 is `RGPOT_HAS_CACHE`, which adds the virtual `setCache` to `PotentialBase`.

Covered types:

- `ForceInput`, `ForceOut`, `ForceBatch`, `PotCaps`, `CalculatorGroup`
- `LJConfig`, `LJClusterConfig`, `MorseConfig`, `ZBLConfig`, `SuttonChenConfig`, `D2Config`, `D2CpmdConfig`, `D4Config`, `MullerBrownConfig`
- `Reentrancy` and `PotType`
- `PotentialBase`, `Potential<Derived>` (through one probe instantiation), `LJPot`, `LJClusterPot`, `MorsePot`, `ZBLPot`, `SuttonChenPot`, `SumPot`, `lr::SumPot`, `D2Pot`, `D2CpmdPot`, `MullerBrownPot`, `nlist::Builder`, `nlist::Walk`
- with the cache: `cache::EvalCounts` and `cache::PotentialCache`

The classes of the optional backends are not covered (xtb, tblite, dftd3, dftd4, ExprPot, XcKernel, Metatomic, UMA, NWChem, CPMD, MOPAC, Skala, the Fortran potentials). `D4Config` is covered, because it sits in a header of its own that does not include dftd4; `D4Pot` is not. Their headers and features differ between builds, so a stamp over them would refuse libraries that agree on everything a consumer uses.

The hash depends on the platform: operating system, architecture, standard library and data model form the tag `kCxxPlatformTag`. `kCxxSoversionTable` records the no-cache hash of each platform that CI builds, and `CppCore/rgpot/abi/cxx_soversion_ledger.txt` records a platform-independent fingerprint of the stamp's inputs for each soversion. `kCxxSoversion` is the ELF soversion of `librgpot`, read by Meson and CMake; it is not the hash.

### History

| Release    | `rgpot.h` stamp | `librgpot` soversion |
|------------|-----------------|----------------------|
| 3.5.0      | 1, 0, 1         | 3                    |
| 3.5.1      | 1, 0, 1         | 4                    |
| 3.6.0      | 1, 1, 1         | 6                    |
| 3.7.0      | 1, 2, 1         | 6                    |
| 3.8.0      | 1, 10, 1        | 9                    |
| 3.10.0     | 1, 11, 1        | 11                   |
| unreleased | 1, 13, 2        | 12                   |

3.6.0 raised the minor for `rgpot_eindir_abi_compatible`; a caller built against minor 0 still matches it. 3.7.0 raised the minor to 2 for the Hessian-vector functions. They are additions, and their state lives behind the `fused_cache` pointer of the handle, so `rgpot_potential_t` keeps its layout and the layout revision stays at 1. A 3.7 library still serves a caller built against minor 0 or 1. A caller built against minor 2 is refused by a 3.6 library. 3.8.0 raises the minor to 3 for `RGPOT_SCC_NOT_CONVERGED`, `rgpot_set_last_error` and the fused-cache settings and error kind. They are additions, no old call changes, and the layout revision stays at 1. It also raises the minor to 4 for the Taylor jet functions and the statuses `RGPOT_NO_JET` (6), `RGPOT_JET_BRANCH` (7) and `RGPOT_JET_DOMAIN` (8). The jet callback also lives behind `fused_cache`, so the layout revision stays at 1. It also raises the minor to 5 for the engine and RPC Hessian-vector interfaces. It raises the minor to 6 for `rgpot_potential_new_eam_table` and the four `RGPOT_EAM_TABLE_*` format codes. They are additions that take no new struct, so the layout revision stays at 1. It raises the minor to 8 for `rgpot_potential_hessian`, `rgpot_potential_hvp_resolved`, the analytic and dual-number Hessian callbacks, the dual-number Hessian-vector callback, `rgpot_potential_derivative_caps` and `rgpot_potential_derivative_counts`, the new structs `rgpot_derivative_caps_t` and `rgpot_derivative_counts_t`, the enum `rgpot_hessian_scheme_t`, and the values `RGPOT_HVP_AD` (4) and `RGPOT_HVP_EXACT` (5). The product takes its scheme as an `int`, so a library of minor 6 refuses the new values with `RGPOT_INVALID_PARAMETER` instead of misreading them. No existing struct changes and the new state lives behind `fused_cache`, so the layout revision stays at 1. It raises the minor to 9 for the `rgpot_mdi_server_start` export. The symbol is present in every build, so a library that reports minor 9 has it. A build without the Cargo feature `mdi` answers the call with `RGPOT_RPC_ERROR` and a message that names the feature. It raises the minor to 10 for `rgpot_rpc_client_select_orbitals`, which is an additive export behind `RGPOT_HAS_RPC`, so the layout revision stays at 1. The unreleased version raises the minor to 12 for `rgpot_rpc_calculate_batch` and `rgpot_rpc_calculate_hvp_batch`, additive exports behind `RGPOT_HAS_RPC`. The molecular-dynamics session entry points and their optional neighbour-query and neighbour-setter slots are symbols of the C++ library, not of the core C ABI, so they did not move the minor. The session operation table carries its byte size and the new slots follow `destroy`, so an older table still loads. `rgpot_md_session_get_source_indices` is one of those slots, after `set_neighbors`. An engine that leaves it null, or whose table ends before it, does not report a separate source index. The C++ layout revision stays 2. The session vtable is not one of the covered potential types, so it did not move the soversion.

The ledger notes that soversion 3 was the 3.4.0 layout, which 3.5.0 reused after the layout changed, and that 4 is the 3.5.0 layout, shipped from 3.5.1. Soversion 5 recorded `LJPot` and `MorsePot` gaining a neighbour list and a cached pair table. Soversion 6 drops the copied half-list from LJ and Morse and gives ZBL and the open Lennard-Jones cluster a neighbour list. A program linked against soversion 4 does not load `librgpot.so.6`.

Soversion 9 stamps `SumPot`, `lr::SumPot` and `PotType::LrSum`. `lr::SumPot` derives from `SumPot` now, so it grows from 56 to 120 bytes and its old constructor and `add` symbols leave the library. It also stamps `D2Config`, `D2Pot` and `PotType::D2`. It also stamps `D2CpmdConfig`, `D2CpmdPot` and `PotType::D2Cpmd`. `D4Config` gains `periodic` in the padding after `atm`, so it keeps its size and only the field offsets show it. `D2CpmdConfig` gains `symmetry`. `PotCaps` gains `analyticHessian`, `adHessian` and `adHvp`, and `PotentialBase` gains the virtuals `hessianImpl`, `hessianAdImpl` and `hessianVectorAdImpl` after `hessianVectorImpl`. The vtable changed, so `kCxxLayoutRevision` is 2. It also stamps `MullerBrownConfig` and `MullerBrownPot`. The zero-argument `MullerBrownPot` constructor remains its own symbol. It also stamps `nlist::Builder` and `nlist::Walk`, which move their state behind a pointer so each is one pointer wide. It also adds a process-unique generation id on `Neighbours`. A program linked against soversion 8 does not load `librgpot.so.9`.

Soversion 10 stamps `ForceInput::compute_stress`. The field grows `ForceInput`. No release carries soversion 10.

Soversion 11 stamps `PotCaps::energyOnly` and `PotCaps::stochasticEnergy`, which `QMCPot` sets. The two fields grow `PotCaps`. A program linked against soversion 9 does not load `librgpot.so.11`. 3.10.0 raises the C ABI minor to 11 for `rgpot_potential_calculate_stress`, `rgpot_potential_set_stress_callback`, `rgpot_potential_supports_stress` and `rgpot_stress_out_create`. They are additions, no old call changes, and the layout revision stays at 1. Minor 13 adds `rgpot_potential_set_neutral`, also with no change to an old call. Minor 14 adds `rgpot_rpc_engine_message` behind `RGPOT_HAS_RPC`. The unreleased tree moves the layout revision to 2. `rgpot_potential_t` embeds the eindir-core 0.8.1 objective, and that objective appends a descriptor pointer. The handle is larger and every field after `base` moved. The minor does not move for that. The crate version stays 3.10.0.

Soversion 12 changes no stamped type, so the layout hash is that of soversion 11. `ORCACConfig` has the new field `keep_files` in the padding after `restart`. The stamp does not cover that struct, but the exported `ORCACPot` constructor takes it by value, and a program compiled for soversion 11 leaves the byte unset. The stamp covers neither `nlist::NeighborList` nor `TersoffSiC`, which holds one. Both are smaller, because the record has no pair columns. A program compiled for soversion 11 does not load `librgpot.so.12`.

Soversion 13 stamps `LJConfig::tail_correction`. `LJConfig` grows, and `LJPot`, which holds one, grows with it.
