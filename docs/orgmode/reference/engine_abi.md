# Engine plugin ABI

## Engine plugin ABI

`CppCore/rgpot/engine_c_abi.h` declares the functions a host calls to drive an engine shared library through `dlopen` and `dlsym`. The host selects the backend by the library it opens. The configuration is a versioned binary message defined by each engine. The core engines use a Cap'n Proto flat-array message whose root is the engine's params struct in `Potentials.capnp`. The potlibc engine accepts `RgpotPotlibcConfigV1` and `RgpotPotlibcConfigV2` from `rgpot/potlibc_engine.h`, and the coupled-well engine accepts `RgpotCoupledWellConfigV1` and `RgpotCoupledWellConfigV2` from `rgpot/coupled_well_engine.h`. Positions and cells are in Angstrom, energies in eV and forces in eV/Angstrom. A cell is nine doubles in row-major order.

Status codes are three-valued. 0 is success. A positive value means the evaluation failed at this input and the caller may back off. A negative value means the instance is unusable. The engines in this repository return 1 for an invalid argument, 2 when the evaluation or the setting failed (the reason is in `rgpot_engine_last_error`), and 3 when the backend does not support the operation. They return -2 (`RGPOT_ENGINE_ERR_LOCK`, minor 8) when acquiring an engine or handle lock fails. The dxtb engine returns -1 when its worker process is lost: the worker exited, or sent a malformed reply or one larger than its limit. That status is fatal; destroy the instance and create a new one. A worker that cannot be started fails creation with the reason in the error buffer. `rgpot_engine_force` and `rgpot_engine_force_batch` also return the nonzero code of the host's coordinate transform.

To open, build and test an engine, see [Open, build and test engine plugins](../howto/engine-plugins.md).

### Libraries

`CppCore/rgpot/engine/EngineTable.cc` implements every function the engine libraries export except `rgpot_engine_abi_stamp`, for any `PotentialBase`. `CppCore/rgpot/engine/EngineAbiStamp.cc` defines `rgpot_engine_abi_stamp`. Every engine plugin, including the standalone ones that do not use the table, adds that file, so all of them report the same ABI major, minor and layout revision. Each library adds one file that defines `rgpot::engine::create` (build the potential from the params message) and `rgpot::engine::backend_name`.

| library | root message | backend name | selects |
|----|----|----|----|
| `libuma_engine` | `UmaParams` | `uma` | the UMA package at `modelPath`; a `checkpointSha256` has to equal the digest that the package records |
| `libmetatomic_engine` | `MetatomicParams` | `metatomic` | the metatomic model at `modelPath`; `create` refuses `outputs` other than `energy` |
| `libxtb_engine` | `BuiltinParams` | `xtb` | GFN-xTB with the settings of `config.xtb`, or GFN2-xTB with the `XTBConfig` defaults; `name` is empty or `xtb` |
| `libclassical_engine` | `BuiltinParams` | `classical` | `name` `lj`, `ljcluster`, `morse`, `zbl`, `qsc`, `eckart`, `muller_brown`, `modified_muller_brown`, `leps_hh2`, `leps_hcl2`, `leps_fh2`, `double_well`, `coupled_proton_well` and (when built with CBE) `cbe`; with the water kernels `tip4p`, `spce`, `tip4p_pt`; with the Fortran kernels `sw`, `edip`, `lenosky`, `tersoff`, `eamal`, `fehe`, `cuh2`, `waterh`; `lj` and `ljcluster` read `config.lj`, `morse` reads `config.morse`, `zbl` reads `config.zbl` and `muller_brown` reads `config.mullerBrown`, where an empty list keeps that parameter's default; the others have no settings |
| `libdxtb_engine` | `BuiltinParams` | `dxtb` | dxtb 0.4.0 GFN1/GFN2-xTB; `config.xtb` supplies method (`gfn1`, `gfn1-xtb`, `gfn2` or `gfn2-xtb`), charge, unpaired electrons, SCF iterations, accuracy and electronic temperature; `set_charge_spin` returns 3 for a spin below 1 |
| `libcomposite_engine` | `CompositeParams` | `composite` | a weighted sum: each `CompositeTerm` names its child with a `PotentialSpec`, the `builtin` arm for `lj`, `morse`, `zbl`, `d2`, `d2cpmd`, `d4` (on a build with dftd4) and a nested `composite` (with their config arms) or the `cpmd` arm; a disabled term is not built |
| `libmopac_engine` | `BuiltinParams` | `mopac` | MOPAC; `name` is empty or `mopac`, `library` is the path of `libmopacc`, and `config.mopac` has `charge`, `spin`, `model`, `tolerance`, `maxTime` and `enginePath`; `create` refuses its other fields |
| `libnwchem_engine` | `NWChemParams` | `nwchem` | NWChem through `libnwchemc` |
| `libcpmd_engine` | `CPMDParams` | `cpmd` | CPMD through `libcpmdc` |
| `libgpr_model_engine` | `GprParams` | `gpr_model` | the fixed Gaussian-process model of `model`, through `libgpridge`; `create` refuses `oracle` |
| `libskala_engine` | `NWChemParams` | `skala` | Skala XC on NWChem; reads `basis`, `charge`, `multiplicity`, `enginePath` and `nwchemRoot`; `create` refuses a `theory` other than `dft` and the default `scf`, and the input, memory and directory fields |
| `libpotlibc_engine` | `RgpotPotlibcConfigV1` or `RgpotPotlibcConfigV2` | `potlibc` | one fixed-size or variable-size surface from the potlibc catalog |
| `libcoupled_well_engine` | `RgpotCoupledWellConfigV1` or `RgpotCoupledWellConfigV2` | `coupled-well` | one atom on the analytic two-coordinate coupled well; the message carries the atomic number and the four parameters |

`BuiltinParams.name` is compared in lower case. A config arm of another potential than `name` is refused, and so is a field that the backend cannot take, with an error that names the arm or the field.

For dxtb, `BuiltinParams.library` may name the Python executable; otherwise `RGPOT_DXTB_PYTHON` and then `python3` select it. The first of these that is set is the only one tried. Creation starts one worker process and imports Python, Torch and dxtb once. Force and HVP calls use a typed binary stream to that same process, so each call pays pipe serialization and two process crossings but no Python startup. The worker rebuilds its calculator only when the element sequence or configuration changes. The Metatomic and XTB libraries also export their own tables (`rgpot_mta_*`, `rgpot_xtb_*`). NWChem and CPMD keep the prefix-parameterized profile ABI that `NWChemPot` and `CPMDPot` load, and MOPAC keeps `mopac_c_abi.h`. The plugin interface in `include/rgpot/plugin.h` is a separate family. tblite, dftd3, dftd4, ExprPot, XcKernel and CP2K have no engine library.

Every library above except `libpotlibc_engine` and `libcoupled_well_engine` exports `rgpot_engine_force_batch`, `rgpot_engine_hvp`, `rgpot_engine_taylor_jet`, `rgpot_engine_hessian`, `rgpot_engine_abi_stamp`, `rgpot_engine_abi_compatible`, `rgpot_engine_name`, `rgpot_engine_version`, `rgpot_engine_model_digest`, `rgpot_engine_caps`, `rgpot_engine_last_error`, `rgpot_engine_set_num_threads`, `rgpot_engine_set_charge_spin`, `rgpot_engine_set_periodic`, `rgpot_engine_select_orbitals`, `rgpot_engine_copy_orbitals`, `rgpot_engine_last_components`, `rgpot_engine_component_name`, `rgpot_engine_set_cache`, `rgpot_engine_cache_counts`, `rgpot_engine_last_eval_flags`, `rgpot_engine_set_scc_rescue` and `rgpot_engine_source_revision`. Only `libcomposite_engine` has components; the others report none. Only `libxtb_engine` has an SCC rescue to switch and evaluation flags to report; the others report 0 for each system and answer code 3 to the switch. `libpotlibc_engine` and `libcoupled_well_engine` export the stamp, compatibility, name, version, caps, last-error, analytic-HVP and batch symbols; they omit the model digest, setting and component symbols. `libpotlibc_engine` serves a batch natively with one `potlibc_evaluate` call, and `libcoupled_well_engine` reports `reentrancy` 0. Both write nothing to the output buffers of a batch that fails. None of them exports `rgpot_engine_model_state`, `rgpot_engine_set_callbacks`, `rgpot_engine_hint`, `rgpot_engine_neighbor_options` or `rgpot_engine_unload_policy`.

### Persistent result cache and evaluation counts

Probe for `rgpot_engine_set_cache` and `rgpot_engine_cache_counts` when loading a plugin. Pass an engine handle and a database directory to the setter before submitting force calls. A cache-enabled build opens or creates the directory. The handle owns the open database until detachment (a null path) or destruction.

Each stored result is keyed by the potential type, a fingerprint of the potential's parameters, and the geometry. A potential that overrides its parameter fingerprint gets a new key whenever a setting that changes its output changes. The metatomic engine does this for its model path, device, length unit, dtype, determinism policy, task name, extras and every other setting the model sees. Calling `rgpot_engine_set_charge_spin` on it changes the fingerprint, so the next query is a miss that computes under the new charge and spin. Returning to an earlier charge and spin serves the earlier results again. Use a separate directory for each model when the engine does not fingerprint its parameters.

The key is a fixed 64-bit hash, stored as one version byte followed by eight little-endian bytes. The key layout does not depend on the width of `size_t` on the host. Keys written on a 64-bit little-endian host keep their bytes. The version byte goes up when results of earlier builds must not be served. Their entries stay in the directory and are not read again.

The database has no size cap and never evicts on its own. Its size is bounded by the number of distinct geometries that the caller submits. To bound it, detach the cache and delete the directory, or attach a fresh directory. Deleting the directory discards every stored result and does not corrupt a later attachment. The ABI has no call that sets a cap.

Read the two unsigned 64-bit counters after all requests in a phase return. `computed` counts geometry results produced by the kernel. `served` counts geometry results supplied by the cache. One successful batch can contribute to both counters. Take differences between snapshots to measure a phase. Attaching an existing database starts both counters at zero and retains its stored results. A count query returns status 3 when the handle has no active cache. Older plugins can omit the symbols. Record counters as unavailable in both cases.

On Windows the engine opens the path as UTF-8. A caller must pass a path that is valid Unicode. The Rust loader refuses any other path with an invalid-argument error. On other platforms the loader passes the path bytes unchanged.

#### `rgpot_engine_set_cache`

``` c
int rgpot_engine_set_cache(RgpotEnginePot *pot, const char *path);
```

Inputs  
a handle and a database path, or a null path to detach. The path is UTF-8 on Windows.

Units  
none.

Outputs  
a successful call replaces the current attachment. Detaching leaves the stored results on disk.

Errors  
1 for an invalid argument, 2 when opening fails, 3 for a build without cache support or a composite potential with per-term records. An open failure preserves the current attachment.

#### `rgpot_engine_cache_counts`

``` c
int rgpot_engine_cache_counts(RgpotEnginePot *pot, uint64_t *computed,
                              uint64_t *served);
```

Inputs  
a handle and two output pointers.

Units  
geometry results.

Outputs  
the two counts since the current cache attachment.

Errors  
1 for a null argument, 3 when the handle has no attached cache.

### Identity and version

#### `rgpot_engine_abi_version`

``` c
int rgpot_engine_abi_version(void);
```

Inputs  
none.

Units  
none.

Outputs  
the major version, `RGPOT_ENGINE_ABI_VERSION` (1).

Errors  
none; the call cannot fail.

Required symbol. A host compares the value for equality with its own `RGPOT_ENGINE_ABI_VERSION`.

#### `rgpot_engine_available`

``` c
int rgpot_engine_available(void);
```

Inputs  
none.

Units  
none.

Outputs  
nonzero when the engine can create instances. `libdxtb_engine` returns 1 only when the Python that `RGPOT_DXTB_PYTHON`, or `python3` when it is unset, selects imports Torch, dxtb 0.4.0 and tad-libcint 0.1.2 or newer, and caches that verdict for each executable; the other engines in this repository return 1.

Errors  
none; the call cannot fail.

Optional symbol. Every engine in this repository exports it. A host that finds it calls it before `rgpot_engine_create`, and the Rust loader returns `EngineError::Unavailable` without creating an instance when it returns 0. A plugin that does not export it is treated as available, so the loader does not require the symbol for a plugin to load.

#### `RgpotEngineAbiStamp`

Inputs  
none; a value type.

Units  
none.

Outputs  
three `unsigned short` fields: `abi_major` (`RGPOT_ENGINE_ABI_VERSION`, 1), `abi_minor` (`RGPOT_ENGINE_ABI_MINOR`, 14) and `layout_revision` (`RGPOT_ENGINE_ABI_LAYOUT_REVISION`, 1).

Errors  
none.

The major increments for an incompatible change. The minor increments for an addition that leaves every existing call valid: a new optional symbol, or a new field at the end of a size-prefixed structure. The layout revision increments when an existing structure changes size or field order. A host built against minor N runs against an engine of the same major and layout revision whose minor is at most N; a plugin with a newer minor than the host's is refused, while an older plugin whose newer optional exports are absent still loads. An engine without `rgpot_engine_abi_stamp` is minor 0, layout 1. Minor 1 added the stamp, `rgpot_engine_caps`, `rgpot_engine_last_error`, `rgpot_engine_set_num_threads` and `rgpot_engine_set_charge_spin`. Minor 2 added `rgpot_engine_name`, `rgpot_engine_version`, `rgpot_engine_model_digest` and the generic table for every backend. Minor 3 added `RgpotEngineCaps.orbital_selection`, `RgpotEngineCaps.orbital_copy`, `rgpot_engine_select_orbitals` and `rgpot_engine_copy_orbitals`. Minor 4 added `rgpot_engine_hvp` and the trailing `RgpotEngineCaps.analytic_hvp` field. Minor 5 added `RgpotEngineComponent`, `rgpot_engine_last_components` and `rgpot_engine_component_name`. Minor 6 adds `rgpot_engine_set_cache` and `rgpot_engine_cache_counts`. Minor 7 adds `rgpot_engine_unload_policy`, `RGPOT_ENGINE_UNLOAD_RESIDENT` and `RGPOT_ENGINE_UNLOAD_SAFE`. Minor 8 adds `RGPOT_ENGINE_ERR_LOCK`. Minors 9 and 10 are reserved. Minor 11 adds `rgpot_engine_taylor_jet`, `RgpotEngineDerivativeReport` and the trailing `RgpotEngineCaps.jet_order` field. Minor 12 adds `rgpot_engine_set_periodic`. Minor 13 adds `rgpot_engine_hessian` and the trailing `RgpotEngineCaps.analytic_hessian` field. Minor 14 adds `rgpot_engine_last_eval_flags`, `rgpot_engine_set_scc_rescue`, `rgpot_engine_source_revision` and the `RGPOT_ENGINE_EVAL_*` bits.

The persistent dxtb engine exports the shared stamp, so it reports the current `RGPOT_ENGINE_ABI_MINOR`, and it adds no field to `RgpotEngineCaps`. The version does not cover the Cap'n Proto params schema, the tensor runtime the engine links, or the model.

#### `rgpot_engine_abi_stamp`

``` c
RgpotEngineAbiStamp rgpot_engine_abi_stamp(void);
```

Inputs  
none.

Units  
none.

Outputs  
the stamp of the loaded engine.

Errors  
none; the call cannot fail.

Optional symbol.

#### `rgpot_engine_abi_compatible`

``` c
int rgpot_engine_abi_compatible(const RgpotEngineAbiStamp *host_stamp);
```

Inputs  
`host_stamp`, the stamp the host was built against.

Units  
none.

Outputs  
1 when the major and the layout revision equal the engine's and the engine's minor is at most the host's; 0 otherwise.

Errors  
a null `host_stamp` returns 0.

Optional symbol.

#### `rgpot_engine_name`

``` c
const char *rgpot_engine_name(void);
```

Inputs  
none.

Units  
none.

Outputs  
the backend name, a static NUL-terminated string (the backend name column of the library table).

Errors  
none; the call cannot fail.

Optional symbol.

#### `rgpot_engine_version`

``` c
const char *rgpot_engine_version(void);
```

Inputs  
none.

Units  
none.

Outputs  
`<name>/<rgpot version>`, a static NUL-terminated string; the version part is `unknown` when the library was built without `RGPOT_ENGINE_PROJECT_VERSION`.

Errors  
none; the call cannot fail.

Optional symbol.

### Instances

#### `RgpotPotlibcConfigV1`

Inputs  
`magic` (`RGPOT_POTLIBC_CONFIG_MAGIC`), `version` (`RGPOT_POTLIBC_CONFIG_VERSION_V1`), `atom_count` and `surface_id`.

Units  
`atom_count` is a count; the other fields have no unit.

Outputs  
passed as the exact 144-byte create message for `libpotlibc_engine`.

Errors  
a length other than 144 bytes, an unknown magic, a `version` other than `RGPOT_POTLIBC_CONFIG_VERSION_V1` (the plain error string `potlibc config version is unknown`, including when a recompiled version-1 source passes `RGPOT_POTLIBC_CONFIG_VERSION`), an empty or unterminated catalog id, zero atoms for a variable-size surface, or a nonzero count for a fixed-size surface makes `rgpot_engine_create` return NULL.

`magic` is at offset 0, `version` at offset 4, `atom_count` at offset 8 and `surface_id` at offset 16. `surface_id` has `RGPOT_POTLIBC_SURFACE_ID_CAPACITY` bytes and is NUL-terminated. `atom_count` is zero for a fixed-size catalog entry and the requested count for a variable-size entry. There is no `size` field and no reserved field. `RGPOT_POTLIBC_CONFIG_VERSION` is 2, so version-1 sources recompiled against this header must use `RGPOT_POTLIBC_CONFIG_VERSION_V1` and `RGPOT_POTLIBC_CONFIG_V1_SIZE`.

#### `RgpotPotlibcConfigV2`

Inputs  
`magic` (`RGPOT_POTLIBC_CONFIG_MAGIC`), `size` (bytes, at least `RGPOT_POTLIBC_CONFIG_MIN_SIZE`), `version` (`RGPOT_POTLIBC_CONFIG_VERSION`), `reserved` (zero), `atom_count` and `surface_id`.

Units  
`atom_count` is a count; the other fields have no unit.

Outputs  
passed as the version-2 create message for `libpotlibc_engine`.

Errors  
an unknown magic, a version other than `RGPOT_POTLIBC_CONFIG_VERSION` (the plain error string `potlibc config version is unknown`), a nonzero `reserved`, an empty or unterminated catalog id, zero atoms for a variable-size surface, or a nonzero count for a fixed-size surface makes `rgpot_engine_create` return NULL. `size < RGPOT_POTLIBC_CONFIG_MIN_SIZE` is refused as a typed size error. A message larger than `RGPOT_POTLIBC_CONFIG_MIN_SIZE` is accepted only when every unknown trailing byte up to `size` is zero.

`size` is at offset 4 and `version` is at offset 8. `surface_id` and `atom_count` have the same meaning as in `RgpotPotlibcConfigV1`.

#### `RgpotCoupledWellConfigV1`

Inputs  
`magic` (`RGPOT_COUPLED_WELL_CONFIG_MAGIC`), `version` (`RGPOT_COUPLED_WELL_CONFIG_VERSION_V1`), `atomic_number`, `reserved` (zero), `barrier_energy`, `well_position`, `transverse_spring` and `coupling`.

Units  
`barrier_energy` in eV, `well_position` in Angstrom, `transverse_spring` in eV/Angstrom<sup>2</sup> and `coupling` in 1/Angstrom.

Outputs  
passed as the exact 48-byte create message for `libcoupled_well_engine`.

Errors  
a length other than the 48 bytes of the structure, an unknown magic, a `version` other than `RGPOT_COUPLED_WELL_CONFIG_VERSION_V1` (the plain error string `coupled-well config version is unknown`, including when a recompiled version-1 source passes `RGPOT_COUPLED_WELL_CONFIG_VERSION`), a nonzero `reserved`, a non-positive `atomic_number`, a `barrier_energy`, `well_position` or `transverse_spring` that is not finite and positive, or a `coupling` that is not finite makes `rgpot_engine_create` return NULL with the reason in `errbuf`.

`magic` is at offset 0, `version` at offset 4, `atomic_number` at offset 8, `reserved` at offset 12, `barrier_energy` at offset 16, `well_position` at offset 24, `transverse_spring` at offset 32 and `coupling` at offset 40. `RGPOT_COUPLED_WELL_CONFIG_VERSION` is 2, so version-1 sources recompiled against this header must use `RGPOT_COUPLED_WELL_CONFIG_VERSION_V1` and `RGPOT_COUPLED_WELL_CONFIG_V1_SIZE`.

#### `RgpotCoupledWellConfigV2`

Inputs  
`magic` (`RGPOT_COUPLED_WELL_CONFIG_MAGIC`), `size` (bytes, at least `RGPOT_COUPLED_WELL_CONFIG_MIN_SIZE`), `version` (`RGPOT_COUPLED_WELL_CONFIG_VERSION`), `reserved0` (zero), `atomic_number`, `reserved1` (zero), `barrier_energy`, `well_position`, `transverse_spring` and `coupling`.

Units  
`barrier_energy` in eV, `well_position` in Angstrom, `transverse_spring` in eV/Angstrom<sup>2</sup> and `coupling` in 1/Angstrom.

Outputs  
passed as the version-2 create message for `libcoupled_well_engine`.

Errors  
a `size` below `RGPOT_COUPLED_WELL_CONFIG_MIN_SIZE`, an unknown magic, a version other than `RGPOT_COUPLED_WELL_CONFIG_VERSION` (the plain error string `coupled-well config version is unknown`), a nonzero reserved field, a non-positive `atomic_number`, a `barrier_energy`, `well_position` or `transverse_spring` that is not finite and positive, or a `coupling` that is not finite makes `rgpot_engine_create` return NULL with the reason in `errbuf`. A message larger than `RGPOT_COUPLED_WELL_CONFIG_MIN_SIZE` is accepted only when every unknown trailing byte up to `size` is zero.

`size` is at offset 4 and `version` is at offset 8. The physical fields have the same meaning as in `RgpotCoupledWellConfigV1`.

The engine evaluates one atom of species `atomic_number` with the energy `V0 ((x / x0)^2 - 1)^2 + k / 2 (y - alpha x^2)^2`, where `V0`, `x0`, `k` and `alpha` are the four parameters in order. The z force and the z row and column of the Hessian are zero, and the cell is ignored. See [the coupled-well how-to](../howto/coupled-well-engine.md).

#### `RgpotEnginePot`

Inputs  
none; an opaque handle.

Units  
none.

Outputs  
returned by `rgpot_engine_create` and released by `rgpot_engine_destroy`.

Errors  
none.

A handle holds the backend potential, its capabilities, the last error message and the model digest once computed.

#### `rgpot_engine_create`

``` c
RgpotEnginePot *rgpot_engine_create(const void *config, size_t config_len,
                                    char *errbuf, size_t errlen);
```

Inputs  
`config`, the library's versioned binary message; core engines use a Cap'n Proto flat-array message (as produced by `capnp::messageToFlatArray`) whose root is their params struct, while `libpotlibc_engine` accepts `RgpotPotlibcConfigV1` and `RgpotPotlibcConfigV2`, and `libcoupled_well_engine` accepts `RgpotCoupledWellConfigV1` and `RgpotCoupledWellConfigV2`; `config_len`, its length in bytes; `errbuf` and `errlen`, a buffer for the failure reason (may be null or 0).

Units  
none.

Outputs  
a new handle, or NULL on failure.

Errors  
returns NULL and writes the reason to `errbuf` (at most `errlen - 1` bytes, NUL-terminated). A null `config`, a zero `config_len` or a length that is not a multiple of 8 gives `rgpot_engine_create(<name>): a word-aligned Cap'n Proto params message is required`. An empty `modelPath` (UMA, Metatomic), an unknown `BuiltinParams.name`, a malformed message or an exception from the backend constructor gives that message. A `MetatomicParams.charge` or `spin` the model does not read, other than charge 0 or multiplicity 1, gives `rgpot_engine_create(metatomic):` followed by the reason `rgpot_engine_set_charge_spin` gives.

Required symbol. `RgpotPotlibcConfigV1` carries a magic, version, atom count and canonical surface id and is exactly 144 bytes. `RgpotPotlibcConfigV2` carries a magic, message size, version, reserved word, atom count and canonical surface id. Its atom count is zero for fixed-size surfaces and the exact count for variable-size surfaces. A version other than 1 or 2 is reported as the plain error string `potlibc config version is unknown` or `coupled-well config version is unknown`. `RgpotCoupledWellConfigV1` carries a magic, version, the accepted atomic number, one reserved word and the four coupled-well parameters and is exactly 48 bytes. `RgpotCoupledWellConfigV2` carries a magic, message size, version, two reserved words, the accepted atomic number and the four coupled-well parameters. `UmaParams` and `MetatomicParams` carry `intraopThreads` and `interopThreads` (default 1), which create applies with the rules of `rgpot_engine_set_num_threads`; a refused inter-op count fails create with the reason. `UmaParams.deterministicAlgorithms` turns on deterministic torch algorithms, so an operation without a deterministic implementation throws. `MetatomicParams.torchDeterminism` (`fast` or `deterministic`) selects the `TorchDeterminismPolicy` of the Metatomic potential. `MetatomicParams.charge`, `spin` (a value below 1 becomes 1) and `attachSystemExtras` go to the Metatomic potential; see Charge and spin below. `UmaParams.cacheDir` is the root of the cache the UMA package is unpacked into; see the UMA unpack cache below.

#### `rgpot_engine_destroy`

``` c
void rgpot_engine_destroy(RgpotEnginePot *pot);
```

Inputs  
`pot`, a handle from `rgpot_engine_create` or NULL.

Units  
none.

Outputs  
none; the handle and its backend are freed.

Errors  
none; NULL is accepted.

Required symbol. Must not run concurrently with another call on the same handle.

#### `RgpotEngineDerivativeReport`

Inputs  
none; the engine fills it in `rgpot_engine_taylor_jet`.

Units  
`scale` is in the units of the returned jet, eV/Angstrom.

Outputs  
`tracked` (0 or 1), `operations` (`long long`) and `scale` (`double`).

Errors  
none.

When `tracked` is 1, `operations` times the machine epsilon times `scale` is the engine's first-order estimate of the roundoff of the returned derivatives; it is an estimate from an operation count, not a rigorous bound. For a batch, `operations` is the sum over the systems and `scale` the largest. When `tracked` is 0, `operations` and `scale` are 0.

#### `RgpotEngineCaps`

Inputs  
`size`, set by the host to `sizeof(RgpotEngineCaps)` before `rgpot_engine_caps`.

Units  
none.

Outputs  
`size` (bytes the engine wrote), `reentrancy`, `per_image_instances`, `batched`, `periodic`, `stress`, `group_collective`, `orbital_selection`, `orbital_copy`, `analytic_hvp` and `jet_order` and `analytic_hessian`; the flags are 0 or 1.

Errors  
none.

The fields mirror rgpot's `PotCaps`. `per_image_instances` asks multi-image methods (NEB) to clone one instance per image. `batched` means the backend serves `rgpot_engine_force_batch` natively. `periodic` means periodic boundary conditions are supported. `stress` means the backend computes cell stress; the engine ABI has no call that returns it. `group_collective` means every rank of a calculator group enters each call. `orbital_selection` means the backend supports `rgpot_engine_select_orbitals`. `orbital_copy` means the backend supports `rgpot_engine_copy_orbitals`. `analytic_hvp` means `rgpot_engine_hvp` returns an exact directional product. `jet_order` is the highest order `rgpot_engine_taylor_jet` serves, 0 when the backend has no gradient jet. `analytic_hessian` means the backend has a closed-form dense Hessian, which `rgpot_engine_hessian` returns. It is independent of `analytic_hvp`: a backend may set either flag, both or neither.

`reentrancy` decides how the table admits concurrent `rgpot_engine_force` and `rgpot_engine_force_batch` calls:

- 0, shared instance: calls run concurrently on one handle (UMA, Metatomic, and the coupled-well engine).
- 1, per instance: one call at a time per handle; calls on different handles run concurrently (XTB and every potential of the classical engine).
- 2, process serial: one call at a time across all handles of the library in the process (MOPAC, NWChem, Skala).

#### `rgpot_engine_caps`

``` c
int rgpot_engine_caps(const RgpotEnginePot *pot, RgpotEngineCaps *out);
```

Inputs  
`pot`, a handle; `out`, a structure whose `size` field the host has set.

Units  
none.

Outputs  
0 on success; the engine copies at most `out->size` bytes of its structure into `out` and sets `out->size` to the number of bytes written.

Errors  
returns 1 when `pot` or `out` is null, or when `out->size` is smaller than an `unsigned`; `out` is then not written and `rgpot_engine_last_error` is not set.

Optional symbol.

#### `rgpot_engine_last_error`

``` c
size_t rgpot_engine_last_error(const RgpotEnginePot *pot, char *buf, size_t len);
```

Inputs  
`pot`, a handle; `buf` and `len`, the destination (may be null or 0 to query the length).

Units  
none.

Outputs  
the full length of the message of the last failed call on the handle, 0 when there is none; at most `len - 1` bytes are copied to `buf` and NUL-terminated.

Errors  
a null `pot` returns 0 and writes nothing.

Optional symbol. Reading does not clear the message. A successful `rgpot_engine_force`, `rgpot_engine_force_batch`, `rgpot_engine_hvp`, `rgpot_engine_taylor_jet`, `rgpot_engine_hessian`, `rgpot_engine_set_num_threads`, `rgpot_engine_set_charge_spin`, `rgpot_engine_set_periodic`, `rgpot_engine_select_orbitals` or `rgpot_engine_copy_orbitals` clears it. Under concurrent calls on one handle, a success in one call may clear a failure message written by another before the reader observes it. Errors of `rgpot_engine_create` go to its `errbuf`. May run at any time, also during an evaluation on the same handle.

#### `rgpot_engine_model_digest`

``` c
size_t rgpot_engine_model_digest(const RgpotEnginePot *pot, char *buf, size_t len);
```

Inputs  
`pot`, a handle; `buf` and `len`, the destination.

Units  
none.

Outputs  
64, with the SHA-256 of the model file as 64 lowercase hexadecimal digits copied to `buf` (at most `len - 1` bytes, NUL-terminated); 0 when the backend has no model file.

Errors  
returns 0 and writes an empty string when `pot` is null, the backend has no model file (every library except UMA, Metatomic and the Gaussian-process model), or the file cannot be read.

Optional symbol. The digest is computed on the first request and kept for the life of the handle, including a failed read. For `libuma_engine` it is the digest of the `.pt2`; the digest of the weights inside it is package metadata, under UMA checkpoint provenance below. For `libgpr_model_engine` it is the digest of the trained state at `modelPath`, or of the archive at `trainingPath` that the model was fitted to. May run at any time.

#### `rgpot_engine_set_num_threads`

``` c
int rgpot_engine_set_num_threads(RgpotEnginePot *pot, int intra_op, int inter_op);
```

Inputs  
`pot`, a handle; `intra_op` and `inter_op`, the intra-op and inter-op worker thread counts of the engine's tensor runtime (a value below 1 leaves that count alone).

Units  
none.

Outputs  
0 on success.

Errors  
returns 1 for a null `pot` (no message). Returns 3 for a backend without a tensor runtime (every library except UMA and Metatomic), with `backend has no tensor runtime` in `rgpot_engine_last_error`. Returns 2 when the runtime refuses the setting, with the reason in `rgpot_engine_last_error`.

Optional symbol. The counts act on the process's libtorch, so engines in one process share them. The inter-op count can be set once per process before the runtime starts parallel work; asking for the count already in force succeeds and another count afterwards returns 2. Must not run concurrently with another call on the same handle.

#### `rgpot_engine_set_charge_spin`

``` c
int rgpot_engine_set_charge_spin(RgpotEnginePot *pot, int charge, int spin);
```

Inputs  
`pot`, a handle; `charge`, the total charge; `spin`, the spin value (integer in `[0, 100]` for UMA; multiplicity for Metatomic and Skala).

Units  
`charge` in elementary charges; `spin` none.

Outputs  
0 on success; the next evaluations use the new values.

Errors  
returns 1 for a null `pot` or negative `spin` (no message). Returns 3 for a backend without a charge or spin, with `backend has no charge or spin to change` in `rgpot_engine_last_error`: every library except UMA, Metatomic and Skala, and Metatomic with a model that reads neither. Returns 3 for a value the backend or task cannot take (for example `spin` 0 on Metatomic or Skala, or `spin` above 100 on UMA), with the reason in `rgpot_engine_last_error`; the values in force do not change. For Metatomic the reason is `the model reads no charge (rgpot::charge), so charge <n> cannot reach it` or the same sentence for the spin multiplicity. Returns 2 when the backend throws, with the reason in `rgpot_engine_last_error`.

Optional symbol. UMA stores the values and passes them to the model at the next evaluation. Skala applies them to NWChem at once. Metatomic stores them for the next evaluations of a model that reads them; see Charge and spin below. Must not run concurrently with another call on the same handle.

#### `rgpot_engine_set_periodic`

``` c
int rgpot_engine_set_periodic(RgpotEnginePot *pot, const int periodic[3]);
```

Inputs  
`pot`, a handle; `periodic`, one flag for each row of the box: nonzero when the system repeats along that row, 0 when the direction is open.

Units  
none.

Outputs  
0 on success; the next evaluations follow the flags.

Errors  
returns 1 for a null `pot` (no message) or a null `periodic`. Returns 3 for flags the backend cannot follow, with the reason in `rgpot_engine_last_error`; the flags in force do not change. With an open direction, an evaluation returns 2 when a periodic row is zero or not finite, when two periodic rows are parallel, or when a coordinate is not finite.

Optional symbol. A slab has one open direction, a wire two and a cluster three. A new handle repeats along all three rows, and three nonzero flags bring that back; both leave the box as the host passed it. The engine does not read the row of an open direction, so it may be zero. It puts a vector there that is orthogonal to the periodic rows and long enough that no atom meets an image across it. The atoms are not wrapped along an open direction: atoms placed a cell vector apart along it are far apart. Force, batch, Hessian-vector and Taylor-jet calls all follow the flags, and one setting serves every system of a batch.

`libclassical_engine` follows the flags for its periodic potentials. A backend whose potential is not periodic accepts three zero and three nonzero flags, answers the same for both, and returns 3 for a mix. Every other periodic backend returns 3 for an open direction. Must not run concurrently with another call on the same handle.

#### `rgpot_engine_select_orbitals`

``` c
int rgpot_engine_select_orbitals(RgpotEnginePot *pot, long long key);
```

Inputs  
`pot`, a handle; `key`, the signed image or bead identifier.

Units  
none.

Outputs  
0 on success. The next force call uses the orbitals stored for `key` and parks the orbitals of the key it leaves. On CPMD backends, seeding a key means choosing the next SCF initial guess from the session's current converged orbitals or from the orbitals last converged under that key.

Errors  
returns 1 for a null `pot` (no message). Returns 3 when the backend has no orbital-selection primitive, with `backend has no orbital selection` in `rgpot_engine_last_error`. Returns 3 when the backend rejects `key` and reports it through an `Unsupported` exception, with the reason in `rgpot_engine_last_error`. Returns 2 for another backend exception, with the reason in `rgpot_engine_last_error`.

Optional symbol. `libcpmd_engine` routes this call directly to `CPMDPot::selectOrbitals`; it does not keep a second orbital table. The RPC equivalent sets `ForceInput.hasOrbitalKey` and `ForceInput.orbitalKey` on every keyed calculation. Must not run concurrently with another call on the same handle.

#### `rgpot_engine_copy_orbitals`

``` c
int rgpot_engine_copy_orbitals(RgpotEnginePot *pot, long long from_key,
                               long long to_key);
```

Inputs  
`pot`, a handle; `from_key`, source orbital slot; `to_key`, destination orbital slot.

Units  
none.

Outputs  
0 on success.

Errors  
returns 1 for a null `pot` (no message). Returns 3 when the backend has no orbital-copy primitive, with `backend has no orbital copy` in `rgpot_engine_last_error`. Returns 3 when the backend rejects the copy through an `Unsupported` exception, with the reason in `rgpot_engine_last_error`. Returns 2 for another backend exception, with the reason in `rgpot_engine_last_error`.

Optional symbol.

#### `RgpotEngineComponent`

Inputs  
none; a value type filled by `rgpot_engine_last_components`.

Units  
`energy` eV and `stress` eV/Angstrom<sup>3</sup> row-major, the term's own values before its `weight`.

Outputs  
`double weight`, `double energy`, `double stress[9]`, `int enabled` (0 for a term switched off), `int evaluated` (0 for a disabled term and before the first call) and `int has_stress`. `rgpot_engine_force` requests no stress, so a term that computes stress only on request, as the built-in potentials do, reports `has_stress` 0 and a zero `stress`.

Errors  
none.

#### `rgpot_engine_last_components`

``` c
long rgpot_engine_last_components(const RgpotEnginePot *pot,
                                  RgpotEngineComponent *out, double *forces,
                                  long capacity);
```

Inputs  
`pot`, a handle; `out`, room for `capacity` records (may be null with `capacity` 0 to query the count); `forces`, null or room for `capacity` blocks of `3 * nAtoms` doubles, `nAtoms` of the last successful call.

Units  
`forces` in eV/Angstrom, each term's own forces before its weight.

Outputs  
the number of terms of a composite engine, whatever `capacity`; the first `capacity` records are written in term order from the last successful `rgpot_engine_force` on the handle, or the last system of the last `rgpot_engine_force_batch`. The force blocks are term-major and zero for a term that was not evaluated. An engine that is not a sum returns 0 and writes nothing.

Errors  
returns -1 for a null `pot`.

Optional symbol, minor 5. The record of a failed call is that of the last successful call. The call takes the handle's call lock, so it waits for an evaluation on the same handle to finish.

#### `rgpot_engine_component_name`

``` c
size_t rgpot_engine_component_name(const RgpotEnginePot *pot, long index,
                                   char *buf, size_t len);
```

Inputs  
`pot`, a handle; `index`, a term index; `buf` and `len`, the destination (may be null or 0 to query the length).

Units  
none.

Outputs  
the full length of the term's name; at most `len - 1` bytes are copied to `buf` and NUL-terminated.

Errors  
returns 0, with `buf` set to the empty string when it has room, for a null `pot`, an engine that is not a sum, and an index outside the terms.

Optional symbol, minor 5.

#### `rgpot_engine_unload_policy`

``` c
int rgpot_engine_unload_policy(void);
```

Inputs  
none.

Units  
none.

Outputs  
`RGPOT_ENGINE_UNLOAD_SAFE` (1) when the library may be unloaded after its last handle is destroyed, or `RGPOT_ENGINE_UNLOAD_RESIDENT` (0) when it must stay loaded.

Errors  
none; the call cannot fail.

Optional symbol, minor 7. Without it every engine library stays loaded for the life of the process. A host honours the answer only from an engine whose `rgpot_engine_abi_stamp` reports minor 7 or later, and unloads only after `rgpot_engine_destroy` has returned for every handle. Return `RGPOT_ENGINE_UNLOAD_SAFE` only when no thread, TLS destructor, `atexit` handler or callback of the library outlives its last handle, and the library links no runtime that keeps process state, such as OpenMP, CUDA, Torch, MPI, GROMACS, LAMMPS or OpenMM. No engine in this repository exports it.

### Evaluation

#### `rgpot_engine_coord_transform`

``` c
typedef int (*rgpot_engine_coord_transform)(void *user, long nAtoms,
                                            double *positions, double *box);
```

Inputs  
`user`, the `transform_user` pointer of the force call; `nAtoms`; `positions`, 3\*nAtoms doubles; `box`, 9 doubles, row-major.

Units  
`positions` and `box` in Angstrom.

Outputs  
0 on success; the transform edits `positions` and `box` in place.

Errors  
a nonzero return aborts the force call, which returns the same code.

The engine applies the transform to its own scratch copy, so the caller's buffers are not changed. An example is a molecular-box convention that recentres a gas-phase molecule in a fixed cell.

#### `rgpot_engine_force`

``` c
int rgpot_engine_force(RgpotEnginePot *pot, long nAtoms, const double *positions,
                       const int *atomicNrs, double *forces, double *energy,
                       double *variance, const double *box,
                       rgpot_engine_coord_transform transform,
                       void *transform_user);
```

Inputs  
`pot`, a handle; `nAtoms`, the atom count; `positions`, 3\*nAtoms doubles, row-major (x, y, z per atom); `atomicNrs`, nAtoms atomic numbers; `box`, 9 doubles, row-major; `transform` and `transform_user`, an optional coordinate transform (may be NULL).

Units  
`positions` and `box` in Angstrom; energy in eV; forces in eV/Angstrom.

Outputs  
0 on success; `forces`, 3\*nAtoms doubles in the layout of `positions`; `*energy`; `*variance`, the backend's uncertainty estimate without unit conversion (0 for backends that have none; `variance` may be NULL).

Errors  
returns 1 when `pot`, `positions`, `atomicNrs`, `forces`, `energy` or `box` is null or `nAtoms` is not positive, with `invalid argument` in `rgpot_engine_last_error`. Returns the transform's nonzero code with `coordinate transform returned <code>`. Returns 2 when the backend throws, with the exception text in `rgpot_engine_last_error` and on standard error as `rgpot_engine(<name>): <text>`. On failure `forces`, `*energy` and `*variance` are not written.

Required symbol. Any thread may call it on any handle; concurrency follows `RgpotEngineCaps.reentrancy`. When the host holds the Python GIL, the call releases it during the evaluation.

#### `rgpot_engine_force_batch`

``` c
int rgpot_engine_force_batch(RgpotEnginePot *pot, long nSystems, long nAtoms,
                             const double *positions, const int *atomicNrs,
                             double *forces, double *energies, double *variances,
                             const double *boxes,
                             rgpot_engine_coord_transform transform,
                             void *transform_user);
```

Inputs  
`pot`, a handle; `nSystems` systems of one composition (`nAtoms`, `atomicNrs` with nAtoms entries); `positions`, 3\*nAtoms\*nSystems doubles with system stride 3\*nAtoms; `boxes`, 9\*nSystems doubles with system stride 9; `transform` and `transform_user`, applied per system (may be NULL).

Units  
as `rgpot_engine_force`.

Outputs  
0 on success; `forces`, 3\*nAtoms\*nSystems doubles in the layout of `positions`; `energies`, nSystems doubles; `variances`, nSystems doubles (may be NULL).

Errors  
returns 1 when a required pointer is null or `nSystems` or `nAtoms` is not positive, with `invalid argument (batch)` in `rgpot_engine_last_error`. Returns the first nonzero transform code; no system is evaluated. Returns 2 when the backend throws, with the reason as for `rgpot_engine_force`. The backend writes `forces` in place, so after a code 2 `forces` may be partly written; `energies` and `variances` are not written.

#### `rgpot_engine_hvp`

``` c
int rgpot_engine_hvp(RgpotEnginePot *pot, long nAtoms,
                     const double *positions, const int *atomicNrs,
                     const double *direction, double *hv_out,
                     const double *box);
```

Inputs  
the potential and geometry as for `rgpot_engine_force`, plus `direction` with `3 * nAtoms` Cartesian entries; `direction` and `hv_out` must not overlap.

Units  
positions, box and direction in Angstrom; `hv_out` is the energy Hessian (eV/Angstrom squared) times that direction, hence eV/Angstrom.

Outputs  
`RGPOT_ENGINE_OK` and the exact energy-Hessian product in `hv_out`.

Errors  
returns `RGPOT_ENGINE_ERR_INVALID` for a NULL pointer, an invalid atom count, or overlapping `direction` and `hv_out`; `RGPOT_ENGINE_ERR_UNSUPPORTED` when the potential does not advertise `analytic_hvp`; and `RGPOT_ENGINE_ERR_EVAL` when the implementation throws. The reason is available from `rgpot_engine_last_error`.

Optional symbol. Absence of the symbol or a false `analytic_hvp` is a hard unsupported result; the adapter and Rust loader never approximate it with finite differences. For learning engines the call is also an incorporation boundary. A variant for groups of different compositions would be a separate symbol.

#### `rgpot_engine_taylor_jet`

``` c
int rgpot_engine_taylor_jet(RgpotEnginePot *pot, long nSystems, long nAtoms,
                            const double *positions, const int *atomicNrs,
                            const double *directions, long order,
                            double *jet_out,
                            RgpotEngineDerivativeReport *report,
                            const double *boxes);
```

Inputs  
`nSystems` systems sharing one composition (`atomicNrs`, `nAtoms`), as for `rgpot_engine_force_batch`. `positions` and `directions` hold `nSystems * 3 * nAtoms` doubles, `boxes` holds `nSystems * 9`, and `order` is the highest order wanted. `jet_out` holds `order * nSystems * 3 * nAtoms` doubles laid out `[order][system][3 * nAtoms]` and must not overlap `directions`, the geometry buffers or `report`. `report` may be NULL.

Units  
positions, boxes and directions in Angstrom; every block of `jet_out` is eV/Angstrom, a force, because the Angstrom of the line parameter is absorbed by the direction.

Outputs  
`RGPOT_ENGINE_OK` and, in block `k - 1` of system `s`, the exact `k`-th derivative with respect to `t` of the energy gradient at `positions_s + t * directions_s`, at `t = 0`. These are derivatives, not Taylor coefficients, and not the interval enclosures of the energy jet of `rgpot_jet_*`. Block 0 is the Hessian-vector product, so an engine that serves the jet also serves what `rgpot_engine_hvp` returns, and for the same inputs the two agree in every bit when the backend takes both from one evaluation. `report` receives `RgpotEngineDerivativeReport` for the whole call: when `tracked` is nonzero, `operations` times the machine epsilon times `scale` is the engine's first-order estimate (not a rigorous bound) of the roundoff of the returned derivatives, with `operations` summed and `scale` the largest over the systems; when `tracked` is 0 the other fields are 0.

Errors  
returns `RGPOT_ENGINE_ERR_INVALID` for a NULL pointer, an invalid system or atom count, `order` below 1 or overlapping buffers; `RGPOT_ENGINE_ERR_UNSUPPORTED` when the backend has no gradient jet or `order` exceeds `jet_order`; and `RGPOT_ENGINE_ERR_EVAL` when the implementation throws. The reason is available from `rgpot_engine_last_error`. Nothing is written to `jet_out` or `report` on an error.

Optional symbol, minor 11. A backend serves it by deriving `rgpot::GradientJet` next to its potential class; the table finds the interface with `dynamic_cast`, so `PotentialBase` and its layout stamp do not change. Absence of the symbol, `jet_order` 0 or an order above `jet_order` is a hard unsupported result; the adapter and the Rust loader never approximate it with finite differences. A host loads an engine of an earlier minor that has neither the symbol nor the trailing caps field, and gets that unsupported result only when it asks for the jet.

#### `rgpot_engine_hessian`

``` c
int rgpot_engine_hessian(RgpotEnginePot *pot, long nAtoms,
                         const double *positions, const int *atomicNrs,
                         double *hessian_out, const double *box);
```

Inputs  
the potential and geometry as for `rgpot_engine_force`. `hessian_out` must not overlap `positions`, `atomicNrs` or `box`.

Units  
positions and box in Angstrom; `hessian_out` is the energy Hessian in eV/Angstrom squared, row-major, with `3 * nAtoms` rows.

Outputs  
`RGPOT_ENGINE_OK` and the exact energy Hessian in `hessian_out`. A backend that advertises `analytic_hessian` writes it from its dense Hessian in one call. A backend that advertises only `analytic_hvp` gets each column from `rgpot_engine_hvp` on one unit direction.

Errors  
returns `RGPOT_ENGINE_ERR_INVALID` for a NULL pointer, an invalid atom count, an overflowing dimension, or an overlapping output; `RGPOT_ENGINE_ERR_UNSUPPORTED` when the potential advertises neither `analytic_hessian` nor `analytic_hvp`; and `RGPOT_ENGINE_ERR_EVAL` when the implementation throws. The reason is available from `rgpot_engine_last_error`.

Optional symbol. Absence of the symbol, or neither `analytic_hessian` nor `analytic_hvp`, is a hard unsupported result. The table does not call a numerical Hessian. The Rust loader calls the symbol only when `analytic_hessian` is set.

### Evaluation flags and the SCC rescue

A self-consistent backend can return success for an SCC that did not converge at the configured settings. The GFN-xTB backend retries such an SCC with a smeared occupation at 1000, 3000 and 5000 K and then cools back to the configured temperature; the energy it returns can belong to another self-consistent state than a plain SCC reaches. `rgpot_engine_last_eval_flags` says which systems of the last call needed that, and `rgpot_engine_set_scc_rescue` turns the rescue off so that such an SCC fails the call instead. The defaults are unchanged: the rescue is on and a host that reads no flags sees the same answers as before minor 14. A cached answer carries `RGPOT_ENGINE_EVAL_CACHED` only, because the call ran no SCC. A backend with flags is evaluated one system at a time by `rgpot_engine_force_batch`, so each system gets its own flags.

#### `rgpot_engine_last_eval_flags`

``` c
long rgpot_engine_last_eval_flags(const RgpotEnginePot *pot, uint64_t *flags,
                                  long capacity);
```

Inputs  
`pot`, a handle; `flags`, room for `capacity` values (may be null with `capacity` 0 to query the count).

Units  
none.

Outputs  
the number of systems the last `rgpot_engine_force` (1) or `rgpot_engine_force_batch` (`nSystems`) evaluated, whatever `capacity`; the first `capacity` values are written in system order. 0 before the first call and after a failed one. Each value is a set of bits: `RGPOT_ENGINE_EVAL_SCC_RESCUED` (`0x1`) when the SCC converged only after the rescue, `RGPOT_ENGINE_EVAL_SCC_RETRIED` (`0x2`) when the first attempt failed and a second one at the configured settings, from the engine's own guess, converged, and `RGPOT_ENGINE_EVAL_CACHED` (`0x4`) when the attached result cache served the answer.

Errors  
returns -1 for a null `pot`.

Optional symbol, minor 14. A backend that tells nothing about its evaluations reports 0 for each system. May run at any time.

#### `rgpot_engine_set_scc_rescue`

``` c
int rgpot_engine_set_scc_rescue(RgpotEnginePot *pot, int enabled);
```

Inputs  
`pot`, a handle; `enabled`, nonzero for the rescue (the default) and 0 to switch it off.

Units  
none.

Outputs  
0 on success.

Errors  
returns 1 for a null `pot`, 2 when the setting fails and 3 for a backend without an SCC rescue; codes 2 and 3 record the reason in `rgpot_engine_last_error`.

Optional symbol, minor 14. With the rescue off an SCC that does not converge fails the evaluation with code 2 and a `rgpot_engine_last_error` that names the iteration budget and the temperature. The setting is part of the result-cache key of `libxtb_engine`, so a result cached under the other setting is not served. The call must not run concurrently with a call on the same handle.

#### `rgpot_engine_source_revision`

``` c
const char *rgpot_engine_source_revision(void);
```

Inputs  
none.

Units  
none.

Outputs  
the source revision the library was built from (a git short hash or `RGPOT_SOURCE_REVISION`), or the empty string when the build had none to record; static storage.

Errors  
none; the call cannot fail.

Optional symbol, minor 14.

### Learning engines

No engine in this repository implements this set; the entries state what the header requires. `libgpr_engine` of gpridge implements it.

The surrogate is a function of the positions. The atomic numbers and the box of the first evaluation on a handle belong to it, and an engine need not compare those of a later call with them, so a host creates one handle per system. `rgpot::EnginePot` declares no incorporation boundary, so a learning engine answers it from the oracle at every call.

#### `RgpotEngineGprGate`

Inputs  
`magic` (`RGPOT_ENGINE_GPR_GATE_MAGIC`, `0x47505247`), `version` (`RGPOT_ENGINE_GPR_GATE_VERSION`, 1), `sigmaLoFactor`, `sigmaHiFactor`, `certifyBelowForce`, `refitTrainingRevisions`.

Units  
`sigmaLoFactor` and `sigmaHiFactor` are multiples of the model's likelihood noise (none); `certifyBelowForce` in eV/Angstrom; `refitTrainingRevisions` is a count.

Outputs  
passed as the `config` blob of `rgpot_engine_create` to a learning engine.

Errors  
none in the header; an engine dispatches on `magic`.

The model answers below `sigmaLoFactor` times its noise. Above `sigmaHiFactor` times its noise the geometry is not learned from. Positive infinity sets no upper bound. A model with few training geometries is that uncertain nearly everywhere, and a finite bound then keeps out the geometries that it needs, so a host that starts without training data sets infinity. A predicted force magnitude below `certifyBelowForce` forces a ground-truth call; a non-positive value disables this check. `refitTrainingRevisions` is the refit cadence in training-set appends; 0 refits at every incorporation boundary. `GprParams` of `Potentials.capnp` carries the same settings and names the oracle. The structure is for a host that writes no Cap'n Proto and registers its oracle with `rgpot_engine_set_callbacks`.

#### `rgpot_engine_model_state`

``` c
unsigned long long rgpot_engine_model_state(const RgpotEnginePot *pot);
```

Inputs  
`pot`, a handle.

Units  
none.

Outputs  
a monotone counter that increments on every refit, hyperparameter change or observation incorporation.

Errors  
none in the header.

Optional symbol. Host caches keyed on model output are valid only while the value is unchanged. Acquisition never increments it. An engine without the symbol behaves as a counter fixed at 0.

#### `rgpot_engine_acquire_reason`

Inputs  
none; an enum.

Units  
none.

Outputs  
`RGPOT_ACQUIRE_VARIANCE` (1, predictive variance above the low threshold), `RGPOT_ACQUIRE_CERTIFY` (2, checking a surrogate convergence claim), `RGPOT_ACQUIRE_BATCH` (3, batched acquisition sweep), `RGPOT_ACQUIRE_REJECT` (4, geometry above the high threshold, evaluated and not incorporated).

Errors  
none.

Passed to `RgpotEngineCallbacks.on_acquire`.

#### `RgpotEngineCallbacks`

Inputs  
`ctx`, passed back to every callback; `oracle`, the ground-truth evaluation; `on_acquire` and `on_model_update`, notifications (either may be NULL).

Units  
`oracle` uses the units of `rgpot_engine_force` (Angstrom, eV, eV/Angstrom).

Outputs  
`oracle` writes `forces` (3\*nAtoms doubles) and `*energy` and returns a three-valued status like `rgpot_engine_force`; it has no variance.

Errors  
none.

`on_acquire` fires when the engine delegates a point to the oracle. `on_model_update` fires after each incorporation with the new model-state value; host state built from history (quasi-Newton memory, cached factorizations) must be reset there.

#### `rgpot_engine_set_callbacks`

``` c
int rgpot_engine_set_callbacks(RgpotEnginePot *pot,
                               const RgpotEngineCallbacks *callbacks);
```

Inputs  
`pot`, a handle; `callbacks`, copied by the engine.

Units  
none.

Outputs  
a three-valued status.

Errors  
the header defines no codes beyond the three-valued convention.

Optional symbol. A NULL `callbacks` pointer clears the registration. On success the engine copies the struct and uses the new `ctx` from then on. It must not use a previously registered `ctx` after the call returns, so the host may free that `ctx` once a replacing or clearing call has returned zero. The new `ctx` must stay valid until a later successful call replaces or clears it, or until `rgpot_engine_destroy` returns. On a nonzero return the previous registration remains in effect and the engine must not retain the supplied struct or its `ctx`, so the host may free that `ctx`. Engines built before the header said so, under the same 1.5 identity, may have kept a refused `ctx`. A host that cannot tell must keep every `ctx` it supplied valid until `rgpot_engine_destroy` returns; `EngineSession` does that for refused contexts. `rgpot_engine_create` takes no callbacks, so they can be registered only on a handle it has already returned. A learning engine therefore creates without an oracle and requires one before the first evaluation. An evaluation that needs the oracle before one is registered fails with a nonzero code. Must not run concurrently with another call on the same handle.

#### `rgpot_engine_hint`

``` c
int rgpot_engine_hint(RgpotEnginePot *pot, const void *msg, size_t msg_len,
                      char *errbuf, size_t errlen);
```

Inputs  
`pot`, a handle; `msg` and `msg_len`, a Cap'n Proto flat-array message whose root is the engine's hint struct in `Potentials.capnp`; `errbuf` and `errlen`, a buffer for the reason.

Units  
none.

Outputs  
a three-valued status; on success the new configuration takes effect.

Errors  
the engine validates the resulting configuration as a whole; on failure the previous configuration stays active and `errbuf` holds the reason.

Optional symbol. For learning engines it is also the host-initiated incorporation boundary. A NULL `msg` with `msg_len` 0 changes no setting and declares the boundary alone; it succeeds when no acquired point waits for one. Must not run concurrently with another call on the same handle.

#### `RgpotEngineNeighborOptions`

Inputs  
none; filled by `rgpot_engine_neighbor_options`.

Units  
`cutoff` in Angstrom; `full_list` and `strict` none.

Outputs  
`cutoff`; `full_list` (1 full list, 0 half list); `strict` (0 tolerates neighbours beyond the cutoff).

Errors  
none.

#### `rgpot_engine_neighbor_options`

``` c
long rgpot_engine_neighbor_options(const RgpotEnginePot *pot,
                                   RgpotEngineNeighborOptions *opts,
                                   long capacity);
```

Inputs  
`pot`, a handle; `opts`, room for `capacity` declarations (`capacity` 0 queries the count).

Units  
as `RgpotEngineNeighborOptions`.

Outputs  
the total number of declarations; up to `capacity` are written to `opts`.

Errors  
none in the header.

Optional symbol. An engine that exports it expects the host to provide every declared list before evaluation; an engine without it builds its own. Declarations may change after `on_model_update`, so hosts query again there.

### Charge and spin

`rgpot_engine_set_charge_spin` sets the total charge and the spin of the next calls on a handle, and a negative spin returns 1. A value the backend or task cannot take returns 3, keeps the values in force and leaves the reason in `rgpot_engine_last_error`. No engine returns 0 for a value its model does not receive.

| library | charge and spin |
|----|----|
| `libuma_engine` | graph inputs of every call; `UmaParams.charge` and `spin` at create |
| `libmetatomic_engine` | system data the model declares; `MetatomicParams.charge` and `spin` at create |
| `libskala_engine` | the NWChem input of the next call; `NWChemParams.charge` and `multiplicity` at create |
| `libclassical_engine`, `libcomposite_engine`, `libmopac_engine`, `libnwchem_engine`, `libcpmd_engine`, `libgpr_model_engine`, `libxtb_engine` | none, so 3 for any value |

A UMA package records the charge and spin it was exported for, and the next force call reports a mismatch. A Metatomic model reads the charge as `rgpot::charge` and the multiplicity as `rgpot::spin_multiplicity` or `rgpot::spin`. Each system carries the names the model declares in `requested_inputs`. Without `attachSystemExtras`, a model that declares none of them gets 3 from `rgpot_engine_set_charge_spin`. A value the model does not read must stay at its default, charge 0 or multiplicity 1. `rgpot_engine_set_charge_spin` returns 3 for another, and `create` fails for one in `MetatomicParams`. `MetatomicParams.attachSystemExtras` attaches all three names and accepts any value, for a model that reads them without declaring them. It needs `checkConsistency` off, because metatomic then rejects data the model does not declare. [Metatomic and the engine ABI](../howto/engine-metatomic.md) shows the declaration.

### UMA unpack cache

`UmaParams.cacheDir` (`UmaConfig::cache_dir` for a directly compiled `UmaPot`) names the root of the persistent cache that the `.pt2` is unpacked into. When it is empty the root is `$RGPOT_CACHE_DIR`, then `$XDG_CACHE_HOME/rgpot` (absolute values only), then `.rgpot-cache` in the working directory. torch's `AOTIModelPackageLoader` is not used, because it unpacks into a new directory under the system temporary directory and leaves it behind when the process dies.

| Path under the root | Contents |
|----|----|
| `aoti/<sha256>.model/` | the package's `data/aotinductor/model` files and constants, as torch lays them out |
| `aoti/<sha256>.model/rgpot-unpack.manifest` | package digest, model name, and the size of every unpacked file |
| `aoti/.<sha256>.model.tmp-*` | an unpack in progress |

`<sha256>` is the digest of the `.pt2` bytes, so two models never share a directory and a rewritten package gets a new one. An unpack is written into a private `.tmp-` sibling and renamed into place once its manifest is complete. Processes and threads that load the same package at once each build a sibling, one rename wins, and the others use the winner's directory. A directory whose manifest is missing or whose files have the wrong size is replaced. Shared libraries lose the executable-stack flag (`PT_GNU_STACK` `PF_X`) on the way, for loaders that refuse an executable stack. A `.tmp-` sibling older than an hour, left by a process that died, is removed the next time that package is loaded.

### UMA checkpoint provenance

`rgpot_engine_model_digest` of `libuma_engine` is the SHA-256 of the `.pt2`. The digest of the weights inside it is package metadata, written by `scripts/export_uma_aoti.py`:

| Key | Value |
|----|----|
| `checkpoint_source` | `cli`, `env` or `hf`: where the exporter took the checkpoint from |
| `checkpoint_path` | the local checkpoint file (`cli` and `env`) |
| `checkpoint_hf_repo` | Hugging Face repository (`hf`) |
| `checkpoint_hf_filename` | file inside that repository (`hf`) |
| `checkpoint_hf_revision` | commit the file was served from (`hf`) |
| `checkpoint_sha256` | SHA-256 of the checkpoint file, 64 lowercase hexadecimal digits |

`UmaPot::checkpointProvenance()` returns them as a `UmaCheckpointProvenance`, whose fields are `std::optional` and unset for packages exported before the keys existed. `UmaPot` prints `checkpoint_sha256` on stderr when it loads the package, and `unset` for those packages. No engine ABI call returns the keys. A malformed `checkpoint_sha256`, `checkpoint_hf_revision` or `checkpoint_source` fails the load.

### CP2K shim

`CP2KPot` drives CP2K through `libcp2kc_rgpot`, a shim over libcp2k declared in `CppCore/rgpot/CP2KPot/cp2kc_abi.h` (`CP2KC_ABI_VERSION` 1). This is a separate ABI from the engine table. The shim is the only target that links libcp2k and MPI; `CP2KPot` opens it with `dlopen`, so `librgpot` gains neither dependency. Meson builds it with `-Dwith_cp2k=enabled` from the `libcp2k` pkg-config module (CMake: `-DRGPOT_WITH_CP2K=ON`). Without it `librgpot` contains no CP2K code, `potserv CP2K` exits with an error naming the option, and the other potserv backends refuse the `cp2k` arm in `configure()`. `CP2KPot` tries `CP2KParams.enginePath`, then `CP2KC_LIBRARY`, then `RGPOT_CP2K_ENGINE`, then `libcp2kc_rgpot.so` and `./libcp2kc_rgpot.so` (`.dylib` on macOS).

| symbol | purpose |
|----|----|
| `cp2kc_abi_version`, `cp2kc_version`, `cp2kc_available` | identity |
| `cp2kc_adopt_calculator_comm` | borrow the calculator's `MPI_Comm` |
| `cp2kc_session_create` | write the deck to `dir/input.inp`, initialise libcp2k once |
| `cp2kc_session_select_orbitals` | name the key whose force environment the next call uses |
| `cp2kc_session_calculate` | positions and cell in Bohr in, Hartree and Hartree/Bohr forces out |
| `cp2kc_session_destroy` | destroy the session's force environments |

The shim uses CP2K's atomic units and takes no Cap'n Proto. `CP2KPot` renders the deck from `CP2KParams` and the first geometry, multiplies positions and cell rows by `ANGSTROM_TO_BOHR`, and returns the energy times `HARTREE_TO_EV` and the forces times `HARTREE_BOHR_TO_EV_ANGSTROM`. libcp2k returns forces, so there is no sign change. The cell rows are the cell vectors a, b and c.

`cp2kc_session_calculate` returns 0 on success, 1 for a bad argument (including an atom count that differs from the deck), 2 when the SCF did not converge, and a negative value on a fatal error. The rendered deck sets `IGNORE_CONVERGENCE_FAILURE`, so CP2K warns instead of calling `MPI_ABORT`. After each evaluation the first rank of the calculator reads the new part of `cp2k.out` for `SCF run NOT converged` and shares the result, so every rank returns 2 for the same call. `CP2KPot` turns code 2 into `rgpot::CP2KScfError` (a `std::runtime_error`) on every rank without the error exchange. Any other failure takes the abort path described in [MPI](mpi.md). `CP2KPot` sets `has_stress` to 0.

### XTB table

`CppCore/rgpot/XTBPot/xtb_c_abi.h` declares the table that `libxtb_engine` exports next to the engine table and that `XTBDlopen` loads; see [C++ engine-backed potentials](cpp_backends.md). `CppCore/rgpot/XTBPot/XTBEngineAbi.cc` implements it over a linked `XTBPot`, so Meson builds the library only with `-Dwith_xtb=true`. Positions and cells are in Angstrom, energies in eV and forces in eV/Angstrom. A cell is nine doubles in row-major order. `RGPOT_XTB_ABI_VERSION` is 1. The return codes of `rgpot_xtb_force` are not those of the engine table.

`XTBDlopen` needs every function below. It refuses a `libxtb_engine` built before `rgpot_xtb_set_warm_min_gap` and `rgpot_xtb_warm_min_gap` existed as missing the C ABI, although that library reports the same version.

#### `RgpotXtbPot`

Inputs  
none; an opaque handle.

Units  
none.

Outputs  
returned by `rgpot_xtb_create` and released by `rgpot_xtb_destroy`.

Errors  
none.

A handle owns one `XTBPot`, so one thread uses it at a time.

#### `RgpotXtbConfig`

Inputs  
`method` (`RGPOT_XTB_METHOD_GFNFF` 0, `RGPOT_XTB_METHOD_GFN0` 1, `RGPOT_XTB_METHOD_GFN1` 2 or `RGPOT_XTB_METHOD_GFN2` 3), `accuracy`, `electronic_temperature`, `max_iterations`, `charge` and `uhf`, the `XTBConfig` fields with those names.

Units  
`electronic_temperature` in K; `charge` in elementary charges; the other fields have no unit.

Outputs  
read by `rgpot_xtb_create`.

Errors  
none; a `method` outside 0 to 3 selects GFN2-xTB.

The struct has no `warm_move` or `warm_min_gap`. A new handle starts with the `XTBConfig` defaults, and `rgpot_xtb_set_warm_move` and `rgpot_xtb_set_warm_min_gap` change them.

#### `rgpot_xtb_abi_version`

``` c
int rgpot_xtb_abi_version(void);
```

Inputs  
none.

Units  
none.

Outputs  
`RGPOT_XTB_ABI_VERSION` (1).

Errors  
none.

`XTBDlopen` refuses a library that returns another value.

#### `rgpot_xtb_available`

``` c
int rgpot_xtb_available(void);
```

Inputs  
none.

Units  
none.

Outputs  
1.  

Errors  
none.

#### `rgpot_xtb_create`

``` c
RgpotXtbPot *rgpot_xtb_create(const RgpotXtbConfig *cfg,
                              char *errbuf, size_t errlen);
```

Inputs  
`cfg`, the settings, or NULL for the `XTBConfig` defaults; `errbuf` and `errlen`, a buffer for the failure reason (may be null or 0).

Units  
as `RgpotXtbConfig`.

Outputs  
a new handle, or NULL on failure.

Errors  
returns NULL and writes the message of the `XTBPot` constructor to `errbuf` when xtb cannot create its environment, calculator or results.

#### `rgpot_xtb_destroy`

``` c
void rgpot_xtb_destroy(RgpotXtbPot *pot);
```

Inputs  
`pot`, a handle from `rgpot_xtb_create` or NULL.

Units  
none.

Outputs  
none; the handle and its `XTBPot` are freed.

Errors  
none; NULL is accepted.

#### `rgpot_xtb_force`

``` c
int rgpot_xtb_force(RgpotXtbPot *pot, long nAtoms,
                    const double *positions, const int *atomicNrs,
                    double *forces, double *energy,
                    double *variance, const double *box);
```

Inputs  
`pot`; `nAtoms`; `positions`, `3 * nAtoms` doubles; `atomicNrs`, `nAtoms` atomic numbers; `box`, the cell; `forces` (`3 * nAtoms` doubles), `energy` and `variance`, where the results go. `variance` may be NULL.

Units  
`positions` and `box` in Angstrom, `energy` in eV, `forces` in eV/Angstrom.

Outputs  
0, with `*energy`, `forces` and `*variance` (always 0) written.

Errors  
`RGPOT_XTB_RC_INVALID_ARGUMENT` (-1) for a null handle, a null pointer other than `variance`, or `nAtoms` of zero or less. `RGPOT_XTB_RC_FAILED` (-2) when `XTBPot` threw a `std::exception`; the message is not kept. `RGPOT_XTB_RC_UNKNOWN` (-3) for any other exception. `RGPOT_XTB_RC_SCC_NOT_CONVERGED` (-4) when `XTBPot` threw `rgpot::SccNotConverged`, and `RGPOT_XTB_RC_GFN2_AFTER_GFN0` (-5) when it threw `rgpot::Gfn2AfterGfn0`. An engine built before one of these two never returns it, and a frontend that does not know it treats it as a failure of unknown kind. Nothing is written on an error.

#### `rgpot_xtb_reset`

``` c
void rgpot_xtb_reset(RgpotXtbPot *pot);
```

Inputs  
`pot`, a handle or NULL.

Units  
none.

Outputs  
none; `XTBPot::reset` drops the stored wavefunction.

Errors  
none returned; NULL is ignored. The call does not catch the `std::runtime_error` of `XTBPot::reset`.

#### `rgpot_xtb_set_warm_move`

``` c
void rgpot_xtb_set_warm_move(RgpotXtbPot *pot, double angstrom);
```

Inputs  
`pot`, a handle or NULL; `angstrom`, the displacement guard of `XTBPot::setWarmMove`.

Units  
Angstrom.

Outputs  
none.

Errors  
none; NULL is ignored.

#### `rgpot_xtb_warm_move`

``` c
double rgpot_xtb_warm_move(const RgpotXtbPot *pot);
```

Inputs  
`pot`, a handle or NULL.

Units  
Angstrom.

Outputs  
the displacement guard, or 0 for NULL.

Errors  
none.

#### `rgpot_xtb_set_warm_min_gap`

``` c
void rgpot_xtb_set_warm_min_gap(RgpotXtbPot *pot, double ev);
```

Inputs  
`pot`, a handle or NULL; `ev`, the gap guard of `XTBPot::setWarmMinGap`.

Units  
eV.

Outputs  
none.

Errors  
none; NULL is ignored.

#### `rgpot_xtb_warm_min_gap`

``` c
double rgpot_xtb_warm_min_gap(const RgpotXtbPot *pot);
```

Inputs  
`pot`, a handle or NULL.

Units  
eV.

Outputs  
the gap guard, or 0 for NULL.

Errors  
none.

#### `rgpot_xtb_reused_wavefunction`

``` c
int rgpot_xtb_reused_wavefunction(const RgpotXtbPot *pot);
```

Inputs  
`pot`, a handle or NULL.

Units  
none.

Outputs  
1 when `XTBPot::reusedWavefunction` is true, else 0; 0 for NULL.

Errors  
none.

The four entries below are optional: an engine built before them lacks them, and `XTBDlopen` probes them with `dlsym`, so `RGPOT_XTB_ABI_VERSION` stays 1.

#### `rgpot_xtb_last_eval_flags`

``` c
unsigned long long rgpot_xtb_last_eval_flags(const RgpotXtbPot *pot);
```

Inputs  
`pot`, a handle or NULL.

Units  
none.

Outputs  
the `XTBPot::lastEvalFlags` bits of the last successful force: `RGPOT_XTB_EVAL_SCC_RESCUED` (`0x1`) and `RGPOT_XTB_EVAL_SCC_RETRIED` (`0x2`), the values of the matching `RGPOT_ENGINE_EVAL_*` bits. 0 for a plain SCC, before the first force, after a failed force or `rgpot_xtb_reset`, and for NULL.

Errors  
none.

#### `rgpot_xtb_set_scc_rescue`

``` c
void rgpot_xtb_set_scc_rescue(RgpotXtbPot *pot, int enabled);
```

Inputs  
`pot`, a handle or NULL; `enabled`, nonzero for the smeared-occupation rescue (the default) and 0 to switch it off.

Units  
none.

Outputs  
none; with the rescue off, `rgpot_xtb_force` returns `RGPOT_XTB_RC_SCC_NOT_CONVERGED` for an SCC that does not converge.

Errors  
none; NULL is ignored.

#### `rgpot_xtb_scc_rescue`

``` c
int rgpot_xtb_scc_rescue(const RgpotXtbPot *pot);
```

Inputs  
`pot`, a handle or NULL.

Units  
none.

Outputs  
1 when the rescue is on, 0 when it is off or for NULL.

Errors  
none.

#### `rgpot_xtb_source_revision`

``` c
const char *rgpot_xtb_source_revision(void);
```

Inputs  
none.

Units  
none.

Outputs  
the source revision the engine was built from, or the empty string; static storage.

Errors  
none.

### Metatomic table

`CppCore/rgpot/MetatomicPot/metatomic_c_abi.h` declares the table that `libmetatomic_engine` exports next to the engine table and that `MetatomicDlopen` loads. `CppCore/rgpot/MetatomicPot/MetatomicEngineAbi.cc` implements it over a `MetatomicPot`. Positions and cells are in Angstrom, energies in eV and forces in eV/Angstrom, unless the config names another `length_unit`. `RGPOT_MTA_ABI_VERSION` is 1. The return codes of `rgpot_mta_force` are not those of the engine table.

#### `RgpotMtaPot`

Inputs  
none; an opaque handle.

Units  
none.

Outputs  
returned by `rgpot_mta_create` and released by `rgpot_mta_destroy`.

Errors  
none.

#### `RgpotMtaConfig`

Inputs  
`model_path`, `device`, `length_unit`, `extensions_directory`, `check_consistency`, `uncertainty_threshold`, `dtype_override`, `random_rotation`, `n_symmetry_rotations` and `so3_probe_scatter`, the `MetatomicConfig` fields with those names, and `torch_determinism_strict` (0 for `TorchDeterminismPolicy::Fast`, 1 for `Strict`). A null string counts as empty.

Units  
as `MetatomicConfig`.

Outputs  
read by `rgpot_mta_create`.

Errors  
none here; `rgpot_mta_create` reports a missing model.

An empty `device` becomes `cpu`, not metatomic's choice, and an empty `length_unit` becomes `angstrom`. The struct has no `engine_path`, `task_name`, `charge`, `spin` or `attach_system_extras`.

#### `rgpot_mta_abi_version`

``` c
int rgpot_mta_abi_version(void);
```

Inputs  
none.

Units  
none.

Outputs  
`RGPOT_MTA_ABI_VERSION` (1).

Errors  
none.

`MetatomicDlopen` refuses a library that returns another value.

#### `rgpot_mta_available`

``` c
int rgpot_mta_available(void);
```

Inputs  
none.

Units  
none.

Outputs  
1.  

Errors  
none.

`MetatomicDlopen` does not call it.

#### `rgpot_mta_create`

``` c
RgpotMtaPot *rgpot_mta_create(const RgpotMtaConfig *cfg,
                              char *errbuf, size_t errlen);
```

Inputs  
`cfg`, the settings; `errbuf` and `errlen`, a buffer for the failure reason (may be null or 0).

Units  
as `RgpotMtaConfig`.

Outputs  
a new handle, or NULL on failure.

Errors  
returns NULL and writes `rgpot_mta_create: model_path required` for a null `cfg` or an empty `model_path`. Returns NULL with the message of the `MetatomicPot` constructor when the model does not load, has no energy output, or has a dtype other than `float32` or `float64`.

#### `rgpot_mta_destroy`

``` c
void rgpot_mta_destroy(RgpotMtaPot *pot);
```

Inputs  
`pot`, a handle from `rgpot_mta_create` or NULL.

Units  
none.

Outputs  
none; the handle and its `MetatomicPot` are freed.

Errors  
none; NULL is accepted.

#### `rgpot_mta_force`

``` c
int rgpot_mta_force(RgpotMtaPot *pot, long nAtoms,
                    const double *positions, const int *atomicNrs,
                    double *forces, double *energy,
                    double *variance, const double *box);
```

Inputs  
as `rgpot_xtb_force`, with an `RgpotMtaPot` handle.

Units  
as `MetatomicPot`: Angstrom in, eV and eV/Angstrom out with the default `length_unit`. The `*variance` is eV<sup>2</sup>, or eV<sup>2</sup> per Angstrom squared without model uncertainty.

Outputs  
0, with `*energy`, `forces` and `*variance`, the `MetatomicPot` variance, written.

Errors  
1 for a null handle, a null pointer other than `variance`, or `nAtoms` of zero or less. 2 when the potential threw, after printing `rgpot_mta_force: <message>` on stderr. Nothing is written on an error.

A thread that holds the Python GIL releases it for the evaluation, so torch autograd can run. The engine looks the CPython calls up at run time and does not link libpython.

### Rust loader (`rgpot-core` `engine` feature)

Enable the `engine` feature on `rgpot-core` to expose `rgpot_core::engine`, a thin Rust wrapper over the symbols declared in `CppCore/rgpot/engine_c_abi.h`. No second engine abstraction is added: `EnginePotential::into_potential` wraps the handle as a `PotentialImpl`.

#### Plugin lifetime

Engine plugins stay resident. The loader keeps one process-wide registry entry per plugin file, keyed by the device and inode of the canonical path. An entry holds the `dlopen` handle and the resolved `EngineSymbols`. A later load of the same file through any path, symlink or hard link reuses the entry and does not call `dlopen` again. The library is opened with `RTLD_NODELETE`, and the loader never calls `dlclose` on it. Dropping an `EnginePotential`, or the `PotentialImpl` built from it, calls `rgpot_engine_destroy` and leaves the library mapped.

A backend may keep OpenMP or CUDA runtimes, Torch thread pools, MPI state, GROMACS, LAMMPS or OpenMM state, TLS destructors or `atexit` handlers that call into the library after its last instance is gone. Unmapping such a library crashes the process later, or at exit. A load that fails its required-symbol check, its ABI check or `rgpot_engine_create` does not stay resident. The loader destroys any engine the attempt created, closes the handle, and keeps no registry entry for the file. A later load of the same file opens it again, runs its static constructors again, and returns the same error. A library linked with `-z nodelete` stays mapped after that close, as it does after any `dlclose`.

Two loads are refused with `EngineError::Load`:

A path whose file was replaced after it was loaded  
The path names a new inode, but the dynamic linker would return the mapping of the old one. A file replaced while its first load runs is refused the same way, and the handle of that attempt is closed. Load the new file from another path, or restart the process.

A bare library name such as `libuma_engine.so`  
The dynamic loader resolves it through its search path rather than the filesystem, so the file cannot be identified before it is opened. Pass a path that names the file.

A plugin can opt out of residency. When it exports `rgpot_engine_unload_policy` returning `RGPOT_ENGINE_UNLOAD_SAFE` and its stamp reports minor 7 or later, the loader opens it without `RTLD_NODELETE`. It still stays loaded until the `unsafe` `EnginePotential::unload(path)` removes its registry entry and calls `dlclose`. `unload` returns `EngineError::Unsupported` for `rgpot_engine_unload_policy` when the plugin has not opted in, and `EngineError::Invalid` while an `EnginePotential` or a `PotentialImpl` built from it is alive or when the file was never loaded. `unload` releases the registry lock before it calls `dlclose`, so a destructor of the plugin may load another engine. A later `load` opens the file again.

`libuma_engine`, `libmetatomic_engine`, `libxtb_engine`, `libopenmm_engine`, `libnwchem_engine` and `libskala_engine` are also linked with `-z nodelete`, so a host that does call `dlclose` on them leaves them mapped.

`ENGINE_ERR_LOCK`  
Rust constant for `RGPOT_ENGINE_ERR_LOCK` (-2).

- `ENGINE_ABI_VERSION`, `ENGINE_ABI_MINOR`, `ENGINE_ABI_LAYOUT_REVISION` :: Host ABI identity (`1`, `13`, `1`) matching `RGPOT_ENGINE_ABI_VERSION`, `RGPOT_ENGINE_ABI_MINOR` and `RGPOT_ENGINE_ABI_LAYOUT_REVISION`.
- `ENGINE_UNLOAD_RESIDENT`, `ENGINE_UNLOAD_SAFE`, `ENGINE_UNLOAD_POLICY_MINOR` :: `RGPOT_ENGINE_UNLOAD_RESIDENT` (`0`), `RGPOT_ENGINE_UNLOAD_SAFE` (`1`), and the first minor (`7`) that defines `rgpot_engine_unload_policy`.
- `RgpotEngineAbiStamp` :: Compatibility stamp (`abi_major`, `abi_minor`, `layout_revision`) with `RgpotEngineAbiStamp::HOST` and `serves(host)` accepting any plugin of the same major and layout revision whose minor is at most `host.abi_minor` (rejecting plugins with a newer minor than the host's).
- `RgpotEnginePot` :: Opaque handle type matching `struct RgpotEnginePot`.
- `RgpotEngineComponent` :: Per-term composite record matching `RgpotEngineComponent` of the header.
- `CoupledWellConfig`, `PotlibcConfig` :: Typed version-2 create messages for `libcoupled_well_engine` and `libpotlibc_engine`, laid out as `RgpotCoupledWellConfigV2` (`COUPLED_WELL_CONFIG_MAGIC`, `COUPLED_WELL_CONFIG_VERSION` 2, `COUPLED_WELL_CONFIG_VERSION_V1` 1, `COUPLED_WELL_CONFIG_V1_SIZE` 48, `COUPLED_WELL_CONFIG_MIN_SIZE` 56, with `size` at byte offset 4) and `RgpotPotlibcConfigV2` (`POTLIBC_CONFIG_MAGIC`, `POTLIBC_CONFIG_VERSION` 2, `POTLIBC_CONFIG_VERSION_V1` 1, `POTLIBC_CONFIG_V1_SIZE` 144, `POTLIBC_CONFIG_MIN_SIZE` 152, `POTLIBC_SURFACE_ID_CAPACITY` 128, with `size` at byte offset 4). Both are `#[non_exhaustive]`, implement `Default` and have `with_*` builders, `validate` (the create-time checks of the message itself) and `as_bytes` (the bytes for `EnginePotential::load`). `PotlibcConfig::with_surface_id` refuses an empty, over-long or NUL-containing identifier. The engines also accept the version-1 layouts of 48 and 144 bytes when their `version` field is set to the `_V1` constant.
- `CoordTransformFn`, `AbiVersionFn`, `AvailableFn`, `AbiStampFn`, `CreateFn`, `DestroyFn`, `ForceFn`, `ForceBatchFn`, `HvpFn`, `TaylorJetFn`, `HessianFn`, `CapsFn`, `LastErrorFn`, `LastComponentsFn`, `ComponentNameFn`, `ModelStateFn`, `SetCallbacksFn`, `HintFn`, `SetPeriodicFn`, `UnloadPolicyFn`, `LastEvalFlagsFn`, `SetSccRescueFn`, `SourceRevisionFn` :: `extern "C"` function-pointer types matching the C declarations above.
- `EngineSymbols` :: Resolved symbol table holding required (`abi_version`, `create`, `destroy`, `force`) and optional (`available`, `abi_stamp`, `force_batch`, `hvp`, `taylor_jet`, `hessian`, `caps`, `last_error`, `last_components`, `component_name`, `model_state`, `set_callbacks`, `hint`, `set_periodic`, `last_eval_flags`, `set_scc_rescue`, `source_revision`) function pointers. The struct is `#[non_exhaustive]`: build it with `EngineSymbols::new` for the four required symbols and one `with_*` method per optional symbol, such as `with_available` or `with_hint`.
- `EngineError` :: Typed error enum covering `Load`, `Missing`, `Abi` (`expected`, `found`), `AbiStamp` (`expected`, `found`), `Unavailable`, `Create`, `Invalid`, `Unsupported`, `Recoverable` (`code`, `message`), `Fatal` (`code`, `message`), and `Lock` (`operation`, `message`).
- `EngineRequest` :: Single-geometry input with `positions` (Angstrom, row-major `[n_atoms, 3]`), `atomic_numbers`, and `box_matrix` (row-major 3x3 lattice in Angstrom).
- `EngineEvaluation` :: Output containing `energy` (eV) and `forces` (eV/Angstrom, row-major `[n_atoms, 3]`).
- `EnginePrediction` :: Output containing `energy`, `forces` and `variance`, the engine's uncertainty estimate as `rgpot_engine_force` wrote it: the variance of the energy in eV<sup>2</sup> for a fitted model or a sampled energy, and 0 for an engine that has none. The struct is `#[non_exhaustive]`.
- `EvalFlags`, `ENGINE_EVAL_SCC_RESCUED`, `ENGINE_EVAL_SCC_RETRIED`, `ENGINE_EVAL_CACHED`, `ENGINE_EVAL_FLAGS_MINOR` :: The bits of `rgpot_engine_last_eval_flags` and a newtype over them with `scc_rescued()`, `scc_retried()`, `cached()`, `is_plain()` and `contains()`.
- `EnginePotential::last_eval_flags()`, `EnginePotential::force_flagged(&request)`, `EnginePotential::set_scc_rescue(enabled)`, `EnginePotential::source_revision()` :: `last_eval_flags` returns one `EvalFlags` per system of the last call, and `EngineError::Unsupported` when the engine does not export the symbol. `force_flagged` is `force` followed by that read, with `None` for an engine without it. `set_scc_rescue` maps code 3 and a missing symbol to `EngineError::Unsupported`; with the rescue off a nonconverged SCC is `EngineError::Recoverable`. `source_revision` is `None` without the symbol. `EngineSession` forwards all four except `force_flagged`.
- `EnginePotential::load(path, config)` / `EnginePotential::from_symbols(symbols, config)` :: `load` takes the resident registry entry for `path`, opening the file on first use. Both verify `rgpot_engine_abi_version() =` ENGINE<sub>ABIVERSION</sub>=, resolve the optional `rgpot_engine_abi_stamp` (treating an engine without it as minor 0, layout 1) and require `stamp.serves(RgpotEngineAbiStamp::HOST)`, copy `config` into an 8-byte-aligned `Vec<u64>` buffer (so engines that cast `config` to `capnp::word` never receive an unaligned pointer), check `rgpot_engine_available() !` 0= when the engine exports it, and call `rgpot_engine_create`. `EnginePotential::abi_stamp()` returns the resolved stamp. When the engine exports `rgpot_engine_caps`, one call at creation reads `reentrancy`. A negative code (`EngineError::Lock` for `RGPOT_ENGINE_ERR_LOCK`, `EngineError::Fatal` otherwise) rejects the engine: the loader destroys the new handle once and returns the error. A positive code or a truncated answer is not trusted, so the engine is serialized process wide like `reentrancy` 2. Only a successful answer of 0 or 1 skips that lock.
- `EnginePotential::force(&request)` and `EnginePotential::force_batch(&atomic_numbers, &positions, &boxes)` :: Validates input lengths and output finiteness, dispatches to `rgpot_engine_force` or `rgpot_engine_force_batch`, and maps positive codes to `EngineError::Recoverable` and negative codes to `EngineError::Fatal` using `rgpot_engine_last_error` when present. A negative status, including `RGPOT_ENGINE_ERR_LOCK` (`EngineError::Lock`), poisons the handle: every later call on that `EnginePotential` (or the `PotentialImpl` built from it) returns the same error without calling into native code, while dropping the handle still calls `rgpot_engine_destroy` once to release the `RgpotEnginePot` allocation. The process-wide lock of a `reentrancy` 2 engine is poisoned when a thread panics inside native code that holds it. The first call that finds it poisoned returns `EngineError::Lock` and poisons its handle the same way, without calling into native code.
- `EnginePotential::force_with_variance(&request, transform)` and `EnginePotential::force_batch_with_variance(&atomic_numbers, &positions, &boxes, transform)` :: The same calls with one `EnginePrediction` per system. The calls that return an `EngineEvaluation` pass a NULL variance to the engine, so it need not compute one. A variance that is negative or not finite is `EngineError::Invalid`. `EngineSession` has both methods too.
- `EnginePotential::set_periodic([a, b, c])` :: Name the box rows the system repeats along through `rgpot_engine_set_periodic`. `EngineSession` has the method too. `EngineError::Unsupported` means that the engine lacks the symbol or cannot follow the flags; the flags in force and the instance stay as they were.
- `EngineSession` :: Owns the callbacks of one `EnginePotential`. It borrows a `CoordinateTransform` only for the duration of each `force` or `force_batch` call and never keeps it. A callback or transform failure during a call is considered before the code the engine returns. A fatal failure from either side wins over a recoverable one. The first fatal failure poisons the handle, and every later call returns that `EngineError::Fatal` with the same code and message. A failure reported without a message carries one that names its code.
- `EngineSession::set_callbacks(callbacks)` :: Registers owned callbacks, or clears them with `None`, which passes a NULL table to `rgpot_engine_set_callbacks`. On success the session installs the new callbacks first and then drops the old ones, so the engine never holds a context the session has freed. A panic in the old callbacks' destructor is caught and reported as a fatal failure, which poisons the session; it never unwinds out of the call. On a nonzero return the previous callbacks stay registered and the refused ones are kept alive until the engine is destroyed, because an engine built before the header forbade it may have retained them. Dropping the session destroys the engine before it frees any callbacks.
- `EngineSession::attach_cache(path)`, `EngineSession::cache_counts()` and `EngineSession::clear_cache()` :: Attach a result cache, read its counts, and detach it through `rgpot_engine_set_cache` and `rgpot_engine_cache_counts`. `cache_counts()` returns `(computed, served)` and reports `EngineError::Unsupported` when no cache is attached or the plugin lacks the symbols. `clear_cache()` detaches the cache and leaves its entries on disk. Each call goes through the same fatal-failure handling as a force call.
- `EngineSession::model_state()` and `EngineSession::hint(message)` :: Read `rgpot_engine_model_state` (zero when the engine lacks it) and send a typed hint through `rgpot_engine_hint`. The message of a failed hint is the one the engine wrote to the error buffer, or one naming the code when it wrote none.
- `EnginePotential::caps()` / `EnginePotential::hvp(&request, direction)` / `EnginePotential::hessian(&request)` :: Reads the size-prefixed engine capability structure and dispatches the exact product or dense Hessian. A missing symbol, a false capability bit, or `RGPOT_ENGINE_ERR_UNSUPPORTED` returns `EngineError::Unsupported` (retaining the engine's last-error message) without a finite-difference fallback.
- `EnginePotential::taylor_jet(&JetBatchRequest, order)` :: Dispatches `rgpot_engine_taylor_jet` for a uniform batch in one engine call and returns a `GradientJet`: `order()`, `n_systems()`, `derivative(k)` (every system, `k` in `1..=order`; block 0 is the Hessian-vector product), `system_derivative(k, s)` and `report()`, a `DerivativeReport` (`operations` summed, `scale` the largest) or `None` when the engine does not count operations. `JetBatchRequest` holds `atomic_numbers`, `positions`, `directions` and `boxes`. A missing symbol, a `jet_order` below `order`, or `RGPOT_ENGINE_ERR_UNSUPPORTED` returns `EngineError::Unsupported` naming `rgpot_engine_taylor_jet` (retaining the engine's last-error message) without a finite-difference fallback. `order` 0, a length mismatch and a non-finite position, direction or box are `EngineError::Invalid` before the engine is called. A non-finite or negative report scale is `EngineError::Invalid`, and the loader substitutes no other scale. `EngineSession::taylor_jet(&JetBatchRequest, order)` is the same call on a session: a failure a registered callback reports during the call is settled with the engine's return code as for `EngineSession::force`, so a fatal one poisons the session. `EnginePotential::caps()` asks the engine once and caches the answer; `EngineCaps::jet_order` carries the capability and is 0 for an engine whose caps struct ends before the field.
- `EnginePotential::into_potential(self)` :: Converts the instance into a `PotentialImpl` callback handle, serializes calls to its engine instance, and registers an analytic callback on the underlying `rgpot_potential_t` only when both `rgpot_engine_caps` and `rgpot_engine_hvp` are exported and `analytic_hvp` is true. It registers an analytic dense-Hessian callback when `rgpot_engine_hessian` is exported and `analytic_hessian` is true. The handle asks for the variance at every call and writes it to `output->variance` as the engine reports it.
- `unsafe EnginePotential::unload(path)` :: Removes the registry entry of a plugin that declared itself unload-safe and calls `dlclose`, as described under the plugin lifetime above. The caller vouches for the declaration: no thread, TLS destructor, `atexit` handler or callback of the library may run afterwards, and no function pointer taken from it may be called.
