# C++ engine-backed potentials

## C++ engine-backed potentials

These potentials call an external program or library: a quantum-chemistry engine, a tight-binding library, a machine-learned model or a socket peer. Every class derives from `rgpot::Potential<Derived>`, except the dlopen frontends `XTBDlopen` and `MetatomicDlopen`, which have no base class and declare `forceImpl` themselves. The members they inherit (`forceImpl`, `forceBatch`, `caps`, the call operator) are described with the base class; this page lists only the members each class declares itself. The in-process kernels are in [C++ potentials](cpp_potentials.md).

Unless an entry says otherwise, a class takes positions and the cell in Angstrom (cell vectors as rows) and returns the energy in eV and the forces in eV/Angstrom. Engines that work in atomic units get positions converted with `units::ANGSTROM_TO_BOHR`, the energy with `units::HARTREE_TO_EV` and gradients with `units::NEG_GRAD_TO_FORCE` (minus Hartree/bohr to eV/Angstrom), all from `CppCore/rgpot/units.hpp`.

### How each class finds its engine

The dlopen frontends try a list of library names in order. A bare name is resolved by the dynamic linker search path. `CP2KPot`, `CPMDPot`, `MOPACPot`, `NWChemPot`, `XTBDlopen` and `MetatomicDlopen` stop at the first library that opens and then check its symbols, so a library with missing symbols ends the search. `LammpsPot`, `GromacsPot` and `OpenMMPot` skip a library that lacks the symbols and try the next name.

| Class | Library | Search order |
|----|----|----|
| `CP2KPot` | `libcp2kc_rgpot` | `enginePath`, `CP2KC_LIBRARY`, `RGPOT_CP2K_ENGINE`, `libcp2kc_rgpot.so`, `./libcp2kc_rgpot.so` |
| `CPMDPot` | `libcpmdc` | `enginePath`, `CPMDC_LIBRARY`, `RGPOT_CPMDC_ENGINE`, `RGPOT_CPMD_ENGINE`, `libcpmdc.so`, `./libcpmdc.so` |
| `MOPACPot` | `libmopacc` | `Config::engine_path`, `MOPACC_LIBRARY`, `RGPOT_MOPACC_ENGINE`, `libmopacc.so`, `./libmopacc.so` |
| `NWChemPot` | `libnwchemc` | `enginePath` alone when set; else the variables that are set among `NWCHEMC_LIBRARY`, `RGPOT_NWCHEMC_ENGINE` and `RGPOT_NWCHEM_ENGINE`, in that order, with no default names after them; else `libnwchemc.so`, `./libnwchemc.so` |
| `SkalaPot` | `libnwchemc` | as `NWChemPot` |
| `LammpsPot` | engine plugin | `engine_path` alone when set; else `RGPOT_LAMMPS_ENGINE`, `LAMMPS_ENGINE`, `liblammps_engine.so`, `liblj_engine.so` |
| `GromacsPot` | `rgpot_md_native_force` | `engine_path` alone; empty means the in-process Lennard-Jones |
| `OpenMMPot` | `rgpot_md_native_force` | as `GromacsPot` |
| `XTBDlopen` | `libxtb_engine` | `engine_path` alone when set; else `RGPOT_XTB_ENGINE`, `XTB_ENGINE`, `libxtb_engine.so`, then each directory of `EON_POTENTIALS_PATH` and `RGPOT_ENGINE_PATH` |
| `MetatomicDlopen` | `libmetatomic_engine` | `engine_path`, `RGPOT_METATOMIC_ENGINE`, `METATOMIC_ENGINE`, `libmetatomic_engine.so`, then each directory of `EON_POTENTIALS_PATH` and `RGPOT_ENGINE_PATH` |
| `GPRPot` | `libgpridge` | `library_path` alone when set; else `GPRIDGE_LIBRARY` alone when set; else `libgpridge.so` |

After the `.so` names the CP2K, CPMD, MOPAC and NWChem lists also try the `.dylib` names (bare and with `./`), and CPMD, MOPAC and NWChem try `cpmdc.dll`, `mopacc.dll` and `nwchemc.dll`. `LammpsPot` uses `.dylib` names on macOS and `.dll` names on Windows instead of `.so`. `GPRPot` tries `libgpridge.dylib` before `libgpridge.so` on macOS, and `gpridge.dll` and `libgpridge.dll` on Windows. `XTBDlopen` and `MetatomicDlopen` try the `.dylib` name before the `.so` name on macOS, and on Windows try `xtb_engine.dll` and `libxtb_engine.dll` (`metatomic_engine.dll` and `libmetatomic_engine.dll`) in place of the `.so` name. `TBLitePot` and `XTBPot` link `libtblite` and `libxtb` at build time. `MetatomicPot` and `UmaPot` link libtorch. `XTBDlopen` and `MetatomicDlopen` are in every `librgpot` and need neither; their engine libraries carry the C ABIs in [Engine C ABI](engine_abi.md). `IPIPot` opens a socket and waits for a driver. `ORCAPot` starts the `orca` program for every force and needs no library.

None of the dlopen constructors throw when the library is missing. They record the reason, `available()` returns false, and the first force throws `std::runtime_error` with that reason. The exceptions are `LammpsPot`, `GromacsPot` and `OpenMMPot` with an `engine_path`: their constructors throw `std::runtime_error` when no library opens. `XTBDlopen` and `MetatomicDlopen` also throw from the constructor, so `available()` is true for every object they construct. `GPRPot` throws `rgpot::GPRError` from the constructors that build a model.

### CP2K

The Quickstep method is VandeVondele and coauthors, Computer Physics Communications 167, 103-128 (2005), <doi:10.1016/j.cpc.2004.12.014>. CP2KPotFakeEngineTest does not run Quickstep. Its surface is a spring, half k times the sum of squared displacements, in Hartree and Bohr with k = 0.5. On the water geometry in that test the spring is 1.8600113677425840 Hartree, so the host energy is 50.613487749571874 eV, and the test requires a relative agreement of 1e-12.

#### `rgpot::CP2KPot`

``` cpp
CP2KPot();
explicit CP2KPot(const ::CP2KParams::Reader &params);
```

Inputs  
optional `CP2KParams` (Cap'n Proto); the default constructor uses the schema defaults.

Units  
positions and cell in Angstrom, energy in eV, forces in eV/Angstrom. The class converts positions and cell to bohr, and the shim's Hartree energy and Hartree/bohr forces back. The shim returns forces, so there is no sign change.

Outputs  
a potential that runs CP2K Quickstep through the `libcp2kc_rgpot` shim.

Errors  
the constructors do not throw when the shim is missing; see `loadError`. A force throws `rgpot::CP2KScfError` (a `std::runtime_error`) when the SCF does not converge, on every rank of the calculator. Any other failure throws `std::runtime_error`: shim not loaded, a bad `inputTemplate`, `nAtoms` of zero, a null buffer, a refused calculator binding, the shim refusing the deck or the orbital key, or a nonzero shim status.

The shim must report `cp2kc_abi_version()` equal to `CP2KC_ABI_VERSION` and export the session functions, and `cp2kc_available()`, when exported, must be nonzero. The deck is rendered from the params (or from `inputTemplate`, which must contain both `@RGPOT_COORD@` and `@RGPOT_CELL@`) on the first force and again whenever the sequence of atomic numbers changes. A non-empty `dataDir` sets `CP2K_DATA_DIR` before the session starts. The build option is `-Dwith_cp2k=enabled` and it needs `-Dwith_rpc=true`.

#### `rgpot::CP2KPot::setParams`

``` cpp
bool setParams(const ::CP2KParams::Reader &params);
```

Inputs  
`params`, the next `CP2KParams`.

Units  
as the message fields (`cutoffRy` in Rydberg); the call converts nothing.

Outputs  
true when the shim is loaded and the params are usable. False when the shim cannot be loaded, or `inputTemplate` lacks `@RGPOT_COORD@` or `@RGPOT_CELL@`. The params are stored either way.

Errors  
no exception of its own; failures are reported by the return value and `loadError`.

The live session is destroyed when the serialized params differ or `enginePath` changes; otherwise it keeps its wavefunctions. The shim is loaded again when it was not loaded or `enginePath` changed.

#### `rgpot::CP2KPot::getParams`

``` cpp
void getParams(::CP2KParams::Builder out) const;
```

Inputs  
`out`, a builder to fill.

Units  
as the message fields.

Outputs  
`out` holds every field of the stored params, including `enginePath`.

Errors  
none.

#### `rgpot::CP2KPot::available`

``` cpp
bool available() const;
```

Inputs  
none.

Units  
none.

Outputs  
true when the shim is loaded and the params are usable.

Errors  
none.

#### `rgpot::CP2KPot::loadError`

``` cpp
std::string loadError() const;
```

Inputs  
none.

Units  
none.

Outputs  
why `available()` is false: the shim load error when the shim is not loaded, else the template error; empty when available.

Errors  
none.

#### `rgpot::CP2KPot::runDirectory`

``` cpp
std::string runDirectory() const;
```

Inputs  
none.

Units  
none.

Outputs  
the directory that holds the live session's input and CP2K output; empty before the first force.

Errors  
none.

The directory is `rgpot-cp2k-<pid>-g<group>-r<rank>-i<serial>` under `workDir`, else under `TMPDIR`, else under the system temporary directory. It is removed when the session ends unless `keepWorkDir` is set.

### CPMD

The method is Car and Parrinello, Phys. Rev. Lett. 55, 2471 (1985), <doi:10.1103/PhysRevLett.55.2471>. `CPMDPot` loads `libcpmdc` and does not carry a plane-wave energy of its own. Positions are Angstrom and the energy is eV. The parameters are the `CPMDParams` arm. The tutorial's 0.77 eV is the stand-in engine on a 20 Angstrom cell (0.75 plus 0.001 times the cell's z length), not a published water energy.

#### `rgpot::CPMDPot`

``` cpp
CPMDPot();
explicit CPMDPot(const ::CPMDParams::Reader &params);
```

Inputs  
optional `CPMDParams` (Cap'n Proto); the default constructor uses the schema defaults.

Units  
positions in Angstrom, energy in eV, forces in eV/Angstrom, stress in eV/Angstrom<sup>3</sup>. With the session ABI, rgpot sends a `ForceInput` tagged `angstrom` and `eV` and the engine returns those units. With the one-shot ABI, positions go in Angstrom and the class converts the Hartree energy and the Hartree/bohr gradient. It also converts a Hartree/bohr<sup>3</sup> stress when the engine exports `cpmdc_last_stress` and reports a valid tensor.

Outputs  
a potential that runs CPMD through `libcpmdc`.

Errors  
the constructors do not throw when the engine is missing. A force throws `std::runtime_error` when the engine is not available, `nAtoms` is zero, a buffer is null, the calculator binding was refused, the orbital key is refused, the engine reports failure, or the returned `PotentialResult` is malformed or has the wrong force count.

The engine must export the feature discovery functions (`cpmdc_feature_count`, `cpmdc_feature_table`, `cpmdc_feature_find`) and either the session result ABI or `cpmdc_energy_gradient` with `cpmdc_set_params`. A non-empty `cpmdRoot` sets `CPMD_ROOT`. The one-shot ABI does not receive the cell. The class is built when `-Dwith_rpc=true`.

#### `rgpot::CPMDPot::setParams`

``` cpp
bool setParams(const ::CPMDParams::Reader &params);
```

Inputs  
`params`, the next `CPMDParams`.

Units  
as the message fields (`cutOffRy` in Rydberg); the call converts nothing.

Outputs  
true when the engine is loaded and accepts the params (a session is created, or `cpmdc_set_params` returns 0).

Errors  
no exception of its own; a false return covers a missing engine and a refusal.

The engine is loaded again when it was not loaded or `enginePath` changed. A live session is kept when the engine path and the serialized params are unchanged. A refused orbital key drops the session just created, so the same params are applied again on the next call. The `Potential` RPC interface has no session open, close or reset method. An RPC client restarts `potserv`, which destroys the potential with the process, or sends `configure` with changed `CPMDParams`, which calls `setParams`.

#### `rgpot::CPMDPot::getParams`

``` cpp
void getParams(::CPMDParams::Builder out) const;
```

Inputs  
`out`, a builder to fill.

Units  
as the message fields.

Outputs  
`out` holds the stored params, including `enginePath` and `cpmdRoot`.

Errors  
none.

#### `rgpot::CPMDPot::available`

``` cpp
bool available() const;
```

Inputs  
none.

Units  
none.

Outputs  
true when the engine is loaded and, for the session ABI, a session exists; for the one-shot ABI, when both one-shot functions are present.

Errors  
none.

### MOPAC

The default model is AM1: Dewar, Zoebisch, Healy and Stewart, Journal of the American Chemical Society 107, 3902-3909 (1985), <doi:10.1021/ja00299a024>. PM6 is Stewart, Journal of Molecular Modeling 13, 1173-1213 (2007), <doi:10.1007/s00894-007-0233-4>. MOPACPotTest does not pin an AM1 energy. The fake engine returns 0.25 Hartree, and the test requires the host energy to equal that times `HARTREE_TO_EV` (27.211386245988), which is 6.802846561497 eV.

#### `rgpot::MOPACPot`

``` cpp
MOPACPot();
explicit MOPACPot(const Config &cfg);
```

Inputs  
`Config` with `charge`, `spin`, `model` (0 PM7, 1 PM6-D3H4, 2 PM6-ORG, 3 PM6, 4 AM1, 5 RM1; default 4), `tolerance`, `max_time` and `engine_path`.

Units  
positions in Angstrom, energy in eV, forces in eV/Angstrom. `libmopacc` returns Hartree and a Hartree/bohr gradient, which the class converts. The cell is not sent; the class reports `periodic = false`.

Outputs  
a potential that runs OpenMOPAC through `libmopacc`.

Errors  
the constructors do not throw when the engine is missing. A force throws `std::runtime_error` when the engine is not loaded, `nAtoms` is zero, a buffer is null, or the engine reports failure.

The library must export `mopacc_energy_gradient`, `mopacc_c_abi_version`, `mopacc_abi_version`, `mopacc_result_size` and `mopacc_params_size`. Both versions must equal 2 (`RGPOT_MOPACC_C_ABI_VERSION` and `MOPACC_ABI_VERSION`), `mopacc_result_size` must equal `sizeof(MopacCResult)`, and `mopacc_params_size` must equal `sizeof(MopacCParams)`. A later ABI may change the layout without changing the sizes, so a library reporting version 3 is refused even when its sizes match. These checks run before any call that returns a `MopacCResult`; a library that fails one stays unloaded, and the load error names the missing symbol or the expected and found values. When the library exports `mopacc_available`, that must be nonzero. The constructor passes the params once through `mopacc_set_params` when present; a nonzero status leaves the engine unloaded.

#### `rgpot::MOPACPot::paramsKey`

``` cpp
[[nodiscard]] uint64_t paramsKey() const noexcept override;
```

Inputs  
none.

Units  
none.

Outputs  
a 64-bit FNV-1a hash of the charge, spin, model, tolerance and the requested engine path. `max_time` is left out, because it does not change the energy. Instances that differ in one of these values get different result-cache keys.

Errors  
none.

#### `rgpot::MOPACPot::available`

``` cpp
bool available() const;
```

Inputs  
none.

Units  
none.

Outputs  
true when `libmopacc` passed the load check above and `mopacc_set_params`, when exported, returned 0.

Errors  
none.

### NWChem

The engine is NWChem: Valiev and coauthors, Computer Physics Communications 181, 1477-1489 (2010), <doi:10.1016/j.cpc.2010.04.018>, and Aprà and coauthors, Journal of Chemical Physics 152, 184102 (2020), <doi:10.1063/5.0004997>. NWChemPotTest requires a water B3LYP/6-31G\* energy below -2070.0 eV and a second SCF within 1e-3 eV of the first.

#### `rgpot::NWChemPot`

``` cpp
NWChemPot();
explicit NWChemPot(const ::NWChemParams::Reader &params);
```

Inputs  
optional `NWChemParams` (Cap'n Proto); the default constructor uses the schema defaults.

Units  
positions in Angstrom, energy in eV, forces in eV/Angstrom. `libnwchemc` returns Hartree and a Hartree/bohr gradient, which the class converts. The cell is not sent; the class reports `periodic = false`.

Outputs  
a potential that runs NWChem through `libnwchemc`.

Errors  
the constructors do not throw when the engine is missing. A force throws `std::runtime_error` when the engine is not loaded, `nAtoms` is zero, a buffer is null, or `nwchemc_energy_gradient` reports failure.

The library must export `nwchemc_energy_gradient` and `nwchemc_set_params`. With an export of `nwchemc_analytic_hessian` too, and with `theory` `scf` or `dft`, `caps()` reports `analyticHvp` and `analyticHessian`. `hessianImpl` is then NWChem's analytic Hessian in eV/Angstrom<sup>2</sup>, row-major, with the atoms in the order of the input, and `hessianVectorImpl` is that matrix times the direction. NWChem computes whole Hessians only, and the object keeps the one of the last geometry. The first product at a geometry costs a Hessian, and every further one costs a matrix-vector multiply. `setParams` and `setPotentialConfig` drop the kept matrix. Both calls throw `std::runtime_error` with the reason of `libnwchemc` when NWChem has no analytic Hessian for the method. They never fall back to finite differences. A loaded library stays mapped for the life of the process. `enginePath` and `nwchemRoot` are cleared from the message the engine receives. A non-empty `nwchemRoot` sets `NWCHEM_TOP`, and sets `NWCHEM_BASIS_LIBRARY` to `<nwchemRoot>/src/basis/libraries/` when that variable is unset or empty. The class is built when `-Dwith_rpc=true`.

#### `rgpot::NWChemPot::setParams`

``` cpp
bool setParams(const ::NWChemParams::Reader &params);
```

Inputs  
`params`, the next `NWChemParams`.

Units  
as the message fields; the call converts nothing.

Outputs  
true when the engine is loaded and `nwchemc_set_params` returns 0. The params are stored either way and are sent again with every force.

Errors  
no exception of its own; a false return covers a missing engine and a refusal.

A library that is already loaded is kept while `enginePath` is empty or names that same library. A non-empty `enginePath` that differs from the loaded library is loaded in its place, and a failed load leaves no engine loaded, so the call returns false.

#### `rgpot::NWChemPot::forgetHessian`

``` cpp
void forgetHessian() const;
```

Inputs  
none.

Units  
none.

Outputs  
none; the next Hessian or product runs a calculation.

Errors  
none.

An MPI group calls this on every rank after a failure on one of them. Otherwise one rank could answer from memory while the others wait in the engine.

#### `rgpot::NWChemPot::getParams`

``` cpp
void getParams(::NWChemParams::Builder out) const;
```

Inputs  
`out`, a builder to fill.

Units  
as the message fields.

Outputs  
`out` holds the stored params, including `enginePath` and `nwchemRoot`.

Errors  
none.

#### `rgpot::NWChemPot::paramsKey`

``` cpp
[[nodiscard]] uint64_t paramsKey() const noexcept override;
```

Inputs  
none.

Units  
none.

Outputs  
a 64-bit FNV-1a hash of the stored `NWChemParams` message, which holds every field and the engine path. `setParams` changes it. Instances that differ in one of these values get different result-cache keys.

Errors  
none.

#### `rgpot::NWChemPot::available`

``` cpp
bool available() const;
```

Inputs  
none.

Units  
none.

Outputs  
true when `libnwchemc` is loaded with both required functions.

Errors  
none.

This example compiles here; running it needs `libnwchemc`.

``` cpp
#include "rgpot/NWChemPot/NWChemPot.hpp"

#include <capnp/message.h>

#include <cstdio>
#include <string>

int main() {
  ::capnp::MallocMessageBuilder msg;
  auto params = msg.initRoot<::NWChemParams>();
  params.setTheory("scf");
  params.setBasis("6-31g*");
  params.setCharge(0);
  params.setMultiplicity(1);

  rgpot::NWChemPot pot(params.asReader());
  std::string message;
  ::capnp::MallocMessageBuilder cfg_msg;
  auto cfg = cfg_msg.initRoot<::PotentialConfig>();
  cfg.setNwchem(params.asReader());
  if (!pot.setPotentialConfig(cfg.asReader(), &message)) {
    std::fprintf(stderr, "%s\n", message.c_str());
    return 1;
  }
  return 0;
}
```

### ORCA

`ORCAPot` runs the `orca` executable as a child process and reads the energy and gradient from the `.engrad` file it writes. ORCA is not linked or loaded. It is described in Neese, WIREs Computational Molecular Science 2, 73-78 (2012), [<doi:10.1002/wcms.81>](https://doi.org/10.1002/wcms.81), and in Neese, Wennmohs, Becker and Riplinger, The Journal of Chemical Physics 152, 224108 (2020), [<doi:10.1063/5.0004608>](https://doi.org/10.1063/5.0004608). Version 5 is Neese, WIREs Computational Molecular Science 12, e1606 (2022), [<doi:10.1002/wcms.1606>](https://doi.org/10.1002/wcms.1606), and version 6 is Neese, WIREs Computational Molecular Science 15, e70019 (2025), [<doi:10.1002/wcms.70019>](https://doi.org/10.1002/wcms.70019). The how-to is [ORCA single points](../howto/orca.md). The tests use a fake `orca` script that returns a Hartree energy of -1.25 and a gradient of 0.01 Hartree/bohr times the component number, and require the host energy and forces to equal those times the `units.hpp` factors. They do not pin an ORCA energy.

#### `rgpot::ORCAConfig`

Inputs  
`executable` (a path, or a bare name looked up on PATH; empty looks up `orca`), `method` (an ORCA method keyword, required), `basis` (a basis set keyword, empty for a composite method), `keywords` (further simple-input keywords, empty for none), `charge` (default 0), `multiplicity` (default 1), `nprocs` (default 1), `maxcore_mb` (default 1024), `restart` (default false), `scratch_dir` (empty for the system temporary directory), `keep_files` (default false) and `timeout_s`. A `maxcore_mb` of 0 leaves `%maxcore` out so ORCA's own default applies, 4096 MB in ORCA 6.1, and a negative one is refused. The default `timeout_s` is `ORCAConfig::kDefaultTimeout`, 3600 seconds, and 0 waits with no limit.

Units  
`maxcore_mb` in MB per process; `charge` in elementary charges; `timeout_s` in seconds; the other fields have no unit.

Outputs  
a plain struct read by `rgpot::ORCAPot`. `method`, `basis` and `keywords` become the `!` line, `nprocs` above 1 becomes `%pal nprocs`, a positive `maxcore_mb` becomes `%maxcore`, and `charge` and `multiplicity` go on the `* xyz` line. `restart` turns the `%moinp` and `MORead` reuse of the previous `.gbw` on and off; off, every call starts from ORCA's own guess, and on, `rgpot::ORCAPot` does not use a result cache it is given. The input always carries `%scf ConvForced true end` (section 2.6.1 of the ORCA 6.1 manual). `timeout_s` is the time to wait for the `orca` process. The process is the leader of a new process group. Past the limit that group is sent SIGTERM and, if any process in the group is still alive two seconds later, SIGKILL even if the leader has exited, and the child is reaped.

Errors  
`rgpot::ORCAPot` throws `std::invalid_argument` for an empty method. It does so too for a `multiplicity` or `nprocs` below 1, a negative `maxcore_mb`, a `timeout_s` that is negative or not finite, and a `method`, `basis` or `keywords` that holds a line break.

#### `rgpot::ORCAPot`

``` cpp
explicit ORCAPot(const ORCAConfig &config);
```

Inputs  
`config`, an `rgpot::ORCAConfig`.

Units  
positions in Angstrom, energy in eV, forces in eV/Angstrom. ORCA takes Angstrom in a `* xyz` block, so the positions are written as they are. The `.engrad` energy in Hartree is multiplied by `units::HARTREE_TO_EV` and its gradient in Hartree per bohr by `units::NEG_GRAD_TO_FORCE`. The box, in Angstrom, is padding only: absent, all zero, or a cell in which every pair of atoms is its own nearest periodic image, so that along every nonzero lattice vector, cell vectors and their combinations alike, the atoms span at most half its length. The cube of at least 100 Angstrom that `rgpot.ase` pads a cluster into is such a cell. The positions are passed to ORCA unchanged.

Outputs  
a potential that runs one ORCA energy and gradient per force call. `caps()` reports `Reentrancy::PerInstance`, `periodic = false` and no stress. The constructor resolves the executable, follows its symlinks, records the size, modification time, change time, device, inode and content hash of the file they lead to, and makes a directory of its own under `scratch_dir`; the destructor removes it unless `keep_files` is set. Each call first checks that the executable still resolves to that file with that data, and only then removes the files of the last call and writes the input file `rgpot_orca.inp` there. It closes extra file descriptors above 2 before `exec` and runs the resolved file with the argument `rgpot_orca.inp`. On Linux, FreeBSD and NetBSD it runs the descriptor it checked with `fexecve`; elsewhere, or when the kernel cannot run a descriptor, it falls back to `execv` on the path. Its standard output goes to `rgpot_orca.out` and its standard error to `rgpot_orca.err`. The call then reads `rgpot_orca.engrad` in the C locale, as when writing coordinates. The files removed are an `.engrad` and a `.gbw` left by an earlier call, and any removal failure other than a missing file throws `rgpot::ORCAError`. With `restart` off, the default, every call starts from ORCA's own guess and no orbitals are kept. With `restart` on, the orbitals of a successful call are copied to `rgpot_orca_guess.gbw`, and the next call with the same atomic numbers reads them through `%moinp` and `! MORead`. Even then, a call without a `.gbw`, after a call that threw for any reason, after `reset()`, or with other atomic numbers starts from ORCA's own guess. With `restart` on, a result cache passed to `setCache` is not used.

Errors  
the constructor throws `std::invalid_argument` in the cases of `rgpot::ORCAConfig`, and `rgpot::ORCAError` when no executable is found or read, or the directory cannot be made. A force call throws `std::invalid_argument` for a box with a periodic image closer than the atom itself, a singular box, a cell too skewed to check (including one whose bound on the lattice coefficients is not finite or out of range), a non-finite box entry or, with a box, a non-finite position (ORCA has no periodic boundary conditions), for an atomic number outside 1 to 118, and for a charge and multiplicity that the electron count cannot hold. It throws `rgpot::ORCAError`, a `std::runtime_error`, in the following cases. A stale `.engrad` or `.gbw` cannot be removed, the input cannot be written, the executable changed since the instance was made or while it ran, ORCA cannot be started or is ended by a signal, the run passes `timeout_s` (then the process group is stopped and the child reaped), the output reports an SCF that did not converge, ORCA exits with a non-zero status, no `.engrad` appears, the `.engrad` is malformed or lists other atoms, or the energy or a gradient component is not finite. The message holds the last 2048 bytes of the standard error and of the output file.

#### `rgpot::ORCAPot::reset`

``` cpp
void reset();
```

Inputs  
none.

Units  
none.

Outputs  
none; the stored `.gbw` copy is removed, so the next force starts from ORCA's own guess.

Errors  
none.

#### `rgpot::ORCAPot::config`

``` cpp
[[nodiscard]] const ORCAConfig &config() const noexcept;
```

Inputs  
none.

Units  
as `rgpot::ORCAConfig`.

Outputs  
the config the instance was built with.

Errors  
none.

#### `rgpot::ORCAPot::executablePath`

``` cpp
[[nodiscard]] const std::string &executablePath() const noexcept;
```

Inputs  
none.

Units  
none.

Outputs  
the absolute path of the executable as named or found. A name with a directory part is made absolute; a bare name is the first executable of that name in the directories of `PATH`. Symlinks are not resolved here; see `resolvedExecutablePath`.

Errors  
none.

#### `rgpot::ORCAPot::resolvedExecutablePath`

``` cpp
[[nodiscard]] const std::string &resolvedExecutablePath() const noexcept;
```

Inputs  
none.

Units  
none.

Outputs  
`executablePath()` with symlinks resolved by the constructor: the file every call runs. A call throws `rgpot::ORCAError` once `executablePath()` resolves to another file, or the size, modification time, change time, device, inode or content hash of this file has changed. A change seen before the run stops the call without running anything; one seen only after the run discards the result of the run that took place. Where the call runs the checked descriptor, a file swapped in after the check is not run; with the `execv` fallback such a swap is caught only after the run.

Errors  
none.

#### `rgpot::ORCAPot::runDirectory`

``` cpp
[[nodiscard]] const std::string &runDirectory() const noexcept;
```

Inputs  
none.

Units  
none.

Outputs  
the directory that holds the input, the output files and the `.gbw` files of the instance. Two instances never share one.

Errors  
none.

#### `rgpot::ORCAPot::reusedWavefunction`

``` cpp
[[nodiscard]] bool reusedWavefunction() const noexcept;
```

Inputs  
none.

Units  
none.

Outputs  
true when the last successful force read the orbitals of the call before it, which only happens with `restart` on; always false with `restart` off.

Errors  
none.

#### `rgpot::ORCAPot::probeAvailable`

``` cpp
[[nodiscard]] static bool probeAvailable(const std::string &executable = {});
```

Inputs  
`executable`, as in `rgpot::ORCAConfig` (empty looks up `orca` on PATH).

Units  
none.

Outputs  
true when that name resolves to an executable regular file (including through a symlink). A test that needs ORCA calls this and skips when it is false.

Errors  
none.

#### `rgpot::ORCAError`

Inputs  
a message; the class inherits the constructors of `std::runtime_error`.

Units  
none.

Outputs  
the exception `rgpot::ORCAPot` throws when a run fails: no executable, a working directory that cannot be made, an executable that changed since the instance was made or while it ran, a stale `.engrad` or `.gbw` that cannot be removed, an input that cannot be written, a process that cannot start, is ended by a signal, passes `timeout_s` or exits with a non-zero status, an SCF that did not converge, and a missing, malformed or non-finite `.engrad`. The message names the input file and ends with the last 2048 bytes of the standard error and of the ORCA output file. Input the caller got wrong throws `std::invalid_argument` instead.

Errors  
none.

#### `rgpot::orca::Engrad`

Inputs  
none; a struct that `rgpot::orca::parseEngrad` fills from the text of a `.engrad` file (`CppCore/rgpot/ORCAPot/ORCAFiles.hpp`).

Units  
ORCA's own: `energy_hartree` in Hartree and `gradient_hartree_per_bohr` in Hartree/bohr.

Outputs  
`energy_hartree`, `gradient_hartree_per_bohr` (3 \* `nAtoms` entries of dE/dR, atom-major) and `atomic_numbers` (one per atom). The Bohr coordinates of the file are read past and not kept. The parser does not check that the numbers are finite; `rgpot::ORCAPot` does.

Errors  
none on the struct. `parseEngrad` throws `std::runtime_error` naming the first value that does not fit, including an atom count other than the one asked for.

#### `rgpot::orca::InputSpec`

Inputs  
none; a struct that `rgpot::ORCAPot` fills from its `rgpot::ORCAConfig` for `rgpot::orca::renderInput`.

Units  
`maxcore_mb` in MB per process; `charge` in elementary charges; the other fields have no unit.

Outputs  
everything the input of one single point depends on: `method`, `basis` and `keywords` (joined on the `!` line, followed by `EnGrad`), `charge` and `multiplicity` (the `* xyz` line), `nprocs` (`%pal nprocs` above 1), `maxcore_mb` (`%maxcore`, left out when 0) and `moinp`, the `.gbw` the orbitals are read from relative to the run directory. Every input also carries `%scf ConvForced true end`. A non-empty `moinp` adds `%moinp` and `MORead`; an empty one starts from ORCA's own guess.

Errors  
none on the struct. `renderInput` throws `std::invalid_argument` when `method`, `basis`, `keywords` or `moinp` holds a line break, or an atomic number is outside 1 to 118.

### QMCPACK

`QMCPot` (`CppCore/rgpot/QMCPot/`) is the frontend of the split qmcpackc engine (`libqmcpackc`), on the pattern of `CPMDPot`: it opens the library through the minimum potential ABI profile (`abi::ProfileLoader`, prefix `qmcpackc`), hands it `QmcpackParams` as a `PotentialConfig` message and keeps one engine session. The engine renders the two deck templates, runs QMCPACK, reads the `scalar.dat` and estimates the error; see the documentation in the qmcpackc repository. rgpot links no QMCPACK and carries no parser, estimator or launcher for it. The frontend returns no forces, and the caller supplies the orbital file of each geometry. QMCPACK is described in Kim et al., J. Phys.: Condens. Matter 30, 195901 (2018), <doi:10.1088/1361-648X/aab9c3>, and in Kent et al., J. Chem. Phys. 152, 174105 (2020), <doi:10.1063/5.0004860>. The standard error the engine reports follows Flyvbjerg and Petersen, J. Chem. Phys. 91, 461 (1989), <doi:10.1063/1.457480>, and its automatic equilibration length follows White, Simulation 69, 323 (1997), <doi:10.1177/003754979706900601>. The how-to is [QMCPACK energies with an error bar](../howto/qmcpack.md). `QMCPotTest` runs the frontend over `CppCore/tests/qmcpackc_fake_engine.cc`, a stand-in that exports the thirteen profile symbols and samples nothing. With `-Dqmcpackc_main=enabled` the test build also compiles `libqmcpackc` from the release archive in `subprojects/qmcpackc.wrap`, and `QMCPotEngineTest` runs the frontend over it with the engine's stand-in for the `qmcpack` executable. No test runs QMCPACK itself.

#### `rgpot::QMCConfig`

Inputs  
`command` (the argument vector of the engine's process arm, in which `@RGPOT_INPUT@` becomes the input file name and `@RGPOT_WORKDIR@` the run directory; empty selects the arm that runs QMCPACK inside the engine), `system_template_path` (the system part of the input, required), `section_template_path` (one `qmc` element, required), `method` (`vmc` or `dmc`, default `dmc`), `walkers` (default 0), `time_step` (default 0), `target_energy_uncertainty` (default 0), `max_blocks` (default 0), `equilibration_blocks` (default 0), `energy_unit` (default `hartree`), `work_dir` (empty for the system temporary directory), `orbital_file_template` (a path with `@RGPOT_ORBITAL_KEY@`, default empty), `blocks_per_section` (default 0), `steps_per_block` (default 0) and `engine_path` (the library to open; empty searches `QMCPACKC_LIBRARY`, `RGPOT_QMCPACKC_ENGINE` and the default names of `libqmcpackc`).

Units  
`time_step` in 1/hartree; `target_energy_uncertainty` in `energy_unit`; `walkers`, `max_blocks`, `equilibration_blocks`, `blocks_per_section` and `steps_per_block` are counts; the other fields have no unit.

Outputs  
a plain struct read by `rgpot::QMCPot`: the fields of `QmcpackParams` and `engine_path`, which is not on the wire. `method`, `walkers`, `time_step`, `blocks_per_section`, `steps_per_block` and `target_energy_uncertainty` fill the section tokens `@RGPOT_METHOD@`, `@RGPOT_WALKERS@`, `@RGPOT_TIMESTEP@`, `@RGPOT_BLOCKS@`, `@RGPOT_STEPS@` and `@RGPOT_TARGET_UNCERTAINTY@`. A zero in one of the five numbers means it is not set. With `target_energy_uncertainty` set, one call runs sections until the pooled standard error is at or below it or `max_blocks` blocks are pooled; with it zero each call adds one section. `equilibration_blocks` is the number of leading blocks discarded from a section that starts new walkers; zero chooses the count from the series. `energy_unit` is the unit of `LocalEnergy` in the `scalar.dat`.

Errors  
none on the struct. The engine checks the fields when `rgpot::QMCPot` is built.

#### `rgpot::QMCPot`

``` cpp
QMCPot();
explicit QMCPot(const QMCConfig &config);
```

Inputs  
`config`, an `rgpot::QMCConfig`. The default constructor makes an instance without a configuration, the state of `potserv <port> QMCPACK` before `configure`.

Units  
positions and box in Angstrom, energy in eV. The engine writes positions and cell vectors to QMCPACK in bohr.

Outputs  
a potential of type `PotType::QMC`. The constructor loads `libqmcpackc`, requires its `Capabilities` to carry the `energy` operation at schema protocol minor 5 or later, and creates one engine session, which the destructor destroys. `forceImpl` sends the geometry as a `ForceInput` and reads the `PotentialResult`: the energy goes to `ForceOut::energy` and the squared standard error to `ForceOut::variance`, in eV and eV<sup>2</sup>. The energy of a geometry is cumulative: a call for the geometry of the call before it adds sampling to the engine's pool, so the standard error shrinks. No forces are returned: every entry of `ForceOut::F` is a quiet NaN. `caps()` reports `Reentrancy::PerInstance`, `periodic = true` (the system template decides the boundary conditions) and `stress = false`.

Errors  
the constructor throws `rgpot::QMCError` when the library cannot be loaded, lacks a profile symbol or reports capabilities this frontend cannot use, and `std::invalid_argument` with the engine's reason when the engine refuses the configuration: a template that cannot be read, a `method` that is neither `vmc` nor `dmc`, a target without `max_blocks`, or an empty `command` in an engine without the embedded arm. `forceImpl` throws `rgpot::QMCError` for every failure of the run, including an orbital token in a call without an orbital key; it then leaves `ForceOut` untouched.

#### `rgpot::QMCPot::selectOrbitals`

``` cpp
void selectOrbitals(std::optional<std::int64_t> key);
```

Inputs  
`key`, the orbital key of the calls that follow, or `std::nullopt` for none.

Units  
none.

Outputs  
nothing. The key travels to the engine as `ForceInput.orbitalKey`, where it fills `@RGPOT_ORBITAL_KEY@` in the system template and in `orbital_file_template`, whose result fills `@RGPOT_ORBITAL_FILE@`. A call with another key is another geometry to the engine and starts a new pool. `potserv` sets it from `ForceInput.orbitalKey` for every request and clears it for a request without one. The caller owns the mapping from a geometry to a prepared orbital file; nothing checks that the file exists or belongs to the geometry.

Errors  
none.

#### `rgpot::QMCPot::lastUncertainty`

``` cpp
[[nodiscard]] double lastUncertainty() const noexcept;
```

Inputs  
none.

Units  
eV.

Outputs  
one standard error of the energy of the last successful call, over every block the engine has pooled for the geometry. `potserv` sends it as `PotentialResult.energyUncertainty`.

Errors  
none.

#### `rgpot::QMCPot::lastSamples`

``` cpp
[[nodiscard]] std::uint64_t lastSamples() const noexcept;
```

Inputs  
none.

Units  
none.

Outputs  
the effective independent samples behind `lastUncertainty`. `potserv` sends it as `PotentialResult.energySamples`.

Errors  
none.

#### `rgpot::QMCPot::configured`

``` cpp
[[nodiscard]] bool configured() const noexcept;
```

Inputs  
none.

Units  
none.

Outputs  
false for a default-constructed instance, whose `forceImpl` throws `rgpot::QMCError`.

Errors  
none.

#### `rgpot::QMCPot::config`

``` cpp
[[nodiscard]] const QMCConfig &config() const noexcept;
```

Inputs  
none.

Units  
as `rgpot::QMCConfig`.

Outputs  
the configuration the instance was built with.

Errors  
none.

#### `rgpot::QMCPot::libraryPath`

``` cpp
[[nodiscard]] const std::string &libraryPath() const noexcept;
```

Inputs  
none.

Units  
none.

Outputs  
the candidate `libqmcpackc` was opened from; empty for a default-constructed instance.

Errors  
none.

#### `rgpot::QMCPot::engineVersion`

``` cpp
[[nodiscard]] std::string engineVersion() const;
```

Inputs  
none.

Units  
none.

Outputs  
`qmcpackc_version()` of the loaded library, `qmcpackc/<semver>`; empty for a default-constructed instance.

Errors  
none.

#### `rgpot::QMCPot::paramsKey`

``` cpp
[[nodiscard]] uint64_t paramsKey() const noexcept override;
```

Inputs  
none.

Units  
none.

Outputs  
a 64-bit FNV-1a hash of the library path, `command`, the two template paths, `method`, `walkers`, `time_step`, `target_energy_uncertainty`, `max_blocks`, `equilibration_blocks`, `energy_unit`, `orbital_file_template`, `blocks_per_section`, `steps_per_block` and a kernel version. `work_dir` is left out, because it does not change the energy. The templates enter by path: the engine reads them, not the frontend.

Errors  
none.

#### `rgpot::QMCError`

Inputs  
a message; the class inherits the constructors of `std::runtime_error`.

Units  
none.

Outputs  
the exception `rgpot::QMCPot` throws at run time: no configuration, a `libqmcpackc` that cannot be loaded or is not a profile engine, a request the engine refuses, a failed run, and a reply without a standard error or with forces. The message of a failed run is the engine's own text, which ends with the tail of what QMCPACK wrote. A configuration the engine refuses throws `std::invalid_argument` instead.

Errors  
none.

### ORCA through liborcac

`ORCACPot` (`CppCore/rgpot/ORCACPot/`) is the frontend of the split orcac shim (`liborcac`), on the pattern of `MOPACPot`: it dlopens the library and keeps one orcac session, which owns one run directory and one set of stored orbitals. `liborcac` writes the ORCA input, runs ORCA and reads the `.engrad`; see the rgpot integration guide in the orcac repository. It is in every `librgpot` and needs neither ORCA nor `liborcac` to build. `rgpot::makePotential` builds it for the `orca` arm. `ORCAPot` is the separate in-process frontend.

`ORCACPot` loads the released `liborcac` session interface. Parameters are a flat Cap'n Proto message, either `ORCAParams` or a `PotentialConfig` whose union is the `orca` arm. The header it builds against, `CppCore/rgpot/ORCACPot/orcac.h`, is the public header of orcac 0.1.2, pinned in `CppCore/rgpot/ORCACPot/orcac.h.pin`. The `OrcacHeaderPin` test checks the copy against the pin, and `subprojects/orcac.wrap` fetches that release archive. `CppCore/tests/orcac_abi1_exports.txt` lists the dynamic symbols. The released library and the older struct interface both report C ABI 1, so the number does not tell them apart. A library is refused when `orcac_session_create` is missing, and the message names the version that was found and the one needed, 0.1.1 or newer.

#### `rgpot::ORCACConfig`

Inputs  
the `ORCAParams` fields: `method` (the method text, which may hold several words), `basis` (empty for a composite method), `keywords` (further keywords), `executable` (empty lets `liborcac` search), `scratch_dir` (empty uses the library default), `charge` (default 0), `multiplicity` (default 1), `nprocs` (default 1), `maxcore_mb` (default 1024; 0 omits `%maxcore`), `timeout_s` (default 3600; 0 waits with no limit), `restart` (default true), `keep_files` (default false) and `engine_path`, the library to open. The words of a one-line `keywords` join the `!` line of the ORCA input. A value that starts with `!` or `%`, or that has several lines, is copied as it is, so simple keywords in it need a line that starts with `!`. `blocks` has no field in `ORCAParams`.

Units  
`maxcore_mb` in MB per process, `timeout_s` in seconds per ORCA run.

Outputs  
a plain struct read by `rgpot::ORCACPot`.

Errors  
a non-empty `blocks` is a load error that names `keywords`, where that text belongs. `liborcac` checks the other fields when the session is created.

The `orca` arm of `rgpot::makePotential` passes the whole `PotentialConfig` to `liborcac`. Values set on the arm win. For an empty method the library takes the only entry of `common.xcFunctionals`, for an empty basis `common.basisSet`, for a charge of 0 `common.charge` and for a multiplicity of 1 `common.spinMultiplicity`. It puts `common.relativityMethod` (ZORA, DKH, DKH2 or X2C) in front of the keywords, and refuses it when `keywords` is copied as it is. A plane-wave cutoff, a k-point mesh, smearing, SCF thresholds and dispersion settings in `common` are errors, and so is a `commonPatch`. `keepFiles` is passed through.

#### `rgpot::ORCACPot`

``` cpp
explicit ORCACPot(ORCACConfig config);
ORCACPot(const void *config_words, std::size_t n_words, ORCACConfig summary);
```

Inputs  
`config`, an `rgpot::ORCACConfig`. The second constructor takes `config_words`, a flat `PotentialConfig` message of `n_words` words of 8 bytes whose union is the `orca` arm. `liborcac` reads that message alone. `summary` is what `config()` returns, and its `engine_path` names the library. A non-empty `engine_path` is the only library tried. Otherwise the search is `ORCAC_LIBRARY` and `RGPOT_ORCAC_ENGINE` when set, then the versioned soname (`liborcac.so.1` on Linux, `liborcac.1.dylib` on macOS), `liborcac.so`, `./liborcac.so`, the `.dylib` names and `orcac.dll`.

Units  
positions in Angstrom, energy in eV, forces in eV/Angstrom. `liborcac` returns the energy in Hartree and the gradient `dE/dx` in Hartree/Bohr; the force is the negative gradient, converted with `units::HARTREE_TO_EV` and `units::HARTREE_BOHR_TO_EV_ANGSTROM`. ORCA has no periodic cell, and the box is not used.

Outputs  
a potential that runs one ORCA energy and gradient per force call through `orcac_session_energy_gradient`. `caps()` reports `Reentrancy::PerInstance` and `periodic = false`; calls on one instance are serialised. The destructor calls `orcac_session_destroy`.

Errors  
the constructor does not throw when `liborcac` is missing, lacks `orcac_session_create` or another session call it uses, reports a C ABI other than 1, or refuses the session, and when the message is empty. It records the reason in `loadError()` and the first force throws `std::runtime_error` with it. A force throws `std::invalid_argument` when the atom count is zero or does not fit in `int`, and `std::runtime_error` with the library's message when the evaluation fails.

#### `rgpot::ORCACPot::available`

``` cpp
[[nodiscard]] bool available() const noexcept;
```

Inputs  
none.

Units  
none.

Outputs  
true when `liborcac` loaded and the session was created.

Errors  
none.

#### `rgpot::ORCACPot::loadError`

``` cpp
[[nodiscard]] const std::string &loadError() const noexcept;
```

Inputs  
none.

Units  
none.

Outputs  
why `available()` is false, naming every library tried or the first missing function; empty when it is true.

Errors  
none.

#### `rgpot::ORCACPot::libraryPath`

``` cpp
[[nodiscard]] const std::string &libraryPath() const noexcept;
```

Inputs  
none.

Units  
none.

Outputs  
the candidate `liborcac` was opened from; empty when none opened.

Errors  
none.

#### `rgpot::ORCACPot::engineVersion`

``` cpp
[[nodiscard]] std::string engineVersion() const;
```

Inputs  
none.

Units  
none.

Outputs  
`orcac_version()` of the loaded library; empty when none loaded.

Errors  
none.

#### `rgpot::ORCACPot::config`

``` cpp
[[nodiscard]] const ORCACConfig &config() const noexcept;
```

Inputs  
none.

Units  
as `rgpot::ORCACConfig`.

Outputs  
the configuration the instance was built with.

Errors  
none.

#### `rgpot::ORCACPot::paramsKey`

``` cpp
[[nodiscard]] uint64_t paramsKey() const noexcept override;
```

Inputs  
none.

Units  
none.

Outputs  
a hash of the release the frontend speaks, the library path and the message that was sent.

Errors  
none.

#### Testing against the released library

`PotentialFactoryTest` runs the `orca` arm against `CppCore/tests/orcac_fake_engine.c`, a stand-in that exports the same dynamic symbols as the released library. `OrcacFakeExports` checks that list. A second stand-in still exports the older calls and reports C ABI 1, and the test requires the refusal to name both versions. With `-Dorcac_main=enabled` the test build compiles `liborcac` from the archive in `subprojects/orcac.wrap`. `OrcacMainExports` checks its exports. `PotentialFactoryTest` then runs the arm against that library and the `fake_orca.sh` of the archive, a script that copies the recorded `orca6_water.engrad`. The same case covers a failed run, a run that passes its time limit, and two sessions at once.

### Skala

skala-1.1 is the exchange-correlation keyword this class writes into NWChem, not a separate energy surface. The functional is Luise and coauthors, arXiv:2506.14665, <doi:10.48550/arXiv.2506.14665>. The abstract reports an error of 2.8 kcal/mol on GMTKN55. SkalaPotTest checks that the keyword is written; it does not pin an energy.

#### `rgpot::SkalaConfig`

Inputs  
`xc` (exchange-correlation keyword, default `skala-1.1`), `basis` (default `def2-tzvp`), `charge` (default 0), `multiplicity` (2S+1, default 1), `engine_path` (default empty), `nwchem_root` (default empty).

Units  
`charge` in elementary charges; the other fields have no unit.

Outputs  
a plain struct read by `SkalaPot`, which copies the fields into an `NWChemParams` message.

Errors  
`SkalaPot` throws `std::runtime_error` when `basis` or `xc` is empty or `multiplicity` is below 1. Other values reach NWChem unchecked; a rejection makes `NWChemPot::setParams` return false, and `SkalaPot` ignores that result.

#### `rgpot::SkalaPot`

``` cpp
SkalaPot();
explicit SkalaPot(const SkalaConfig &config);
```

Inputs  
`config`, an `rgpot::SkalaConfig`; the default constructor, where there is one, uses its defaults.

Units  
as `rgpot::NWChemPot`: Angstrom in, eV and eV/Angstrom out.

Outputs  
a potential that runs NWChem Kohn-Sham DFT with the Skala functional through an owned `NWChemPot`. The message it builds sets `theory` to `dft`, `task` to `gradient` and one DFT stanza with `xc`.

Errors  
`std::runtime_error` from the constructor when `basis` or `xc` is empty or `multiplicity` is below 1. A missing engine does not throw here; forces then throw `std::runtime_error` from `NWChemPot`.

The owned `NWChemPot` is default-constructed first, so a library found by the environment search is kept while `engine_path` is empty. A non-empty `engine_path` is passed on as `enginePath`, and that library is loaded in place of the one the search found. The build option is `-Dwith_skala=true` and it needs `-Dwith_rpc=true`.

#### `rgpot::SkalaPot::config`

``` cpp
[[nodiscard]] const SkalaConfig &config() const noexcept;
```

Inputs  
none.

Units  
none.

Outputs  
the stored `SkalaConfig`, including charge and multiplicity set later.

Errors  
none.

#### `rgpot::SkalaPot::setChargeMultiplicity`

``` cpp
void setChargeMultiplicity(int charge, int multiplicity);
```

Inputs  
`charge` in elementary charges and `multiplicity` as 2S+1.

Units  
none.

Outputs  
none; the new params are passed to the engine and `paramsKey` is recomputed.

Errors  
`std::runtime_error` when `multiplicity` is below 1. The config already holds the new values when that throws.

#### `rgpot::SkalaPot::available`

``` cpp
[[nodiscard]] bool available() const;
```

Inputs  
none.

Units  
none.

Outputs  
`NWChemPot::available()` of the owned engine.

Errors  
none.

#### `rgpot::SkalaPot::getParams`

``` cpp
void getParams(::NWChemParams::Builder out) const;
```

Inputs  
`out`, a builder to fill.

Units  
as the message fields.

Outputs  
the `NWChemParams` the class built and passed to the engine.

Errors  
none.

### dxtb

#### `rgpot::DxtbMethod`

Inputs  
none; an enumeration.

Units  
none.

Outputs  
the dxtb method a `rgpot::DxtbConfig` selects.

Errors  
none.

#### `rgpot::DxtbConfig`

Inputs  
`method` (`DxtbMethod::GFN1` or `GFN2`; default `GFN2`), `accuracy` (default 1.0), `electronic_temperature` (default 300.0), `max_iterations` (default 250), `charge` (default 0.0), `uhf` (unpaired electrons, default 0) and `python` (an optional Python executable).

Units  
`electronic_temperature` is K and `charge` is in elementary charges.

Outputs  
the plain configuration used to start one persistent dxtb worker.

Errors  
invalid values return `RGPOT_ENGINE_ERR_INVALID` during engine creation; only GFN1 and GFN2 are accepted. The engine reads `BuiltinParams.config.xtb.method` as `gfn1`, `gfn1-xtb`, `gfn2` or `gfn2-xtb`, in any letter case, and refuses every other name. `python` is tried first, then `RGPOT_DXTB_PYTHON`, then `python3`; an executable that cannot start is an error, not a reason to try the next.

#### `rgpot::DxtbError`

``` cpp
DxtbError(int code, const std::string &message);
```

Inputs  
the C ABI return `code` and the message string.

Units  
none.

Outputs  
a `rgpot::engine::BackendError` that `rgpot::DxtbPot` throws when worker startup, protocol, validation or evaluation fails.

Errors  
none.

#### `rgpot::DxtbPot`

``` cpp
explicit DxtbPot(const DxtbConfig &config);
```

Inputs  
one `DxtbConfig`.

Units  
positions and directions are Angstrom; energies are eV; forces and Hessian-vector products are eV/Angstrom.

Outputs  
a non-periodic, per-instance potential whose `caps().analyticHvp` is true.

Errors  
throws `DxtbError` with the typed engine return code when worker startup, protocol, validation or evaluation fails, and `std::domain_error` when two atoms are within 1e-10 Angstrom of each other.

Construction starts Python once. Before it serves a request, the worker imports Torch, tad-libcint and dxtb and checks that dxtb is 0.4.0 and tad-libcint is 0.1.2 or newer, the lowest release dxtb 0.4.0 accepts. A Python that fails either check makes construction throw `DxtbError` with code -1 and a message naming the executable and what it lacks, instead of reporting that the worker exited. Calls thereafter use a binary socket stream to that process. The worker keeps one calculator and rebuilds it when the atomic-number sequence changes. `forceImpl` differentiates the float64 dxtb energy once. `hessianVectorImpl` uses Torch double backward, not finite differences.

#### `rgpot::DxtbPot::runtimeAvailable`

``` cpp
static bool runtimeAvailable();
```

Inputs  
none; the Python is the one a worker without `DxtbConfig::python` would run: `RGPOT_DXTB_PYTHON` when it is set and not empty, otherwise `python3`.

Units  
none.

Outputs  
true when that Python passes the worker's runtime check: it imports Torch, tad-libcint and dxtb, dxtb is 0.4.0 and tad-libcint is 0.1.2 or newer. False when the check fails or the executable cannot be started.

Errors  
none.

The check runs once per executable name in a process, with its output discarded, and the verdict is cached; a later value of `RGPOT_DXTB_PYTHON` gets its own check. A check that does not finish within 120 s, or whose exit status cannot be read, is not cached and reports true, so creation gives the verdict. `rgpot_engine_available` of `libdxtb_engine` returns this. It cannot see `BuiltinParams.library`; an instance that names its own Python gets the same checks when its worker starts.

#### `rgpot::DxtbPot::paramsKey`

``` cpp
[[nodiscard]] uint64_t paramsKey() const noexcept override;
```

Inputs  
none.

Units  
none.

Outputs  
a 64-bit FNV-1a hash of the method, charge, unpaired-electron count, accuracy, electronic temperature and iteration limit, together with a kernel version. Instances that differ in these values get different result-cache keys.

Errors  
none.

#### `rgpot::DxtbPot::setChargeSpin`

``` cpp
void setChargeSpin(int charge, int multiplicity);
```

Inputs  
integral `charge` and positive `multiplicity`; dxtb receives `multiplicity - 1` as its unpaired-electron count.

Units  
charge is in elementary charges.

Outputs  
reconfigures the persistent worker, drops its calculator and refreshes `paramsKey`.

Errors  
`engine::Unsupported` for a multiplicity below one, which the engine reports as return code 3 as the Skala and Metatomic engines do, or `DxtbError` with the worker's typed failure code. Neither leaves the charge and spin it holds changed: a refused or failed call keeps the previous values.

#### `rgpot::DxtbPot::setNumThreads`

``` cpp
void setNumThreads(int intra_op, int inter_op);
```

Inputs  
Torch intra-op and inter-op thread counts; a value below one leaves that setting unchanged.

Units  
none.

Outputs  
applies the counts in the worker process.

Errors  
`DxtbError` with the worker's typed failure code, including Torch's refusal to change inter-op threads after parallel work has started.

### tblite

The library is the extended tight-binding implementation of Bannwarth and coauthors, WIREs Computational Molecular Science 11, e1493, <doi:10.1002/wcms.1493>. GFN1-xTB is the 2017 GFN-xTB method of Grimme, Bannwarth and Shushkov, Journal of Chemical Theory and Computation 13, 1989-2009 (2017), <doi:10.1021/acs.jctc.7b00118>. IPEA1-xTB is the IPEA parametrization of Ásgeirsson, Bauer and Grimme, Chemical Science 8, 4879-4895 (2017), <doi:10.1039/c7sc00601b>. GFN2-xTB, the default, is cited under xtb. TBLitePotTest requires the GFN2 energy of its three-atom water geometry to lie within 1 eV of -137.9 eV.

#### `rgpot::TBLiteConfig`

Inputs  
`method` (`TBLiteMethod::GFN1`, `GFN2` or `IPEA1`; default `GFN2`), `accuracy` (default 1.0), `electronic_temperature` (default 300.0), `max_iterations` (default 250), `charge` (default 0.0), `uhf` (unpaired electrons, default 0).

Units  
`electronic_temperature` in K; `charge` in elementary charges; the other fields have no unit.

Outputs  
a plain struct read by `TBLitePot`.

Errors  
`TBLitePot` does not check the values. tblite rejects them on the first force, and `TBLitePot` throws `std::runtime_error` with the tblite message.

#### `rgpot::TBLitePot`

``` cpp
TBLitePot();
explicit TBLitePot(const TBLiteConfig &config);
```

Inputs  
`config`, an `rgpot::TBLiteConfig`; the default constructor, where there is one, uses its defaults.

Units  
positions in Angstrom, energy in eV, forces in eV/Angstrom, stress in eV/Angstrom<sup>3</sup>. The class sends positions and cell in bohr and the electronic temperature in Hartree (times `KB_HARTREE`), and converts the Hartree energy and the Hartree/bohr gradient. A stress request is answered for GFN1 only, as the central difference of the energy under each of the six strains (a step of 5e-4), divided by the cell volume; it costs twelve extra single points and only when requested. The virial of tblite 0.4 is not used: for a periodic cell it disagrees with the derivative of its own energy. Stress is set only when the cell volume is positive. `caps().stress` is false for GFN2 and IPEA1, whose energies are not smooth under strain, and a request for either throws `std::invalid_argument`.

Outputs  
a potential that calls the linked tblite C API.

Errors  
`std::runtime_error` from the constructor when the tblite context or result cannot be created. A force throws `std::runtime_error` on a tblite structure, calculator, geometry update or SCF error. A singular cell throws `std::invalid_argument`; an all-zero box is a molecule.

The first force builds the structure and the calculator from that call's atoms. Later forces of the same atoms only update the geometry. The build option is `-Dwith_tblite=true`.

#### `rgpot::TBLitePot::paramsKey`

``` cpp
[[nodiscard]] uint64_t paramsKey() const noexcept override;
```

Inputs  
none.

Units  
none.

Outputs  
a 64-bit FNV-1a hash of the tblite version, the method, accuracy, electronic temperature, iteration budget, charge and number of unpaired electrons. Instances that differ in one of these values get different result-cache keys.

Errors  
none.

### xtb

The default method is GFN2-xTB: Bannwarth, Ehlert and Grimme, J. Chem. Theory Comput. 15, 1652 (2019), <doi:10.1021/acs.jctc.8b01176>. Host positions are Angstrom and the host energy is eV. `XTBConfig` holds the parameters: the method, accuracy 1, an electronic temperature of 300 K, 250 iterations, charge 0 and no unpaired electrons. A numerical GFN2 energy needs libxtb, which the default build does not link, so this tree does not pin one. GFN1-xTB is the 2017 GFN-xTB method of Grimme, Bannwarth and Shushkov, Journal of Chemical Theory and Computation 13, 1989-2009 (2017), <doi:10.1021/acs.jctc.7b00118>. GFN0-xTB is Pracht, Caldeweyher, Ehlert and Grimme, ChemRxiv (2019), <doi:10.26434/chemrxiv.8326202.v1>. GFN-FF is Spicher and Grimme, Angewandte Chemie International Edition 59, 15665-15673 (2020), <doi:10.1002/anie.202004239>.

#### `rgpot::XTBConfig`

Inputs  
`method` (`GFNMethod::GFNFF`, `GFN0xTB`, `GFN1xTB` or `GFN2xTB`; default `GFN2xTB`), `accuracy` (default 1.0), `electronic_temperature` (default 300.0), `max_iterations` (default 250), `charge` (default 0.0), `uhf` (unpaired electrons, default 0), `warm_move` (default 1.0), `warm_min_gap` (default 1.0), `scc_rescue` (default true).

Units  
`electronic_temperature` in K; `charge` in elementary charges; `warm_move` in Angstrom; `warm_min_gap` in eV; the other fields have no unit.

Outputs  
a plain struct read by `XTBPot` and, inside `XTBDlopenConfig`, by `XTBDlopen`.

Errors  
neither class checks the values. A value xtb rejects fails the force with `std::runtime_error`. Zero or a negative `warm_move` disables wavefunction reuse. Zero or a negative `warm_min_gap` reuses the wavefunction at any gap. `scc_rescue` true retries an SCC that does not converge with a smeared occupation at 1000, 3000 and 5000 K and cools back to `electronic_temperature`; the call then reports `eval_flags::SccRescued`. False makes such a call throw `rgpot::SccNotConverged`.

#### `rgpot::Gfn2AfterGfn0`

Inputs  
none; the message is fixed.

Units  
none.

Outputs  
an exception derived from `std::runtime_error`. It reports that GFN2-xTB was to be loaded after GFN0-xTB in one process with an xtb before 6.8.0, and says to use a new process or a newer xtb.

Errors  
none.

#### `rgpot::XTBDlopenConfig`

Inputs  
`xtb` (an `XTBConfig`, default-constructed), `engine_path` (default empty).

Units  
as `XTBConfig`; `engine_path` none.

Outputs  
a plain struct read by `XTBDlopen`, the frontend that loads `libxtb_engine` instead of linking libxtb.

Errors  
`XTBDlopen` throws `std::runtime_error` when a non-empty `engine_path` has no directory separator, when no candidate library opens, or when the library lacks the C ABI or reports another ABI version.

A non-empty `engine_path` is the only candidate. An empty one searches `RGPOT_XTB_ENGINE`, `XTB_ENGINE`, the platform name (`libxtb_engine.so` on Linux), then `libxtb_engine.so` in each directory of `EON_POTENTIALS_PATH` and `RGPOT_ENGINE_PATH`.

#### `rgpot::XTBPot`

``` cpp
XTBPot();
explicit XTBPot(const XTBConfig &config);
```

Inputs  
`config`, an `rgpot::XTBConfig`; the default constructor, where there is one, uses its defaults.

Units  
positions in Angstrom, energy in eV, forces in eV/Angstrom, stress in eV/Angstrom<sup>3</sup>. The class sends positions and cell in bohr and converts the Hartree energy and the Hartree/bohr gradient. The molecule is created non-periodic in all three directions, so libxtb returns a zero virial. `caps().stress` is false. A force call clears `has_stress` and the tensor before it runs. A request then throws `std::invalid_argument` instead of reporting that zero, and a later failure leaves both clear.

Outputs  
a potential that calls the linked libxtb C API.

Errors  
`std::runtime_error` from the constructor when the xtb environment, calculator or results cannot be created. A force throws `rgpot::SccNotConverged`, a `std::runtime_error`, when the SCC does not converge or ends in a doubtful state and the rescue below does not help, `rgpot::Gfn2AfterGfn0` when an xtb before 6.8.0 has loaded GFN0-xTB in this process and GFN2-xTB is to be loaded, and `std::runtime_error` when the handles are missing, `xtb_newMolecule` fails, xtb cannot load the method, another single point failure occurs, or the energy or gradient is not finite. After such a failure the handles are replaced. `Gfn2AfterGfn0` replaces nothing, so a potential that already had GFN2-xTB for another composition still answers for that one.

A new composition rebuilds the molecule. A force starts the SCC from the previous wavefunction when the composition is unchanged, no atom moved further than `warmMove()`, and the HOMO-LUMO gap of that wavefunction is at least `warmMinGap()`. A single point started that way that does not converge, or whose gap falls below `warmMinGap()`, is run again from xtb's own guess. GFN-FF has no orbitals, so its gap never blocks reuse. Every single point has `max_iterations` SCC iterations. A GFN1-xTB or GFN2-xTB result with a HOMO-LUMO gap below 1 eV and more than 1.5 e on one atom is doubtful, because clusters without a gap have such solutions far below the physical energy. A result with more than two extra electrons on one atom, not counting the charge of an anion, is doubtful at any gap. An SCC that does not converge or ends in a doubtful state is retried at 2000, 3000, 5000, 7000, 10000 and 1000 K (those above the configured temperature) and then evaluated again at the configured temperature, until a result is not doubtful. Once more than two extra electrons sit on an atom, the wavefunctions of the molecule stretched by 10 % and by 20 % are tried as well. A doubtful state is returned only when at least three starts reach it and none reaches another energy. One with more than two extra electrons on an atom is never returned. The build option is `-Dwith_xtb=true`.

#### `rgpot::XTBPot::reset`

``` cpp
void reset();
```

Inputs  
none.

Units  
none.

Outputs  
none; the stored SCC wavefunction and the previous geometry are dropped, so the next force starts from xtb's own guess.

Errors  
`std::runtime_error` when a new xtb results object cannot be created.

#### `rgpot::XTBPot::setWarmMove`

``` cpp
void setWarmMove(double angstrom);
```

Inputs  
`angstrom`, the largest atom displacement that still reuses the previous wavefunction.

Units  
Angstrom.

Outputs  
none. Zero or a negative value disables reuse.

Errors  
none.

#### `rgpot::XTBPot::warmMove`

``` cpp
[[nodiscard]] double warmMove() const noexcept;
```

Inputs  
none.

Units  
Angstrom.

Outputs  
the current displacement guard.

Errors  
none.

#### `rgpot::XTBPot::setWarmMinGap`

``` cpp
void setWarmMinGap(double ev);
```

Inputs  
`ev`, the smallest HOMO-LUMO gap at which the previous wavefunction is still the next guess.

Units  
eV.

Outputs  
none. Zero or a negative value reuses the wavefunction at any gap.

Errors  
none.

#### `rgpot::XTBPot::warmMinGap`

``` cpp
[[nodiscard]] double warmMinGap() const noexcept;
```

Inputs  
none.

Units  
eV.

Outputs  
the current gap guard.

Errors  
none.

#### `rgpot::XTBPot::setAccuracy`

``` cpp
void setAccuracy(double accuracy);
```

Inputs  
`accuracy`, the xtb numerical accuracy level.

Units  
none.

Outputs  
none; the next force applies it.

Errors  
none. The accuracy is part of `fusedSettings()`, so a handle made by `PotentialHandle::from_impl` needs `sync_fused_settings` after the change to evaluate a stored failure again.

#### `rgpot::XTBPot::setElectronicTemperature`

``` cpp
void setElectronicTemperature(double kelvin);
```

Inputs  
`kelvin`, the electronic temperature.

Units  
kelvin.

Outputs  
none; the next force applies it.

Errors  
none; part of `fusedSettings()` like `setAccuracy`.

#### `rgpot::XTBPot::setMaxIterations`

``` cpp
void setMaxIterations(int iterations);
```

Inputs  
`iterations`, the SCC iteration budget.

Units  
iterations.

Outputs  
none; the next force applies it.

Errors  
none; part of `fusedSettings()` like `setAccuracy`.

#### `rgpot::XTBPot::config`

``` cpp
[[nodiscard]] const XTBConfig &config() const noexcept;
```

Inputs  
none.

Units  
as `XTBConfig`.

Outputs  
the current configuration, with the values the setters wrote.

Errors  
none.

#### `rgpot::XTBPot::paramsKey`

``` cpp
[[nodiscard]] uint64_t paramsKey() const noexcept override;
```

Inputs  
none.

Units  
none.

Outputs  
a 64-bit FNV-1a hash of the libxtb API version, the method, accuracy, electronic temperature, iteration budget, charge, number of unpaired electrons, the two limits for reuse of a wavefunction and `scc_rescue`. It is read when asked, so a setter changes it at once: a result cached with the SCC rescue on is not served after `setSccRescue(false)`. Instances that differ in one of these values get different result-cache keys.

Errors  
none.

#### `rgpot::XTBPot::fusedSettings`

``` cpp
[[nodiscard]] FusedSettingsSpec fusedSettings() const;
```

Inputs  
none.

Units  
`charge` in elementary charges, `electronicTemperature` in kelvin.

Outputs  
the number of unpaired electrons, charge, accuracy, electronic temperature, SCC iteration budget and, as the engine build, the libxtb API version, the method and `-turned` when the molecule goes to xtb in the rotated frame that an xtb before 6.8.0 needs. The potential is non-periodic, so `periodic` is 0. `PotentialHandle::from_impl` installs them as the key of the fused cache.

Errors  
none.

#### `rgpot::XTBPot::reusedWavefunction`

``` cpp
[[nodiscard]] bool reusedWavefunction() const noexcept;
```

Inputs  
none.

Units  
none.

Outputs  
true when the last successful force kept the previous wavefunction as its guess: same composition, a stored wavefunction, a positive displacement guard that no atom moved past, and a gap at or above `warmMinGap()` before and after the single point. False when that force fell back to xtb's own guess.

Errors  
none.

#### `rgpot::XTBPot::setSccRescue`

``` cpp
void setSccRescue(bool enabled);
```

Inputs  
`enabled`, the new `XTBConfig::scc_rescue`.

Units  
none.

Outputs  
none; later forces use the setting, and `fusedSettings` and `paramsKey` follow it. A handle made by `PotentialHandle::from_impl` needs `sync_fused_settings` after the change; without it the handle keeps returning a failure stored under the old setting.

Errors  
none.

#### `rgpot::XTBPot::sccRescue`

``` cpp
[[nodiscard]] bool sccRescue() const noexcept;
```

Inputs  
none.

Units  
none.

Outputs  
the current `XTBConfig::scc_rescue`.

Errors  
none.

#### `rgpot::XTBPot::lastEvalFlags`

``` cpp
[[nodiscard]] std::uint64_t lastEvalFlags() const noexcept;
```

Inputs  
none.

Units  
none.

Outputs  
the `rgpot::eval_flags` bits (`rgpot/EvalFlags.hpp`) of the last successful force: `SccRescued` when the smeared-occupation rescue produced it, `SccRetried` when a reused guess failed and xtb's own guess converged. 0 for a plain SCC, before the first force and after a failed force or `reset`. A call that an attached result cache answers runs no force and leaves the bits alone; the engine table reports such a call as `RGPOT_ENGINE_EVAL_CACHED`.

Errors  
none.

#### `rgpot::XTBDlopen`

``` cpp
explicit XTBDlopen(const XTBDlopenConfig &config);
explicit XTBDlopen(const XTBConfig &xtb = XTBConfig{});
```

Inputs  
`config`, an `rgpot::XTBDlopenConfig`; the second form takes only the `XTBConfig` and searches for the engine with an empty `engine_path`.

Units  
as `XTBPot`; `libxtb_engine` wraps an `XTBPot`.

Outputs  
a frontend that loads `libxtb_engine` and drives it through the XTB C ABI in [Engine C ABI](engine_abi.md). `warm_move` and `warm_min_gap` are passed to the engine after it is created.

Errors  
`std::runtime_error` when a non-empty `engine_path` has no directory separator, when no candidate library opens, when the library lacks any `rgpot_xtb_*` symbol, when `rgpot_xtb_abi_version` is not `RGPOT_XTB_ABI_VERSION`, when `scc_rescue` is false and the engine lacks `rgpot_xtb_set_scc_rescue`, and with the engine's message when `rgpot_xtb_create` fails.

A library that opens but lacks a symbol ends the search; the next candidate is not tried. The destructor destroys the engine object and closes the library.

#### `rgpot::XTBDlopen::available`

``` cpp
[[nodiscard]] bool available() const noexcept;
```

Inputs  
none.

Units  
none.

Outputs  
true while the engine object exists, which is the whole life of a constructed `XTBDlopen`.

Errors  
none.

#### `rgpot::XTBDlopen::forceImpl`

``` cpp
void forceImpl(const ForceInput &in, ForceOut *out) const;
```

Inputs  
`in`, the positions, atomic numbers and cell; `out`, where the energy, forces and variance go.

Units  
as `XTBPot`.

Outputs  
`out->energy`, `out->F` and `out->variance` from `rgpot_xtb_force`. A successful call sets `out->has_stress` to 0 and zeros `out->stress`. The engine does not compute a stress. A failed call throws before that write.

Errors  
`rgpot::SccNotConverged` when `rgpot_xtb_force` returns `RGPOT_XTB_RC_SCC_NOT_CONVERGED`, `rgpot::Gfn2AfterGfn0` for `RGPOT_XTB_RC_GFN2_AFTER_GFN0`, and `std::runtime_error` with the return code for any other nonzero value.

#### `rgpot::XTBDlopen::fusedSettings`

``` cpp
[[nodiscard]] FusedSettingsSpec fusedSettings() const;
```

Inputs  
none.

Units  
as `XTBPot::fusedSettings`.

Outputs  
the settings of the configuration the engine was created with, and the engine ABI version and method as the engine build. The engine ABI has no setters for them, so another setting means another `XTBDlopen`.

Errors  
none.

#### `rgpot::XTBDlopen::reset`

``` cpp
void reset();
```

Inputs  
none.

Units  
none.

Outputs  
none; `rgpot_xtb_reset` drops the engine's stored wavefunction, as `XTBPot::reset`.

Errors  
`std::runtime_error` when the engine is not available.

#### `rgpot::XTBDlopen::setWarmMove`

``` cpp
void setWarmMove(double angstrom);
```

Inputs  
`angstrom`, the displacement guard, as `XTBPot::setWarmMove`.

Units  
Angstrom.

Outputs  
none.

Errors  
`std::runtime_error` when the engine is not available.

#### `rgpot::XTBDlopen::warmMove`

``` cpp
[[nodiscard]] double warmMove() const;
```

Inputs  
none.

Units  
Angstrom.

Outputs  
the engine's displacement guard.

Errors  
`std::runtime_error` when the engine is not available.

#### `rgpot::XTBDlopen::setWarmMinGap`

``` cpp
void setWarmMinGap(double ev);
```

Inputs  
`ev`, the gap guard, as `XTBPot::setWarmMinGap`.

Units  
eV.

Outputs  
none.

Errors  
`std::runtime_error` when the engine is not available.

#### `rgpot::XTBDlopen::warmMinGap`

``` cpp
[[nodiscard]] double warmMinGap() const;
```

Inputs  
none.

Units  
eV.

Outputs  
the engine's gap guard.

Errors  
`std::runtime_error` when the engine is not available.

#### `rgpot::XTBDlopen::reusedWavefunction`

``` cpp
[[nodiscard]] bool reusedWavefunction() const;
```

Inputs  
none.

Units  
none.

Outputs  
`XTBPot::reusedWavefunction` of the engine's potential.

Errors  
`std::runtime_error` when the engine is not available.

#### `rgpot::XTBDlopen::setSccRescue`

``` cpp
void setSccRescue(bool enabled);
```

Inputs  
`enabled`, as `XTBPot::setSccRescue`.

Units  
none.

Outputs  
none; the engine's potential uses the setting from the next force.

Errors  
`std::runtime_error` when the engine lacks `rgpot_xtb_set_scc_rescue`.

#### `rgpot::XTBDlopen::sccRescue`

``` cpp
[[nodiscard]] bool sccRescue() const;
```

Inputs  
none.

Units  
none.

Outputs  
`XTBPot::sccRescue` of the engine's potential; true for an engine without `rgpot_xtb_scc_rescue`, which always rescues.

Errors  
none.

#### `rgpot::XTBDlopen::lastEvalFlags`

``` cpp
[[nodiscard]] std::uint64_t lastEvalFlags() const;
```

Inputs  
none.

Units  
none.

Outputs  
`XTBPot::lastEvalFlags` of the engine's potential; 0 for an engine without `rgpot_xtb_last_eval_flags`.

Errors  
none.

#### `rgpot::XTBDlopen::reportsEvalFlags`

``` cpp
[[nodiscard]] bool reportsEvalFlags() const noexcept;
```

Inputs  
none.

Units  
none.

Outputs  
true when the engine exports `rgpot_xtb_last_eval_flags`, so that a 0 from `lastEvalFlags` means a plain SCC.

Errors  
none.

#### `rgpot::XTBDlopen::engineRevision`

``` cpp
[[nodiscard]] std::string engineRevision() const;
```

Inputs  
none.

Units  
none.

Outputs  
`rgpot_xtb_source_revision` of the engine, or the empty string when the engine does not export it.

Errors  
none.

### Metatomic

The model container is metatomic: Bigi et al., J. Chem. Phys. 164, 064113 (2026), <doi:10.1063/5.0304911>. Positions are Angstrom and the energy is eV. The parameters are the exported model plus `MetatomicConfig`. Reference value: the 13-atom geometry in `MetatomicPotTest`, on `CppCore/tests/data/lj38/lennard-jones.pt`, is 98374.87753058573 eV within 1e-2, the pin from eOn `MetatomicTest`.

#### `rgpot::MetatomicConfig`

Inputs  
the fields and their defaults: `model_path` (empty; the exported model file), `device` (empty; let metatomic pick from the model's devices), `length_unit` (`angstrom`), `extensions_directory` (empty), `check_consistency` (false), `uncertainty_threshold` (-1.0; a positive value requests the model's per-atom `energy_uncertainty` output), `dtype_override` (empty; `float32` or `float64`), `random_rotation` (false), `n_symmetry_rotations` (0; 12 or more averages over a rotation group, 12 elements below 24 and 24 from 24 up), `so3_probe_scatter` (false; with rotations, the unrotated pass gives the energy and forces and the rotated passes only the variance), `torch_determinism` (`TorchDeterminismPolicy::Fast`), `engine_path` (empty), `task_name` (empty), `charge` (0), `spin` (multiplicity, 1), `attach_system_extras` (false; true attaches the charge and spin names to every system).

Units  
`length_unit` names the unit of the positions given to the model; `charge` in elementary charges; the other fields have no unit.

Outputs  
a plain struct read by `MetatomicPot` and by the dlopen frontend `MetatomicDlopen`.

Errors  
`MetatomicPot` throws what metatomic raises for a model that does not load, and `std::runtime_error` for a model without an energy output or with a dtype other than `float32` or `float64`. A `dtype_override` other than `float32` or `float64` is ignored, and a model that cannot move to the override keeps its own dtype. An `energy_uncertainty` output that is missing or not per-atom turns the uncertainty request off. `MetatomicDlopen` throws `std::runtime_error` when no engine library opens or the engine refuses the config.

`MetatomicPot` compares `uncertainty_threshold` only with zero; the value itself is not used as a threshold. Each system carries `charge` as `rgpot::charge` and `spin` as `rgpot::spin_multiplicity` and `rgpot::spin`, each name only when the model declares it in `requested_inputs`. `attach_system_extras` attaches all three, for a model that reads them without declaring them; it needs `check_consistency` off, because metatomic then rejects data the model does not declare. `engine_path` is read only by `MetatomicDlopen`, which tries it first, then `RGPOT_METATOMIC_ENGINE`, `METATOMIC_ENGINE`, the platform name (`libmetatomic_engine.so` on Linux) and the directories of `EON_POTENTIALS_PATH` and `RGPOT_ENGINE_PATH`. `MetatomicDlopen` does not pass `task_name`, `charge`, `spin` or `attach_system_extras` to the engine.

#### `rgpot::MetatomicPot`

``` cpp
explicit MetatomicPot(const MetatomicConfig &config);
```

Inputs  
`config`, an `rgpot::MetatomicConfig`; the default constructor, where there is one, uses its defaults.

Units  
positions are passed unchanged and declared to the model in `length_unit`; the energy is requested in eV. With the default `length_unit` that is Angstrom in, eV and eV/Angstrom out. The `variance` is a variance, so one square root gives a scale in the units of the quantity it describes. It is the square of the mean model `energy_uncertainty` in eV<sup>2</sup> when that output is used. Otherwise it is the mean square of the force deviation over the rotations, in eV<sup>2</sup> per Angstrom squared: the mean over every atom, Cartesian component and rotation of the squared difference from the force the potential returns. It is 0 when neither applies.

Outputs  
a potential that evaluates the model in process with libtorch.

Errors  
the constructor throws what metatomic raises when the model cannot be loaded, and `std::runtime_error` for a model dtype other than `float32` or `float64` or a model without an energy output. Forces propagate torch and metatomic exceptions.

The device is chosen by `metatomic_torch::pick_device` from the model's supported devices and `device`. `TorchDeterminismPolicy::Strict` changes process-global libtorch flags. The build option is `-Dwith_metatomic=true`; the class is not linked into `librgpot` when `-Dwith_python=true`.

#### `rgpot::MetatomicPot::setChargeSpin`

``` cpp
void setChargeSpin(int charge, int spin);
```

Inputs  
`charge` in elementary charges and `spin` as the multiplicity.

Units  
none.

Outputs  
none; later forces attach these values under the names the model reads (see `readsCharge` and `readsSpin`). The result-cache key from `paramsKey` is recomputed, so a result cached under the previous pair is not served for the new one.

Errors  
none; a value the model does not read has no effect, and `libmetatomic_engine` refuses such a value without calling this.

#### `rgpot::MetatomicPot::paramsKey`

``` cpp
[[nodiscard]] uint64_t paramsKey() const noexcept override;
```

Inputs  
none.

Units  
none.

Outputs  
a 64-bit FNV-1a hash of every setting the model sees. These are the model path, device, length unit, extensions directory, uncertainty threshold, dtype override, rotation averaging, determinism policy, task name, extras flag, charge and spin, together with a kernel version. Instances that differ in these values get different result-cache keys, and `setChargeSpin` changes the key. The consistency check and the engine path are not part of the hash.

Errors  
none.

#### `rgpot::MetatomicPot::readsCharge`

``` cpp
[[nodiscard]] bool readsCharge() const noexcept;
```

Inputs  
none.

Units  
none.

Outputs  
true when the model declares `rgpot::charge` in `requested_inputs` or `attach_system_extras` is true, so later forces attach the charge.

Errors  
none.

#### `rgpot::MetatomicPot::readsSpin`

``` cpp
[[nodiscard]] bool readsSpin() const noexcept;
```

Inputs  
none.

Units  
none.

Outputs  
true when the model declares `rgpot::spin_multiplicity` or `rgpot::spin` in `requested_inputs`, or `attach_system_extras` is true, so later forces attach the multiplicity.

Errors  
none.

#### `rgpot::MetatomicDlopen`

``` cpp
explicit MetatomicDlopen(const MetatomicConfig &config);
```

Inputs  
`config`, an `rgpot::MetatomicConfig`; `engine_path` is read here, and `task_name`, `charge`, `spin` and `attach_system_extras` are not passed on.

Units  
as `MetatomicPot`; `libmetatomic_engine` wraps a `MetatomicPot`.

Outputs  
a frontend that loads `libmetatomic_engine` and drives it through the Metatomic C ABI in [Engine C ABI](engine_abi.md). An empty `device` runs on `cpu`.

Errors  
`std::runtime_error` when no candidate library opens, when the library lacks `rgpot_mta_abi_version`, `rgpot_mta_create`, `rgpot_mta_destroy` or `rgpot_mta_force`, when the version is not `RGPOT_MTA_ABI_VERSION`, and with the engine's message when `rgpot_mta_create` fails.

The library is opened with `RTLD_GLOBAL`. The destructor destroys the engine object and leaves the library mapped, because the static teardown of torch and metatomic after `dlclose` crashes at process exit.

#### `rgpot::MetatomicDlopen::available`

``` cpp
[[nodiscard]] bool available() const noexcept;
```

Inputs  
none.

Units  
none.

Outputs  
true while the engine object exists, which is the whole life of a constructed `MetatomicDlopen`.

Errors  
none.

#### `rgpot::MetatomicDlopen::forceImpl`

``` cpp
void forceImpl(const ForceInput &in, ForceOut *out) const;
```

Inputs  
`in`, the positions, atomic numbers and cell; `out`, where the energy, forces and variance go.

Units  
as `MetatomicPot`.

Outputs  
`out->energy`, `out->F` and `out->variance` from `rgpot_mta_force`. A successful call sets `out->has_stress` to 0 and zeros `out->stress`. The engine does not compute a stress. A failed call throws before that write.

Errors  
`std::runtime_error` with the return code when `rgpot_mta_force` returns nonzero; the engine prints the reason on stderr.

### UMA

The model family is Wood and coauthors, Advances in Neural Information Processing Systems 38, pages 143528-143564 (2025), <doi:10.52202/085713-4310>. UmaPotTest pins the ASE FAIRChemCalculator energy of HCN, uma-s-1p1 task omol, at -2542.4200323230975 eV within 1e-4. That figure is the test's parity pin, not a value from the paper.

#### `rgpot::UmaConfig`

Inputs  
`model_path` (default empty; an AOTInductor `.pt2` package from `scripts/export_uma_aoti.py`), `task_name` (default `omol`), `device` (default `cpu`), `charge` (default 0), `spin` (integer from 0 to 100, default 1), `cutoff` (default 6.0), `max_neighbors` (default 300), `cache_dir` (default empty; the root of the persistent cache the package is unpacked into).

Units  
`cutoff` in Angstrom; `charge` in elementary charges; the other fields have no unit.

Outputs  
a plain struct read by `UmaPot`.

Errors  
`UmaPot` throws `std::runtime_error` when `model_path` is empty or does not end in `.pt2`, and `std::invalid_argument` (via `rgpot::validate_uma_spin_for_task`) when `spin` is outside `[0, 100]`. The first force throws `std::runtime_error` when the cache root cannot be created or the package cannot be unpacked into it. An empty `cache_dir` means `$RGPOT_CACHE_DIR`, then `$XDG_CACHE_HOME/rgpot`, then `.rgpot-cache` in the working directory; the UMA unpack cache in [Engine C ABI](engine_abi.md) gives the layout. A `device` that is neither `cpu` nor starts with `cuda` runs on the CPU. A `cutoff` that is not positive and finite becomes 6.0, and a `max_neighbors` of zero or less keeps every neighbour. The package's `cutoff` and `max_neighbors` metadata replace the config values when present. A `task_name`, `charge` or `spin` that disagrees with the package metadata makes each force throw `rgpot::UmaContractError`.

#### `rgpot::validate_uma_spin_for_task`

``` cpp
void validate_uma_spin_for_task(std::string_view task_name, int spin,
                                std::string_view where = "UmaPot");
```

Inputs  
`task_name`, the UMA head name; `spin`, the integer spin; `where`, the caller prefix for error messages (default `UmaPot`).

Units  
none.

Outputs  
none; accepted values are not modified.

Errors  
throws `std::invalid_argument` when `spin` is outside `[0, 100]`.

#### `rgpot::UmaPot`

``` cpp
explicit UmaPot(const UmaConfig &config);
```

Inputs  
`config`, an `rgpot::UmaConfig`; the default constructor, where there is one, uses its defaults.

Units  
positions in Angstrom are passed to the package unchanged, and its energy and forces are copied unchanged; packages from that script return eV and eV/Angstrom. The package's `cutoff` metadata replaces the config value when present.

Outputs  
a potential that builds a neighbour list and runs the compiled graph.

Errors  
`std::runtime_error` from the constructor when `model_path` is empty or does not end in `.pt2`, and `std::invalid_argument` when `spin` violates `rgpot::validate_uma_spin_for_task`. The package loads on the first force; loader errors and `std::runtime_error` for bad dtype metadata surface there. A force throws `rgpot::UmaContractError` when charge, spin, task or composition disagree with the package metadata, `rgpot::UmaShapeError` when the input does not fit the package shapes (both are `std::runtime_error`), and `std::runtime_error` for zero atoms, an empty edge list, mixed compositions in one batch, or output of the wrong shape.

The build option is `-Dwith_metatomic=true`; the class is not linked into `librgpot` when `-Dwith_python=true`.

#### `rgpot::UmaPot::config`

``` cpp
[[nodiscard]] const UmaConfig &config() const noexcept;
```

Inputs  
none.

Units  
`cutoff` in Angstrom.

Outputs  
the stored `UmaConfig`, including charge and spin set later.

Errors  
none.

#### `rgpot::UmaPot::setChargeSpin`

``` cpp
void setChargeSpin(int charge, int spin);
```

Inputs  
`charge` in elementary charges and `spin` (integer in `[0, 100]`).

Units  
none.

Outputs  
none; the config is updated and `paramsKey` is recomputed.

Errors  
throws `std::invalid_argument` without mutating the config when `spin` violates `rgpot::validate_uma_spin_for_task`; the next force throws `rgpot::UmaContractError` when the package was exported for other values.

#### `rgpot::UmaPot::posDtypeName`

``` cpp
[[nodiscard]] const char *posDtypeName() const;
```

Inputs  
none.

Units  
none.

Outputs  
`float32`, `float64` or `unset`: the `pos_dtype` recorded in the package. The pointer stays valid while the potential lives.

Errors  
loads the package first, so it throws what loading throws.

#### `rgpot::UmaPot::modelDtypeName`

``` cpp
[[nodiscard]] const char *modelDtypeName() const;
```

Inputs  
none.

Units  
none.

Outputs  
`float32`, `float64` or `unset`: the `model_dtype` recorded in the package.

Errors  
as `posDtypeName`.

#### `rgpot::UmaPot::checkpointProvenance`

``` cpp
[[nodiscard]] const UmaCheckpointProvenance &checkpointProvenance() const;
```

Inputs  
none.

Units  
none.

Outputs  
the checkpoint the package was exported from and the SHA-256 of its weights, read from the package metadata. Every field is unset for a package exported before the keys existed. The reference stays valid while the potential lives.

Errors  
loads the package first, so it throws what loading throws, including the `std::runtime_error` of `UmaCheckpointProvenance::fromMetadata` for malformed keys.

#### `rgpot::UmaCheckpointProvenance`

Inputs  
none; `fromMetadata` fills the six `std::optional<std::string>` fields `source`, `path`, `hf_repo`, `hf_filename`, `hf_revision` and `sha256` from the package keys `checkpoint_source`, `checkpoint_path`, `checkpoint_hf_repo`, `checkpoint_hf_filename`, `checkpoint_hf_revision` and `checkpoint_sha256`.

Units  
none.

Outputs  
`source` is `cli`, `env` or `hf`; `sha256` is 64 and `hf_revision` 40 lowercase hexadecimal digits. `scripts/export_uma_aoti.py` writes `path` for `cli` and `env` and the three `hf_` fields for `hf`.

Errors  
none; `fromMetadata` checks the values.

`CppCore/rgpot/UmaPot/UmaProvenance.hpp` declares it, and the UMA checkpoint provenance in [Engine C ABI](engine_abi.md) lists the keys. `sha256` is the digest of the checkpoint the exporter loaded, not of the `.pt2`; `rgpot_engine_model_digest` hashes the package file.

#### `rgpot::UmaCheckpointProvenance::present`

``` cpp
[[nodiscard]] bool present() const noexcept;
```

Inputs  
none.

Units  
none.

Outputs  
true when any of the six fields is set.

Errors  
none.

#### `rgpot::UmaCheckpointProvenance::fromMetadata`

``` cpp
static UmaCheckpointProvenance
fromMetadata(const std::unordered_map<std::string, std::string> &meta);
```

Inputs  
`meta`, the package metadata as key and value strings.

Units  
none.

Outputs  
the provenance; a key that is missing or empty leaves its field unset.

Errors  
`std::runtime_error` when `checkpoint_source` is not `cli`, `env` or `hf`, when `checkpoint_sha256` is not 64 lowercase hexadecimal digits, or when `checkpoint_hf_revision` is not 40.

### gpridge

`GPRPot` is the frontend of `libgpridge`. gpridge owns the covariance function, the hyperparameter fit and the linear algebra, and its C library is opened at run time, so the class is in every `librgpot` and building it needs no gpridge. The library has to speak C ABI 1.26 or a later 1.x. `third_party/gpridge/gpridge_c.h` is its header at the commit that `third_party/gpridge/PIN` names, and the `GpridgeHeaderPin` test compares the two. `GPRPotTest` runs over a stand-in library (`CppCore/tests/gpridge_fake_library.cc`), and compares the class with direct calls of gpridge where `GPRIDGE_LIBRARY` or the loader path has one. The functional form, the training data and an example are in [Quantum and machine-learned potentials](../howto/potentials-quantum.md).

#### `rgpot::GPRConfig`

Inputs  
where the model comes from: `model_path`, a trained state (`gp-state.npz`, format version 1) that gpridge wrote, or `training_path`, a NumPy `.npz` archive with the arrays of `rgpot::GPRTrainingSet` (both default empty), and `library_path` (default empty). How the model is fitted: `process` (default `Gaussian`), `fit_objective` (default `MaximumAPosteriori`), `prior_mean` (default `Constant`), `likelihood_noise_variance` (default 1e-4), `max_iterations` (default 400), `function_tolerance` (default 1e-3), `solution_tolerance` (default 1e-3), `student_t_shape` and `student_t_scale` (default 1e-20 each), `frozen_activation_radius` (default 0, every frozen atom), `rff_features` (default 0, the exact posterior; -1 selects the count), `rff_force_tolerance_fraction` (default 0) and `use_rigid_null_deflation` (default false). How the model answers: `posterior_solver` (default `LibraryDefault`), `jitter_variance` (default 1e-4), `answer_outside_support` (default false) and `predict_variance` (default true).

Units  
`likelihood_noise_variance` is in eV<sup>2</sup> for an energy and in (eV/Angstrom)<sup>2</sup> for a gradient component, `frozen_activation_radius` in Angstrom, `jitter_variance` in variances of the training energies; the others have no unit.

Outputs  
a plain struct read by `GPRPot`.

Errors  
none of its own. `GPRPot` throws `std::invalid_argument` for a value out of range, for a fit field beside `model_path`, and for two fields that cannot hold together: an `rff_force_tolerance_fraction` without `rff_features` of -1; `StudentT` with `MarginalLikelihood`, `rff_features` or `use_rigid_null_deflation`; a Student-t prior without `StudentT`; and `rff_features` with a `posterior_solver` or `use_rigid_null_deflation`.

#### `rgpot::GPRTrainingSet`

Inputs  
n geometries of N atoms: `atomic_numbers` (N), `atom_types` (N, or empty for one type per element), `is_frozen` (N, nonzero for a frozen atom, or empty when every atom moves), `positions` (n x 3N), `energies` (n) and `gradients` (n x 3N, dE/dR).

Units  
Angstrom, eV and eV/Angstrom.

Outputs  
a plain struct read by `GPRPot`.

Errors  
none of its own. `GPRPot` throws `std::invalid_argument` for no atom, no geometry or no moving atom, for arrays whose lengths do not match, for an atomic number that is no element, for a value that is not finite, and for a frozen atom that changes its place between two geometries.

#### `rgpot::GPRModelReport`

Inputs  
none; `rgpot::GPRPot::report` returns it.

Units  
`noise_variance` in eV<sup>2</sup> for an energy and in (eV/Angstrom)<sup>2</sup> for a gradient component, `length_scales` in 1/Angstrom; `signal_variance` belongs to energies scaled to unit variance and has no unit.

Outputs  
`observations`, the training geometries; `fit_iterations`, zero for a restored model; `fit_stop_reason`, which is `library` when the fit met its tolerances, `budget` when it reached `max_iterations` and `restored` for a trained state; `signal_variance`; `noise_variance`; `length_scales`, one per pair of atom types along the upper triangle of the types in ascending order; and `rff_features`, zero for the exact posterior.

Errors  
none.

#### `rgpot::GPRProcess`

Inputs  
none; an enum.

Units  
none.

Outputs  
`Gaussian`, or `StudentT` with the signal variance marginalized over an inverse-gamma prior.

Errors  
none.

#### `rgpot::GPRFitObjective`

Inputs  
none; an enum.

Units  
none.

Outputs  
`MaximumAPosteriori`, the marginal likelihood times the priors of the length scales, or `MarginalLikelihood`, the marginal likelihood alone, which also fits the noise.

Errors  
none.

#### `rgpot::GPRPriorMean`

Inputs  
none; an enum.

Units  
none.

Outputs  
`Constant`, the mean of the training energies; `ZBL`, the screened nuclear repulsion of Ziegler, Biersack and Littmark; or `Morse`, Morse pair terms at the sums of the covalent radii.

Errors  
none.

#### `rgpot::GPRPosteriorSolver`

Inputs  
none; an enum.

Units  
none.

Outputs  
`LibraryDefault`, `HsSvd` for the stable basis of the Gaussian covariance, or `Cholesky`.

Errors  
none.

#### `rgpot::GPRErrorCode`

Inputs  
none; an enum.

Units  
none.

Outputs  
the reason of a `rgpot::GPRError`:

| Enumerator | Meaning |
|----|----|
| `NotConfigured` | the instance has no model |
| `LibraryNotFound` | `libgpridge` could not be opened |
| `AbiMismatch` | the library is not gpridge, or its C ABI does not fit |
| `ModelFile` | the training archive or trained state is unusable |
| `UnknownElement` | an element of the call is not in the training set |
| `AtomMismatch` | the call has other atoms or another order, or a frozen atom moved |
| `OutsideSupport` | no training geometry is close to the geometry of the call |
| `FitFailed` | gpridge could not condition the model, or conditioned another one |
| `EvaluationFailed` | gpridge could not evaluate the model |

Errors  
none.

#### `rgpot::GPRError`

``` cpp
GPRError(GPRErrorCode code, const std::string &what, int status = 0);
```

Inputs  
`code`, the reason; `what`, the message; `status`, the gpridge status behind the failure.

Units  
none.

Outputs  
a `std::runtime_error` with `code()` and `status()`; `status()` is zero when no gpridge call failed.

Errors  
none.

#### `rgpot::GPRPot`

``` cpp
GPRPot();
explicit GPRPot(GPRConfig config);
GPRPot(GPRConfig config, const GPRTrainingSet &training);
```

Inputs  
`config`, an `rgpot::GPRConfig`, with exactly one of `model_path` and `training_path`; or with both empty beside `training`, the rows in memory.

Units  
positions in Angstrom, energy in eV, forces in eV/Angstrom, `ForceOut::variance` in eV<sup>2</sup>.

Outputs  
a potential that evaluates the posterior mean, and the posterior variance of the energy with the noise and without the jitter. `potserv` sends its square root as `PotentialResult.energyUncertainty`. The default constructor makes an instance without a model. `caps()` reports `Reentrancy::PerInstance`, `batched`, `analyticHvp` and `analyticHessian`, and neither `periodic` nor `stress`; calls on one instance are serialised. A batch is one gpridge call. The force on a frozen atom is zero, and so are its rows and columns of the Hessian.

Errors  
the constructors with a `config` throw `std::invalid_argument` for a configuration that contradicts itself and for a `ZBL` or `Morse` mean over an element beyond curium, and `rgpot::GPRError` for everything else. They read the file before they open the library. The code is `ModelFile` for a file that cannot be read or holds other arrays, `LibraryNotFound`, `AbiMismatch`, or `FitFailed` when gpridge refuses the model or keeps another posterior than the one asked for. A call throws `rgpot::GPRError` with `NotConfigured`, `UnknownElement`, `AtomMismatch`, `OutsideSupport` or `EvaluationFailed`, and `hessianVectorImpl` throws `std::invalid_argument` for a direction that moves a frozen atom.

#### `rgpot::GPRPot::configured`

``` cpp
[[nodiscard]] bool configured() const noexcept { return m_impl != nullptr; }
```

Inputs  
none.

Units  
none.

Outputs  
true when the instance has a model.

Errors  
none.

#### `rgpot::GPRPot::config`

``` cpp
[[nodiscard]] const GPRConfig &config() const noexcept { return m_config; }
```

Inputs  
none.

Units  
as `rgpot::GPRConfig`.

Outputs  
the configuration given to the constructor.

Errors  
none.

#### `rgpot::GPRPot::report`

``` cpp
[[nodiscard]] const GPRModelReport &report() const noexcept;
```

Inputs  
none.

Units  
as `rgpot::GPRModelReport`.

Outputs  
what the model is conditioned on and the hyperparameters it predicts with; the defaults without a model.

Errors  
none.

#### `rgpot::GPRPot::atomicNumbers`

``` cpp
[[nodiscard]] const std::vector<int> &atomicNumbers() const noexcept;
```

Inputs  
none.

Units  
none.

Outputs  
the atomic numbers every call passes, in order; empty without a model.

Errors  
none.

#### `rgpot::GPRPot::libraryPath`

``` cpp
[[nodiscard]] const std::string &libraryPath() const noexcept;
```

Inputs  
none.

Units  
none.

Outputs  
the candidate `libgpridge` was opened from; empty without a model.

Errors  
none.

#### `rgpot::GPRPot::libraryVersion`

``` cpp
[[nodiscard]] const std::string &libraryVersion() const noexcept;
```

Inputs  
none.

Units  
none.

Outputs  
the version string of the loaded gpridge; empty without a model.

Errors  
none.

#### `rgpot::GPRPot::paramsKey`

``` cpp
[[nodiscard]] uint64_t paramsKey() const noexcept override;
```

Inputs  
none.

Units  
none.

Outputs  
a 64-bit FNV-1a hash of the training rows, the atoms, the hyperparameters, the options that change an answer, the version of gpridge and `kKernelVersion`. The paths of the files are left out, so one model read from two places shares a key. Zero without a model.

Errors  
none.

### i-PI socket

The socket is the i-PI force-engine protocol of Ceriotti, More and Manolopoulos, Computer Physics Communications 185, 1019-1026 (2014), <doi:10.1016/j.cpc.2013.10.027>. i-PI 2.0 is Kapil and coauthors, Computer Physics Communications 236, 214-223 (2019), <doi:10.1016/j.cpc.2018.09.020>. IPIPotTest's mock returns 0.25 Hartree. The host energy must lie within 1e-12 of 0.25 times `HARTREE_TO_EV`, which is 6.802846561497 eV. That is a unit conversion, not a path-integral energy.

#### `rgpot::IPIConfig`

Inputs  
`address` (default empty), `timeout_s` (default 30.0). `address` is `unix:/absolute/path`, `unix:<name>` (the i-PI default path with prefix `ipi_`), `tcp:<host>:<port>` or `tcp:<port>` (host 127.0.0.1); port 0 lets the kernel choose.

Units  
`timeout_s` in seconds; it covers one whole force call, including the wait for the driver to connect.

Outputs  
a plain struct read by `IPIPot`.

Errors  
`IPIPot` throws `std::invalid_argument` for an address without a `unix:` or `tcp:` prefix, an empty UNIX address, a UNIX name containing `/`, a UNIX path too long for the socket address, a missing or out-of-range port, or a `timeout_s` that is negative or not finite. It throws `std::runtime_error` when the host does not resolve or the socket cannot be bound or listened on.

#### `rgpot::IPIPot`

``` cpp
explicit IPIPot(const IPIConfig &config);
```

Inputs  
`config`, an `rgpot::IPIConfig`; the default constructor, where there is one, uses its defaults.

Units  
positions and cell in Angstrom, energy in eV, forces in eV/Angstrom, stress in eV/Angstrom<sup>3</sup>. On the wire the class sends bohr (the cell with lattice vectors in columns, and its inverse) and converts the driver's Hartree energy, Hartree/bohr forces and Hartree virial; the stress is -W/V. `timeout_s` is in seconds and covers one whole force call, including the wait for the driver to connect.

Outputs  
a potential that binds the socket at construction and evaluates through one i-PI driver.

Errors  
`std::invalid_argument` from the constructor for a bad address, port or timeout or a UNIX path that is too long; `std::runtime_error` when the socket cannot be bound or listened on. A force throws `std::invalid_argument` for missing buffers, zero atoms, more atoms than the protocol limit, non-finite positions or cell, or a singular cell, and `std::runtime_error` on a timeout, a disconnect, an unexpected header, a driver that does not become READY, or a mismatched atom count. After a failed exchange the connection is closed and the next force waits for a new driver.

Atomic numbers are not sent; the driver keeps its own species list. The destructor sends EXIT. The force call does not write `ForceOut::stress`; read it with `copyStress`. The build option is `-Dwith_ipi`; its default, `auto`, builds the class everywhere except Windows.

#### `rgpot::IPIPot::config`

``` cpp
[[nodiscard]] const IPIConfig &config() const noexcept;
```

Inputs  
none.

Units  
`timeout_s` in seconds.

Outputs  
the `IPIConfig` given to the constructor.

Errors  
none.

#### `rgpot::IPIPot::endpoint`

``` cpp
[[nodiscard]] const std::string &endpoint() const noexcept;
```

Inputs  
none.

Units  
none.

Outputs  
the bound address, `unix:<path>` or `tcp:<host>:<port>` with the port the kernel chose for port 0.

Errors  
none.

#### `rgpot::IPIPot::hasStress`

``` cpp
[[nodiscard]] bool hasStress() const;
```

Inputs  
none.

Units  
none.

Outputs  
true after a force call whose cell had a positive volume. Each force call clears it first.

Errors  
none.

#### `rgpot::IPIPot::copyStress`

``` cpp
bool copyStress(double out[9]) const;
```

Inputs  
`out`, room for 9 doubles.

Units  
eV/Angstrom<sup>3</sup>.

Outputs  
the last Cauchy stress, row-major, in `out`; returns false (and writes nothing) when there is none or `out` is null.

Errors  
none.

This example compiles here; running it needs an i-PI driver that connects to the socket.

``` cpp
#include "rgpot/IPIPot/IPIPot.hpp"

#include <array>
#include <cstdio>
#include <vector>

int main() {
  rgpot::IPIPot pot({.address = "tcp:127.0.0.1:0", .timeout_s = 60.0});
  std::printf("driver should connect to %s\n", pot.endpoint().c_str());

  rgpot::types::AtomMatrix positions(2, 3);
  positions(0, 0) = 0.0;
  positions(0, 1) = 0.0;
  positions(0, 2) = 0.0;
  positions(1, 0) = 0.74;
  positions(1, 1) = 0.0;
  positions(1, 2) = 0.0;
  std::vector<int> numbers{1, 1};
  std::array<std::array<double, 3>, 3> box{{{10, 0, 0}, {0, 10, 0}, {0, 0, 10}}};
  auto [energy, forces, variance] = pot(positions, numbers, box);
  double stress[9];
  if (pot.copyStress(stress))
    std::printf("E = %g eV, sigma_xx = %g eV/A^3\n", energy, stress[0]);
  return 0;
}
```

### LAMMPS, GROMACS and OpenMM

These three classes evaluate the shifted 12-6 Lennard-Jones potential described by `ExternalLjConfig`. The C entry points with the same names as the three factory functions are in `CppCore/rgpot/ExternalPot/external_potentials.h`. The engines are Thompson and coauthors, Computer Physics Communications 271, 108171 (2022), <doi:10.1016/j.cpc.2021.108171>, Abraham and coauthors, SoftwareX 1-2, 19-25 (2015), <doi:10.1016/j.softx.2015.06.001>, and Eastman and coauthors, PLOS Computational Biology 13, e1005659 (2017), <doi:10.1371/journal.pcbi.1005659>. The pair form is Lennard-Jones, Proceedings of the Royal Society A 106, 463 (1924), <doi:10.1098/rspa.1924.0082>. No test in this tree pins an energy for these three classes.

#### `rgpot::ExternalLjConfig`

Inputs  
`u0` (well depth, default 1.0), `cutoff` (truncation distance, default 8.0), `psi` (zero crossing, default 1.0), `engine_path` (default empty).

Units  
`u0` in eV; `cutoff` and `psi` in Angstrom; `engine_path` none.

Outputs  
a plain struct read by the constructors of `LammpsPot`, `GromacsPot` and `OpenMMPot`.

Errors  
those constructors throw `std::invalid_argument` when `u0`, `cutoff` or `psi` is not positive and finite. An `engine_path` that does not open, or lacks the required symbols, makes them throw `std::runtime_error`.

For `LammpsPot` an empty `engine_path` searches `RGPOT_LAMMPS_ENGINE`, `LAMMPS_ENGINE`, `liblammps_engine` and `liblj_engine`. For `GromacsPot` and `OpenMMPot` an empty `engine_path` evaluates the potential in process.

#### `rgpot::rgpot_lammps_potential`

``` cpp
std::unique_ptr<LammpsPot>
rgpot_lammps_potential(const ExternalLjConfig &config);
```

Inputs  
`config`, an `ExternalLjConfig`.

Units  
`u0` in eV, `cutoff` and `psi` in Angstrom.

Outputs  
a new `LammpsPot` built from `config`, owned by the returned `std::unique_ptr`.

Errors  
what the `LammpsPot` constructor throws: `std::invalid_argument` for a non-positive parameter, `std::runtime_error` when no plugin loads or `rgpot_engine_create` fails.

#### `rgpot::rgpot_lammpc_potential`

``` cpp
std::unique_ptr<LammpsPot>
rgpot_lammpc_potential(const void *config_capnp, size_t config_capnp_size,
                       const std::string &engine_path = "");
```

Inputs  
`config_capnp` and `config_capnp_size`, a flat `PotentialConfig` whose `lammps` arm is `LammpsParams`, and `engine_path`. A non-empty `engine_path` is the only library tried. The file behind a link is opened, so a link that was pointed at another engine loads that engine. An empty `engine_path` tries `LAMMPC_LIBRARY` and `RGPOT_LAMMPC_ENGINE` when either is set and not empty, and nothing after them; with neither set it searches `liblammpc.so`, `./liblammpc.so` and the macOS and Windows names.

Units  
those of `LammpsParams.unitsStyle`; `metal` is eV and Angstrom.

Outputs  
a new `LammpsPot` that keeps one lammpc session, owned by the returned `std::unique_ptr`. Destroying it destroys the session. The last `LammpsPot` on a lammpc backend to go, or to have its session refused, calls `lammpc_finalize`.

Errors  
`std::invalid_argument` when the bytes are missing, not a multiple of a Cap'n Proto word, truncated, or not a `PotentialConfig` with the `lammps` arm. `std::runtime_error` when the build has no Cap'n Proto headers, no `liblammpc` loads, its `Capabilities` fail the handshake of `rgpot::abi::checked_load`, the backend reports unavailable, or `lammpc_session_create_from_config` returns null. A non-empty `engine_path` that does not open, or whose backend the handshake refuses, throws a message that names it.

#### `rgpot::rgpot_gromacs_potential`

``` cpp
std::unique_ptr<GromacsPot>
rgpot_gromacs_potential(const ExternalLjConfig &config);
```

Inputs  
`config`, an `ExternalLjConfig`.

Units  
`u0` in eV, `cutoff` and `psi` in Angstrom; the potential stores them in kJ/mol and nm.

Outputs  
a new `GromacsPot` built from `config`, owned by the returned `std::unique_ptr`.

Errors  
what the `GromacsPot` constructor throws: `std::invalid_argument` for a non-positive parameter, `std::runtime_error` when `engine_path` is set and the library does not load or `rgpot_engine_create` fails.

#### `rgpot::rgpot_openmm_potential`

``` cpp
std::unique_ptr<OpenMMPot>
rgpot_openmm_potential(const ExternalLjConfig &config);
```

Inputs  
`config`, an `ExternalLjConfig`.

Units  
as `rgpot::rgpot_gromacs_potential`.

Outputs  
a new `OpenMMPot` built from `config`, owned by the returned `std::unique_ptr`.

Errors  
as `rgpot::rgpot_gromacs_potential`, for the `OpenMMPot` constructor.

#### `rgpot::LammpsPot`

``` cpp
explicit LammpsPot(const ExternalLjConfig &config);
LammpsPot(const void *config_capnp, size_t config_capnp_size,
          const std::string &engine_path = "");
```

Inputs  
`ExternalLjConfig`, or a flat `PotentialConfig` (`config_capnp`, `config_capnp_size`) with the `lammps` arm and `engine_path`.

Units  
`u0` in eV, `cutoff` and `psi` in Angstrom; positions in Angstrom, energy in eV, forces in eV/Angstrom. The plugin receives these values as three doubles and nothing is converted. The lammpc constructor uses the units of `LammpsParams.unitsStyle`.

Outputs  
a potential whose forces come from `rgpot_engine_force` of the loaded plugin, or from `lammpc_session_calculate_result` when the config bytes are given. The plugin or the lammpc session stays the backend. `caps().stress` is true only for a lammpc backend whose `Capabilities` list the `stress` operation; its forces then set `has_stress` and the stress.

Errors  
`std::invalid_argument` when `u0`, `cutoff` or `psi` is not positive and finite; `std::runtime_error` when no library opens with `rgpot_engine_create`, `rgpot_engine_destroy` and `rgpot_engine_force`, or `rgpot_engine_create` fails. The lammpc constructor throws `std::invalid_argument` for missing or misaligned config bytes, and `std::runtime_error` when `liblammpc` does not load, fails the `Capabilities` handshake, reports unavailable, or refuses the session. A force throws `std::invalid_argument` for missing buffers and `std::runtime_error` when `rgpot_engine_force` returns nonzero, the lammpc result is refused, a stress is not 9 values, or a backend that declares `stress` returns none.

#### `rgpot::GromacsPot`

``` cpp
explicit GromacsPot(const ExternalLjConfig &config);
```

Inputs  
`ExternalLjConfig`.

Units  
`u0` in eV, `cutoff` and `psi` in Angstrom; positions in Angstrom, energy in eV, forces in eV/Angstrom. The constructor stores `u0` in kJ/mol and the lengths in nm. With an `engine_path`, positions and cell go to `rgpot_md_native_force` in nm, and the kJ/mol energy, the (kJ/mol)/nm forces and the variance (kJ/mol squared) come back converted. The factors are in `CppCore/rgpot/ExternalPot/md_units.hpp`.

Outputs  
a potential that evaluates in process with `rgpot::LJPot` when `engine_path` is empty, or through the native library otherwise. `caps().stress` is true only for the in-process path.

Errors  
`std::invalid_argument` when `u0`, `cutoff` or `psi` is not positive and finite; `std::runtime_error` when the library does not open, lacks `rgpot_engine_create`, `rgpot_engine_destroy` or `rgpot_md_native_force`, or `rgpot_engine_create` fails. A force throws `std::invalid_argument` for missing buffers and `std::runtime_error` when `rgpot_md_native_force` returns nonzero.

The three classes are built in every configuration except `-Dwith_rpc_client_only=true`.

#### `rgpot::GromacsPot::paramsKey`

``` cpp
[[nodiscard]] uint64_t paramsKey() const noexcept override;
```

Inputs  
none.

Units  
none.

Outputs  
a 64-bit FNV-1a hash of `u0`, `cutoff`, `psi` and `engine_path`. Instances that differ in one of these values get different result-cache keys.

Errors  
none.

#### `rgpot::OpenMMPot`

``` cpp
explicit OpenMMPot(const ExternalLjConfig &config);
```

Inputs  
`ExternalLjConfig`.

Units  
as `rgpot::GromacsPot`.

Outputs  
as `rgpot::GromacsPot`; the two classes share one implementation.

Errors  
as `rgpot::GromacsPot`.

This example runs here because an empty `engine_path` evaluates in process.

``` cpp
#include "rgpot/ExternalPot/ExternalPot.hpp"

#include <array>
#include <cstdio>
#include <vector>

int main() {
  rgpot::ExternalLjConfig cfg;
  cfg.u0 = 1.0;
  cfg.cutoff = 8.0;
  cfg.psi = 1.0;
  auto pot = rgpot::rgpot_gromacs_potential(cfg);

  rgpot::types::AtomMatrix positions(2, 3);
  for (int i = 0; i < 2; ++i)
    for (int k = 0; k < 3; ++k)
      positions(i, k) = 0.0;
  positions(1, 0) = 1.5;
  std::vector<int> numbers{1, 1};
  std::array<std::array<double, 3>, 3> box{{{20, 0, 0}, {0, 20, 0}, {0, 0, 20}}};
  auto [energy, forces, variance] = (*pot)(positions, numbers, box);
  std::printf("u0 = %g kJ/mol, E = %.10f eV, Fx0 = %.10f eV/A\n",
              pot->nativeU0(), energy, forces(0, 0));
  return 0;
}
```

#### `rgpot::OpenMMPot::paramsKey`

``` cpp
[[nodiscard]] uint64_t paramsKey() const noexcept override;
```

Inputs  
none.

Units  
none.

Outputs  
a 64-bit FNV-1a hash of `u0`, `cutoff`, `psi` and `engine_path`. Instances that differ in one of these values get different result-cache keys.

Errors  
none.

#### `rgpot::OpenMMSessionConfig`

Inputs  
`platform` (default `"Reference"`), `time_step` (default `0.001`), `friction` (default `1.0`), `temperature` (default `0.02585 * md::kKjPerEv`), `random_seed` (default `1`).

Units  
`time_step` in ps, `friction` in ps<sup>-1</sup>, `temperature` (kT) in kJ/mol.

Outputs  
configuration struct read by `rgpot::OpenMMSession`, which manages an owned `OpenMM::System` and exposes `numParticles`, `masses`, `setPositions`, `setVelocities`, `stepLangevin` (3N projected BAOAB with specular planar walls and deterministic 64-bit PRNG), `stepNVE`, `state` (returning `OpenMMState` in nm, nm/ps, kJ/(mol nm), and kJ/mol), and `openmm_md_session_init` for the rgpot-unit C ABI.

Errors  
`OpenMMSession` throws `std::invalid_argument` if `platform` is empty, `time_step` or `temperature` is not positive and finite, or `friction` is negative or non-finite.

#### `rgpot::OpenMMSession`

Inputs  
`OpenMMSession(system, config)` with an owned `std::unique_ptr<OpenMM::System>` and an `OpenMMSessionConfig`. The session is move-only. `setPositions` and `setVelocities` take one `OpenMM::Vec3` per particle; `stepLangevin` and `runLangevin` take `kT`, `friction`, `time_step`, a plane point and normal and the wall points and normals, each one `OpenMM::Vec3` per particle, a step count and a seed, and `runLangevin` also an `OpenMMWallMode` and whether to record the constraint force.

Units  
OpenMM native units: nm, nm/ps, kJ/mol, kJ/(mol nm), amu and ps; `kT` in kJ/mol and `friction` in ps<sup>-1</sup>.

Outputs  
`numParticles()` and `masses()` describe the System. `stepNVE` advances velocity Verlet dynamics with the configured or an explicit step, holding only the distance constraints of the System. `stepLangevin` and `runLangevin` run the `rgpot::md::ProjectedLangevin` driver on the Context: projected BAOAB on the 3N hyperplane in the inverse-mass metric, with the System's distance constraints held in every step and planar walls. The first force of a call is evaluated on the hyperplane. `stepLangevin` returns the number of wall reflections and `runLangevin` an `OpenMMLangevinResult`; an empty plane point and normal run `runLangevin` without the hyperplane. A call with the seed of the previous call continues its stream, and setting positions or velocities ends it. `state()` returns an `OpenMMState`; `boxVectors`, `geometry`, `setPeriodicBox`, `usesPeriodicBoundaryConditions` and `initialize` read and set the cell and evaluate the forces once so a failure shows early.

Errors  
the constructor throws `std::invalid_argument` for a null System, bad settings, an empty platform, a System with no particles or no massive particle, a negative mass, a virtual site, or a barostat, an `AndersenThermostat` or a `CMMotionRemover` in the System. On the platform `Reference` the constructor and `setPeriodicBox` throw `std::invalid_argument` for a slanted cell of a periodic System. The setters and steppers throw `std::invalid_argument` for a vector count that differs from the System, a non-finite entry, a negative NVE step count, or a wall point list and normal list of different lengths; errors of `rgpot::md::ProjectedLangevin` and of OpenMM pass through.

#### `rgpot::OpenMMWallMode`

Inputs  
none; an enum.

Units  
none.

Outputs  
`Reflect` or `Reject`, the treatment of a drift that ends outside a wall, mapped onto `rgpot::md::WallMode`. `stepLangevin` always reflects.

Errors  
none.

#### `rgpot::OpenMMLangevinResult`

Inputs  
none; a struct returned by `OpenMMSession::runLangevin`.

Units  
`constraint_force` in kJ/(mol nm).

Outputs  
`wall_hits`, the wall reflections of the run, and `constraint_force`, one Lagrange multiplier `lambda = -(n . M^-1 F) / (n . M^-1 n)` per step for the unit normal over the 3N coordinates when recording was requested and a plane is set, the mean of the two force kicks of the step, and `constraint_metric`, Z per step in 1/amu.

Errors  
none.

#### `rgpot::OpenMMState`

Inputs  
none; a struct returned by `OpenMMSession::state`.

Units  
nm, nm/ps, kJ/(mol nm) and kJ/mol.

Outputs  
`positions`, `velocities` and `forces`, one `OpenMM::Vec3` per particle, and `potential_energy` and `kinetic_energy`. The velocities are those at the time of the positions, and `kinetic_energy` is computed from them.

Errors  
none.

### Construction from a PotentialConfig

`rgpot::makePotential` (`CppCore/rgpot/PotentialFactory.hpp`) is the one entry point from a `PotentialConfig` to a potential. It is in every `librgpot` built with the Cap'n Proto stack. A consumer includes `rgpot/PotentialFactory.hpp` with the directory that holds the generated `rgpot/rpc/Potentials.capnp.h` and `rgpot/rpc/common.capnp.h` on its include path (the installation's include directory, or `CppCore` of a meson build tree): the schema imports `common.capnp`, so `Potentials.capnp.h` includes `common.capnp.h`.

#### `rgpot::makePotential`

``` cpp
[[nodiscard]] std::unique_ptr<PotentialBase>
makePotential(const ::PotentialConfig::Reader &config);
[[nodiscard]] std::unique_ptr<PotentialBase>
makePotential(const void *bytes, std::size_t size);
```

Inputs  
a `PotentialConfig` reader, or the flat-array bytes of one (`size` a non-zero multiple of 8). The `orca` arm passes the whole message to `liborcac`. Every other arm reads only its union fields. The shared fields (`common`, `commonPatch`, `neighborList`, `rpcEndpoint`, `logPotentialCalls`, `emtRasmussenParameters`) are not read by those arms, as no `setPotentialConfig` method reads them either.

Units  
those of the potential returned.

Outputs  
the potential the arm configures, owned by the returned pointer. `lj`, `morse` (with `switchWidth`), `zbl`, `d2`, `d2cpmd`, `mullerBrown` and `composite` build the in-process kernels; `cpmd`, `nwchem`, `mopac` and `lammps` build `CPMDPot`, `NWChemPot`, `MOPACPot` and the lammpc profile of `LammpsPot`; `d3`, `d4`, `xtb`, `tblite`, `skala`, `cp2k` and `expr` build `D3Pot`, `D4Pot`, `XTBPot`, `TBLitePot`, `SkalaPot`, `CP2KPot` and `ExprPot` when the build has them. `orca` builds an `rgpot::ORCACPot` and passes the whole `PotentialConfig` to the released `liborcac`. `gpr` builds an `rgpot::GPRPot` from the fixed model of `GprParams.model`. `metatomic`, `uma`, `plugin`, and `xtb` in a build without `-Dwith_xtb`, return an `rgpot::EnginePot` over an engine library whose configuration message is the arm's params struct (`BuiltinParams` naming `xtb` for `libxtb_engine`, the `opaquePayload` bytes for `plugin`):

| Arm | Library | Search order |
|----|----|----|
| `metatomic` | `libmetatomic_engine` | `enginePath` alone when set; else `RGPOT_METATOMIC_ENGINE`, `METATOMIC_ENGINE` |
| `uma` | `libuma_engine` | `RGPOT_UMA_ENGINE` |
| `xtb` | `libxtb_engine` | `RGPOT_XTB_ENGINE`, `XTB_ENGINE` |
| `plugin` | `lib<pluginName>_engine` | `libraryPath` alone when set; else `RGPOT_<PLUGINNAME>_ENGINE` |

After the variables each search tries `lib<stem>.so`, `./lib<stem>.so`, the `.dylib` names and `<stem>.dll`, then the directories of `EON_POTENTIALS_PATH` and `RGPOT_ENGINE_PATH`.

Errors  
`std::invalid_argument` for bytes that are not a `PotentialConfig` message, for the `none`, `potlib` and `external` arms (rgpot has no backend for them), for the `eamTable` arm (`rgpot::EAMTablePot` takes the table file instead), for `d3`, `d4`, `tblite`, `skala`, `cp2k` and `expr` in a build without `-Dwith_dftd3`, `-Dwith_dftd4`, `-Dwith_tblite`, `-Dwith_skala`, `-Dwith_cp2k` or `-Dwith_expr` (the message names the option), for a `mopac` arm that sets `epsilon`, `solver`, `extraKeywords` or `cell` (`MOPACPot` takes none of them), for a `gpr` arm that sets `oracle` or no `model`, or that sets a field of the learning surrogate beside `model` (the message names the field), for an `xtb`, `tblite` or `d3` method or damping it does not know, for a `plugin` arm with neither `pluginName` nor `libraryPath`, and for an arm newer than the compiled schema. The constructors of the potentials throw as their entries say, and `rgpot::EnginePot` throws `std::runtime_error` as below.

#### `rgpot::EnginePot`

``` cpp
EnginePot(const std::vector<std::string> &candidates, const void *config,
          std::size_t config_len, std::string label);
```

Inputs  
`candidates`, library paths tried in order; `config` and `config_len`, the configuration message handed to `rgpot_engine_create` (for the in-tree engines a word-aligned Cap'n Proto flat array whose root is the backend's params struct); `label`, the name used in messages.

Units  
positions in Angstrom, energy in eV and forces in eV/Angstrom, the units of `rgpot_engine_force`.

Outputs  
one engine instance, destroyed with the potential, from the first candidate that opens and exports `rgpot_engine_create`, `rgpot_engine_destroy` and `rgpot_engine_force`. `caps()` reports `Reentrancy::PerInstance`, and calls on one instance are serialised. The library stays mapped for the life of the process. `getType()` is `PotType::Engine`.

Errors  
`std::runtime_error` when no candidate opens or exports the three symbols (the message names every path tried), when the library's `rgpot_engine_abi_version` is not `RGPOT_ENGINE_ABI_VERSION`, when its `rgpot_engine_available` returns 0, or when `rgpot_engine_create` fails (the message carries the engine's reason). A force call throws `std::runtime_error` with the code `rgpot_engine_force` returned and the engine's `rgpot_engine_last_error`.

An engine that exports `rgpot_engine_model_state` and `rgpot_engine_hint` learns from its calls, and takes a new point into its model at an incorporation boundary. `EnginePot` declares none, because a potential returns the same answer for the same geometry whatever it was asked before. Such an engine answers every call from its oracle here. A host that wants the model drives the engine through the C ABI.

#### `rgpot::EnginePot::libraryPath`

``` cpp
[[nodiscard]] const std::string &libraryPath() const noexcept;
```

Inputs  
none.

Units  
none.

Outputs  
the candidate the library was opened from.

Errors  
none.

#### `rgpot::EnginePot::label`

``` cpp
[[nodiscard]] const std::string &label() const noexcept;
```

Inputs  
none.

Units  
none.

Outputs  
the label given to the constructor (`uma`, `plugin <name>`).

Errors  
none.

#### `rgpot::EnginePot::paramsKey`

``` cpp
[[nodiscard]] uint64_t paramsKey() const noexcept override;
```

Inputs  
none.

Units  
none.

Outputs  
a hash of the library path and the configuration bytes, so cached results never cross engines or configurations.

Errors  
none.

### Members common to several classes

These members have the same declaration in each class that has them. A member whose description differs between classes has one entry per class.

#### `rgpot::CP2KPot::paramsKey`

``` cpp
[[nodiscard]] uint64_t paramsKey() const noexcept override;
```

Inputs  
none.

Units  
none.

Outputs  
a 64-bit FNV-1a hash of the serialized `CP2KParams` bytes and `kKernelVersion`. Instances that differ in these values get different result-cache keys.

Errors  
none.

#### `rgpot::CPMDPot::paramsKey`

``` cpp
[[nodiscard]] uint64_t paramsKey() const noexcept override;
```

Inputs  
none.

Units  
none.

Outputs  
a 64-bit FNV-1a hash of the serialized `CPMDParams` bytes and `kKernelVersion`. Instances that differ in these values get different result-cache keys.

Errors  
none.

#### `rgpot::IPIPot::paramsKey`

``` cpp
[[nodiscard]] uint64_t paramsKey() const noexcept override;
```

Inputs  
none.

Units  
none.

Outputs  
a 64-bit FNV-1a hash of `address` and `timeout_s`. Instances that differ in these values get different result-cache keys.

Errors  
none.

#### `rgpot::LammpsPot::paramsKey`

``` cpp
[[nodiscard]] uint64_t paramsKey() const noexcept override;
```

Inputs  
none.

Units  
none.

Outputs  
a 64-bit FNV-1a hash of the constructor mode, a kernel-version salt and the canonical path of the backend file that loaded. The path is the one resolved after the environment hints are applied, not the path that was requested. The plugin constructor adds `u0`, `cutoff` and `psi`. The lammpc constructor adds the version and ABI revision the backend reports and the flat `PotentialConfig` bytes. Requests that resolve to one backend file share a key. Instances that differ in these values get different result-cache keys.

Errors  
none.

#### `rgpot::ORCAPot::paramsKey`

``` cpp
[[nodiscard]] uint64_t paramsKey() const noexcept override;
```

Inputs  
none.

Units  
none.

Outputs  
a 64-bit FNV-1a hash of `method`, `basis`, `keywords`, `charge`, `multiplicity`, `restart`, the executable path with symlinks resolved, the size, modification time, change time, device, inode and content hash of that file, a kernel version, 2, and whether the executable still matches them. The constructor records the path and the file data; each call resolves and reads the executable again, and once it no longer matches, the key matches no entry an unchanged instance writes. Results of another ORCA installation, of a binary replaced in place, of a retargeted symlink, or of another charge or multiplicity therefore get other result-cache keys. `nprocs`, `maxcore_mb`, `scratch_dir`, `keep_files` and `timeout_s` do not change the result and are left out.

Errors  
none.

#### `rgpot::SkalaPot::paramsKey`

``` cpp
[[nodiscard]] uint64_t paramsKey() const noexcept override;
```

Inputs  
none.

Units  
none.

Outputs  
a 64-bit FNV-1a hash of `xc`, `basis`, `charge`, `multiplicity`, `engine_path` and `nwchem_root`. Instances that differ in these values get different result-cache keys.

Errors  
none.

#### `rgpot::UmaPot::paramsKey`

``` cpp
[[nodiscard]] uint64_t paramsKey() const noexcept override;
```

Inputs  
none.

Units  
none.

Outputs  
a 64-bit FNV-1a hash of `model_path`, `task_name`, `device`, `charge` and `spin`. Instances that differ in these values get different result-cache keys.

Errors  
none.

#### `rgpot::CP2KPot::setPotentialConfig`

``` cpp
bool setPotentialConfig(const ::PotentialConfig::Reader &cfg,
                        std::string *message_out = nullptr);
```

Inputs  
`cfg`, a `PotentialConfig` union; `message_out`, an optional string that receives a one-line summary.

Units  
as the message fields.

Outputs  
true for the `none` arm (nothing changes) and for the `cp2k` arm when `setParams` succeeds. Any other arm returns false and names the arm in `message_out`.

Errors  
no exception of its own; the `setParams` result is returned.

#### `rgpot::CPMDPot::setPotentialConfig`

``` cpp
bool setPotentialConfig(const ::PotentialConfig::Reader &cfg,
                        std::string *message_out = nullptr);
```

Inputs  
`cfg`, a `PotentialConfig` union; `message_out`, an optional string that receives a one-line summary.

Units  
as the message fields.

Outputs  
true for the `none` arm (nothing changes) and for the `cpmd` arm when `setParams` succeeds. Any other arm returns false and names the arm in `message_out`.

Errors  
no exception of its own; the `setParams` result is returned.

#### `rgpot::NWChemPot::setPotentialConfig`

``` cpp
bool setPotentialConfig(const ::PotentialConfig::Reader &cfg,
                        std::string *message_out = nullptr);
```

Inputs  
`cfg`, a `PotentialConfig` union; `message_out`, an optional string that receives a one-line summary.

Units  
as the message fields.

Outputs  
true for the `none` arm (nothing changes) and for the `nwchem` arm when `setParams` succeeds. Any other arm returns false and names the arm in `message_out`.

Errors  
no exception of its own; the `setParams` result is returned.

#### `rgpot::CP2KPot::probeAvailable`

``` cpp
static bool probeAvailable();
```

Inputs  
none.

Units  
none.

Outputs  
true when the environment and default-name search, without an explicit path, finds a library that has the ABI version, the session functions and a nonzero `cp2kc_available`, when exported. The first result is cached for the process.

Errors  
none; a load failure gives false.

#### `rgpot::CPMDPot::probeAvailable`

``` cpp
static bool probeAvailable();
```

Inputs  
none.

Units  
none.

Outputs  
true when the environment and default-name search, without an explicit path, finds a library that has the feature discovery functions and the session or one-shot ABI. The first result is cached for the process.

Errors  
none; a load failure gives false.

#### `rgpot::MOPACPot::probeAvailable`

``` cpp
static bool probeAvailable();
```

Inputs  
none.

Units  
none.

Outputs  
true when the environment and default-name search, without an explicit path, finds a library that passes the `MOPACPot` load check (`mopacc_energy_gradient`, both ABI versions equal to 2, and `mopacc_result_size` and `mopacc_params_size` equal to this build's struct sizes) and has a nonzero `mopacc_available`, when exported. The first result is cached for the process.

Errors  
none; a load failure gives false.

The probed library stays loaded for the process.

#### `rgpot::NWChemPot::probeAvailable`

``` cpp
static bool probeAvailable();
```

Inputs  
none.

Units  
none.

Outputs  
true when the environment and default-name search, without an explicit path, finds a library that has `nwchemc_energy_gradient` and `nwchemc_set_params`. The first result is cached for the process.

Errors  
none; a load failure gives false.

The probed library stays loaded for the process.

#### `rgpot::CPMDPot::abiAvailable`

``` cpp
static bool abiAvailable();
```

Inputs  
none.

Units  
none.

Outputs  
true when the probe search loads a library whose `cpmdc_available` returns nonzero, which tells a real engine from the no-op stub. False when the library does not load or lacks that symbol. The first result is cached for the process.

Errors  
none.

#### `rgpot::MOPACPot::abiAvailable`

``` cpp
static bool abiAvailable();
```

Inputs  
none.

Units  
none.

Outputs  
true when the probe search loads a library whose `mopacc_available` returns nonzero, which tells a real engine from the no-op stub. False when the library does not load or lacks that symbol. The first result is cached for the process.

Errors  
none.

#### `rgpot::NWChemPot::abiAvailable`

``` cpp
static bool abiAvailable();
```

Inputs  
none.

Units  
none.

Outputs  
true when the probe search loads a library whose `nwchemc_available` returns nonzero, which tells a real engine from the no-op stub. False when the library does not load or lacks that symbol. The first result is cached for the process.

Errors  
none.

#### `rgpot::CP2KPot::selectOrbitals`

``` cpp
void selectOrbitals(int64_t key);
```

Inputs  
`key`, an identifier of the calculation the following forces belong to (a band image, a ring-polymer bead).

Units  
none.

Outputs  
none; every later force names this key to the engine first, so each key restarts from its own converged orbitals. Every rank of a calculator names the same key before the same force. An engine without `cp2kc_session_select_orbitals` ignores the key.

Errors  
none here; a force throws `std::runtime_error` when the engine refuses the key.

#### `rgpot::CPMDPot::selectOrbitals`

``` cpp
void selectOrbitals(int64_t key);
```

Inputs  
`key`, an identifier of the calculation the following forces belong to (a band image, a ring-polymer bead).

Units  
none.

Outputs  
none; the key is applied to the live engine session when this call runs and is re-applied after a session recreation. Every rank of a calculator names the same key before the same force. An engine without `cpmdc_session_select_orbitals` ignores the key.

Errors  
throws `std::runtime_error` immediately when the live engine session refuses the key, leaving the previous orbital key in place.

#### `rgpot::CPMDPot::copyOrbitals`

``` cpp
[[nodiscard]] bool copyOrbitals(int64_t from_key, int64_t to_key);
```

Inputs  
`from_key`, the source orbital key; `to_key`, the destination orbital key.

Units  
none.

Outputs  
true when the loaded engine supports and accepts `cpmdc_session_copy_orbitals`. False when that primitive is unavailable or no session is active.

Errors  
none; an engine rejection returns false.

#### `rgpot::CP2KPot::keepsOrbitalsPerKey`

``` cpp
[[nodiscard]] bool keepsOrbitalsPerKey() const;
```

Inputs  
none.

Units  
none.

Outputs  
true when the loaded engine exports `cp2kc_session_select_orbitals`.

Errors  
none.

#### `rgpot::CPMDPot::keepsOrbitalsPerKey`

``` cpp
[[nodiscard]] bool keepsOrbitalsPerKey() const;
```

Inputs  
none.

Units  
none.

Outputs  
true when the loaded engine exports `cpmdc_session_select_orbitals` and the session result ABI.

Errors  
none.

#### `rgpot::CP2KPot::bindCalculators`

``` cpp
static int bindCalculators(int ranks_per_calc);
```

Inputs  
`ranks_per_calc`, the number of MPI ranks in one calculator.

Units  
none.

Outputs  
this rank's calculator index from `rgpot::bindCalculators`, which splits `MPI_COMM_WORLD` and hands the engine the calculator communicator. -1, before any split, when the default search finds no compatible library or the library lacks `cp2kc_adopt_calculator_comm`; -1 also when the world cannot be divided.

Errors  
`std::runtime_error` when the library's communicator callback changes between two loads; otherwise none.

Collective on `MPI_COMM_WORLD`: every rank calls it before the first force. The adopting library stays loaded until the process exits.

#### `rgpot::CPMDPot::bindCalculators`

``` cpp
static int bindCalculators(int ranks_per_calc);
```

Inputs  
`ranks_per_calc`, the number of MPI ranks in one calculator.

Units  
none.

Outputs  
this rank's calculator index from `rgpot::bindCalculators`, which splits `MPI_COMM_WORLD` and hands the engine the calculator communicator. -1, before any split, when the default search finds no compatible library or the library lacks `cpmdc_adopt_calculator_comm`; -1 also when the world cannot be divided.

Errors  
`std::runtime_error` when the library's communicator callback changes between two loads; otherwise none.

Collective on `MPI_COMM_WORLD`: every rank calls it before the first force. The adopting library stays loaded until the process exits.

#### `.config`

``` cpp
[[nodiscard]] const ExternalLjConfig &config() const noexcept;
```

Applies to  
rgpot::LammpsPot, rgpot::GromacsPot, rgpot::OpenMMPot

Inputs  
none.

Units  
`u0` in eV, `cutoff` and `psi` in Angstrom.

Outputs  
the `ExternalLjConfig` given to the constructor.

Errors  
none.

#### `.nativeU0`

``` cpp
[[nodiscard]] double nativeU0() const noexcept;
```

Applies to  
rgpot::GromacsPot, rgpot::OpenMMPot

Inputs  
none.

Units  
kJ/mol.

Outputs  
`config().u0` converted to kJ/mol once in the constructor.

Errors  
none.

#### `.nativeCutoff`

``` cpp
[[nodiscard]] double nativeCutoff() const noexcept;
```

Applies to  
rgpot::GromacsPot, rgpot::OpenMMPot

Inputs  
none.

Units  
nm.

Outputs  
`config().cutoff` converted to nm once in the constructor.

Errors  
none.

#### `.nativePsi`

``` cpp
[[nodiscard]] double nativePsi() const noexcept;
```

Applies to  
rgpot::GromacsPot, rgpot::OpenMMPot

Inputs  
none.

Units  
nm.

Outputs  
`config().psi` converted to nm once in the constructor.

Errors  
none.
