# Architecture reference

## Architecture reference

The layers and why they exist are in [Architecture](../explanation/architecture.md). To add a potential, see [Add a potential to the Rust core](../howto/add-potential.md).

### Potentials

Each potential lives under `CppCore/rgpot/<Name>/`. `PotType` in `CppCore/rgpot/pot_types.hpp` names every type the library knows. `CppCore/meson.build` decides which directories a build compiles.

#### Built-in Potentials

These are compiled in every build of the main library (every build except `-Dwith_rpc_client_only=true`).

`LJPot` (`PotType::LJ`)  
Standard 12-6 Lennard-Jones.

Configurable via `LJConfig` (`u0`, `cutoff`, `psi`, `switch_width`, `tail_correction`).

`LJClusterPot` (`PotType::LJCluster`)  
12-6 Lennard-Jones on free boundaries, for isolated clusters. Pair vectors ignore the cell. A requested stress uses the cell volume.

Configurable via `LJClusterConfig` (`u0`, `cutoff`, `psi`, `switch_width`).

`MorsePot` (`PotType::Morse`)  
Pairwise Morse with a shifted cutoff, platinum parameters by default.

Configurable via `MorseConfig` (`De`, `a`, `re`, `cutoff`, `switch_width`).

With `switch_width` at 0 (the default) these three shift each pair energy to zero at the cutoff, and the force jumps there. A positive `switch_width` multiplies the unshifted pair energy by the quintic switch $`S(t) = 1 - 10t^3 + 15t^4 - 6t^5`$, $`t = (r - r_c +
w)/w`$ clamped to $`[0, 1]`$, so energy, force and curvature reach zero at the cutoff (`PairSwitch.hpp`). The constructors throw `std::invalid_argument` unless $`0 < w \le r_c`$. `scripts/validation/pair_kernels.py` checks the kernels and the switch with sympy, and `scripts/validation/quintic_switch.sollya` bounds the switch's first-order binary64 rounding error at $`28u`$ for $`S`$ and $`12u`$ for $`S'`$ ($`u = 2^{-53}`$).

These pair potentials take their pairs from the shared neighbour layer, `nlist::updateCells` in `CppCore/rgpot/nlist/Neighbours.hpp`. `nlist::Mode` selects a stored Verlet list (`Stored`), a walk over the cells that stores no pair list (`Stream`), or `Auto`, which stores when the candidate index array fits in the memory the OS reports as available. The Verlet skin is 1 Angstrom for `LJPot` and one fifth of the cutoff for `LJClusterPot` and `MorsePot`; a stream uses no skin. A stored list is reused while every atom has moved by at most half the skin and the cell, the atom count and the settings are unchanged. That is the rule of `nlist::Neighbours`, which also keeps the list in a new cell that brings no image into reach, as a longer box around a cluster. `nlist::Builder`, behind the C ABI and the long-range `DualList`, also keeps its table across a cell change whose image moves fit in the skin.

`StillingerWeberSi` (`PotType::SWSi1985`)  
Stillinger-Weber silicon with the 1985 parameters (Phys. Rev. B 31, 5262).

Epsilon is 3.4723e-12 erg, 2.16723920 eV, the value of equation (2.9). `energyAndGradient` evaluates one configuration, and `energyAndGradientBatch` several configurations that share a cell and a species list. A batch is spread across the threads `OMP_NUM_THREADS` requests when no configuration would make `StillingerWeberSi` open a team. `teamSize` uses `StillingerWeberSi::kTeamMinAtoms` and `StillingerWeberSi::kTeamFrom`. Each configuration is evaluated whole, on a neighbour list of its own. See [Stillinger-Weber silicon (1985)](sw_si.md). `locality` declares a full neighbour list and a ghost reach of twice the cutoff, so a domain-decomposed host can evaluate owned atoms and reverse sum the forces on the copies. The Fortran `SWPot` kernel (`PotType::SWSi`) uses eOn's rescaled epsilon, 2.16826 × 1.06767385 = 2.3149945 eV. The ratio of that epsilon to the published value is 1.068176741337. The factor 1.06767385 is copied from eOn's `SWFortran.f90` and is untraced.

`TersoffSiC` (`PotType::TersoffSi`)  
1989 Tersoff kernel for silicon, carbon, and silicon carbide (Phys. Rev. B 39, 5566, and the 1990 erratum).

It accepts atomic numbers 14 and 6 and throws `std::invalid_argument` for any other. `TersoffSiC` always evaluates the 1989 form, including an all-silicon cell. The Fortran `TersoffPot`, which also reports `PotType::TersoffSi` and is the engine name `tersoff`, sends all-silicon calls and a null species pointer to its Fortran gather and every other call to `TersoffSiC`. `setHeldSkin` keeps one Verlet list for `forceImpl`. `locality` declares a full neighbour list and a ghost reach of twice the silicon outer cutoff, so a domain-decomposed host can evaluate owned atoms and reverse sum the forces on the copies. `energyAndGradientBatch` spreads configurations the same way as `StillingerWeberSi`, from `TersoffSiC::kTeamMinAtoms` and `TersoffSiC::kTeamFrom`. See [Tersoff silicon-carbon (1989)](tersoff_sic.md).

`BuckinghamPot` (`PotType::Buckingham`)  
Exp-6 pair potential. Uniform coefficients, or one set per unordered species pair, on a periodic cell, with an optional energy shift at the cutoff.

`BornPot` (`PotType::Born`, `CppCore/rgpot/Born/`)  
Born-Mayer-Huggins pair inside a cutoff, in eV and Angstrom. Coulomb is not included.

`MiePot` (`PotType::Mie`, `CppCore/rgpot/Mie/`)  
Mie pair inside a cutoff. Uniform coefficients apply to every pair, or one row names each unordered species pair.

`StillingerWeberPot` (`PotType::StillingerWeber`)  
Stillinger-Weber pair and angle terms from a triplet table. See [Stillinger-Weber parameter table](stillinger_weber.md).

`ZBLPot` (`PotType::ZBL`)  
Screened nuclear repulsion (Ziegler-Biersack-Littmark) with the LAMMPS switching function, on free boundaries.

Configurable via `ZBLConfig` (`cut_inner`, `cut_global`); the constructor throws `std::invalid_argument` unless `0 < cut_inner < cut_global`.

`SuttonChenPot` (`PotType::SuttonChen`)  
Sutton-Chen 10-8 many-body potential, in reduced units by default.

See [Sutton-Chen potential](sutton_chen.md).

`QSCPot` (`PotType::QSC`)  
Quantum Sutton-Chen multi-element alloy potential for Ni, Cu, Rh, Pd, Ag, Ir, Pt and Au, with customizable element parameters.

See [Quantum Sutton-Chen potential](qsc.md).

`EMTPot` (`PotType::EMT`, `CppCore/rgpot/EMT/`)  
Effective medium theory from Asap.

`EMTConfig::rasmussen` selects the Rasmussen parameters; the default is the Asap copper set.

`EAMPot` (`PotType::EAMCell`, `CppCore/rgpot/EAM/`)  
Cell-list embedded-atom potential.

`MOPACPot` (`PotType::MOPAC`, `CppCore/rgpot/MOPACPot/`)  
Frontend that loads the split `mopacc` engine at run time.

`ORCAPot` (`PotType::ORCA`, `CppCore/rgpot/ORCAPot/`, `-Dwith_orca=true`)  
Frontend that runs the `orca` executable as a child process for each energy and gradient and reads the `.engrad` file. See `docs/orgmode/howto/orca.org`.

`QMCPot` (`PotType::QMC`, `CppCore/rgpot/QMCPot/`)  
Frontend of the split qmcpackc engine: it opens `libqmcpackc` through the profile loader and keeps one engine session, which runs QMCPACK and reads the `scalar.dat`. It returns the energy with its standard error and no forces, and is built with the RPC stack. See `docs/orgmode/howto/qmcpack.org`.

`GPRPot` (`PotType::GPR`, `CppCore/rgpot/GPRPot/`)  
Gaussian-process model through `libgpridge`, which it opens at run time. It restores a trained state or fits a model to rows of energies and gradients, and returns the variance of the energy beside the energy and the forces. `CppCore/rgpot/GPRPot/detail/GpridgeApi.hpp` is the one place that opens the library and checks its C ABI.

`LammpsPot`, `GromacsPot`, `OpenMMPot`  
Shifted Lennard-Jones in `CppCore/rgpot/ExternalPot/`, as `PotType::Lammps`, `PotType::Gromacs` and `PotType::OpenMM`; `GromacsPot` and `OpenMMPot` store nm and kJ/mol parameters.

Gupta and reduced cluster pairs  
C kernels (`rgpot_gupta`, `rgpot_cluster_lj`, `rgpot_cambridge_morse`, `rgpot_lj_gradient`, `rgpot_morse_gradient`) in `CppCore/rgpot/Gupta/`, `CppCore/rgpot/Morse/cambridge_morse.h` and `CppCore/rgpot/ReducedPair/`, not `Potential` classes. [Gupta and reduced cluster kernels](gupta.md) records the parameters and the checked energies.

#### Fortran Potentials

`-Dwith_fortran_pots` (a feature option, `auto` by default) builds the Fortran 2018 kernels under `CppCore/rgpot/fortran/` when a Fortran compiler is found. The C++ classes are in `FortranPots.hpp`, in the namespace `rgpot::fortranpots`:

| Class | `PotType` | Potential |
|----|----|----|
| `CuH2Pot` | `CuH2` | Copper-hydrogen EAM |
| `EDIPPot` | `EDIP` | Environment-dependent interatomic potential for silicon |
| `LenoskyPot` | `LenoskySi` | Cubic-spline MEAM silicon force-matched to LDA |
| `EAMAlPot` | `EAMAl` | EAM aluminium |
| `FeHePot` | `FeHe` | Fe-He embedded atom |
| `WaterHPot` | `WaterH` | Andersson's `potH-H2O` surface for one H among water molecules |
| `SWPot` | `SWSi` | Stillinger-Weber silicon with eOn's epsilon |
| `TersoffPot` | `TersoffSi` | Tersoff silicon: Fortran gather, or `TersoffSiC` for other Z |

The porting rules are in [Fortran potentials: porting rules](fortran_potentials.md).

#### Feature-gated Potentials

`IPIPot` (`-Dwith_ipi`)  
Listens for one i-PI driver on a UNIX or TCP socket.

`-Dwith_ipi` is a feature option, `auto` by default; it needs POSIX sockets and is off on Windows. The driver connects and returns energy, forces and a virial in atomic units. rgpot converts those to eV, eV/Angstrom and the Cauchy stress. The same option builds `IPIDriver` and `rgpot-ipi-driver`, the client side. They answer an i-PI server with any `engines/pot_spec.hpp` potential. See `docs/orgmode/howto/ipi.org`.

`EAMTablePot` (`-Dwith_eam_table=true`)  
EAM and Finnis-Sinclair potentials read from LAMMPS tables.

See [Tabulated EAM and Finnis-Sinclair potentials](eam_table.md).

`MEAMPot` (`PotType::MEAM`, `CppCore/rgpot/MEAM/`)  
Modified embedded-atom method with first and second neighbours, driven by LAMMPS meam library and parameter files.

See [Modified embedded-atom method](meam.md).

`TIP4PPot`, `SPCEPot`, `TIP4PPtPot` (`-Dwith_water=true`)  
Flexible TIP4P, SPC/E and TIP4P on platinum, in `CppCore/rgpot/Water/`.

`XTBPot` (`-Dwith_xtb=true`)  
GFN tight-binding methods (GFN-FF, GFN0-xTB, GFN1-xTB, GFN2-xTB) via the [xtb](https://github.com/grimme-lab/xtb) C API.

`XTBConfig` holds the method, accuracy, electronic temperature (K), iteration limit, charge, unpaired electrons (`uhf`) and `warm_move`, the largest atom move in Angstrom that still reuses the previous wavefunction. Do not share one instance across threads; create separate instances for parallel use. The `XTBDlopen` frontend, which loads xtb at run time, is built in every build of the main library.

`TBLitePot` (`-Dwith_tblite=true`)  
GFN tight-binding methods (GFN1, GFN2, IPEA1) via the [tblite](https://github.com/tblite/tblite) C API.

`TBLiteConfig` has the fields of `XTBConfig` except `warm_move`.

`D3Pot` (`-Dwith_dftd3=true`)  
Grimme DFT-D3 via the [s-dftd3](https://github.com/dftd3/simple-dftd3) ISO C API.

`D3Config` selects BJ or zero damping, the functional key for the C6 parameters (default `pbe`), and an `atm` flag for the Axilrod-Teller-Muto E(3) term (default on). It is an in-process `Potential` summand: it takes a `ForceInput` and returns energy and forces, plus the Cauchy stress when `ForceInput::compute_stress` is set and the cell volume is positive. It is not an XC kernel term. The schema has `PotentialConfig.d3` @12, and its `D3Params` mirror `D3Config`. Nothing applies that arm yet. The `potserv` `D3` backend runs the default `D3Config`. `configure()` refuses the `d3` arm by name on every `potserv` backend.

`D4Pot` (`-Dwith_dftd4=true`)  
Grimme DFT-D4 via the [dftd4](https://github.com/dftd4/dftd4) ISO C API.

`D4Config` selects the functional key (default `pbe`), the total charge forwarded to `dftd4_new_structure` (default 0), an `atm` flag for the many-body (`mdb`) term (default on), and a `periodic` flag (default off) that passes the box to dftd4 as a 3D lattice. It returns the stress from that virial only when `periodic` is set and `ForceInput::compute_stress` is set. It is an in-process `Potential` summand: it takes a `ForceInput` and returns energy and forces, plus stress when both of those are set. It is not an XC kernel term. The schema has `PotentialConfig.d4` @13, and its `D4Params` (with `periodic` from `d4-periodic.diff`) mirror `D4Config`. On a build with dftd4, `potserv <port> D4` starts with the default `D4Config` and `configure()` applies `PotentialConfig.d4` to rebuild its `D4Pot` (refusing unknown functionals with dftd4's message and other arms by name); `d4` is also a builtin term in `PotentialConfig.composite` and `libcomposite_engine`. Other `potserv` backends refuse the `d4` arm by name.

`ExprPot` (`-Dwith_expr=true`)  
Energy as an expression over named child potentials.

The vendored OpenMM Lepton (`third_party/lepton`) compiles the expression. The constructor takes an energy string and a list of names with `unique_ptr<PotentialBase>` children. It throws `std::invalid_argument` for an empty expression, no terms, a null term, a name that is not a Lepton identifier (including an empty name), a duplicate name, a name the expression does not use, an identifier in the expression that is not a term, and an expression Lepton cannot parse or differentiate. Forces are the chain rule, with the weights from `ParsedExpression::differentiate(name)`. `D3Pot` and `D4Pot` can be children. `PotentialConfig.expr` is in the schema as `ExprParams` (with `PotSpec` children), but `potserv` does not apply it; `configure` refuses it by name. `PotentialHandle::from_impl` and `rgpot_potential_new_eindir` wrap one `ExprPot` as one eindir objective.

`lr::CoulombPot`, `lr::DispersionPot`, `lr::NlhPot`, `lr::SumPot`  
Ewald, smooth PME or damped shifted force electrostatics, dispersion, SO3LR NLH repulsion, and a sum of summands, built with `-Dwith_long_range=true` from `CppCore/rgpot/LongRange/`.

`-Dwith_cuda=true` compiles the CUDA path with nvcc.

`XcKernel` (`-Dwith_xckernel=true`)  
In-process libxckernel XC kernel.

It is not a `Potential`.

`MetatomicPot` (`-Dwith_metatomic=true`)  
Pre-trained ML atomistic models via [metatomic](https://github.com/metatensor/metatomic) and PyTorch, loaded as TorchScript (`.pt`) in C++ with no Python at evaluation time.

Neighbour lists are `nlist::build`, which loads linkcell. PyTorch autograd gives the forces. A metatomic package that imports vesin brings that wheel itself. rgpot does not compile it. An internal mutex serialises the Torch session, so a shared instance is safe across threads. `MetatomicConfig` sets the model path, device, dtype override, length unit, consistency checks, and `torch_determinism`. `TorchDeterminismPolicy::Fast` (default) does not touch process-global LibTorch state. `Strict` calls `apply_torch_determinism_policy`, which sets `at::globalContext()` deterministic algorithms (no warn-only fallback), turns off the flash, memory-efficient and cuDNN scaled-dot-product attention backends and keeps the math backend, disables TF32 for cuBLAS and cuDNN, forces deterministic cuDNN algorithms with benchmarking off, and fills uninitialized memory deterministically. Those flags are process-global: they affect every Torch user in the process, and `Fast` does not restore a previous `Strict` setting. CUDA host processes that need bit-stable cuBLAS must also export `CUBLAS_WORKSPACE_CONFIG`:4096:8= (or `:16:8`) before the first cuBLAS call; that is process environment, not `at::globalContext()`. On the RPC server pass `Metatomic:/path/to/model.pt`, optionally followed by `:<device>`. Build with the `metatomicbld` pixi environment (linux-64; it pulls torch, metatomic-torch, and vesin `>=0.6.0,<0.7` from PyPI). CI job `potentials_metatomic` is in `.github/workflows/ci-orchestrator.yml`. `UmaPot` (`PotType::Uma`) builds with it when `with_python` is false.

The pip product (`rgpot` on PyPI) does not link Metatomic into the Python extension. It `dlopen=s a Metatomic engine library from =rgpot/lib/torch-X.Y/` that matches the installed torch major. Bundled engines start at torch 2.7. See:

The remaining feature-gated potentials need the RPC stack (`-Dwith_rpc=true` or `-Dwith_rpc_client_only=true`), because they read parameters from the generated Cap'n Proto schema:

`NWChemPot` (`PotType::NWChem`) and `CPMDPot` (`PotType::CPMD`)  
Frontends that load the split `nwchemc` and `cpmdc` engines at run time.

`CP2KPot` (`PotType::CP2K`, `-Dwith_cp2k`, needs `with_rpc`)  
CP2K Quickstep through the `libcp2kc_rgpot` shim against libcp2k.

`SkalaPot` (`PotType::Skala`, `-Dwith_skala=true`, needs `with_rpc`)  
Skala XC on NWChem DFT through `libnwchemc`.

Each feature-gated potential has its own Meson option. External libraries are found with Meson `dependency()` (pkg-config or CMake), some with a wrap fallback.

#### NWChemPot (`rgpot/NWChemPot/`)

`NWChemPot.cc` serializes `NWChemParams` and `dlopen=s =libnwchemc` (via `DynLib.hpp`). It is built whenever the RPC stack is on. The consumer C ABI in `nwchem_c_abi.h` uses `nwchemc_*` symbols and flat Cap'n Proto message bytes; `nwchem_c_abi_stub.c` is a no-op ABI for tests. rgpot is a pure consumer: the engine implementation (NWChem embed and Fortran) lives in the split [nwchemc](https://github.com/OmniPotentRPC/nwchemc) project, not in rgpot. The schema has `NWChemParams`, `PotentialConfig`, and `configure @1` on `Potential`; start the server with `potserv <port> NWChem`. Engine lookup tries `NWChemParams.enginePath`, then `NWCHEMC_LIBRARY`, `RGPOT_NWCHEMC_ENGINE`, `RGPOT_NWCHEM_ENGINE`, and the default library names. A non-empty `nwchemRoot` is exported as `NWCHEM_TOP`. Details: `CppCore/rgpot/NWChemPot/README.md`.

#### Units (`rgpot/units.hpp`)

rgpot's internal unit system is energy in eV, length in Angstrom, and force in eV/Angstrom.

- Compile-time constants (CODATA 2018): `BOHR_TO_ANGSTROM`, `HARTREE_TO_EV`, `HARTREE_BOHR_TO_EV_ANGSTROM`, `NEG_GRAD_TO_FORCE`, `HARTREE_PER_BOHR3_TO_EV_PER_ANGSTROM3`, `KB_HARTREE` and `KB_EV`.

Backends that work in bohr and hartree, such as `XTBPot` and `TBLitePot`, use them.

- Runtime expression parser (`unit_conversion_factor(from, to)`): a Shunting-Yard parser with SI dimensional analysis, derived from metatomic-torch (PR \#173).

Its table uses the same CODATA 2018 values as the compile-time constants. It accepts compound expressions such as `"kJ/mol"`, `"eV/angstrom^3"`, or `"(eV*u)^(1/2)"`. A factor or an exponent is a decimal number with a point, and two units need an operator between them. It throws `std::invalid_argument` on a dimension mismatch, an unknown token, or a factor that is zero or not finite. `validate_unit(quantity, unit)` checks a unit against a known quantity (`length`, `energy`, `force`, `pressure`, `momentum`, `mass`, `velocity`, `charge`). The table below holds every accepted spelling.

- RPC negotiation: Cap'n Proto `ForceInput` carries `lengthUnit` and `energyUnit` (default `"angstrom"` and `"eV"`).

The server converts inbound positions and box into Angstrom before `forceImpl`, then converts energy and forces into the caller's units on the response. `rgpot_rpc_server_start` converts the same way. It reads products and quotients of the length and energy spellings below, `mol` and plain numbers, such as `"kJ/mol"`, and refuses any other expression.

| Quantity | Exact letter case | Any letter case |
|----|----|----|
| Length | `A`, `nm`, `um`, `mm`, `cm`, `m` | `angstrom`, `bohr`, `nanometer`, `micrometer`, `millimeter`, `centimeter`, `meter` |
| Energy | `eV`, `ev`, `meV`, `mev`, `MeV` | `hartree`, `rydberg`, `Ry`, `joule`, `J`, `kJ`, `kcal` |
| Time | `s`, `ms`, `us`, `ns`, `ps`, `fs` | `second`, `millisecond`, `microsecond`, `nanosecond`, `picosecond`, `femtosecond` |
| Mass | `u`, `m_e`, `kg`, `g` | `dalton`, `electron_mass`, `kilogram`, `gram` |
| Charge | `e`, `C`, `c` (coulomb) | `coulomb` |
| Number |  | `mol` |
| Action |  | `hbar` |

The letter case of a symbol tells one SI prefix or unit from another: `meV` is 1e-3 eV and `MeV` is 1e6 eV, `nm` is a length and `Nm` an energy. A token that differs from a symbol in the letter case only, such as `MEV`, is an unknown unit, and the message names the accepted spellings. `um` and `us` are also read with the micro sign.

### Capability handshake

Why the handshake exists is in [Architecture](../explanation/architecture.md).

The current RPC identity is family `rgpot.potentials`, major 1, minor 2. `ForceInput.neighbors` (@9) is present from minor 0 (v3.6.0). Minor 2 adds only `hasOrbitalKey` and `orbitalKey`. Clients that set an orbital-key field require a server that advertises minor 2. They report the required and advertised minors instead of sending a request that an older server would silently interpret without those fields. That floor is the minor in which the fields appeared. A later bump of the current minor does not raise it. Requests that use only the pre-minor-2 `ForceInput` fields remain valid against a minor-1 server.

A backend loaded through the potential profile reports a `Capabilities` message through `<prefix>_capabilities_result`. Before a session is created, `ProfileSession::load` (Rust) and `rgpot::abi::checked_load` (C++) compare it with the host's expectation. They refuse the backend with a message that names the first mismatch. `ProfileSession::load` returns a `ProfileError`, and `checked_load` throws `std::runtime_error`.

| Field | Refused when |
|----|----|
| `protocolFamily` | the family differs from `rgpot.potentials` |
| `protocolMajor`, `protocolMinor` | the major differs, or the minor is below the host's required minor |
| `schemaId` | the identity differs from that of `Potentials.capnp` |
| `bridgeAbiMajor/Minor`, `bridgeLayout`, `bridgeFeatures` | never |
| `dlpackMajor/Minor` | another DLPack major or a newer minor |
| `operations` | energy or forces is not served |

Metadata that a backend leaves unset is not a declaration and is not checked, so backends that predate the fields keep loading. The protocol minor counts additive wire changes. Minor 1 introduced the capability handshake. Minor 2's schema includes `ForceInput.wantStress`, the opt-in request for the Cauchy stress. The Rust crate (`PROTOCOL_MINOR`), the C++ host (`rgpot::abi::kProtocolMinor`) and the `PROTOCOL_MINOR` macro of `rgpot.h` all state 2.

A peer at minor 1 never sets `wantStress` and never reads it, so for such a peer the stress is not requested. It keeps interoperating for energy and forces, because the default expectation accepts any minor. A client that asks for stress requires minor 2 (`STRESS_PROTOCOL_MINOR`) and the `stress` operation. It refuses a minor-1 server with `protocol minor 1 is below the required 2` before any `calculate`, instead of receiving a stress it did not request.

An empty family skips the three protocol checks, an empty schema identity skips the schema check, and a zero DLPack major skips the DLPack check.

The eindir bridge fields describe a struct in memory. Only Cap'n Proto messages pass between a host and an engine library, and between a client and a server, so rgpot does not compare these fields. Hosts and clients from 3.5.0 to 4.0.0 do compare them and accept a peer that leaves them unset. The rgpot servers therefore leave the bridge and DLPack fields unset, as do `rgpot::abi::fill_compatibility` (C++) and `compat::fill_compatibility` (Rust). A program that hands over an `eindir_objective_t` calls `rgpot_eindir_abi_compatible` first. `buildVersion` and `buildRevision` report the version and source revision of the build that produced the message. For a message that `rgpot-core` fills in, `rgpot_source_revision` returns the same revision through the C ABI.

The same check guards RPC. The rgpot servers implement `Potential.getCapabilities`, in `potserv` and in `rgpot_rpc_server_start`. The Rust client (`RpcClient`) asks for the capabilities once on every connection, and it keeps a connection for the calls that follow. The C bridge (`pot_calculate`) asks once, before its first `calculate`. Both refuse a server whose capabilities are incompatible. The bridge asks again on a new connection, which it opens when the server closed the last one, for example in a restart. A server that does not implement the call answers UNIMPLEMENTED. The client refuses it with a message that names `Potential.getCapabilities` and asks for an rgpot release whose `Potentials.capnp` carries it.

A callback handle (`rgpot_potential_t`) takes the peer's message through `rgpot_potential_set_peer_capabilities`, which exists only when the crate is built with the `schema` feature. When the peer is incompatible, `rgpot_potential_calculate`, `eindir_objective_eval` and `eindir_objective_grad` fail before the callback runs. `rgpot_potential_calculate` returns `RGPOT_INVALID_PARAMETER`, and `rgpot_last_error` holds `peer refused: <first mismatch>`. A handle that never receives a message keeps the plain callback contract. The C entry point is listed in [C ABI of rgpot-core](c_abi.md).

### Directory Reference

| Path | Purpose |
|----|----|
| `rgpot-core/Cargo.toml` | Rust crate configuration. |
| `rgpot-core/build.rs` | Compiles the Cap'n Proto schema with the `schema` feature and runs cbindgen with `gen-header`. |
| `rgpot-core/cbindgen.toml` | cbindgen configuration. |
| `rgpot-core/src/` | Rust source (types, status, potential, c<sub>api</sub>, rpc, eindir, hvp, tensor, profile, version). |
| `rgpot-core/include/rgpot.h` | C header generated by cbindgen and checked in. |
| `include/rgpot/` | Hand-written C++ RAII wrapper headers. |
| `CppCore/rgpot/` | C++ potentials, neighbour lists, the RPC server and helpers. |
| `CppCore/rgpot/fortran/` | Fortran 2018 potential kernels and their C entry points. |
| `engines/` | Engine plugins and `pot_spec.hpp`, which builds a potential from a name and options. |
| `CppCore/rgpot/rpc/schema.pin` | The rgconf commit whose `potential.capnp` and `common.capnp` rgpot vendors. |
| `rgpot-core/schema/Potentials.capnp` | Vendored schema copy, with `common.capnp`; `build.rs` prefers it (works on crates.io). |
| `CppCore/rgpot/rpc/Potentials.capnp` | Vendored schema copy, with `common.capnp`, used by Meson and CMake; `build.rs` falls back to it. Both copies must equal the pinned files. |
| `CppCore/rgpot/rpc/Potentials.ordinals` | Append-only ledger of schema ordinals. |
