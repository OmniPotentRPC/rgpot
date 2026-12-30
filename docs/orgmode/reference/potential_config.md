# PotentialConfig arms

## PotentialConfig arms

This page lists the arms of the Cap'n Proto `PotentialConfig` union and what `potserv` does with each.

### rgpot user parameters (`PotentialConfig`) over RPC

Backend options for a live `Potential` go in `PotentialConfig` (`CppCore/rgpot/rpc/Potentials.capnp`, rgpot's copy of rgconf's `potential.capnp` at the commit `CppCore/rgpot/rpc/schema.pin` names). It is a union whose arms and ordinals are `none` @0, `nwchem` @1, `cpmd` @2, `metatomic` @4, `lammps` @5, `xtb` @6, `tblite` @7, `uma` @8, `lj` @9, `morse` @10, `zbl` @11, `d3` @12, `d4` @13, `mopac` @14, `skala` @15, `expr` @16, `cp2k` @17, `composite` @18, `d2` @19, `d2cpmd` @20, `mullerBrown` @21, `gpr` @27, `potlib` @28, `external` @29, `plugin` @30, `orca` @31, `qmcpack` @32 and `eamTable` @33. rgpot added `composite`, `d2`, `d2cpmd` and `mullerBrown`, `D4Params.periodic` and `D2CpmdParams.symmetry` before rgconf adopted them at the same ordinals; `gpr`, `potlib`, `external`, `plugin`, `orca`, `qmcpack` and `eamTable` are rgconf's. No potential of rgpot reads the `eamTable` arm yet. Outside the union, `common` @3 is a `CommonMethodSpec` overlay, and rgconf's `commonPatch` @22, `neighborList` @23, `rpcEndpoint` @24, `logPotentialCalls` @25, `emtRasmussenParameters` @26 and `ranksPerImage` @34 follow it. `rgpot::makePotential` builds the potential an arm names (see [C++ engine-backed potentials](cpp_backends.md)). Geometry stays on `ForceInput`; `configure(config)` applies method and backend setup only. `potserv` applies `nwchem`, `cpmd`, `lj`, `morse`, `composite`, `d2`, `d2cpmd` and `mullerBrown` on the matching backend. It applies `cp2k` on a build with CP2K and `d4` on a build with dftd4. It applies `qmcpack` on the `QMCPACK` backend, which every build except a Windows one has, and `gpr` on the `GPR` backend, which every build has. `none` is a no-op on every backend. Every other arm gets `ok=false` with a message that names the arm. An arm from a newer schema is named by its discriminant. The `getCapabilities` reply of `potserv` names the arm its backend takes in `configKinds`. The list is empty for a backend that takes none, and from an older server, which leaves it unset. `D3Pot` stays an in-process `Potential` summand; `potserv` refuses the `d3` arm.

### QMCPACK arm (`PotentialConfig.qmcpack` / `QmcpackParams`)

With `potserv <port> QMCPACK`, pass `configure` with the `qmcpack` arm set before the first `calculate`. Each accepted `configure` builds a new `QMCPot` from the arm, which creates a new session of the qmcpackc engine, and replaces the previous one; a rejected one returns `ok=false` with the engine's reason and changes nothing. The engine renders the system template for a request, runs sampling sections from the section template and returns the energy with its standard error. A request for the geometry of the request before it adds sections to the same pool, so the reply is cumulative. Forces are not returned, and the caller owns the mapping from a geometry to its orbital file. The how-to is [QMCPACK energies with an error bar](../howto/qmcpack.md).

| Field | Ordinal | Type | Default | Meaning |
|----|----|----|----|----|
| `command` | 0 | `List(Text)` | empty | Argument vector with `@RGPOT_INPUT@` and `@RGPOT_WORKDIR@`; empty runs QMCPACK inside the engine |
| `systemTemplatePath` | 1 | `Text` | empty | File holding the system part of the input, with no `qmc` section |
| `method` | 2 | `Text` | `dmc` | `vmc` or `dmc`; fills `@RGPOT_METHOD@` |
| `walkers` | 3 | `UInt32` | 0 | Fills `@RGPOT_WALKERS@`; 0 is not set |
| `timeStep` | 4 | `Float64` | 0 | Fills `@RGPOT_TIMESTEP@`, 1/hartree; 0 is not set |
| `targetEnergyUncertainty` | 5 | `Float64` | 0 | Pooled standard error to reach, in `energyUnit`; 0 is no target |
| `maxBlocks` | 6 | `UInt32` | 0 | Most pooled blocks of one geometry; required with a target |
| `equilibrationBlocks` | 7 | `UInt32` | 0 | Leading blocks discarded from a section that starts new walkers; 0 is chosen from the series |
| `energyUnit` | 8 | `Text` | `hartree` | Unit of `LocalEnergy` in the `scalar.dat` |
| `workDir` | 9 | `Text` | empty | Parent of the run directory |
| `orbitalFileTemplate` | 10 | `Text` | empty | Path with `@RGPOT_ORBITAL_KEY@` |
| `sectionTemplatePath` | 11 | `Text` | empty | File holding one `qmc` element, the sampling section |
| `blocksPerSection` | 12 | `UInt32` | 0 | Fills `@RGPOT_BLOCKS@`; 0 is not set |
| `stepsPerBlock` | 13 | `UInt32` | 0 | Fills `@RGPOT_STEPS@`; 0 is not set |

`systemTemplatePath` and `sectionTemplatePath` are required. `ForceInput.hasOrbitalKey` and `ForceInput.orbitalKey` select the orbital file of one request through `orbitalFileTemplate`. With `targetEnergyUncertainty` set, one request runs sections until the pooled standard error is at or below it or `maxBlocks` blocks are pooled; with it zero each request adds one section.

### Gaussian-process arm (`PotentialConfig.gpr` / `GprParams`)

With `potserv <port> GPR`, pass `configure` with the `gpr` arm set before the first `calculate`. The arm has two modes, and a message sets one of them:

- `GprParams.model` names a fixed model, which is a trained state of gpridge or an archive of energies and gradients to fit.
- `GprParams.oracle` asks for a surrogate that learns from the calls it answers.

rgpot serves the fixed model. A surrogate that learns answers one geometry differently after other calls, and a potential does not, so `oracle` is refused. The settings of that mode are `sigmaLoFactor`, `sigmaHiFactor`, `certifyBelowForce`, `refitTrainingRevisions` and `enginePath`. One of them beside `model` is refused by its name when it differs from its default. In a message for the learning engine itself, `sigmaHiFactor` can be positive infinity, which sets no upper bound on the uncertainty of a geometry that the model learns from. Its default of 20 is the value of a message that leaves the field out.

Each accepted `configure` builds a new `GPRPot` and replaces the previous one; a rejected one returns `ok=false` with the reason and changes nothing. The message of an accepted one says how many training geometries the model has, how the fit ended and which gpridge computes. A fit that reached `maxIterations` is served, and its message has "stop reason budget". A geometry that the model does not cover fails the `calculate` call with the reason: an element outside the training set, other atoms than the training set has, or a place far from every training geometry.

`potserv <port> GPR:<path>` restores the trained state in `<path>` at the start, with the defaults below, and exits with 1 when it cannot. `rgpot::makePotential` builds the same class for the arm. The engine library `libgpr_model_engine` takes the `GprParams` message by itself and serves the same class to a host of the [engine ABI](engine_abi.md).

These are the fields of `GprModelParams`. Each fills one field of `GPRConfig`, and the parameters table of [the how-to](../howto/potentials-quantum.md) has the units, the meanings and the pairs that exclude each other.

| Field | Ordinal | Type | Default | `GPRConfig` |
|----|----|----|----|----|
| `modelPath` | 0 | `Text` | empty | `model_path` |
| `trainingPath` | 1 | `Text` | empty | `training_path` |
| `libraryPath` | 2 | `Text` | empty | `library_path` |
| `process` | 3 | `Process` | `gaussian` | `process` |
| `fitObjective` | 4 | `FitObjective` | `maximumAPosteriori` | `fit_objective` |
| `priorMean` | 5 | `PriorMean` | `constant` | `prior_mean` |
| `likelihoodNoiseVariance` | 6 | `Float64` | 1e-4 | `likelihood_noise_variance` |
| `maxIterations` | 7 | `UInt32` | 400 | `max_iterations` |
| `functionTolerance` | 8 | `Float64` | 1e-3 | `function_tolerance` |
| `solutionTolerance` | 9 | `Float64` | 1e-3 | `solution_tolerance` |
| `studentTShape` | 10 | `Float64` | 1e-20 | `student_t_shape` |
| `studentTScale` | 11 | `Float64` | 1e-20 | `student_t_scale` |
| `frozenActivationRadius` | 12 | `Float64` | 0 | `frozen_activation_radius` |
| `rffFeatures` | 13 | `FeatureCount` | `disabled` | `rff_features` |
| `rffForceToleranceFraction` | 14 | `Float64` | 0 | `rff_force_tolerance_fraction` |
| `useRigidNullDeflation` | 15 | `Bool` | false | `use_rigid_null_deflation` |
| `posteriorSolver` | 16 | `PosteriorSolver` | `libraryDefault` | `posterior_solver` |
| `jitterVariance` | 17 | `Float64` | 1e-4 | `jitter_variance` |
| `answerOutsideSupport` | 18 | `Bool` | false | `answer_outside_support` |
| `predictVariance` | 19 | `Bool` | true | `predict_variance` |

The paths are those of the host that `potserv` runs on. `FeatureCount` is a union: `disabled` keeps the exact posterior, `autoSelect` lets gpridge choose, and `count` is a number from 1 to 2147483647. An enumerator or a union member that this build's schema does not know is refused by the name of its field.

### Stochastic energies (`PotentialResult` and `Capabilities`)

Schema protocol minor 5 adds the members a sampled energy needs. They follow the members of minor 4, so a message from an older peer decodes with the defaults in the table, and an older peer reading a newer message sees the fields it knows unchanged.

| Member | Ordinal | Type | Default | Meaning |
|----|----|----|----|----|
| `PotentialResult.energyUncertainty` | 33 | `Float64` | 0 | One standard error of `energy`, in the unit of `energy` |
| `PotentialResult.energySamples` | 34 | `UInt64` | 0 | Effective independent samples behind `energyUncertainty` |
| `PotentialResult.forcesValid` | 35 | `Bool` | true | False when the backend returns no forces; `forces` is empty |
| `Capabilities.energyStochastic` | 20 | `Bool` | false | The energy is a statistical estimate |

`potserv` sets all four for the `QMCPACK` backend: `energyUncertainty` and `energySamples` from the engine's blocking estimate, `forcesValid = false` with an empty `forces` list, `energyStochastic = true`, and an operations list that holds `energy` without `forces`. A client that requires the `forces` operation, as the force calls of the C and Rust clients do, refuses such a server before the first `calculate`; the Rust call for it is `RpcClient::calculate_energy`, and the ASE calculator drops `forces` from its implemented properties.

For the `GPR` backend `potserv` sets `energyUncertainty` alone. It is the standard deviation of the energy that the model predicts, with the noise of its data. Nothing is sampled there, so the same geometry gets the same energy, `energySamples` stays 0, `energyStochastic` stays false and the reply has forces.

`energyUncertainty` is converted to `ForceInput.energyUnit` with the energy. Every other backend leaves the four members at their defaults. The handshake constants `kProtocolMinor`, `PROTOCOL_MINOR` (Rust) and `PROTOCOL_MINOR` (Python) stay at 2: no request field was added, so no request needs a newer server.

### Messages of an engine (`PotentialResult.engineMessage`)

Schema protocol minor 10 adds `PotentialResult.engineMessage`, a `Text` at ordinal 36. An engine library can say something with a successful result, for example that the result may belong to a higher state than the ground state. `potserv` sends that with an energy or a Hessian, as one line `<engine>: <message>` for each message. The field is empty when the engine said nothing or only `ok`. `potserv` also writes each line to its own standard error, once per process.

Every client gives the text of its last calculation:

| Client   | Text                                                   |
|----------|--------------------------------------------------------|
| Python   | `results["engine_message"]` and `get_engine_message()` |
| C        | `rgpot_rpc_engine_message`                             |
| C++      | `rgpot::RpcClient::engine_message`                     |
| Rust     | `rgpot_core::rpc::engine_message::engine_message`      |
| C bridge | `pot_get_engine_message`                               |

A client also writes each line to its standard error as `rgpot: <engine>: <message>`, the first time that its process gets it. The Python calculator does not when it started the server itself, because that server writes to the same standard error.

An older client ignores the field, and the text is empty with an older server. A server of `rgpot_rpc_server_start` leaves the field empty, because its callback has no way to pass a message. A Hessian-vector product has no field for a message.

### Periodic support (`Capabilities.periodic`)

Schema protocol minor 6 adds `Capabilities.periodic`. The type is `PeriodicSupport` and the default is `unknown`. When a server predates the field, the client reads the missing field as `unknown`; a server also leaves the field unset when it does not classify the potential. `supported` means the potential applies periodic boundaries. `unsupported` means it does not, so a stress it publishes is the stress of the geometry it was given. `potserv` writes `supported` or `unsupported` from the potential's `caps().periodic` and does not leave the field `unknown`. The handshake constants stay at 2, because no request field was added. The ASE calculator refuses a structure that `pbc` repeats along any axis when the field is `unsupported`. When the field is `unknown`, a stress request on a fully periodic cell is still sent if the server reports the stress operation.

### Open axes (`ForceInput.periodic` and `Capabilities.openAxes`)

Schema protocol minor 9 adds both fields. `ForceInput.periodic` has one flag for each row of `box`, true for a row that the system repeats along. An empty list means that it repeats along all three. A list of any length other than zero or three is an error.

`Capabilities.openAxes` says what the server does with a false flag. It describes the potential that the server evaluates now, so a client reads it again after a `configure`.

| Value | `potserv` writes it for |
|----|----|
| `supported` | potentials without images, LJ, Morse, Buckingham, SW silicon, |
|  | ZBL, Mie, Born, CuH2, EAMAl, D2, D2Cpmd and Metatomic |
| `simulationBox` | CPMD, CP2K and QMC, which solve their equations in the box |
| `unsupported` | every other periodic potential, such as a periodic D4 |
| `unknown` | IPI, where the driver decides |

The Rust server and an older server leave the field `unknown`. A server refuses a request with a false flag when it answers `unsupported` or `unknown`, except an older one, which does not see the flags. A client therefore reads the capability before it sends an open axis.

For a `supported` potential, no atom meets an image across the row of a false flag, and the values of that row do not count. With an open row there is no volume, so a request that also asks for a stress is refused. A `Composite` is `supported` when each enabled term is, and `simulationBox` when one term is.

The handshake constants stay at 2. A request without flags means what it meant before.

### NWChem arm (`PotentialConfig.nwchem` / `NWChemParams`)

With `potserv <port> NWChem`, pass `configure` with the `nwchem` arm set. The payload fields (`basis`, `theory`, `scfType`, `charge`, `multiplicity`, `enginePath`, `nwchemRoot`, `task`, `title`, `memoryMb`, `scratchDir`, `permanentDir`, `inputBlocks`, `inputStanzas`) are NWChem-specific.

Python: `tests/nwchem_params.py` builds `PotentialConfig` with the `nwchem` arm. The helper uses `RGPOT_NWCHEM_ENGINE` for `enginePath` and `NWCHEM_TOP` for `nwchemRoot` when explicit values are not supplied. For BLYP, set `theory="dft"` and give the functional as an input block with the line `xc becke88 lyp` between `dft` and `end`. `libnwchemc` up to 1.4.0 drops most functional names in `scfType`. `calculate` still needs a loadable `libnwchemc` engine.

### LJ arm (`PotentialConfig.lj` / `LennardJonesParams`)

With `potserv <port> LJ` or `LJCluster`, pass `configure` with the `lj` arm. The server rebuilds the pot from `u0`, `psi`, `cutoff` and `tailCorrection`. A `switchWidth` of 0 on the wire keeps the switch of the pot being replaced. `LJCluster` has free boundaries and refuses `tailCorrection`. A `u0`, `psi` or `cutoff` that is not finite and positive gets `ok=false` and leaves the pot as it was.

### Morse arm (`PotentialConfig.morse` / `MorseParams`)

With `potserv <port> Morse`, pass `configure` with the `morse` arm set. `MorseParams` carries `de`, `a`, `re` and `cutoff`, with the platinum defaults of `MorseConfig` (0.7102 eV, 1.6047 1/Angstrom, 2.897 Angstrom, 9.5 Angstrom). The server rebuilds its `MorsePot` from those values and keeps its switch width, so the next `calculate` uses them. A non-finite value, a cutoff that is not positive, or a cutoff below the switch width gets `ok=false` and leaves the pot as it was. `tests/rpc_integ.py` doubles `de` and checks that the energy at `re` doubles.

### Muller-Brown arm (`PotentialConfig.mullerBrown` / `MullerBrownParams`)

With `potserv <port> MullerBrown`, the `mullerBrown` arm rebuilds the surface. The six list fields are `amplitude`, `a`, `b`, `c`, `x0` and `y0`. Their schema names are `MullerBrownParams.amplitude`, `MullerBrownParams.a`, `MullerBrownParams.b`, `MullerBrownParams.c`, `MullerBrownParams.x0` and `MullerBrownParams.y0`.

The parameter rule is the same wherever these lists are set. Each call describes the whole surface. Nothing carries over from an earlier call or from the pot it replaces. A list that is empty, or not set, takes its published default. A list of four finite values replaces that default. Any other length, or a non-finite value, is an error. An unset list reads as an empty one, so the wire cannot tell them apart. That leaves no way to keep a value from an earlier call.

The rule applies to these entry points.

- `configure` on a `MullerBrown` server. An error, or any arm other than `mullerBrown`, gets `ok=false` and leaves the pot as it was.
- The classical engine reads `BuiltinParams.config` when `name` is `muller_brown`. An arm that does not belong to the named potential is refused with an error that names it.
- The `rgpot.MullerBrownPot` constructor. An error raises `ValueError`.
- `rgpot::MullerBrownConfig`, whose members start at the published defaults. A field that is not assigned stays at its default.
- `rgpot_builtin_muller_brown_new`, where a NULL config is the defaults. Its arrays are fixed at four values, so it has no empty form.

### Composite arm (`PotentialConfig.composite` / `CompositeParams`)

With `potserv <port> Composite`, pass `configure` with the `composite` arm set. The server starts with an empty sum, whose energy is 0. `CompositeParams.terms` is a list of `CompositeTerm`, summed in order:

| field | type | default | meaning |
|----|----|----|----|
| `CompositeTerm.name` | Text | empty | label in the component record and the log; empty becomes `term<i>` |
| `CompositeTerm.enabled` | Bool | true | a disabled term is recorded and never built or evaluated |
| `CompositeTerm.weight` | Float64 | 1.0 | multiplies the term's energy, forces and stress; the sign is allowed |
| `CompositeTerm.pot` | `PotentialSpec` | unset | the child backend |

The `builtin` arm of `PotentialSpec` builds `lj`, `morse`, `zbl`, `d2`, `d2cpmd` and, on a build with dftd4, `d4` with the parameters of its `config` arm (`lj`, `morse`, `zbl`, `d2`, `d2cpmd`, `d4`, or `none` for the defaults) and `composite` (or `sum`) for a nested sum. The `cpmd` arm builds a `CPMDPot` from its `CPMDParams`, which loads `libcpmdc`. Other `PotentialSpec` arms, an unknown builtin name, a builtin config arm that belongs to another backend, an enabled term without a `pot` and a weight that is not finite get `ok=false` with a message that names the term, and leave the previous sum in place. `CppCore/rgpot/rpc/CompositeConfigure.hpp` holds the mapping, which `libcomposite_engine` also uses. `tests/rpc_integ.py` checks that a weight of -1 cancels a term, that a weight scales one, that a disabled term with an unknown name is not built, that an LJ plus D2 sum is the sum of the two and loses the D2 again under a second D2 term at weight -1, and that every other arm is refused.

### D2 arm (`PotentialConfig.d2` / `D2Params`)

With `potserv <port> D2`, pass `configure` with the `d2` arm set; the same struct is the `config` of a `d2` builtin in a composite term. The server starts with the BLYP defaults and rebuilds its `D2Pot` from the arm.

| field | type | default | meaning |
|----|----|----|----|
| `D2Params.s6` | Float64 | 1.2 | global scaling (BLYP) |
| `D2Params.d` | Float64 | 20.0 | steepness of the damping |
| `D2Params.sr` | Float64 | 1.1 | scale on the tabulated R0 |
| `D2Params.cutoff` | Float64 | 150.0 | pair cutoff over all images, Angstrom |
| `D2Params.functional` | Text | empty | a dftd3 `-func` name; when set, its `s6` and `d` replace the two fields |

An unknown functional, a cutoff that is not positive and finite, or an `sr` that is not positive gets `ok=false` and leaves the pot as it was. `tests/rpc_integ.py` switches the functional to PBE and checks that the energy scales by the ratio of the two `s6`.

### CPMD D2 arm (`PotentialConfig.d2cpmd` / `D2CpmdParams`)

With `potserv <port> D2Cpmd`, pass `configure` with the `d2cpmd` arm set; the same struct is the `config` of a `d2cpmd` builtin in a composite term, where a weight of -1 takes CPMD's built-in D2 back out of a `cpmd` term.

| field | type | default | meaning |
|----|----|----|----|
| `D2CpmdParams.s6` | Float64 | 1.2 | CPMD's `S6GRIMME` (BLYP) |
| `D2CpmdParams.alpha` | Float64 | 20.0 | damping exponent |
| `D2CpmdParams.vdweps` | Float64 | 0.01 | pairs with $`\lvert\alpha (r/R_r - 1)\rvert \ge 1/\mathrm{vdweps}`$ drop |
| `D2CpmdParams.functional` | Text | empty | a CPMD functional name; when set, its `set_s6` value replaces `s6` |
| `D2CpmdParams.symmetry` | Int32 | -1 | the `SYMMETRY` code of the run, which picks the branch of CPMD's `pbc3`; -1 reads it from the box, which cannot name 12 |

An unknown functional, a `vdweps` that is not positive or a `symmetry` that is not -1, 1 to 8, 12 or 14 gets `ok=false` and leaves the pot as it was. `tests/rpc_integ.py` checks the PBE switch as for `d2` and that a composite of `d2cpmd` at weight -1 and `d2` is the difference of the two.

### D4 arm (`PotentialConfig.d4` / `D4Params`)

With `potserv <port> D4` on a build with dftd4, pass `configure` with the `d4` arm set; the same struct is the `config` of a `d4` builtin in a composite term. The server starts with the defaults below and rebuilds its `D4Pot` from the arm.

| field | type | default | meaning |
|----|----|----|----|
| `D4Params.functional` | Text | `"pbe"` | dftd4 method key; dftd4 supplies its rational damping parameters (`"blyp"` for BLYP) |
| `D4Params.charge` | Float64 | 0.0 | total charge, elementary charges |
| `D4Params.atm` | Bool | true | the three-body (ATM) term |
| `D4Params.periodic` | Bool | false | pass the box as a 3D lattice and return the stress; off, the box is ignored |

A functional dftd4 has no parameters for gets `ok=false` with dftd4's message and leaves the pot as it was. `tests/rpc_integ.py` switches to periodic BLYP and checks the refusals when `potserv` lists `D4`.

### CPMD arm (`PotentialConfig.cpmd` / `CPMDParams`)

With `potserv <port> CPMD`, pass `configure` with the `cpmd` arm set. `CPMDParams` is method and backend setup only; each `calculate()` call still carries geometry in `ForceInput`.

The rgpot frontend loads `libcpmdc` at run time and forwards serialized `CPMDParams` to that C ABI. Engine lookup tries `CPMDParams.enginePath`, then `CPMDC_LIBRARY`, `RGPOT_CPMDC_ENGINE`, `RGPOT_CPMD_ENGINE`, and the default shared-library names. A non-empty `CPMDParams.cpmdRoot` is exported as `CPMD_ROOT` before the engine loads (not on Windows).

The payload fields are method-level defaults (`functional`, `cutOffRy`, `charge`, `multiplicity`, `task`, `title`, `memoryMb`), frontend hints (`enginePath`, `cpmdRoot`), file placement (`scratchDir`, `permanentDir`), raw `inputBlocks`, and structured `inputSections`. `CPMDInputSection` has typed arms for `system`, `cpmd`, `dft`, `atoms` and `set`, a `generic` arm, a `raw` arm, directive-only arms for the other CPMD sections, and typed arms for `&VDW`, `&PROP`, `&LINRES`, `&PIMD`, `&PATH`, `&TDDFT`, `&RESP`, `&EXTE` and `&VECTORS`. The typed `cpmd` section includes wavefunction and geometry optimization, molecular dynamics, orbital and geometry convergence thresholds, iteration limits, timestep, electron mass, CP/BO/EH/PT/classical MD variants, MD file, Nose/Berendsen/Langevin/annealing/quench thermostat controls, RATTLE/SHAKE, constraints, Trotter factor, restart, print/store, center molecule, DIIS/ODIIS/PCG/diagonalization, free-energy, interface, QMMM, bicanonical, CDFT, properties, and trajectory controls. The typed `dft` section includes functional, LSD, GC cutoff, XC driver, LIBXC, LR kernel, refunct, MTS high/low functionals, HFX, HFX screening, Hubbard, alpha, beta, old/new code selection, correlation, exchange, and Becke88 controls.

Python: `tests/cpmd_params.py` builds `PotentialConfig` with the `cpmd` arm. The helper uses `CPMD_ROOT` for `cpmdRoot` and `CPMDC_LIBRARY`, `RGPOT_CPMDC_ENGINE` or `RGPOT_CPMD_ENGINE` for `enginePath` when explicit values are not supplied. Its `input_sections` argument builds the `generic`, `system`, `cpmd`, `dft`, `atoms`, `set` and `raw` arms without raw Cap'n Proto builder code in clients.

Typed `atoms` sections carry pseudopotential entries and structured `directives` for ATOMS keywords that are not pseudopotential entries. Per `CppCore/rgpot/CPMDPot/README.md`, the engine groups `ForceInput` coordinates into `&ATOMS`, requires entries for every atomic number present in a step, and without an `atoms` section has built-in BLYP defaults for H and O only.

The `Potential` interface has no session open, close or reset method. Restart `potserv` to drop the session: the process owns the `CPMDPot`, and exit destroys it. `configure` with changed `CPMDParams` forces a new session when the loaded engine has the session result ABI. The same serialized params and engine path keep the live session. The `none` arm does not reset it.

The `cpmd` configure result is `ok=false` when no usable `libcpmdc` engine can be loaded or when the engine rejects the params. The integration script exercises RPC `configure()` with the `cpmd` arm:

``` bash
pixi run -e rpctest python tests/rpc_integ.py \
  --server-bin build/CppCore/potserv \
  --cpmd-smoke
```
