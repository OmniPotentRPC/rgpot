# QMCPACK energies with an error bar

## QMCPACK energies with an error bar

`QMCPot` returns the QMCPACK energy of a geometry with its statistical error. A variational or diffusion Monte Carlo energy is a sample mean, so the reply carries three numbers: the energy, one standard error of it, and the effective number of independent samples behind that error. A surrogate model such as a Gaussian process takes the squared standard error as the noise of the observation.

Two limits apply to every call.

- Forces are not returned. Over RPC the reply has `forcesValid = false` and an empty `forces` list. In process every entry of `ForceOut::F` is a NaN.
- The caller owns the mapping from a geometry to its orbital file. rgpot does not run the density functional step that produces the orbitals. The caller prepares one file per geometry and names it with an integer key.

The class is in `CppCore/rgpot/QMCPot/` and reports `PotType::QMC`. It is the frontend of the split qmcpackc engine: it opens `libqmcpackc` at run time and keeps one engine session. The engine renders the input, runs QMCPACK, reads the `scalar.dat` and estimates the error, so rgpot links no QMCPACK library and carries no QMCPACK code, parser or estimator. The energy of a geometry is cumulative. A call for the geometry of the call before it makes the engine sample further and pool the new blocks with the earlier ones, so the error bar shrinks from call to call. QMCPACK is described in Kim et al., J. Phys.: Condens. Matter 30, 195901 (2018), <doi:10.1088/1361-648X/aab9c3>, and in Kent et al., J. Chem. Phys. 152, 174105 (2020), <doi:10.1063/5.0004860>. [The backend reference](../reference/cpp_backends.md) lists the class members, and [PotentialConfig arms](../reference/potential_config.md) lists the wire fields.

### Build

`QMCPot` is built with the RPC stack on every host except Windows. There is no build option, and the build looks for neither QMCPACK nor `libqmcpackc`. The library is opened when a `QMCPot` is configured: from `QMCConfig::engine_path` when it is set, otherwise from `QMCPACKC_LIBRARY`, `RGPOT_QMCPACKC_ENGINE` or the default names of `libqmcpackc`. Build it from the qmcpackc repository, whose default build runs the `qmcpack` executable as a child process and needs no QMCPACK to compile.

``` bash
meson setup bbdir -Dwith_rpc=true -Dwith_tests=true
meson test -C bbdir QMCPotTest StochasticEnergyWire
```

`QMCPotTest` runs the frontend over a stand-in engine. `-Dqmcpackc_main=enabled` adds `QMCPotEngineTest`, which builds `libqmcpackc` from the release archive in `subprojects/qmcpackc.wrap` and runs the frontend over it.

### Write the two templates

The input is yours, in two files. The system template holds the project, the particle sets, the wavefunction and the Hamiltonian, and no `qmc` section. The section template holds one `qmc` element, the sampling section the engine runs once or many times. The engine substitutes tokens in both. The system template must hold `@RGPOT_POSITIONS@`; every other token is optional.

| Token | Template | Replaced by |
|----|----|----|
| `@RGPOT_POSITIONS@` | system | one row of three coordinates per atom, in bohr |
| `@RGPOT_IONIDS@` | system | the element symbols, in the order of the positions |
| `@RGPOT_NATOMS@` | system | the number of atoms |
| `@RGPOT_LATTICE@` | system | the three cell vectors, one per row, in bohr |
| `@RGPOT_ORBITAL_KEY@` | system | the orbital key of the request |
| `@RGPOT_ORBITAL_FILE@` | system | `orbitalFileTemplate` with the key substituted |
| `@RGPOT_METHOD@` | section | `method`, which is `vmc` or `dmc` |
| `@RGPOT_WALKERS@` | section | `walkers` |
| `@RGPOT_TIMESTEP@` | section | `timeStep`, in 1/hartree |
| `@RGPOT_BLOCKS@` | section | `blocksPerSection` |
| `@RGPOT_STEPS@` | section | `stepsPerBlock` |
| `@RGPOT_TARGET_UNCERTAINTY@` | section | `targetEnergyUncertainty` |
| `@RGPOT_SECTION@` | section | the index of the section for the geometry, from 0 |

Positions arrive in Angstrom and are written in bohr, the length unit of QMCPACK, in the order of the request. A token whose value is not set is an error, and so is a token that starts with `@RGPOT_` and is not in the table. A template that uses none of the optional tokens fixes those choices itself.

``` xml
<simulation>
  <project id="h2" series="0"/>
  <particleset name="ion0" size="@RGPOT_NATOMS@">
    <attrib name="ionid" datatype="stringArray">@RGPOT_IONIDS@</attrib>
    <attrib name="position" datatype="posArray" condition="0">
@RGPOT_POSITIONS@
    </attrib>
  </particleset>
  <sposet_collection type="bspline" href="@RGPOT_ORBITAL_FILE@"/>
</simulation>
```

``` xml
<qmc method="@RGPOT_METHOD@" move="pbyp">
  <parameter name="walkers_per_rank">@RGPOT_WALKERS@</parameter>
  <parameter name="blocks">@RGPOT_BLOCKS@</parameter>
  <parameter name="steps">@RGPOT_STEPS@</parameter>
  <parameter name="timestep">@RGPOT_TIMESTEP@</parameter>
</qmc>
```

### Configure the arm

The `qmcpack` arm of `PotentialConfig` carries a `QmcpackParams`. `QMCConfig` holds the same fields in process.

| Field | Default | Meaning |
|----|----|----|
| `command` | empty | Argument vector of the run; empty runs QMCPACK inside the engine |
| `systemTemplatePath` | none | File holding the system template; required |
| `sectionTemplatePath` | none | File holding the section template; required |
| `method` | `dmc` | `vmc` or `dmc`; fills `@RGPOT_METHOD@` |
| `walkers` | 0 | Fills `@RGPOT_WALKERS@`; 0 leaves the count to the section |
| `timeStep` | 0 | Fills `@RGPOT_TIMESTEP@`; 0 leaves it to the section |
| `blocksPerSection` | 0 | Fills `@RGPOT_BLOCKS@`; 0 leaves the count to the section |
| `stepsPerBlock` | 0 | Fills `@RGPOT_STEPS@`; 0 leaves the count to the section |
| `targetEnergyUncertainty` | 0 | Pooled standard error to reach; 0 sets no target |
| `maxBlocks` | 0 | Most pooled blocks of one geometry; required with a target |
| `equilibrationBlocks` | 0 | Leading blocks discarded from a section that starts new walkers; 0 chooses the count from the series |
| `energyUnit` | `hartree` | Unit of `LocalEnergy` in the `scalar.dat` |
| `workDir` | empty | Parent of the run directory; empty uses the temp directory |
| `orbitalFileTemplate` | empty | Path with `@RGPOT_ORBITAL_KEY@` |

`command` is an argument vector, not a shell line, so no quoting applies. In each argument, `@RGPOT_INPUT@` becomes the input file name and `@RGPOT_WORKDIR@` the run directory, which is also the working directory of the process. The first argument is a path, or a bare name looked up on `PATH`. A parallel launch is spelled out in full, for example `mpirun`, `-np`, `32`, `qmcpack`, `@RGPOT_INPUT@`. An empty `command` selects the arm of the engine that runs QMCPACK inside the process and keeps the wavefunction and the walkers in memory between calls; only a build of the engine linked to QMCPACK has it.

Without `targetEnergyUncertainty` each request runs one section. With it, one request runs sections until the pooled standard error is at or below the target or the pool holds `maxBlocks` blocks, so `maxBlocks` is required with a target. A request that finds the target already met runs nothing and returns the pooled result.

``` python
config = schema.PotentialConfig.new_message()
qmc = config.init("qmcpack")
qmc.command = ["mpirun", "-np", "32", "qmcpack", "@RGPOT_INPUT@"]
qmc.systemTemplatePath = "/work/h2/system.xml"
qmc.sectionTemplatePath = "/work/h2/dmc_section.xml"
qmc.method = "dmc"
qmc.walkers = 64
qmc.timeStep = 0.005
qmc.blocksPerSection = 100
qmc.stepsPerBlock = 50
qmc.targetEnergyUncertainty = 2.0e-4
qmc.maxBlocks = 4000
qmc.workDir = "/scratch/h2"
qmc.orbitalFileTemplate = "/work/h2/orbitals/image-@RGPOT_ORBITAL_KEY@.h5"
reply = await potential.configure(config)
assert reply.ok, reply.message
```

`potserv <port> QMCPACK` starts a server with no configuration. A `calculate` before `configure` fails with a message that says so. Each `configure` with the `qmcpack` arm replaces the configuration and starts a new engine session, which drops the pooled blocks; a rejected one leaves the previous configuration in place.

### Name the orbital file

Every request names its orbitals with `ForceInput.hasOrbitalKey` and `ForceInput.orbitalKey`, the fields the CPMD and CP2K backends use for images and beads. `orbitalFileTemplate` turns the key into a path: with the template above, key 7 selects `/work/h2/orbitals/image-7.h5`. The key belongs to one request, and a request with another key is another geometry to the engine: it starts a new pool. A request without a key, sent to a system template that holds `@RGPOT_ORBITAL_FILE@` or `@RGPOT_ORBITAL_KEY@`, fails before anything runs. Neither rgpot nor the engine checks that the file exists or that it belongs to the geometry; QMCPACK reports a missing file, and the wrong orbitals for a geometry give a wrong energy without any error.

### Read the result

| Field | Meaning |
|----|----|
| `PotentialResult.energy` | weighted mean of `LocalEnergy` over the pool, in the caller's unit |
| `PotentialResult.energyUncertainty` | one standard error of `energy`, in the same unit |
| `PotentialResult.energySamples` | effective independent samples behind that error |
| `PotentialResult.forcesValid` | false |
| `PotentialResult.forces` | empty |

`Capabilities.energyStochastic` is true for this backend and its operations list holds `energy` only, so a client can learn both before the first call.

``` python
request = schema.ForceInput.new_message()
request.pos = [0.0, 0.0, 0.0, 0.0, 0.0, 0.74]
request.atmnrs = [1, 1]
request.box = [10.0, 0.0, 0.0, 0.0, 10.0, 0.0, 0.0, 0.0, 10.0]
request.hasOrbitalKey = True
request.orbitalKey = 7
result = (await potential.calculate(request)).result
noise_variance = result.energyUncertainty**2
assert not result.forcesValid
```

The ASE calculator `rgpot.ase.RgpotRpcCalculator` reads the same fields. Against this backend it implements `energy` and `free_energy` only, puts `energy_uncertainty` and `energy_samples` in `results`, and raises `PropertyNotImplementedError` for forces. The Rust client call is `RpcClient::calculate_energy`, which returns an `EnergyEstimate`.

### How the error bar is computed

The engine computes it; its documentation has the full statement. QMCPACK writes one `scalar.dat` per section, with one row per block and a header line that names the columns, and the engine takes `LocalEnergy`, `LocalEnergy_sq` and `BlockWeight` by name.

1.  A section that starts new walkers loses its leading `equilibrationBlocks` rows. When that field is 0 the count is chosen by the marginal standard error rule of White, Simulation 69, 323 (1997), <doi:10.1177/003754979706900601>. A section that continues the walkers of the section before it keeps every row.
2.  The rows every section of the geometry keeps are pooled, in the order the sections ran.
3.  The energy is the mean of `LocalEnergy` weighted by `BlockWeight` over the pool.
4.  The standard error follows Flyvbjerg and Petersen, J. Chem. Phys. 91, 461 (1989), <doi:10.1063/1.457480>. Neighbouring blocks are merged in pairs, again and again, and the standard error of the mean is computed at every level. The engine reports the first level that no later level exceeds by more than that later level's own uncertainty.
5.  The effective sample count is the number of pooled rows times the squared ratio of the standard error at level 0 to the one reported.

The call is an error while fewer than 16 rows are pooled. When the level reported holds fewer than 16 merged blocks the estimate was still growing; the engine then reports the largest standard error of any level and does not count a target as met. Plan a section for at least 64 blocks.

### Failures

A run that fails is an error, never an energy of zero. The message is the engine's and ends with the tail of what QMCPACK wrote. Over RPC it is the error of the `calculate` call. The cases are:

- a `libqmcpackc` that cannot be loaded or lacks a symbol of the profile;
- a command that cannot be started, exits with a non-zero status or is ended by a signal;
- no `scalar.dat` for a section;
- more than one `scalar.dat` for a section, which is a run with several twists or groups;
- a malformed `scalar.dat`;
- a pool that is too short.

After a failed run the engine drops the geometry, so the next call starts a new pool. The engine removes its run directory when the configuration is replaced; a server that is killed leaves its last run directory behind. There is no time limit on the process; the queue or the launcher bounds it.

### Units

QMCPACK reports hartree, the default of `energyUnit`. The frontend asks the engine for eV, the engine converts the mean and the standard error, and `potserv` then converts both to `ForceInput.energyUnit`. The sample count has no unit. In process `ForceOut::variance` is the squared standard error in eV<sup>2</sup>.
