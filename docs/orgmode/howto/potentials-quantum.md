# Quantum and machine-learned potentials

## Quantum and machine-learned potentials

The potentials on this page do not evaluate a formula that rgpot owns. Each one hands the atoms to a tight-binding library, a quantum-chemistry engine or a machine-learned model, and converts the answer to the rgpot units: positions in Angstrom, energy in eV and forces in eV/Angstrom. The "functional form" part of each section therefore says which method runs, what rgpot does around it (unit conversion, wavefunction reuse, neighbour lists), and where the method's own parameters live.

The per-class entries are in [C++ engine-backed potentials](../reference/cpp_backends.md). The C ABIs of the engines that are opened with `dlopen` are in [Quantum engine C ABIs](../reference/quantum_abi.md) and [Engine C ABI](../reference/engine_abi.md). The names that `rgpot-eval`, `pair_style rgpot` and the PLUMED action accept are in [Potential names and options](../reference/potential_names.md). None of the potentials below has such a name, so none is reachable from those three tools.

None of xtb, tblite, libtorch, NWChem, CPMD, CP2K, MOPAC, ORCA, QMCPACK or gpridge is installed on the machine that builds this page. Most examples therefore compile against the rgpot headers but do not run, and each section says what to install to run them. The blocks that do run print the error a missing engine gives. Every program that needs a build feature carries a `requires` marker, so a build without that feature skips it.

Energies are converted with the constants in `CppCore/rgpot/units.hpp`:

| Constant           | Value              | Meaning            |
|--------------------|--------------------|--------------------|
| `BOHR_TO_ANGSTROM` | 0.529177210903     | Angstrom per bohr  |
| `HARTREE_TO_EV`    | 27.211386245988    | eV per Hartree     |
| `KB_HARTREE`       | 3.1668115634556e-6 | Hartree per kelvin |

A force is minus the gradient, so a gradient in Hartree/bohr is multiplied by `NEG_GRAD_TO_FORCE`, which is minus `HARTREE_TO_EV` over `BOHR_TO_ANGSTROM`.

| Enumerator | Class | Needs at run time | Meson option |
|----|----|----|----|
| `XTB` | `XTBPot` | libxtb | `-Dwith_xtb=true` |
| `TBLite` | `TBLitePot` | libtblite | `-Dwith_tblite=true` |
| `Metatomic` | `MetatomicPot` | libtorch, metatomic model | `-Dwith_metatomic=true` |
| `Uma` | `UmaPot` | libtorch, UMA `.pt2` | `-Dwith_uma=true` or `-Dwith_metatomic=true` |
| `NWChem` | `NWChemPot` | `libnwchemc` | `-Dwith_rpc=true` |
| `Skala` | `SkalaPot` | `libnwchemc` with Skala | `-Dwith_skala=true` |
| `CPMD` | `CPMDPot` | `libcpmdc` | `-Dwith_rpc=true` |
| `CP2K` | `CP2KPot` | `libcp2kc_rgpot`, libcp2k | `-Dwith_cp2k=enabled` |
| `MOPAC` | `MOPACPot` | `libmopacc` | none |
| `ORCA` | `ORCAPot` | the `orca` executable | `-Dwith_orca=true` |
| `QMC` | `QMCPot` | `libqmcpackc` and QMCPACK | none |
| `GPR` | `GPRPot` | `libgpridge` | none |

The defaults in `meson_options.txt` are false for `with_xtb`, `with_tblite`, `with_metatomic`, `with_uma`, `with_skala`, `with_orca` and `with_rpc`, and `disabled` for `with_cp2k`. `with_uma` builds `UmaPot` and the UMA plugin against torch alone without the metatensor and metatomic packages, while `with_metatomic` enables both. `with_skala` and `with_cp2k` also need `with_rpc`. `MOPACPot` and `GPRPot` are always built and open `libmopacc` and `libgpridge` at run time.

### `XTB` GFN tight binding through libxtb

#### What it is

`XTBPot` (`CppCore/rgpot/XTBPot/XTBPot.hpp`) runs GFN0-xTB, GFN1-xTB, GFN2-xTB or GFN-FF from the xtb library, which it links at build time. Use it for molecules and clusters when a quantum surface is needed at a cost of milliseconds per atom set. `XTBDlopen` (`CppCore/rgpot/XTBPot/XTBDlopen.hpp`) runs the same method through `libxtb_engine.so`, so a host does not link libxtb. `XTBDlopen` is always built, and the engine library is built by the same `-Dwith_xtb=true` build. There is no Python class, no `rgpot-eval` or `pair_coeff` name, and the `potserv` type names are `XTB` (GFN2-xTB), `GFNFF`, `GFN1xTB` and `GFN0xTB`. `potserv` knows them only in a build with xtb. The class entries are under "xtb" in [C++ engine-backed potentials](../reference/cpp_backends.md), and the engine ABI is in [Engine C ABI](../reference/engine_abi.md).

#### Functional form

xtb returns the total energy of the chosen method at the geometry, and its gradient. The method papers below define that energy, and the parameter files are part of xtb. rgpot adds no term and applies no cutoff, shift or species rule of its own. Every element the method is parametrized for is accepted, by atomic number. These are the steps the source takes in `CppCore/rgpot/XTBPot/XTBPot.cc`:

- Positions and the cell are multiplied by `ANGSTROM_TO_BOHR`. The molecule is built with all three periodicity flags false, so the cell does not enter the energy.
- With an xtb before 6.8.0, GFN1-xTB and GFN2-xTB get the molecule in a fixed rotated frame, and the forces are rotated back. Those versions leave a pair of orbitals with zero overlap out of the gradient, so a bond along x, y or z had a force that was wrong by up to several eV/Angstrom. The energy does not depend on the frame.
- With an xtb before 6.8.0, GFN2-xTB cannot be loaded after GFN0-xTB in the same process. Loading GFN0-xTB there changes dispersion data that GFN2-xTB reads, and the GFN2-xTB energy of a Si13 cluster was 0.25 eV off. `XTBPot` throws `rgpot::Gfn2AfterGfn0` instead and says to use a new process or xtb 6.8. GFN1-xTB, GFN-FF and a GFN2-xTB calculator that was loaded earlier are not affected, and `potserv` runs one method for each process. Those versions also need `XTBPATH` to find the parameter file of GFN0-xTB. Without the file GFN0-xTB cannot be loaded, the error names the file, and GFN2-xTB still works.
- Energy in eV is the Hartree energy times `HARTREE_TO_EV`.
- Forces are the gradient times `NEG_GRAD_TO_FORCE`.
- A call with `ForceInput::compute_stress` set throws `std::invalid_argument`. The molecule is built with every periodicity flag false, and xtb returns a zero virial for it, so the kernel does not publish a stress. The call clears `has_stress` and the tensor first, so a force-only call, a refused request and a later failure all leave both clear.
- The first force builds the molecule and loads the parametrization. A later force with the same atomic numbers only updates the geometry. A change of composition builds the molecule again.
- The previous self-consistent wavefunction is the next guess while no atom moved by more than `warm_move` and the HOMO-LUMO gap is at least `warm_min_gap`. Otherwise the results object is replaced, so the energy does not depend on the call history.
- The first pass has `max_iterations` iterations. With GFN1-xTB and GFN2-xTB, a state with a HOMO-LUMO gap below 1 eV and more than 1.5 e on one atom is doubtful. Clusters without a gap have such solutions 40 to 60 eV below the physical one. A state with more than two extra electrons on one atom is doubtful at any gap. A cluster of nine magnesium atoms has one 640 eV below the physical state, with a gap of 2.7 eV.
- After an unconverged pass or a doubtful state the source tries 2000 K, 3000 K, 5000 K, 7000 K, 10000 K and 1000 K in turn, skipping a rung that is not above `electronic_temperature`. Each rung starts from fresh results and is followed by a pass at the configured temperature. Once a state has more than two extra electrons on an atom, the source also starts from the wavefunction of the same molecule stretched by 10 % and by 20 %, because atoms that sit too close cause such a state. The first rung that converges to a state that is not doubtful ends the ladder. A doubtful state is returned only when at least three starts reach it and none reaches another energy. One with more than two extra electrons on an atom is never returned. Otherwise the call throws `rgpot::SccNotConverged`, and its message gives the charge and the energy of the refused state. The energy returned is that of the configured temperature.

#### Parameters

Every row is a field of `XTBConfig` in `CppCore/rgpot/XTBPot/XTBConfig.hpp`.

| Parameter | Value | Unit | Set in |
|----|----|----|----|
| `method` | `GFN2xTB` | none | `XTBConfig::method` |
| `accuracy` | 1.0 | none | `XTBConfig::accuracy` |
| `electronic_temperature` | 300.0 | K | `XTBConfig::electronic_temperature` |
| `max_iterations` | 250 | none | `XTBConfig::max_iterations` |
| `charge` | 0.0 | e | `XTBConfig::charge` |
| `uhf` | 0 | unpaired electrons | `XTBConfig::uhf` |
| `warm_move` | 1.0 | Angstrom | `XTBConfig::warm_move` |
| `warm_min_gap` | 1.0 | eV | `XTBConfig::warm_min_gap` |

`method` takes `GFNFF`, `GFN0xTB`, `GFN1xTB` or `GFN2xTB`. `XTBDlopenConfig` adds `engine_path`, empty by default. The temperature ladder and the limits of a doubtful state are constants in `CppCore/rgpot/XTBPot/XTBPot.cc`. The GFN parameters have no copy in rgpot.

#### Example

Build with libxtb 6.6 or newer (`xtb` in `pixi.toml` is pinned to `>=6.6.0,<7`) and turn the option on:

``` bash
pixi shell -e xtbbld
meson setup bbdir -Dwith_xtb=true
meson compile -C bbdir
```

The program below evaluates water with GFN2-xTB in a 100 Angstrom cell. It needs libxtb, so it compiles here only in a build with `with_xtb` on.

``` cpp
#include <cstdio>

#include "rgpot/XTBPot/XTBPot.hpp"

int main() {
  rgpot::XTBConfig cfg;
  cfg.method = rgpot::GFNMethod::GFN2xTB;
  rgpot::XTBPot pot(cfg);

  const double pos[9] = {0.0, 0.0,      0.11779,  //
                         0.0, 0.75545,  -0.47116, //
                         0.0, -0.75545, -0.47116};
  const int z[3] = {8, 1, 1};
  const double box[9] = {100.0, 0.0, 0.0, 0.0, 100.0, 0.0, 0.0, 0.0, 100.0};
  double forces[9] = {};
  rgpot::ForceInput in{3, pos, z, box};
  rgpot::ForceOut out{};
  out.F = forces;
  pot.forceImpl(in, &out);
  std::printf("energy %.6f eV, has_stress %d\n", out.energy, out.has_stress);
  std::printf("force on O, z: %.6f eV/Angstrom\n", forces[2]);
  return 0;
}
```

The geometry is the one `TBLitePotTest` uses. No energy is printed here, because this machine has no libxtb. This repository does not pin a GFN2 energy for it either.

The dlopen frontend builds without libxtb. The next program runs here, and shows what a host sees when no `libxtb_engine.so` can be found:

``` cpp
#include <cstdio>
#include <exception>

#include "rgpot/XTBPot/XTBDlopen.hpp"

int main() {
  rgpot::XTBConfig cfg;
  cfg.method = rgpot::GFNMethod::GFN1xTB;
  try {
    rgpot::XTBDlopen pot(cfg);
    std::printf("engine loaded\n");
  } catch (const std::exception &e) {
    std::printf("no engine: %s\n", e.what());
  }
  return 0;
}
```

``` example
no engine: XTBDlopen: libxtb_engine.so not found (set RGPOT_XTB_ENGINE / engine_path / EON_POTENTIALS_PATH); last dlerror: libxtb_engine.so: cannot open shared object file: No such file or directory
```

`XTBDlopen` throws from its constructor, so an object that exists is loaded.

#### Literature

- Goswami and Jónsson, ChemPhysChem 27, e202500730 (2026), <doi:10.1002/cphc.202500730>: the Gaussian-process dimer paper that sets the initial dimer orientation with a GFN2-xTB calculation (xtb with tblite under ASE, not through rgpot).
- Bannwarth, Ehlert and Grimme, J. Chem. Theory Comput. 15, 1652-1671 (2019), <doi:10.1021/acs.jctc.8b01176>: GFN2-xTB, the default method.
- Grimme, Bannwarth and Shushkov, J. Chem. Theory Comput. 13, 1989-2009 (2017), <doi:10.1021/acs.jctc.7b00118>: GFN1-xTB.
- Pracht, Caldeweyher, Ehlert and Grimme, ChemRxiv (2019), <doi:10.26434/chemrxiv.8326202.v1>: GFN0-xTB, a preprint.
- Spicher and Grimme, Angew. Chem. Int. Ed. 59, 15665-15673 (2020), <doi:10.1002/anie.202004239>: GFN-FF.
- Bannwarth and coauthors, WIREs Comput. Mol. Sci. 11, e1493 (2020), <doi:10.1002/wcms.1493>: the xtb program and its methods.

The parameters of each method are the ones shipped with xtb. rgpot holds no copy, so there is no separate table to cite for them.

### `TBLite` GFN tight binding through libtblite

#### What it is

`TBLitePot` (`CppCore/rgpot/TBLitePot/TBLitePot.hpp`) runs GFN1-xTB, GFN2-xTB or IPEA1-xTB from the tblite library, which it links at build time. Use it where xtb is not available or where a tblite-based stack is already in place. The potential has no dlopen frontend, no Python class and no `rgpot-eval` or `pair_coeff` name. The `potserv` type names are `TBLite` and `TBLiteGFN2` (GFN2-xTB), `TBLiteGFN1` and `TBLiteIPEA1`, in a build with tblite. The class entry is under "tblite" in [C++ engine-backed potentials](../reference/cpp_backends.md).

#### Functional form

tblite returns the total energy of the method and its gradient. The method papers define the energy, and tblite holds the parameters. There is no cutoff, shift or species rule in rgpot. The source in `CppCore/rgpot/TBLitePot/TBLitePot.cc` does this:

- Positions and the cell go to tblite in bohr. The structure is periodic along all three vectors of the cell. An all-zero box gives a molecule, and a singular cell throws `std::invalid_argument`.
- The temperature goes to tblite in Hartree, as `electronic_temperature` times `KB_HARTREE`.
- Energy in eV is the Hartree energy times `HARTREE_TO_EV`. Forces are the gradient times `NEG_GRAD_TO_FORCE`.
- GFN1 publishes the Cauchy stress only when `ForceInput::compute_stress` is set and the cell volume is positive. The tensor is a central difference of the energy, with step 5e-4, because the tblite virial disagrees with that derivative. GFN2 and IPEA1 throw `std::invalid_argument` when the call asks for stress. A force-only call leaves `has_stress` at 0.
- The first force builds the structure and the calculator from that call's atoms, including `charge` and `uhf`. Later forces of the same atoms only update the geometry, and their SCF starts from the last one. Other atoms get a structure, a calculator and an SCF of their own.
- A failed SCF replaces the result object, so the next call does not start from the failed wavefunction.

#### Parameters

Every row is a field of `TBLiteConfig`, declared in `CppCore/rgpot/TBLitePot/TBLitePot.hpp`.

| Parameter | Value | Unit | Set in |
|----|----|----|----|
| `method` | `GFN2` | none | `TBLiteConfig::method` |
| `accuracy` | 1.0 | none | `TBLiteConfig::accuracy` |
| `electronic_temperature` | 300.0 | K | `TBLiteConfig::electronic_temperature` |
| `max_iterations` | 250 | none | `TBLiteConfig::max_iterations` |
| `charge` | 0.0 | e | `TBLiteConfig::charge` |
| `uhf` | 0 | unpaired electrons | `TBLiteConfig::uhf` |

`method` takes `GFN1`, `GFN2` or `IPEA1`. The method parameters are the ones shipped with tblite, and rgpot holds no copy.

#### Example

The conda-forge build of tblite 0.6.0 (`gfortran_ha02e54d_0`) stops with a segmentation fault in a GFN2-xTB calculation, also in the `tblite` program. Use another version for GFN2-xTB, such as the 0.8.0 of the `tblitebld` environment.

Build with tblite 0.3 or newer (`tblite` in `pixi.toml` is pinned to `>=0.3.0,<1`):

``` bash
pixi shell -e tblitebld
meson setup bbdir -Dwith_tblite=true
meson compile -C bbdir
```

The program evaluates the same water geometry with GFN1-xTB. It needs libtblite, so it compiles here only in a build with `with_tblite` on.

``` cpp
#include <cstdio>

#include "rgpot/TBLitePot/TBLitePot.hpp"

int main() {
  rgpot::TBLiteConfig cfg;
  cfg.method = rgpot::TBLiteMethod::GFN1;
  rgpot::TBLitePot pot(cfg);

  const double pos[9] = {0.0, 0.0,      0.11779,  //
                         0.0, 0.75545,  -0.47116, //
                         0.0, -0.75545, -0.47116};
  const int z[3] = {8, 1, 1};
  const double box[9] = {100.0, 0.0, 0.0, 0.0, 100.0, 0.0, 0.0, 0.0, 100.0};
  double forces[9] = {};
  rgpot::ForceInput in{3, pos, z, box};
  rgpot::ForceOut out{};
  out.F = forces;
  pot.forceImpl(in, &out);
  std::printf("energy %.6f eV, has_stress %d\n", out.energy, out.has_stress);
  return 0;
}
```

There is no output here, because this machine has no libtblite. `TBLitePotTest` requires the GFN2 energy of this geometry to lie within 1 eV of -137.9 eV; it does not pin a GFN1 energy.

#### Literature

- Goswami and Jónsson, ChemPhysChem 27, e202500730 (2026), <doi:10.1002/cphc.202500730>: the Gaussian-process dimer paper; it computes GFN2-xTB bond orders with the tblite package (under ASE, not through rgpot).
- Bannwarth and coauthors, WIREs Comput. Mol. Sci. 11, e1493 (2020), <doi:10.1002/wcms.1493>: the extended tight-binding methods that tblite implements.
- Grimme, Bannwarth and Shushkov, J. Chem. Theory Comput. 13, 1989-2009 (2017), <doi:10.1021/acs.jctc.7b00118>: GFN1-xTB.
- Bannwarth, Ehlert and Grimme, J. Chem. Theory Comput. 15, 1652-1671 (2019), <doi:10.1021/acs.jctc.8b01176>: GFN2-xTB, the default.
- Asgeirsson, Bauer and Grimme, Chem. Sci. 8, 4879-4895 (2017), <doi:10.1039/c7sc00601b>: the IPEA1-xTB parametrization, introduced for electron ionization mass spectra.

### `Metatomic` machine-learned models through metatomic

#### What it is

`MetatomicPot` (`CppCore/rgpot/MetatomicPot/MetatomicPot.hpp`) loads a metatomic TorchScript model and evaluates it in process with libtorch. Use it for any model exported in the metatomic format, for example a machine-learned interatomic potential. `MetatomicDlopen` (`CppCore/rgpot/MetatomicPot/MetatomicDlopen.hpp`) reaches the same model through `libmetatomic_engine.so`, so a host does not link libtorch. In Python, `rgpot.evaluate_metatomic` and `rgpot.evaluate_metatomic_dlopen` are functions on that engine; there is no Python potential class. The `potserv` type name is `Metatomic:<model_path>[:<device>]`, in a build with metatomic. There is no `rgpot-eval` or `pair_coeff` name. The class entries are under "Metatomic" in [C++ engine-backed potentials](../reference/cpp_backends.md), the Python functions are in [the Python API](../reference/python_api.md), and the engine route is in [Metatomic and the engine ABI](engine-metatomic.md).

#### Functional form

The model defines the surface, and rgpot only differentiates it. The source in `CppCore/rgpot/MetatomicPot/MetatomicPot.cc` does this:

- Positions are in Angstrom, converted to the model dtype, with gradients required. The cell is passed as given, and an axis whose cell vector has length of at most 1e-9 is not periodic. One or two such rows make a slab or a wire, and three make a cluster.
- The neighbour lists the model requests are `nlist::build`, which loads linkcell.
- The model's `energy` output is summed over atoms, or over the batch entry for a per-system output.
- Forces are minus the autograd gradient of that energy with respect to the positions. No stress is written.
- With `n_symmetry_rotations` above 0, the model runs on that many rotated copies of the geometry, rotated about the centroid, and the energy and forces are averaged over them. With `random_rotation` alone there is one rotated copy and no average.
- The variance is the mean-square residual of the force. It sums the squared difference between each copy's force and the returned force over every copy, atom and Cartesian component, and divides by the number of those terms. Its unit is (eV/Angstrom)<sup>2</sup>, and it is not the RMS spread, so take one square root to get a force scale. It is 0 when there is a single pass. With `so3_probe_scatter` the unrotated copy gives the energy and forces, and the residuals of the rotated copies are measured from that force.
- With `uncertainty_threshold` above 0 and a per-atom `energy_uncertainty` output in the model, the variance is instead `energy_uncertainty_mean` squared. Here `energy_uncertainty_mean` is the mean of that output over the atoms of the first pass, in eV. Its unit is eV<sup>2</sup>, and one square root recovers the mean. The threshold only switches the output on; its value is never compared with anything. A model without a per-atom `energy_uncertainty` output turns the switch off and the force residual above is reported.
- Two or more systems evaluated together without rotation in one model call report a variance of 0.
- `charge` and `spin` are attached as system data named `rgpot::charge`, `rgpot::spin_multiplicity` and `rgpot::spin` when the model lists them in `requested_inputs`. `attach_system_extras` attaches all three whatever the model lists.

No cutoff, shift or species rule is applied by rgpot. The cutoffs and the species are those of the model.

#### Parameters

Every row is a field of `MetatomicConfig` in `CppCore/rgpot/MetatomicPot/MetatomicConfig.hpp`.

| Parameter | Value | Unit | Set in |
|----|----|----|----|
| `model_path` | empty | path | `MetatomicConfig::model_path` |
| `device` | empty | none | `MetatomicConfig::device` |
| `length_unit` | `angstrom` | none | `MetatomicConfig::length_unit` |
| `extensions_directory` | empty | path | `MetatomicConfig::extensions_directory` |
| `check_consistency` | false | none | `MetatomicConfig::check_consistency` |
| `uncertainty_threshold` | -1.0 | none | `MetatomicConfig::uncertainty_threshold` |
| `dtype_override` | empty | none | `MetatomicConfig::dtype_override` |
| `random_rotation` | false | none | `MetatomicConfig::random_rotation` |
| `n_symmetry_rotations` | 0 | none | `MetatomicConfig::n_symmetry_rotations` |
| `so3_probe_scatter` | false | none | `MetatomicConfig::so3_probe_scatter` |
| `torch_determinism` | `TorchDeterminismPolicy::Fast` | none | `MetatomicConfig::torch_determinism` |
| `engine_path` | empty | path | `MetatomicConfig::engine_path` |
| `task_name` | empty | none | `MetatomicConfig::task_name` |
| `charge` | 0 | e | `MetatomicConfig::charge` |
| `spin` | 1 | multiplicity | `MetatomicConfig::spin` |
| `attach_system_extras` | false | none | `MetatomicConfig::attach_system_extras` |

The model weights and the species it supports are in the exported model file, not in rgpot. The repository carries one test model, `CppCore/tests/data/lj38/lennard-jones.pt`. `MetatomicPotTest` evaluates it on hydrogen atoms (atomic number 1). `MetatomicDlopen` uses `engine_path` only to find the library. It passes the other fields to the engine except `task_name`, `charge`, `spin` and `attach_system_extras`.

#### Example

The linked class needs libtorch, metatensor-torch and metatomic-torch, which the `metatomicbld` pixi environment provides:

``` bash
pixi shell -e metatomicbld
meson setup bbdir -Dwith_metatomic=true
meson compile -C bbdir
```

The dlopen frontend builds without torch. The next program configures it for the test model, and runs here. Without an engine library it prints the error a missing engine gives:

``` cpp
#include <cstdio>
#include <exception>

#include "rgpot/MetatomicPot/MetatomicDlopen.hpp"

int main() {
  rgpot::MetatomicConfig cfg;
  cfg.model_path = "CppCore/tests/data/lj38/lennard-jones.pt";
  cfg.device = "cpu";
  try {
    rgpot::MetatomicDlopen pot(cfg);
    std::printf("engine loaded\n");
  } catch (const std::exception &e) {
    std::printf("no engine: %s\n", e.what());
  }
  return 0;
}
```

``` example
no engine: MetatomicDlopen: libmetatomic_engine.so not found (set RGPOT_METATOMIC_ENGINE / engine_path / EON_POTENTIALS_PATH); last dlerror: libmetatomic_engine.so: cannot open shared object file: No such file or directory
```

With `libmetatomic_engine.so` on the search path, the same configuration loads the engine, and `forceImpl` evaluates a hydrogen dimer on the test model:

``` cpp
#include <cstdio>

#include "rgpot/MetatomicPot/MetatomicDlopen.hpp"

int main() {
  rgpot::MetatomicConfig cfg;
  cfg.model_path = "CppCore/tests/data/lj38/lennard-jones.pt";
  cfg.device = "cpu";
  rgpot::MetatomicDlopen pot(cfg);

  const double pos[6] = {50.0, 50.0, 50.0, 51.5, 50.0, 50.0};
  const int z[2] = {1, 1};
  const double box[9] = {100.0, 0.0, 0.0, 0.0, 100.0, 0.0, 0.0, 0.0, 100.0};
  double forces[6] = {};
  rgpot::ForceInput in{2, pos, z, box};
  rgpot::ForceOut out{};
  out.F = forces;
  pot.forceImpl(in, &out);
  std::printf("energy %.6f eV\n", out.energy);
  return 0;
}
```

That program only compiles here, because the engine library and torch are absent. Linking `MetatomicPot` instead of `MetatomicDlopen` needs `-Dwith_metatomic=true` and the torch headers.

#### Literature

- Goswami, Gunde and Jónsson, Front. Chem. 14, 1807063 (2026), <doi:10.3389/fchem.2026.1807063>: enhanced climbing image NEB, whose calculations use the metatomic interface of eOn to the PET-MAD-S v1.5.0 potential.
- Goswami, ACS Phys. Chem. Au 6, 633-664 (2026), <doi:10.1021/acsphyschemau.6c00038>: the tutorial review; its molecular examples use the PET-MAD potential, and one benchmark row is labelled as a metatomic run.
- Bigi and coauthors (Goswami is among them), J. Chem. Phys. 164, 064113 (2026), <doi:10.1063/5.0304911>: the metatensor and metatomic libraries that define the model format.

A metatomic model carries its own training data and parameters. rgpot has no parameter set for it, so there is no table or paper to cite for one.

### `Uma` UMA models through AOTInductor packages

#### What it is

`UmaPot` (`CppCore/rgpot/UmaPot/UmaPot.hpp`) evaluates a UMA (Universal Model for Atoms) checkpoint that `scripts/export_uma_aoti.py` has exported to an AOTInductor package (`.pt2`). Use it when a UMA surface is needed for a molecule or a periodic cell, for example along a NEB band, since the class evaluates a band in one call. rgpot builds the neighbour list with its own pair search and passes it to the compiled graph, which does not call fairchem. There is no Python class, no `rgpot-eval` or `pair_coeff` name, and no dlopen frontend in `librgpot`. The `potserv` type names are `Uma:<model_path>` and `Uma:<model_path>:<task>`, where `<task>` is one of `omol`, `omat`, `oc20`, `oc22`, `oc25`, `odac` and `omc`, in a build with metatomic. The class entry is under "UMA" in [C++ engine-backed potentials](../reference/cpp_backends.md), and the export is in [Export a UMA model with dynamic shapes](uma-export.md).

#### Functional form

The package defines the surface. It returns the energy and the forces, and rgpot copies both unchanged: the package must return eV and eV/Angstrom, which the exporter's packages do. No stress is written. What rgpot does in `CppCore/rgpot/UmaPot/UmaPot.cc` is the graph input:

- The neighbour list is a full pair list with periodic images along all three cell vectors and a strict cutoff. Zero-distance pairs are dropped. Each atom keeps its `max_neighbors` nearest neighbours. Edges are sorted by center, distance, neighbour and cell shift, so a run is reproducible.
- The cutoff is `cutoff` unless the package carries its own, which wins. A cutoff that is not positive and finite becomes 6.0 Angstrom.
- Charge and spin go to the graph as per-call integer tensors. The spin is the multiplicity.
- A package is exported for one task, charge and spin, and for a composition or a range of compositions. A force call compares the config and the input with the package metadata and throws `rgpot::UmaContractError` or `rgpot::UmaShapeError` on a mismatch.

#### Parameters

Every row is a field of `UmaConfig` in `CppCore/rgpot/UmaPot/UmaConfig.hpp`.

| Parameter       | Value  | Unit         | Set in                     |
|-----------------|--------|--------------|----------------------------|
| `model_path`    | empty  | path         | `UmaConfig::model_path`    |
| `task_name`     | `omol` | none         | `UmaConfig::task_name`     |
| `device`        | `cpu`  | none         | `UmaConfig::device`        |
| `charge`        | 0      | e            | `UmaConfig::charge`        |
| `spin`          | 1      | multiplicity | `UmaConfig::spin`          |
| `cutoff`        | 6.0    | Angstrom     | `UmaConfig::cutoff`        |
| `max_neighbors` | 300    | none         | `UmaConfig::max_neighbors` |
| `cache_dir`     | empty  | path         | `UmaConfig::cache_dir`     |

The weights are in the checkpoint, and the package records which checkpoint it came from (`UmaPot::checkpointProvenance`). rgpot holds no copy of them. An empty `cache_dir` means `$RGPOT_CACHE_DIR`, then `$XDG_CACHE_HOME/rgpot`, then `.rgpot-cache` in the working directory.

#### Example

Building `UmaPot` needs libtorch, via `-Dwith_uma=true` (torch alone) or `-Dwith_metatomic=true` (with the metatensor and metatomic packages). A package that imports vesin brings that wheel itself. Exporting a package needs the `umaexport` environment and a UMA checkpoint, as in [Export a UMA model with dynamic shapes](uma-export.md).

``` bash
pixi shell -e metatomicbld
meson setup bbdir -Dwith_metatomic=true
meson compile -C bbdir
```

The program evaluates a hydrogen cyanide molecule with a package exported for the `omol` task, charge 0 and spin multiplicity 1. The package must have been exported for this composition. It needs libtorch to build the class, so it compiles here only in a build with `with_uma` or `with_metatomic` on.

``` cpp
#include <cstdio>

#include "rgpot/UmaPot/UmaPot.hpp"

int main() {
  rgpot::UmaConfig cfg;
  cfg.model_path = "uma-omol.pt2";
  cfg.task_name = "omol";
  cfg.charge = 0;
  cfg.spin = 1;
  rgpot::UmaPot pot(cfg);

  const double pos[9] = {0.0, 0.0, 0.0,  //
                         0.0, 0.0, 1.07, //
                         0.0, 0.0, -1.16};
  const int z[3] = {6, 1, 7};
  const double box[9] = {20.0, 0.0, 0.0, 0.0, 20.0, 0.0, 0.0, 0.0, 20.0};
  double forces[9] = {};
  rgpot::ForceInput in{3, pos, z, box};
  rgpot::ForceOut out{};
  out.F = forces;
  pot.forceImpl(in, &out);
  std::printf("energy %.6f eV\n", out.energy);
  return 0;
}
```

There is no output here, because there is no package and no libtorch. `UmaPotTest` pins the ASE `FAIRChemCalculator` energy of its own HCN geometry (uma-s-1p1, task `omol`); that geometry is not the one above, and the figure is listed in [C++ engine-backed potentials](../reference/cpp_backends.md).

#### Literature

- Wood and coauthors, Advances in Neural Information Processing Systems 38, 143528-143564 (2025), <doi:10.52202/085713-4310>: the UMA model family, which defines the architecture and the training data of the checkpoints.

No Goswami paper listed for this page uses UMA through rgpot, so none is cited. The weights are the checkpoint's, so rgpot has no parameter set to cite.

### `NWChem` quantum chemistry through libnwchemc

#### What it is

`NWChemPot` (`CppCore/rgpot/NWChemPot/NWChemPot.hpp`) evaluates Hartree-Fock or density functional theory with NWChem. Use it for molecules at a first-principles level. The class opens `libnwchemc`, the split engine of the nwchemc project, with `dlopen`. rgpot builds no NWChem engine of its own. The options travel as the `NWChemParams` message. There is no Python class and no `rgpot-eval` or `pair_coeff` name. The `potserv` type name is `NWChem[:basis[:theory[:xc]]]`. The class entries are under "NWChem" in [C++ engine-backed potentials](../reference/cpp_backends.md), and the ABI is in [Quantum engine C ABIs](../reference/quantum_abi.md).

#### Functional form

The surface is the NWChem total energy for the theory, basis and charge in `NWChemParams`. `theory` `scf` with `scfType` `rhf` or `uhf` is Hartree-Fock, and `theory` `dft` takes the exchange-correlation functional from an `xc` line in `inputBlocks`. `libnwchemc` up to 1.4.0 drops a functional named in `scfType` or in a typed `dft` stanza, except `pbe0`, and NWChem then uses the local density without a message. rgpot applies no cutoff, shift or species rule. The source in `CppCore/rgpot/NWChemPot/NWChemPot.cc` does this:

- Positions go to the engine in Angstrom, and the energy comes back in Hartree. The gradient comes back in Hartree/bohr.
- Energy in eV is the Hartree energy times `HARTREE_TO_EV`. Forces are the gradient times `NEG_GRAD_TO_FORCE`.
- The cell is not sent, and the class reports `periodic = false`. No stress is written.
- The Hessian is NWChem's analytic one, which comes back in Hartree/bohr<sup>2</sup> and is converted to eV/Angstrom<sup>2</sup>. See "Second derivatives" below.
- `potserv` turns `NWChem:<basis>:<theory>:<xc>` into those fields. When `<xc>` is given it adds one raw input block: a `dft` block with `xc <xc>` and `iterations 60`, with each comma of `<xc>` replaced by a space.

#### Parameters

The rows are the fields of `NWChemParams` in `CppCore/rgpot/rpc/Potentials.capnp`, with the schema defaults. `NWChemPot` sends them unchanged unless the caller sets them.

| Parameter      | Value      | Unit | Set in                      |
|----------------|------------|------|-----------------------------|
| `basis`        | `sto-3g`   | none | `NWChemParams.basis`        |
| `theory`       | `scf`      | none | `NWChemParams.theory`       |
| `scfType`      | `rhf`      | none | `NWChemParams.scfType`      |
| `charge`       | 0          | e    | `NWChemParams.charge`       |
| `multiplicity` | 1          | 2S+1 | `NWChemParams.multiplicity` |
| `enginePath`   | empty      | path | `NWChemParams.enginePath`   |
| `nwchemRoot`   | empty      | path | `NWChemParams.nwchemRoot`   |
| `task`         | `gradient` | none | `NWChemParams.task`         |
| `title`        | empty      | none | `NWChemParams.title`        |
| `memoryMb`     | 0          | MB   | `NWChemParams.memoryMb`     |
| `scratchDir`   | empty      | path | `NWChemParams.scratchDir`   |
| `permanentDir` | empty      | path | `NWChemParams.permanentDir` |
| `inputBlocks`  | empty list | text | `NWChemParams.inputBlocks`  |
| `inputStanzas` | empty list | none | `NWChemParams.inputStanzas` |

Basis sets and functionals are NWChem's own libraries. rgpot holds no copy of them.

#### Second derivatives

With `theory` `scf` or `dft` the class advertises an analytic Hessian and an analytic Hessian-vector product. The library has to export `nwchemc_analytic_hessian`; with an older `libnwchemc` the class advertises neither, and a request for one names the missing function.

NWChem computes whole Hessians only. The class keeps the Hessian of the last geometry, so any number of products at one geometry costs one Hessian calculation. A caller that needs a single product at each of many geometries does better with differences of forces, because one analytic Hessian costs as much as many force calls on a large molecule. Such a caller asks for `RGPOT_HVP_FORWARD` or `RGPOT_HVP_CENTRAL`, because `RGPOT_HVP_AUTO` takes the analytic product.

A method that has no analytic Hessian in NWChem fails with the reason and is never replaced by finite differences. The theory decides what `caps()` reports, and `libnwchemc` checks the rest of the input when the Hessian is asked for. It refuses restricted open shells, meta-GGA and range-separated functionals, a list of functionals without second derivatives, fractional occupations, COSMO and point charges, among others.

`potserv` serves both through `calculateHessian` and `calculateHvp`, and the generic engine table through `rgpot_engine_hessian` and `rgpot_engine_hvp`.

#### Example

Build rgpot with the schema support that the frontend needs, and build `libnwchemc` from the nwchemc project against an NWChem source tree (`NWCHEM_TOP`). The conda-forge `nwchem` packages ship the driver and not the embed SDK, so they do not provide `libnwchemc`.

``` bash
pixi shell -e rpctest
meson setup bbdir -Dwith_rpc=true
meson compile -C bbdir
export NWCHEMC_LIBRARY=/path/to/libnwchemc.so
```

The program asks for B3LYP in the 6-31G\* basis on water. It needs the generated schema header, so it compiles here only in a build with RPC on.

``` cpp
#include <cstdio>

#include <capnp/message.h>

#include "rgpot/NWChemPot/NWChemPot.hpp"

int main() {
  capnp::MallocMessageBuilder msg;
  auto params = msg.initRoot<NWChemParams>();
  params.setTheory("dft");
  params.setBasis("6-31g*");
  params.initInputBlocks(1).set(0, "dft\n  xc b3lyp\nend");
  rgpot::NWChemPot pot(params.asReader());

  const double pos[9] = {0.0, 0.0,      0.11779,  //
                         0.0, 0.75545,  -0.47116, //
                         0.0, -0.75545, -0.47116};
  const int z[3] = {8, 1, 1};
  const double box[9] = {};
  double forces[9] = {};
  rgpot::ForceInput in{3, pos, z, box};
  rgpot::ForceOut out{};
  out.F = forces;
  pot.forceImpl(in, &out);
  std::printf("energy %.6f eV\n", out.energy);
  return 0;
}
```

With NWChem 7.3.1 it prints `energy -2079.187756 eV`. `NWChemPotTest` requires a water B3LYP/6-31G\* energy below -2070.0 eV.

Without the engine, the default constructor still works, and the first force reports why it cannot run:

``` cpp
#include <cstdio>
#include <exception>

#include "rgpot/NWChemPot/NWChemPot.hpp"

int main() {
  rgpot::NWChemPot pot;
  std::printf("available: %d\n", pot.available() ? 1 : 0);

  const double pos[9] = {0.0, 0.0,      0.11779,  //
                         0.0, 0.75545,  -0.47116, //
                         0.0, -0.75545, -0.47116};
  const int z[3] = {8, 1, 1};
  const double box[9] = {};
  double forces[9] = {};
  rgpot::ForceInput in{3, pos, z, box};
  rgpot::ForceOut out{};
  out.F = forces;
  try {
    pot.forceImpl(in, &out);
  } catch (const std::exception &e) {
    std::printf("force failed: %s\n", e.what());
  }
  return 0;
}
```

``` example
available: 0
force failed: NWChem engine (libnwchemc) not loaded: libnwchemc not loaded: dlopen failed: nwchemc.dll: nwchemc.dll: cannot open shared object file: No such file or directory
```

#### Literature

- Goswami, Masterov, Kamath, Peña-Torres and Jónsson, J. Chem. Theory Comput. 21, 7935-7943 (2025), <doi:10.1021/acs.jctc.5c00866>: Gaussian-process accelerated saddle searches on molecular reactions; the surfaces are Hartree-Fock energies and forces with a 3-21G basis from NWChem, driven through eOn and ASE.
- Goswami and Jónsson, ChemPhysChem 27, e202500730 (2026), <doi:10.1002/cphc.202500730>: adaptive pruning for the same searches; its molecular surfaces are NWChem Hartree-Fock calculations with a 3-21G basis.
- Goswami, AIP Adv. 15, 085210 (2025), <doi:10.1063/5.0283639>: Bayesian hierarchical models for saddle search performance; the saddle searches use eOn with NWChem at the Hartree-Fock level and a 3-21G basis.
- Valiev and coauthors, Comput. Phys. Commun. 181, 1477-1489 (2010), <doi:10.1016/j.cpc.2010.04.018>: the NWChem program.
- Aprà and coauthors, J. Chem. Phys. 152, 184102 (2020), <doi:10.1063/5.0004997>: NWChem, past, present and future.

Those three papers do not use `NWChemPot`. The same level of theory is `theory` `scf` with `scfType` `rhf` for singlets and `uhf` for doublets, and `basis` `3-21g`. The basis sets and functionals are NWChem's, so rgpot has no parameter set to cite for them.

### `Skala` the Skala functional on NWChem

#### What it is

`SkalaPot` (`CppCore/rgpot/SkalaPot/SkalaPot.hpp`) is Kohn-Sham DFT in NWChem with the Skala exchange-correlation functional, a neural-network functional. Use it when a deep-learned XC functional is wanted on molecules. It is not a separate surface: `SkalaPot` builds an `NWChemParams` message with `theory` `dft` and the Skala keyword, and evaluates it through `NWChemPot` and `libnwchemc`. The `potserv` type names are `Skala` and `Skala:<basis>`, in a build with `with_skala`. There is no Python class and no `rgpot-eval` or `pair_coeff` name. The class entries are under "Skala" in [C++ engine-backed potentials](../reference/cpp_backends.md).

#### Functional form

The energy is the NWChem Kohn-Sham energy with Skala as the exchange-correlation term. The functional itself is defined in the paper below, and the engine evaluates it. rgpot only writes the keyword. The source in `CppCore/rgpot/SkalaPot/SkalaPot.cc` does this:

- It sets `theory` to `dft`, `task` to `gradient`, and the basis, charge and multiplicity from the config.
- It adds one typed `dft` stanza whose `xc` is the config's `xc` keyword.
- Units, signs and the missing cell and stress are those of `NWChemPot`.
- The constructor throws `std::runtime_error` when `basis` or `xc` is empty or `multiplicity` is below 1. A `setParams` failure of the inner `NWChemPot` is ignored.
- The generic engine route for Skala reads only the basis, charge, multiplicity, engine path and NWChem root, and keeps the default `xc`. It refuses a message that sets `memoryMb`, `scratchDir`, `permanentDir`, `inputBlocks` or `inputStanzas`, a `theory` other than `dft`, or a `scfType` other than `rhf`, `uhf` and `rohf`. `scf`, the default of `theory`, passes and runs Skala's DFT as well.

The engine has to be an NWChem build that accepts the `skala-1.1` keyword. rgpot does not check that.

#### Parameters

Every row is a field of `SkalaConfig` in `CppCore/rgpot/SkalaPot/SkalaConfig.hpp`.

| Parameter      | Value       | Unit | Set in                      |
|----------------|-------------|------|-----------------------------|
| `xc`           | `skala-1.1` | none | `SkalaConfig::xc`           |
| `basis`        | `def2-tzvp` | none | `SkalaConfig::basis`        |
| `charge`       | 0           | e    | `SkalaConfig::charge`       |
| `multiplicity` | 1           | 2S+1 | `SkalaConfig::multiplicity` |
| `engine_path`  | empty       | path | `SkalaConfig::engine_path`  |
| `nwchem_root`  | empty       | path | `SkalaConfig::nwchem_root`  |

The weights of the functional belong to the Skala release that the engine uses. rgpot holds no copy.

#### Example

`SkalaPot` is built only with `-Dwith_skala=true`, which needs `-Dwith_rpc=true`, and it needs the same `libnwchemc` as `NWChem`.

``` bash
pixi shell -e rpctest
meson setup bbdir -Dwith_rpc=true -Dwith_skala=true
meson compile -C bbdir
export NWCHEMC_LIBRARY=/path/to/libnwchemc.so
```

The program evaluates water with the default functional and basis. It compiles here only in a build with `with_skala` on.

``` cpp
#include <cstdio>

#include "rgpot/SkalaPot/SkalaPot.hpp"

int main() {
  rgpot::SkalaConfig cfg;
  cfg.xc = "skala-1.1";
  cfg.basis = "def2-tzvp";
  cfg.charge = 0;
  cfg.multiplicity = 1;
  rgpot::SkalaPot pot(cfg);

  const double pos[9] = {0.0, 0.0,      0.11779,  //
                         0.0, 0.75545,  -0.47116, //
                         0.0, -0.75545, -0.47116};
  const int z[3] = {8, 1, 1};
  const double box[9] = {};
  double forces[9] = {};
  rgpot::ForceInput in{3, pos, z, box};
  rgpot::ForceOut out{};
  out.F = forces;
  pot.forceImpl(in, &out);
  std::printf("energy %.6f eV\n", out.energy);
  return 0;
}
```

There is no output here, because there is no engine. `SkalaPotTest` checks that the keyword is written and that the energy is finite when an engine is present; this repository pins no Skala energy.

#### Literature

- Luise and coauthors, arXiv:2506.14665 (2025), "Accurate and scalable exchange-correlation with deep learning": the Skala functional. This is an arXiv preprint, and it has no DOI in Crossref. Its abstract reports an error of 2.8 kcal/mol on GMTKN55.
- Weigend and Ahlrichs, Phys. Chem. Chem. Phys. 7, 3297 (2005), <doi:10.1039/b508541a>: the def2 basis sets, of which `def2-tzvp` is the default here.
- Valiev and coauthors, Comput. Phys. Commun. 181, 1477-1489 (2010), <doi:10.1016/j.cpc.2010.04.018>: the NWChem program that runs the Kohn-Sham calculation.

No Goswami paper listed for this page uses Skala, so none is cited.

### `CPMD` plane-wave density functional theory through libcpmdc

#### What it is

`CPMDPot` (`CppCore/rgpot/CPMDPot/CPMDPot.hpp`) evaluates plane-wave DFT with CPMD. Use it for periodic or isolated systems where plane waves and norm-conserving pseudopotentials are wanted. The class opens `libcpmdc`, the split engine of the cpmdc project, with `dlopen`, and sends the `CPMDParams` message. It does not write CPMD decks itself. There is no Python class and no `rgpot-eval` or `pair_coeff` name. The `potserv` type name is `CPMD`. The class entries are under "CPMD" in [C++ engine-backed potentials](../reference/cpp_backends.md), and the ABI is in [Quantum engine C ABIs](../reference/quantum_abi.md). The walk-through with a stand-in engine is in [Evaluate a water geometry with CPMD](../tutorials/cpmd.md).

The `Potential` interface has no session open, close or reset method. Restart `potserv` to drop the engine session with the process. `configure` with changed `CPMDParams` forces a new session when the engine has the session result ABI. The same serialized params and the same engine path keep the live session. The `none` arm does not reset it.

#### Functional form

The energy is the CPMD Kohn-Sham total energy for the functional, plane-wave cutoff and pseudopotentials in `CPMDParams`. The default functional is BLYP, which is Becke exchange with Lee-Yang-Parr correlation. rgpot applies no cutoff, shift or species rule of its own. In `CppCore/rgpot/CPMDPot/CPMDPot.cc`:

- Positions go to the engine in Angstrom and the energy comes back in Hartree, so the energy in eV is that times `HARTREE_TO_EV`. The gradient in Hartree/bohr is converted with `NEG_GRAD_TO_FORCE`.
- The box of the call is the cell CPMD uses when it is not all zero. An all-zero box keeps the cell of the deck. The README in `CppCore/rgpot/CPMDPot/README.md` gives the details.
- A session keeps the converged wavefunction while the atom count and the element counts stay the same. The engine fixes both on the first evaluation and refuses a later change. A call whose counts differ destroys that session and creates a new one with the same parameters before the force, so the next SCF is cold. Positions, the order of the atoms, and the cell keep the session.
- The stress is copied when the engine reports one, and then `has_stress` is 1. An engine tensor in Hartree/bohr<sup>3</sup> is multiplied by `HARTREE_PER_BOHR3_TO_EV_PER_ANGSTROM3`.
- Every rank of a calculator group enters a force call together. A failure is printed on every rank, and then `MPI_Abort` runs on the world.
- The typed `atoms` section carries the pseudopotentials by element symbol. Without it the engine's built-in BLYP defaults cover hydrogen and oxygen only.

#### Parameters

The rows are the fields of `CPMDParams` in `CppCore/rgpot/rpc/Potentials.capnp`, with the schema defaults.

| Parameter       | Value      | Unit | Set in                     |
|-----------------|------------|------|----------------------------|
| `functional`    | `BLYP`     | none | `CPMDParams.functional`    |
| `cutOffRy`      | 70.0       | Ry   | `CPMDParams.cutOffRy`      |
| `charge`        | 0          | e    | `CPMDParams.charge`        |
| `multiplicity`  | 1          | 2S+1 | `CPMDParams.multiplicity`  |
| `task`          | `gradient` | none | `CPMDParams.task`          |
| `title`         | empty      | none | `CPMDParams.title`         |
| `memoryMb`      | 0          | MB   | `CPMDParams.memoryMb`      |
| `scratchDir`    | empty      | path | `CPMDParams.scratchDir`    |
| `permanentDir`  | empty      | path | `CPMDParams.permanentDir`  |
| `cpmdRoot`      | empty      | path | `CPMDParams.cpmdRoot`      |
| `enginePath`    | empty      | path | `CPMDParams.enginePath`    |
| `inputBlocks`   | empty list | text | `CPMDParams.inputBlocks`   |
| `inputSections` | empty list | none | `CPMDParams.inputSections` |

Pseudopotential files and their parameters are CPMD's own, and rgpot holds no copy.

#### Example

Build `libcpmdc` from the cpmdc project (documented at cpmdc.rgoswami.me) against a CPMD tree, then point rgpot at it:

``` bash
pixi shell -e rpctest
meson setup bbdir -Dwith_rpc=true
meson compile -C bbdir
export CPMDC_LIBRARY=/path/to/libcpmdc.so
```

The program evaluates water in a 20 Angstrom cube with BLYP and a 70 Ry cutoff. It compiles here only in a build with RPC on. Do not run it without an engine: a failed force ends in `MPI_Abort` on an MPI build.

``` cpp
#include <cstdio>

#include <capnp/message.h>

#include "rgpot/CPMDPot/CPMDPot.hpp"

int main() {
  capnp::MallocMessageBuilder msg;
  auto params = msg.initRoot<CPMDParams>();
  params.setFunctional("BLYP");
  params.setCutOffRy(70.0);
  rgpot::CPMDPot pot(params.asReader());

  const double pos[9] = {0.0, 0.0,      0.11779,  //
                         0.0, 0.75545,  -0.47116, //
                         0.0, -0.75545, -0.47116};
  const int z[3] = {8, 1, 1};
  const double box[9] = {20.0, 0.0, 0.0, 0.0, 20.0, 0.0, 0.0, 0.0, 20.0};
  double forces[9] = {};
  rgpot::ForceInput in{3, pos, z, box};
  rgpot::ForceOut out{};
  out.F = forces;
  pot.forceImpl(in, &out);
  std::printf("energy %.6f eV, has_stress %d\n", out.energy, out.has_stress);
  return 0;
}
```

There is no output here, because this machine has no `libcpmdc` and no CPMD.

#### Literature

- Car and Parrinello, Phys. Rev. Lett. 55, 2471-2474 (1985), <doi:10.1103/PhysRevLett.55.2471>: the unified density-functional and molecular dynamics scheme that CPMD implements.
- Becke, Phys. Rev. A 38, 3098-3100 (1988), <doi:10.1103/PhysRevA.38.3098>: the exchange part of BLYP, the default functional.
- Lee, Yang and Parr, Phys. Rev. B 37, 785-789 (1988), <doi:10.1103/PhysRevB.37.785>: the correlation part of BLYP.

No Goswami paper listed for this page uses CPMD, so none is cited. The pseudopotentials are the ones the user supplies in the `atoms` section, so rgpot has no pseudopotential set to cite.

### `CP2K` Quickstep through the libcp2k shim

#### What it is

`CP2KPot` (`CppCore/rgpot/CP2KPot/CP2KPot.hpp`) evaluates Gaussian and plane wave (GPW) DFT with CP2K Quickstep. Use it for periodic cells and larger systems than the Gaussian-basis engines reach. It renders a CP2K input deck from `CP2KParams` and the first geometry, then loads `libcp2kc_rgpot`, a thin shim over libcp2k, with `dlopen`. There is no Python class and no `rgpot-eval` or `pair_coeff` name. The `potserv` type name is `CP2K`, in a build with `with_cp2k`. The class entries are under "CP2K" in [C++ engine-backed potentials](../reference/cpp_backends.md). The walk-through is in [Evaluate diamond silicon with CP2K](../tutorials/cp2k.md).

#### Functional form

The energy is the Quickstep total energy of the deck. With an empty `inputTemplate`, `CppCore/rgpot/CP2KPot/CP2KDeck.cc` writes a GPW deck from the typed fields:

- `&MGRID` with `CUTOFF` and `REL_CUTOFF`.
- `CHARGE`, `MULTIPLICITY`, and `UKS` when `uks` is set.
- `&SCF` with `SCF_GUESS ATOMIC`, `EPS_SCF`, `MAX_SCF` and `IGNORE_CONVERGENCE_FAILURE`, an `&OT` block with the DIIS minimizer and the `FULL_SINGLE_INVERSE` preconditioner when `ot` is set, and an `&OUTER_SCF` block when `outerMaxScf` is above 0.
- `&XC_FUNCTIONAL` named by `functional`.
- One `&KIND` for each element, with `basisSet` and `pseudopotential`.
- A `&CELL` with the `PERIODIC` setting from `periodic`.

A non-empty `inputTemplate` is used as written, apart from the `@RGPOT_COORD@` and `@RGPOT_CELL@` tokens, which `setParams` requires. rgpot applies no cutoff or species rule outside the deck. In `CppCore/rgpot/CP2KPot/CP2KPot.cc`:

- Positions and the cell go to the shim in bohr. The energy in eV is the Hartree energy times `HARTREE_TO_EV`.
- libcp2k returns forces and not gradients, so the force is the shim's value in Hartree/bohr times `HARTREE_TO_EV` over `BOHR_TO_ANGSTROM` with no sign change.
- No stress is written.
- An unconverged SCF throws `rgpot::CP2KScfError` on every rank without aborting; another failure ends in `MPI_Abort`.
- The session is created at the first force, and again only when the atomic numbers or the parameters change.

#### Parameters

The rows are the fields of `CP2KParams` in `CppCore/rgpot/rpc/Potentials.capnp`, with the schema defaults.

| Parameter | Value | Unit | Set in |
|----|----|----|----|
| `inputTemplate` | empty | text | `CP2KParams.inputTemplate` |
| `functional` | `PBE` | none | `CP2KParams.functional` |
| `basisSet` | `DZVP-MOLOPT-SR-GTH` | none | `CP2KParams.basisSet` |
| `pseudopotential` | `GTH-PBE` | none | `CP2KParams.pseudopotential` |
| `basisSetFile` | `BASIS_MOLOPT` | none | `CP2KParams.basisSetFile` |
| `potentialFile` | `GTH_POTENTIALS` | none | `CP2KParams.potentialFile` |
| `cutoffRy` | 650.0 | Ry | `CP2KParams.cutoffRy` |
| `relCutoffRy` | 70.0 | Ry | `CP2KParams.relCutoffRy` |
| `charge` | 0 | e | `CP2KParams.charge` |
| `multiplicity` | 1 | 2S+1 | `CP2KParams.multiplicity` |
| `uks` | false | none | `CP2KParams.uks` |
| `periodic` | `XYZ` | none | `CP2KParams.periodic` |
| `epsScf` | 1.0e-6 | none | `CP2KParams.epsScf` |
| `maxScf` | 50 | none | `CP2KParams.maxScf` |
| `outerMaxScf` | 0 | none | `CP2KParams.outerMaxScf` |
| `ot` | true | none | `CP2KParams.ot` |
| `dataDir` | empty | path | `CP2KParams.dataDir` |
| `workDir` | empty | path | `CP2KParams.workDir` |
| `keepWorkDir` | false | none | `CP2KParams.keepWorkDir` |
| `enginePath` | empty | path | `CP2KParams.enginePath` |
| `extraDftSections` | empty list | text | `CP2KParams.extraDftSections` |
| `extraForceEvalSections` | empty list | text | `CP2KParams.extraForceEvalSections` |

The basis and pseudopotential files are CP2K's own, found through `CP2K_DATA_DIR` or `dataDir`, and rgpot holds no copy.

#### Example

Build the shim against a libcp2k that ships `libcp2k.pc`, such as the conda-forge `cp2k` package. The option is a feature, and it needs RPC:

``` bash
pixi shell -e mpibld
meson setup bbdir -Dwith_rpc=true -Dwith_mpi=enabled -Dwith_cp2k=enabled
meson compile -C bbdir
```

The program evaluates water in a 12 Angstrom cube with PBE. It compiles here only in a build with `with_cp2k` on.

``` cpp
#include <cstdio>

#include <capnp/message.h>

#include "rgpot/CP2KPot/CP2KPot.hpp"

int main() {
  capnp::MallocMessageBuilder msg;
  auto params = msg.initRoot<CP2KParams>();
  params.setFunctional("PBE");
  params.setCutoffRy(650.0);
  params.setRelCutoffRy(70.0);
  rgpot::CP2KPot pot(params.asReader());

  const double pos[9] = {0.0, 0.0,      0.11779,  //
                         0.0, 0.75545,  -0.47116, //
                         0.0, -0.75545, -0.47116};
  const int z[3] = {8, 1, 1};
  const double box[9] = {12.0, 0.0, 0.0, 0.0, 12.0, 0.0, 0.0, 0.0, 12.0};
  double forces[9] = {};
  rgpot::ForceInput in{3, pos, z, box};
  rgpot::ForceOut out{};
  out.F = forces;
  pot.forceImpl(in, &out);
  std::printf("energy %.6f eV\n", out.energy);
  return 0;
}
```

There is no output here, because this machine has no libcp2k.

#### Literature

- Kühne and coauthors, J. Chem. Phys. 152, 194103 (2020), <doi:10.1063/5.0007045>: the CP2K package.
- VandeVondele and coauthors, Comput. Phys. Commun. 167, 103-128 (2005), <doi:10.1016/j.cpc.2004.12.014>: Quickstep, the mixed Gaussian and plane wave method.
- Perdew, Burke and Ernzerhof, Phys. Rev. Lett. 77, 3865-3868 (1996), <doi:10.1103/PhysRevLett.77.3865>: the default functional, PBE.
- VandeVondele and Hutter, J. Chem. Phys. 127, 114105 (2007), <doi:10.1063/1.2770708>: the MOLOPT Gaussian basis sets of `BASIS_MOLOPT`.
- Goedecker, Teter and Hutter, Phys. Rev. B 54, 1703-1710 (1996), <doi:10.1103/PhysRevB.54.1703>: the dual-space Gaussian pseudopotential form of `GTH_POTENTIALS`.
- Krack, Theor. Chem. Acc. 114, 145-152 (2005), <doi:10.1007/s00214-005-0655-y>: the GTH pseudopotentials optimized for gradient-corrected functionals, which are the `GTH-PBE` set.

No Goswami paper listed for this page uses CP2K, so none is cited.

### `MOPAC` semiempirical models through libmopacc

#### What it is

`MOPACPot` (`CppCore/rgpot/MOPACPot/MOPACPot.hpp`) evaluates a semiempirical NDDO model with OpenMOPAC. Use it for fast, rough quantum energies of molecules. The class opens `libmopacc`, the split engine of the mopacc project, with `dlopen`, and always builds. There is no Python class, no `rgpot-eval` or `pair_coeff` name, and no `potserv` type name. The class entries are under "MOPAC" in [C++ engine-backed potentials](../reference/cpp_backends.md), and the ABI is in [Quantum engine C ABIs](../reference/quantum_abi.md).

#### Functional form

The energy is the one OpenMOPAC reports for the model, converted by rgpot. `model` picks the Hamiltonian, by the number of the `MOPACC_MODEL_*` constants in `CppCore/rgpot/MOPACPot/mopac_c_abi.h`: 0 is PM7, 1 PM6-D3H4, 2 PM6-ORG, 3 PM6, 4 AM1 and 5 RM1. rgpot applies no cutoff, shift or species rule, and the model parameters are those of libmopac. In `CppCore/rgpot/MOPACPot/MOPACPot.cc`:

- Positions go to the engine in Angstrom unchanged. The energy comes back in Hartree and the gradient in Hartree/bohr.
- Energy in eV is the Hartree energy times `HARTREE_TO_EV`. Forces are the gradient times `NEG_GRAD_TO_FORCE`.
- The cell is not sent, the class reports `periodic = false`, and no stress is written.
- A force throws `std::runtime_error` when the engine is not loaded, `nAtoms` is not positive, a buffer is null, or the engine reports failure. The failure text always begins with "mopacc AM1 failed", whatever `model` is.
- A note that `libmopacc` returns with a successful result goes to standard error, once per process. With a `libmopacc` that cannot guard the SCF of its OpenMOPAC, the note says that the result can belong to a higher state than the ground state.

#### Parameters

Every row is a field of `MOPACPot::Config` in `CppCore/rgpot/MOPACPot/MOPACPot.hpp`.

| Parameter     | Value | Unit                 | Set in                          |
|---------------|-------|----------------------|---------------------------------|
| `charge`      | 0     | e                    | `MOPACPot::Config::charge`      |
| `spin`        | 0     | not stated in source | `MOPACPot::Config::spin`        |
| `model`       | 4     | model number (AM1)   | `MOPACPot::Config::model`       |
| `tolerance`   | 1.0   | not stated in source | `MOPACPot::Config::tolerance`   |
| `max_time`    | 3600  | not stated in source | `MOPACPot::Config::max_time`    |
| `engine_path` | empty | path                 | `MOPACPot::Config::engine_path` |

The header gives no unit for `spin`, `tolerance` or `max_time`, and they reach `libmopacc` in the packed `MopacCParams` struct, which is also where their meaning is defined. `spin` counts spin excitations and is no multiplicity: with an even number of electrons 0 is the singlet and 1 the triplet, and with an odd number 0 is the doublet and 1 the quartet. A program that loads `libmopac_engine` sets the same fields with the `mopac` arm of `BuiltinParams.config`. The model parameters are not in rgpot.

#### Example

OpenMOPAC has to be built as `libmopacc` from the mopacc project, which this repository does not do. There is no meson option for it. rgpot finds the library by `enginePath`, `MOPACC_LIBRARY`, `RGPOT_MOPACC_ENGINE` or the name `libmopacc.so` on the loader path.

The program below runs here. It selects PM6, and shows what a host sees when no engine is installed:

``` cpp
#include <cstdio>
#include <exception>

#include "rgpot/MOPACPot/MOPACPot.hpp"

int main() {
  rgpot::MOPACPot::Config cfg;
  cfg.model = 3;
  rgpot::MOPACPot pot(cfg);
  std::printf("available: %d\n", pot.available() ? 1 : 0);

  const double pos[9] = {0.0, 0.0,      0.11779,  //
                         0.0, 0.75545,  -0.47116, //
                         0.0, -0.75545, -0.47116};
  const int z[3] = {8, 1, 1};
  const double box[9] = {};
  double forces[9] = {};
  rgpot::ForceInput in{3, pos, z, box};
  rgpot::ForceOut out{};
  out.F = forces;
  try {
    pot.forceImpl(in, &out);
  } catch (const std::exception &e) {
    std::printf("force failed: %s\n", e.what());
  }
  return 0;
}
```

``` example
available: 0
force failed: MOPAC engine (libmopacc) not loaded: libmopacc not loaded: dlopen failed: mopacc.dll: mopacc.dll: cannot open shared object file: No such file or directory
```

With `libmopacc` installed, the same program prints no failure line and `forces` holds the PM6 forces; this machine cannot show that.

#### Literature

- Dewar, Zoebisch, Healy and Stewart, J. Am. Chem. Soc. 107, 3902-3909 (1985), <doi:10.1021/ja00299a024>: AM1, the default model.
- Stewart, J. Mol. Model. 13, 1173-1213 (2007), <doi:10.1007/s00894-007-0233-4>: PM6.
- Stewart, J. Mol. Model. 19, 1-32 (2012), <doi:10.1007/s00894-012-1667-x>: PM7.
- Rocha, Freire, Simas and Stewart, J. Comput. Chem. 27, 1101-1111 (2006), <doi:10.1002/jcc.20425>: RM1.

PM6-D3H4 and PM6-ORG are also selectable, and are not cited here. No Goswami paper listed for this page uses MOPAC, so none is cited. The model parameters belong to OpenMOPAC, so rgpot has no table to cite.

### `ORCA` quantum chemistry through the orca executable

#### What it is

`ORCAPot` (`CppCore/rgpot/ORCAPot/ORCAPot.hpp`) runs one ORCA energy and gradient per force call. Use it for molecular single points with any method ORCA offers, from DFT to coupled cluster. The class starts the `orca` executable as a child process and reads back the `.engrad` file, so rgpot links no ORCA library and carries no ORCA code. It is built with `-Dwith_orca=true`, which needs `fork` and `exec` and so is not available on Windows. There is no Python class, no `rgpot-eval` or `pair_coeff` name, and no `potserv` type name. The class entries are under "ORCA" in [C++ engine-backed potentials](../reference/cpp_backends.md), and the walk-through is [ORCA single points](orca.md).

#### Functional form

The energy is the one ORCA reports for the method, basis and keywords of the config, converted by rgpot. In `CppCore/rgpot/ORCAPot/ORCAFiles.cc` and `CppCore/rgpot/ORCAPot/ORCAPot.cc`:

- The input carries `method`, `basis` and `keywords` on the `!` line followed by `EnGrad`, `%maxcore` unless `maxcore_mb` is 0, `%pal nprocs` when `nprocs` is above 1, `%scf ConvForced true end`, and the atoms in a `* xyz` block with `charge` and `multiplicity`. A call whose output reports an SCF that did not converge throws `rgpot::ORCAError`.
- Positions go to ORCA in Angstrom unchanged, the unit of a `* xyz` block. The `.engrad` energy comes back in Hartree and the gradient in Hartree/bohr.
- Energy in eV is the Hartree energy times `HARTREE_TO_EV`. Forces are the gradient times `NEG_GRAD_TO_FORCE`.
- Each call starts from ORCA's own guess. With `restart` on, the orbitals of a successful call start the next one with the same atomic numbers, through `%moinp` and `MORead`, and a result cache is not used.
- The class reports `periodic = false` and writes no stress. A box is padding around the cluster: it is absent, all zero, or a cell in which every pair of atoms is its own nearest periodic image. Any other box throws `std::invalid_argument`.
- The executable is checked before and after each run, and on Linux, FreeBSD and NetBSD it runs through the checked descriptor with `fexecve`.
- A failed run throws `rgpot::ORCAError`, whose message ends with the tail of ORCA's standard error and output file.

#### Parameters

Every row is a field of `ORCAConfig` in `CppCore/rgpot/ORCAPot/ORCAPot.hpp`.

| Parameter      | Value | Unit         | Set in                     |
|----------------|-------|--------------|----------------------------|
| `executable`   | empty | path         | `ORCAConfig::executable`   |
| `method`       | empty | none         | `ORCAConfig::method`       |
| `basis`        | empty | none         | `ORCAConfig::basis`        |
| `keywords`     | empty | none         | `ORCAConfig::keywords`     |
| `charge`       | 0     | e            | `ORCAConfig::charge`       |
| `multiplicity` | 1     | 2S+1         | `ORCAConfig::multiplicity` |
| `nprocs`       | 1     | processes    | `ORCAConfig::nprocs`       |
| `maxcore_mb`   | 1024  | MB / process | `ORCAConfig::maxcore_mb`   |
| `restart`      | false | none         | `ORCAConfig::restart`      |
| `scratch_dir`  | empty | path         | `ORCAConfig::scratch_dir`  |
| `keep_files`   | false | none         | `ORCAConfig::keep_files`   |
| `timeout_s`    | 3600  | s            | `ORCAConfig::timeout_s`    |

`method` is required, and the constructor throws `std::invalid_argument` when it is empty. An empty `executable` looks up `orca` on `PATH`, and an empty `basis` suits a composite method that carries its own. A `timeout_s` of 0 waits with no limit. The method and basis parameters are ORCA's own, and rgpot holds no copy.

#### Example

ORCA is installed separately under its own license; this repository does not build or fetch it. The option only compiles the class:

``` bash
meson setup bbdir -Dwith_orca=true
meson compile -C bbdir
```

The program evaluates water with PBE in the def2-SVP basis. It compiles here only in a build with `with_orca` on.

``` cpp
#include <cstdio>

#include "rgpot/ORCAPot/ORCAPot.hpp"

int main() {
  rgpot::ORCAConfig cfg;
  cfg.method = "PBE";
  cfg.basis = "def2-SVP";
  cfg.keywords = "TightSCF";
  rgpot::ORCAPot pot(cfg);

  const double pos[9] = {0.0, 0.0,      0.11779,  //
                         0.0, 0.75545,  -0.47116, //
                         0.0, -0.75545, -0.47116};
  const int z[3] = {8, 1, 1};
  double forces[9] = {};
  rgpot::ForceInput in{3, pos, z, nullptr};
  rgpot::ForceOut out{};
  out.F = forces;
  pot.forceImpl(in, &out);
  std::printf("energy %.6f eV\n", out.energy);
  return 0;
}
```

There is no output here, because this machine has no ORCA.

#### Literature

- Neese, WIREs Computational Molecular Science 2, 73-78 (2012), <doi:10.1002/wcms.81>: the ORCA program system.
- Neese, Wennmohs, Becker and Riplinger, J. Chem. Phys. 152, 224108 (2020), <doi:10.1063/5.0004608>: the ORCA quantum chemistry program package.
- Neese, WIREs Computational Molecular Science 12, e1606 (2022), <doi:10.1002/wcms.1606>: the version 5 update.
- Neese, WIREs Computational Molecular Science 15, e70019 (2025), <doi:10.1002/wcms.70019>: the version 6 update.

No Goswami paper listed for this page uses ORCA, so none is cited. The method and basis parameters belong to ORCA, so rgpot has no table to cite.

### `QMC` QMCPACK energy with an error bar

#### What it is

`QMCPot` (`CppCore/rgpot/QMCPot/QMCPot.hpp`) returns a QMCPACK energy with its statistical error. Use it as an energy oracle for a surrogate that takes a noise level per observation. It returns no forces: every entry of `ForceOut::F` is a NaN, and over RPC the reply has `forcesValid = false` and an empty `forces` list. The orbitals of a geometry are the caller's, named by an integer key, and rgpot never generates them. The class is the frontend of the split qmcpackc engine: it opens `libqmcpackc` at run time and keeps one engine session, and the engine renders the input, runs QMCPACK and reads the `scalar.dat`. rgpot links no QMCPACK library and carries no QMCPACK code, parser or estimator. It is built with the RPC stack on every host except Windows and has no build option; the engine is installed separately. The `potserv` type name is `QMCPACK`, `rgpot::makePotential` builds it for the `qmcpack` arm of a `PotentialConfig`, and there is no Python class and no `rgpot-eval` or `pair_coeff` name. The class entries are under "QMCPACK" in [C++ engine-backed potentials](../reference/cpp_backends.md), and the walk-through is [QMCPACK energies with an error bar](qmcpack.md).

#### Functional form

The energy is the one QMCPACK samples for the two templates the caller wrote. The engine does the work; in `CppCore/rgpot/QMCPot/QMCPot.cc` the frontend sends the request and reads the reply:

- The request is a `ForceInput` in Angstrom that asks for eV. The engine writes positions and cell vectors to QMCPACK in bohr.
- The engine renders the system template for the geometry and runs sampling sections from the section template, reading the `scalar.dat` of each by column name: `LocalEnergy`, `LocalEnergy_sq` and `BlockWeight`.
- A section that starts new walkers loses its leading rows: `equilibration_blocks` of them, or the count the marginal standard error rule chooses when that field is 0.
- The blocks of every section run for one geometry are pooled. The energy is the mean of `LocalEnergy` weighted by `BlockWeight` over the pool, and the standard error is the plateau of the Flyvbjerg-Petersen blocking estimate of the pool.
- A call for the geometry of the call before it adds a section to the pool, so the energy is cumulative and its error shrinks. With `target_energy_uncertainty` set, one call adds sections until the error is at or below it or `max_blocks` blocks are pooled.
- `ForceOut::energy` is the reply's energy in eV and `ForceOut::variance` the squared standard error.
- No stress is written, and the system template decides the boundary conditions.
- A failed run and a missing `scalar.dat` throw `rgpot::QMCError`, whose message ends with the tail of what QMCPACK wrote.

#### Parameters

Every row is a field of `QMCConfig` in `CppCore/rgpot/QMCPot/QMCPot.hpp`.

| Field | Default | Unit | Source |
|----|----|----|----|
| `command` | empty | none | `QMCConfig::command` |
| `system_template_path` | empty | path | `QMCConfig::system_template_path` |
| `section_template_path` | empty | path | `QMCConfig::section_template_path` |
| `method` | `dmc` | none | `QMCConfig::method` |
| `walkers` | 0 | walkers | `QMCConfig::walkers` |
| `time_step` | 0 | 1/hartree | `QMCConfig::time_step` |
| `target_energy_uncertainty` | 0 | energy unit | `QMCConfig::target_energy_uncertainty` |
| `max_blocks` | 0 | blocks | `QMCConfig::max_blocks` |
| `equilibration_blocks` | 0 | blocks | `QMCConfig::equilibration_blocks` |
| `energy_unit` | `hartree` | none | `QMCConfig::energy_unit` |
| `work_dir` | empty | path | `QMCConfig::work_dir` |
| `orbital_file_template` | empty | path | `QMCConfig::orbital_file_template` |
| `blocks_per_section` | 0 | blocks | `QMCConfig::blocks_per_section` |
| `steps_per_block` | 0 | steps | `QMCConfig::steps_per_block` |
| `engine_path` | empty | path | `QMCConfig::engine_path` |

The two template paths are required, and the constructor throws `std::invalid_argument` with the engine's reason when either is empty. An empty `command` selects the arm that runs QMCPACK inside the engine, which only a build of the engine linked to QMCPACK has. A zero in `walkers`, `time_step`, `blocks_per_section`, `steps_per_block` or `target_energy_uncertainty` means the value is not set, and a section template that asks for it through its token is refused. A zero in `equilibration_blocks` lets the series choose the count. An empty `engine_path` searches `QMCPACKC_LIBRARY`, `RGPOT_QMCPACKC_ENGINE` and the default names of `libqmcpackc`. The wavefunction, the pseudopotentials and every other QMCPACK setting belong to the templates, and rgpot holds no copy.

#### Example

QMCPACK is installed separately under its own license; this repository does not build or fetch it. `libqmcpackc` comes from the qmcpackc repository. The fragment configures a diffusion Monte Carlo run and reads the energy and its standard error for the orbitals of key 7.

``` cpp
#include <cmath>
#include <cstdio>

#include "rgpot/QMCPot/QMCPot.hpp"

rgpot::QMCConfig cfg;
cfg.command = {"mpirun", "-np", "32", "qmcpack", "@RGPOT_INPUT@"};
cfg.system_template_path = "/work/h2/system.xml";
cfg.section_template_path = "/work/h2/dmc_section.xml";
cfg.walkers = 64;
cfg.time_step = 0.005;
cfg.blocks_per_section = 400;
cfg.orbital_file_template = "/work/h2/orbitals/image-@RGPOT_ORBITAL_KEY@.h5";
rgpot::QMCPot pot(cfg);

const double pos[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.74};
const int z[2] = {1, 1};
const double box[9] = {10.0, 0.0, 0.0, 0.0, 10.0, 0.0, 0.0, 0.0, 10.0};
double forces[6] = {};
rgpot::ForceInput in{2, pos, z, box};
rgpot::ForceOut out{};
out.F = forces;
pot.selectOrbitals(7);
pot.forceImpl(in, &out);
std::printf("energy %.6f +/- %.6f eV from %llu samples\n", out.energy,
            std::sqrt(out.variance),
            static_cast<unsigned long long>(pot.lastSamples()));
```

There is no output here, because this machine has no QMCPACK.

#### Literature

- Kim et al., J. Phys.: Condens. Matter 30, 195901 (2018), <doi:10.1088/1361-648X/aab9c3>: the QMCPACK program.
- Kent et al., J. Chem. Phys. 152, 174105 (2020), <doi:10.1063/5.0004860>: the later QMCPACK developments.
- Flyvbjerg and Petersen, J. Chem. Phys. 91, 461 (1989), <doi:10.1063/1.457480>: the blocking estimate of the error of a correlated mean.
- White, Simulation 69, 323 (1997), <doi:10.1177/003754979706900601>: the marginal standard error rule for the equilibration length.

No Goswami paper listed for this page uses QMCPACK, so none is cited. The method parameters belong to the QMCPACK templates, so rgpot has no table to cite.

### `ORCAC` ORCA through liborcac

#### What it is

`ORCACPot` (`CppCore/rgpot/ORCACPot/ORCACPot.hpp`) dlopens `liborcac` and keeps one orcac session. `rgpot::makePotential` builds it for the `orca` arm of a `PotentialConfig`. `ORCAPot`, under `ORCA` above, is the separate child-process frontend. The class is in every `librgpot`. It needs neither ORCA nor `liborcac` at build time. The vendored header is that of orcac 0.1.2. `orcac_c_abi_version` and `orcac_abi_version` both return 1, and the older struct interface returns 1 as well, so `ORCACPot` tells them apart by `orcac_session_create`. The class entries are under "ORCA through liborcac" in [C++ engine-backed potentials](../reference/cpp_backends.md).

#### Functional form

The energy is the one ORCA reports for the session. `liborcac` writes the input, runs ORCA and reads the `.engrad`. In `CppCore/rgpot/ORCACPot/ORCACPot.cc` the Hartree energy is multiplied by `units::HARTREE_TO_EV`, and each Hartree/Bohr gradient component is multiplied by the negative of `units::HARTREE_BOHR_TO_EV_ANGSTROM`. ORCA has no periodic cell. The box is unused, `caps()` reports `Reentrancy::PerInstance` and `periodic = false`, and the call writes no stress.

#### Parameters

The C++ config is `ORCACConfig`. The `orca` arm passes the whole `PotentialConfig`, and a direct `ORCACConfig` is written as an `ORCAParams` message. Defaults are charge 0, multiplicity 1, nprocs 1, maxcore 1024 MB, timeout 3600 seconds, restart on and `keep_files` off. A non-empty `blocks` string is an error: that text belongs in `keywords`, which the library copies as it is when it starts with `!` or `%` or has several lines. There is no runnable example on this page: a force needs `liborcac` and an ORCA executable, and this tree does not ship a numerical ORCA result.

#### Literature

The program is the same ORCA package cited under `ORCA`. No further paper is cited here.

### `GPR` Gaussian-process models through libgpridge

#### What it is

`GPRPot` (`CppCore/rgpot/GPRPot/GPRPot.hpp`) evaluates a Gaussian-process model of a potential energy surface. Use it to serve the surrogate that a saddle, path or instanton search trained, or to fit one to energies and gradients of your own. It returns the variance of the predicted energy beside the energy and the forces. The class opens `libgpridge`, the library of the gpridge project, with `dlopen`, and always builds. The covariance function, the fit and the linear algebra are those of gpridge. The `potserv` type names are `GPR` and `GPR:<model_path>`. The factory `rgpot::makePotential` builds the class for the `gpr` arm of a `PotentialConfig`. A host of the engine ABI, such as the Rust crate, opens `libgpr_model_engine` with the `GprParams` message of that arm. There is no Python class and no `rgpot-eval` or `pair_coeff` name. The class entries are under "gpridge" in [C++ engine-backed potentials](../reference/cpp_backends.md), and the arm is in [PotentialConfig arms](../reference/potential_config.md).

A model belongs to one list of atoms. Every call passes the atoms of the training data in the order they have there, and a frozen atom stays where it was in the training data.

#### Functional form

The energy is the posterior mean of a Gaussian process, conditioned on the energies and the Cartesian gradients of the training geometries. The covariance of the energies at two geometries `x` and `y` is squared exponential in the inverse interatomic distances, `k(x, y) = s^2 exp(-sum_p (1/r_p(x) - 1/r_p(y))^2 / l_p^2)`, over the pairs `p` of atoms of which at least one moves. Every pair of atom types has its own length scale `l_p` in 1/Angstrom. The covariances with the gradients are the derivatives of `k`. Koistinen and coauthors (2019) divide by `2 l_p^2`, so a length scale here is sqrt(2) times one of theirs.

- The prior mean is subtracted from the training data, the energies are shifted by their mean, and the data is divided by the standard deviation of the energies. The signal variance `s^2` belongs to these scaled energies.
- The diagonal of the covariance takes the noise variance of the data and the jitter, which is a fraction of the variance of the training energies.
- The forces are minus the gradient of the posterior mean. The Hessian and its product with a vector are its analytic second derivatives.
- `ForceOut::variance` is the posterior variance of the energy in eV<sup>2</sup>, with the noise and without the jitter.
- The force on a frozen atom is zero, and so are its rows and columns of the Hessian.
- The cell is not used, `caps()` reports `periodic = false`, and no stress is written.
- A geometry whose correlation with every training geometry is below exp(-1/2) throws, because the posterior falls back to the prior mean there. `answer_outside_support` takes the number anyway.

#### Training data

`training_path` names a NumPy `.npz` archive of n geometries of N atoms:

| Array | Shape | Unit | Meaning |
|----|----|----|----|
| `R` | (n, 3N) or (n, N, 3) | Angstrom | positions |
| `E` | (n,) or (n, 1) | eV | energies |
| `G` | as `R` | eV/Angstrom | gradients dE/dR, minus the forces |
| `atomic_numbers` | (N,) | none | atomic numbers |
| `is_frozen` | (N,), optional | none | nonzero for a frozen atom; every atom moves without it |
| `atom_types` | (N,), optional | none | atoms of one type share length scales; one per element without it |

An archive with any other array is refused by the name of the array. `GPRTrainingSet` holds the same rows for a caller that has them in memory.

`model_path` names a trained state instead, the `gp-state.npz` file that the gpridge programs and its Python `GaussianProcess.save` write. The file holds the rows and the fitted hyperparameters, so nothing is fitted again, and a field of the fit beside `model_path` is refused. The jitter is not in the file: set `jitter_variance` to the value of the training run.

#### Parameters

Every row is a field of `GPRConfig` in `CppCore/rgpot/GPRPot/GPRPot.hpp`.

| Field | Default | Unit | Meaning |
|----|----|----|----|
| `model_path` | empty | path | trained state to restore |
| `training_path` | empty | path | archive to fit |
| `library_path` | empty | path | library to open |
| `process` | `Gaussian` | none | `Gaussian` or `StudentT` |
| `fit_objective` | `MaximumAPosteriori` | none | or `MarginalLikelihood`, which has no priors and also fits the noise |
| `prior_mean` | `Constant` | none | `Constant`, `ZBL` or `Morse` |
| `likelihood_noise_variance` | 1e-4 | eV<sup>2</sup> and (eV/Angstrom)<sup>2</sup> | noise of an energy and of a gradient component |
| `max_iterations` | 400 | iterations | limit of the fit; a fit that reaches it is used and reported |
| `function_tolerance` | 1e-3 | none | tolerance of the fit on the objective |
| `solution_tolerance` | 1e-3 | none | tolerance of the fit on the log hyperparameters |
| `student_t_shape` | 1e-20 | none | shape of the inverse-gamma prior of `StudentT` |
| `student_t_scale` | 1e-20 | none | scale of that prior |
| `frozen_activation_radius` | 0 | Angstrom | frozen atoms that enter the model; 0 takes all |
| `rff_features` | 0 | features | random features in place of the exact posterior; -1 selects the count |
| `rff_force_tolerance_fraction` | 0 | fraction | held-out force error the selection accepts |
| `use_rigid_null_deflation` | false | none | deflate rigid motions from the factorization |
| `posterior_solver` | `LibraryDefault` | none | `LibraryDefault`, `HsSvd` or `Cholesky` |
| `jitter_variance` | 1e-4 | variance of the energies | added to the diagonal of the covariance |
| `answer_outside_support` | false | none | answer far from every training geometry |
| `predict_variance` | true | none | fill `ForceOut::variance` |

Exactly one of `model_path` and `training_path` is set. An empty `library_path` takes the library that `GPRIDGE_LIBRARY` names, and without that variable the default name on the loader path. The library has to speak C ABI 1.26 or a later 1.x, which every release of gpridge does.

Two fields that cannot hold together are refused rather than ignored. `StudentT` takes `MaximumAPosteriori` alone and no random features. Random features replace the factorization, so they go with neither `posterior_solver` nor `use_rigid_null_deflation`, and a count needs two training values per feature. The `ZBL` and `Morse` means know the elements up to curium. When gpridge cannot build the random features or the `HsSvd` basis it falls back to another method, and `GPRPot` then throws instead of serving that method under the name of the one asked for.

A noise far below the jitter does not make the model follow its data more closely, so lower both. On training energies with a standard deviation of 1 eV the default jitter is worth a noise of 1e-4 eV<sup>2</sup>, and Koistinen and coauthors (2019) use a noise of 1e-8 eV<sup>2</sup>.

#### Options beside published surrogates

| Choice | In the literature | In `GPRPot` |
|----|----|----|
| covariance | squared exponential, also Matérn 5/2 (Koistinen 2019) | squared exponential |
| coordinates | Cartesian (Koistinen 2017), inverse distances (Koistinen 2019), internal (Laude 2018, Fang 2024) | inverse distances |
| length scales | one per pair of atom types, frozen atoms within 5 Angstrom (Koistinen 2019) | the same, with `frozen_activation_radius` |
| training data | energies and gradients (Koistinen 2017), with Hessians for instantons (Laude 2018, Fang 2024) | energies and gradients |
| prior mean | constant, repulsion (Bisbo 2020), pair force field (Teng 2024) | `Constant`, `ZBL`, `Morse` |
| noise | one value per derivative order (Koistinen 2019) | one value for both |
| fit | maximum a posteriori with scaled conjugate gradients (Koistinen 2019) | the same, or the marginal likelihood |
| factorization | Cholesky | `HsSvd` or `Cholesky` |
| large data | subsets of the rows (Goswami 2026) | random features |

Hessian rows, internal coordinates, a Matérn covariance and a noise per derivative order are not in the C interface of gpridge, and `GPRPot` has no field for them. Which geometry to evaluate next and when to stop belong to the search, not to the potential.

#### Example

gpridge is installed separately; this repository does not build it. The program fits five points of a Morse curve for carbon monoxide and asks for one between them:

``` cpp
#include <cmath>
#include <cstdio>

#include "rgpot/GPRPot/GPRPot.hpp"

// 11.2 eV deep at 1.128 Angstrom, 2.3 per Angstrom wide.
double morse(double r, double &slope) {
  const double decay = std::exp(-2.3 * (r - 1.128));
  slope = 2.0 * 11.2 * 2.3 * decay * (1.0 - decay);
  return 11.2 * decay * (decay - 2.0);
}

int main() {
  rgpot::GPRTrainingSet rows;
  rows.atomic_numbers = {6, 8};
  for (const double r : {1.00, 1.08, 1.16, 1.24, 1.32}) {
    double slope = 0.0;
    rows.energies.push_back(morse(r, slope));
    rows.positions.insert(rows.positions.end(), {0.0, 0.0, 0.0, 0.0, 0.0, r});
    rows.gradients.insert(rows.gradients.end(),
                          {0.0, 0.0, -slope, 0.0, 0.0, slope});
  }

  rgpot::GPRConfig config;
  config.likelihood_noise_variance = 1e-6;
  config.jitter_variance = 1e-6;
  try {
    const rgpot::GPRPot pot(config, rows);
    const double positions[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 1.20};
    const int numbers[2] = {6, 8};
    const double box[9] = {};
    double forces[6] = {};
    const rgpot::ForceInput in{2, positions, numbers, box};
    rgpot::ForceOut out{};
    out.F = forces;
    pot.forceImpl(in, &out);
    double slope = 0.0;
    const double exact = morse(1.20, slope);
    std::printf("energy %.4f +/- %.4f eV, Morse %.4f\n", out.energy,
                std::sqrt(out.variance), exact);
    std::printf("force on O %.4f eV/Angstrom, Morse %.4f\n", forces[5], -slope);
  } catch (const rgpot::GPRError &error) {
    std::printf("%s\n", error.what());
  }
  return 0;
}
```

Without gpridge it prints

``` example
GPRPot: libgpridge not loaded (tried libgpridge.so): dlopen failed: libgpridge.so: libgpridge.so: cannot open shared object file: No such file or directory
```

and with `GPRIDGE_LIBRARY` naming the library of gpridge 1.5.4

``` example
energy -10.9392 +/- 0.0011 eV, Morse -10.9391
force on O -6.6625 eV/Angstrom, Morse -6.6628
```

gpridge also writes one line on the rank of the factorization to the standard error stream.

A trained state is served the same way. The atoms of the call are the ones `atomicNumbers()` returns:

``` cpp
rgpot::GPRConfig config;
config.model_path = "/work/h2co/gp-state.npz";
config.library_path = "/opt/gpridge/lib/libgpridge.so";
const rgpot::GPRPot pot(config);
for (const int z : pot.atomicNumbers()) {
  std::printf("%d ", z);
}
std::printf("\n%s, %zu rows\n", pot.libraryVersion().c_str(),
            pot.report().observations);
```

A Rust host writes the same choice into a `GprParams` message, opens the engine library with it and asks for the variance:

``` rust
let mut message = capnp::message::Builder::new_default();
let mut model = message.init_root::<gpr_params::Builder>().init_model();
model.set_model_path("/work/h2co/gp-state.npz");
model.set_library_path("/opt/gpridge/lib/libgpridge.so");
let words = capnp::serialize::write_message_to_words(&message);
let mut engine = unsafe { EnginePotential::load(path, &words) }?;
let answer = engine.force_with_variance(&request, None)?;
let deviation = answer.variance.sqrt();
```

`path` names `libgpr_model_engine.so`, and `request` is an `EngineRequest` with the atoms of the training data. The crate needs its features `engine` and `schema`; `gpr_params` is in the module `rgpot_core::Potentials_capnp`.

#### Literature

- Koistinen, Dagbjartsdóttir, Ásgeirsson, Vehtari and Jónsson, J. Chem. Phys. 147, 152720 (2017), <doi:10.1063/1.4986787>: Gaussian processes trained on energies and forces along a path.
- Koistinen, Ásgeirsson, Vehtari and Jónsson, J. Chem. Theory Comput. 15, 6738 (2019), <doi:10.1021/acs.jctc.9b00692>: the covariance in inverse interatomic distances.
- Denzel and Kästner, J. Chem. Theory Comput. 14, 5777 (2018), <doi:10.1021/acs.jctc.8b00708>: transition-state search on the surrogate.
- Laude, Calderini, Tew and Richardson, Faraday Discuss. 212, 237 (2018), <doi:10.1039/c8fd00085a>: instanton rates from such a surrogate.
- Fang, Zhu, Cheng, Hao and Richardson, J. Chem. Theory Comput. 20, 3766 (2024), <doi:10.1021/acs.jctc.4c00158>: tunnelling paths at surfaces.
- Goswami, Masterov, Kamath, Peña-Torres and Jónsson, J. Chem. Theory Comput. (2025), <doi:10.1021/acs.jctc.5c00866>: a saddle search on this covariance.
- Goswami and Jónsson, ChemPhysChem (2026), <doi:10.1002/cphc.202500730>: subsets of the training rows.
- Bisbo and Hammer, Phys. Rev. Lett. 124, 086102 (2020), <doi:10.1103/PhysRevLett.124.086102>: a repulsive prior mean.
- Teng, Wang and Bao, J. Chem. Theory Comput. (2024), <doi:10.1021/acs.jctc.4c00291>: pair force fields as prior mean, the `Morse` choice.
- Cordero et al., Dalton Trans. 2832 (2008), <doi:10.1039/b801115j>: the covalent radii of the `ZBL` and `Morse` means.
- Fasshauer and McCourt, SIAM J. Sci. Comput. 34, A737 (2012), <doi:10.1137/110824784>: the stable basis behind `HsSvd`.
- Andrianakis and Challenor, Comput. Stat. Data Anal. 56, 4215 (2012), <doi:10.1016/j.csda.2012.04.020>: what a jitter does to an interpolant.

### `Engine` an engine library over the generic C ABI

#### What it is

`EnginePot` (`CppCore/rgpot/EnginePot/EnginePot.hpp`) is `PotType::Engine`. It opens the first candidate library that exports `rgpot_engine_create`, `rgpot_engine_destroy` and `rgpot_engine_force`, and creates one engine instance from the configuration bytes the caller passes. `rgpot::makePotential` returns it for the `metatomic`, `uma` and `plugin` arms, and for `xtb` in a build without `-Dwith_xtb`. The search order for each arm is in the `makePotential` entry of [C++ engine-backed potentials](../reference/cpp_backends.md). Calls on one instance are serialised. The library stays mapped for the life of the process.

#### Functional form

There is no formula in rgpot. `rgpot_engine_force` supplies the energy and forces. The `makePotential` entry states those units as Angstrom, eV and eV/Angstrom. The constructor throws `std::runtime_error` when no candidate opens, the library reports itself unavailable or another ABI major, or `rgpot_engine_create` fails. The message names every path tried.

#### Parameters

The parameters are the configuration message handed to `rgpot_engine_create`, not fields of this class. For the in-tree engines that message is a word-aligned Cap'n Proto flat array whose root is the backend's params struct. `label` is the name used in messages. There is no single geometry on this page: the energy belongs to the library the caller opened.

#### Literature

The class is a loader. It adds no potential of its own, so no paper is cited.
