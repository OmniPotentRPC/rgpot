# ASE calculators

## ASE calculators

`rgpot.ase` is an optional extra (`pip install 'rgpot[ase]'`, ASE 3.23 or newer). `import rgpot` does not import ASE. The in-process calculator evaluates a bound potential in this process. The Cap'n Proto calculator talks to `potserv`.

ASE itself is described by Hjorth Larsen et al., J. Phys.: Condens. Matter 29, 273002 (2017), <doi:10.1088/1361-648X/aa680e>.

### In process

``` python
from ase.build import bulk
from ase.filters import FrechetCellFilter
from ase.optimize import BFGS
from rgpot.ase import RgpotCalculator

atoms = bulk("Ar", "fcc", a=5.0, cubic=True)
atoms.calc = RgpotCalculator("lj", u0=0.0104, psi=3.40, cutoff=8.5)
BFGS(FrechetCellFilter(atoms), logfile=None).run(fmax=1e-4)
print(atoms.get_potential_energy(), atoms.get_stress())
```

`RgpotCalculator` is an `ase.calculators.calculator.Calculator`. Any ASE code that takes a calculator takes it: the optimizers, the cell filters, molecular dynamics, `ase.mep.NEB`, `ase.vibrations`, and `ase.calculators.mixing.SumCalculator`. `tests/python/test_ase_dropin.py` runs each of them.

### Choosing a potential

The first argument is an rgpot potential object or a kind string. A kind string names any potential class of the build: the class name in any case, with or without the `Pot` suffix, with `_`, `-`, `.` and spaces ignored. `lj`, `LJPot`, `morse`, `ljcluster`, `eam_al`, `sw`, `stillingerwebersi`, `tersoffsic`, `gromacs`, `openmm`, `ipi`, `expr` and `lennard-jones` all resolve when their build features are present. `rgpot.ase.available_kinds()` lists the strings this build accepts. It does not list the unconstructible `LammpsPot`, `GromacsPot` and `OpenMMPot` result classes. The in-process `gromacs` and `openmm` factories are listed; LAMMPS needs its engine plugin and remains available by passing the object returned by `rgpot_lammps_potential`.

The other keyword arguments go to that class's constructor, apart from the calculator's own `numerical_stress`, `stress_step` and `tile_short_cells` and ASE's `label`, `directory`, `restart`, `ignore_bad_restart_file` and `atoms`. A name the constructor does not take raises `ValueError` and lists the names it does take. `numerical_stress` and `stress_step` are calculator parameters, defaulting to off and `1e-6`. `tile_short_cells` is a calculator parameter and defaults to true. `set` changes them and does not pass them to the potential. `todict` keeps a value that differs from the default, so a rebuilt calculator uses the same stress method and the same tiling choice.

``` python
RgpotCalculator("morse", De=0.3429, a=1.3588, re=2.866, cutoff=7.7)
RgpotCalculator(rgpot.MorsePot(De=0.3429, a=1.3588, re=2.866, cutoff=7.7))
```

The calculator has no per-element or per-system tables. It passes the atomic numbers to the kernel unchanged, and the kernel decides what they mean: LJ and Morse are single-species, the Fortran kernels are parameterised for their own elements and refuse every other one.

### Matching ASE's own calculators

| rgpot | ASE |
|----|----|
| `RgpotCalculator("lj", u0=e, psi=s, cutoff=rc)` | `LennardJones(epsilon=e, sigma=s, rc=rc, smooth=False)` |
| `RgpotCalculator("morse", De=e, a=r/r0, re=r0, cutoff=c2*r0, switch_width=(c2-c1)*r0)` | `MorsePotential(epsilon=e, rho0=r, r0=r0, rcut1=c1, rcut2=c2)` |
| `RgpotCalculator("eam_al")` | `EAM` with the closed form of `tests/python/eam_al_reference.py` |

With those arguments LJ and Morse agree with ASE to better than 1e-13 relative in energy, forces and stress, and LJ also in per-atom energies and stresses, on bulk, slab and cluster geometries, including cells narrower than twice the cutoff. The tests assert 1e-10.

Both Lennard-Jones forms shift every pair term by its value at the cutoff, so the force jumps there. ASE's `smooth=True` multiplies by a cutoff function in $`r^2`$ between `ro` and `rc`; rgpot has no equivalent. `switch_width` instead multiplies the unshifted pair term by the quintic switch $`S(t) = 1 - 10t^3 + 15t^4 - 6t^5`$, $`t = (r - r_\mathrm{on})
/ w`$, over $`[r_c - w, r_c]`$.

ASE's `MorsePotential` is unshifted and always uses its `fcut`, which is the same quintic in $`1 - t`$. rgpot's `MorsePot` with `switch_width` 0 instead subtracts the pair energy at the cutoff from every pair inside it and does not taper. The energies then differ by that shift for each pair and by ASE's taper between `rcut1 * r0` and `rcut2 * r0`.

ASE ships no EAM-Al table for the kernel's double-exponential aluminium. ASE's `EAM` accepts callables for the embedding, density and pair functions and their derivatives, so the reference passes the closed form and no spline. It agrees with `eam_al` to better than 1e-12 relative in energy and forces.

### Properties and units

Energies are eV, forces are eV/Angstrom, and stress is eV/Angstrom<sup>3</sup> in ASE Voigt order (xx, yy, zz, yz, xz, xy) with the ASE sign, $`\sigma = V^{-1}
\partial E / \partial \varepsilon`$: a compressed crystal has a negative stress.

`implemented_properties` depends on the kernel:

| Property | Kernels |
|----|----|
| `energy`, `free_energy`, `forces` | every kernel |
| `stress` | `LJPot`, `LJClusterPot`, `MorsePot`, `D2Pot`, `D2CpmdPot`, `StillingerWeberSi`, `TersoffSiC`, Fortran `SWPot`, `TersoffPot`, `LenoskyPot`, `EDIPPot`, `CuH2Pot`, `EAMAlPot` and `FeHePot`, `IPIPot`, `SumPot` when at least one term is enabled and every enabled term reports it, `EAMTablePot`, `MEAMPot`, `EMTPot`, `D3Pot`, `D4Pot` with `periodic` true, in-process `GromacsPot` and `OpenMMPot`, `LammpsPot` when a lammpc profile declares it |
| `energies` | `LJPot`, `LJClusterPot`, `MorsePot`, `EAMTablePot`, `EMTPot` |
| `stresses` | `LJPot`, `LJClusterPot`, `MorsePot`, `EMTPot`, and a default `EAMTablePot` |

`free_energy` equals `energy`: these potentials have no electronic entropy term. For `LJPot`, `LJClusterPot`, `MorsePot` and `EAMTablePot`, a pair term goes half to each atom in `energies`. An `EMTPot` entry is that atom's own `Ec + Eas - E0`. `stresses` is the per-atom virial over the cell volume, the convention of ASE's `LennardJones`; it sums to `stress`. Both exist only when the cell has three nonzero lattice vectors. A shorter cell raises `PropertyNotImplementedError` and keeps the energy. Per-atom values are computed only when asked for, so the first `get_potential_energies()` after `get_potential_energy()` costs one more kernel call.

`numerical_stress=True` adds `stress` for any kernel that writes none, including WaterH, D4 with `periodic` left false, Expr, a GROMACS or OpenMM potential loaded from a native engine, and the shifted 12-6 LAMMPS engine, from a central difference over six cell strains of `stress_step` (default 1e-6). That is twelve energy calls a stress. `get_hessian` raises `NotImplementedError`: no bound potential has an analytic Hessian. `ase.vibrations` uses finite differences of the forces and does not need one.

### Periodic boundaries

Kernels that report periodic support take the minimum image of each pair while every periodic face is wider than twice the cutoff. A narrower face is not one rule. `tile_short_cells` chooses the call and defaults to true. The default turns an ASE geometry into a kernel call with the same energy as the infinite system. `tile_short_cells` false does that only for a kernel that sums every image inside the cutoff, including an atom's own images. A kernel that keeps one minimum image does not. A kernel that refuses a short cell raises.

- With `tile_short_cells` left true, a periodic cell whose perpendicular width along a periodic axis is at most twice the kernel cutoff is tiled into a supercell that is wider. The energy is divided by the number of copies and the forces of the first copy are returned. An 8.5 Angstrom LJ cutoff tiles a cubic 32-atom argon cell, 10.52 Angstrom wide, into 8 copies, two along each axis.
- With `tile_short_cells` false, that short cell is passed to the kernel.

These kernels sum every image inside the cutoff. Where the calculator tiles the cell, the short cell matches the tiled energy and forces. `LJPot`, `MorsePot` and `EAMTablePot` still use one minimum image when every periodic face is wider than twice the cutoff. The flag changes the short cell.

- `LJPot` sums every image whose separation is at most the cutoff, and the half list keeps one of each pair of an atom's own images (`CppCore/rgpot/LennardJones/LJImages.cc` and `CppCore/rgpot/LennardJones/LJPot.cc`).
- `MorsePot` uses that same inclusive walk (`CppCore/rgpot/Morse/MorseImages.cc` and `CppCore/rgpot/Morse/MorsePot.cc`).
- `EAMTablePot` sums every image strictly inside the cutoff, and counts an atom's own image (`CppCore/rgpot/EAMTable/EAMTableImages.cc` and `CppCore/rgpot/EAMTable/EAMTablePot.cc`).
- Fortran `SWPot`, `EDIPPot`, `LenoskyPot`, `EAMAlPot`, `FeHePot` and `CuH2Pot` take every image strictly inside the cutoff from the Fortran neighbour table, an atom's own images included (`CppCore/rgpot/fortran/rgpot_neighbors.f90`).
- `TersoffPot` does so when every atom has atomic number 14, and when the species pointer is null (`CppCore/rgpot/fortran/FortranPots.cc`). Any other species list is `TersoffSiC`.
- `StillingerWeberSi` and `TersoffSiC` take the images inside the cutoff from the walk of `LJPot` (`CppCore/rgpot/nlist/ThreeBodyCommon.hpp`).
- `D2Pot` walks every shift strictly inside the cutoff, including an atom's own image (`CppCore/rgpot/D2Pot/D2Pot.cc` and `CppCore/rgpot/nlist/NeighbourList.cc`). The calculator does not tile it, because its cutoff entry is 0.
- `MEAMPot` copies every image inside the screening radius and raises when the image count is past the cap (`CppCore/rgpot/MEAM/MEAMPot.cc`). Its built-in cutoff entry is 0, so the calculator never tiles it.
- `GromacsPot` and `OpenMMPot` evaluate `LJPot` when no engine library is loaded (`CppCore/rgpot/ExternalPot/ExternalPot.cc`). The in-tree native Lennard-Jones engine evaluates `LJPot` as well (`engines/lj_eval.cpp`). Another engine library walks the geometry itself.
- `ExprPot` and `SumPot` follow each enabled term (`CppCore/rgpot/ExprPot/ExprPot.cc` and `CppCore/rgpot/SumPot/SumPot.cc`). The short cell matches the tiled result only when every enabled term does.

`EMTPot` refuses a short cell instead. Its list visits one layer of neighbouring cells, so every height of the cell has to exceed twice the reach of the list, 10.97 Angstrom for copper. A lower cell raises `ValueError` with a message that starts `EMTPot:` and gives the height that is needed (`CppCore/rgpot/EMT/Asap/CellList.cpp`). The calculator tiles such a cell while `tile_short_cells` is true.

These kernels keep one image, so the short cell does not match a sum of every image.

- `D2CpmdPot` folds each pair once (`CppCore/rgpot/D2Pot/D2CpmdPot.cc`). The calculator does not tile it, because its cutoff entry is 0. The energy is that one image.
- `WaterHPot` wraps each leg to the nearest image and has no cutoff (`CppCore/rgpot/fortran/rgpot_water_h.f90`). The calculator does not tile it.

These kernels are not periodic. A periodic ASE cell raises, and the calculator does not tile them.

- `LJClusterPot` does not fold pair vectors (`CppCore/rgpot/LennardJones/LJClusterPot.hpp`).
- `D3Pot` leaves every periodicity flag false (`CppCore/rgpot/D3Pot/D3Pot.cc` and `CppCore/rgpot/D3Pot/D3Pot.hpp`).
- `MullerBrownPot` reports that it is not periodic (`CppCore/rgpot/Models/ModelPots.cc`).

These kernels hand the cell to code outside this image walk.

- `D4Pot` passes the lattice and the periodic flag to `dftd4_get_dispersion` (`CppCore/rgpot/D4Pot/D4Pot.cc`). The image sum is not in this repository.
- `IPIPot` sends the positions and the cell to the driver (`CppCore/rgpot/IPIPot/IPIPot.cc`).
- `LammpsPot` sends the geometry to the legacy engine or a lammpc profile (`CppCore/rgpot/ExternalPot/ExternalPot.cc`).

A built-in cutoff entry of 0 means the calculator does not build a supercell. That entry is not an image rule.

- `pbc` false on every axis is a cluster. The kernel sees a cube whose side is at least 100 Angstrom and at least the cluster extent plus twice the cutoff, so no image enters the cutoff. When that side is not longer than twice the extent, it is twice the extent plus twice the cutoff instead, so a minimum-image kernel does not fold the cluster. The side is rounded up to a multiple of 50 Angstrom. Small moves of a large cluster then keep the box, and the kernel keeps its neighbour list from call to call. Energy and forces ignore the caller's cell.
- A mixed `pbc` (a slab or a wire) keeps the periodic cell vectors and replaces each non-periodic one with a padded vector orthogonal to them.

Stress is the virial over the caller's cell volume, which is the cell `calculate_numerical_stress` strains. That stress is defined when the cell has three nonzero lattice vectors, periodic or not. A cell with fewer nonzero vectors raises `PropertyNotImplementedError` for `stress` and `stresses`, as ASE's `LennardJones` and `EMT` do. Energy and forces are unchanged.

The cutoff is the `native_cutoff()` of a GROMACS or OpenMM engine, the `cutoff` property of `EAMTablePot`, `ExprPot` and `SumPot`, or `config()["cutoff"]`. A kernel with none of these has a built-in entry. `ExprPot` and `SumPot` report the largest cutoff among their enabled terms, whether the term is a kind string, a dict without a `"cutoff"` key, which takes the class default, or a dict with one. It is the same for an object built in Python and one made from a kind string. `D2Pot`, `D4Pot`, `D3Pot`, `MullerBrownPot`, `WaterHPot`, `D2CpmdPot`, `IPIPot`, `LammpsPot` and `MEAMPot` have the built-in entry 0 and are not tiled. The image rule for each of them is the list above. `D2Pot` and `MEAMPot` still publish a cutoff, and the open box is padded with that one. `ExprPot` and `SumPot` report it for a `"d2"` term as `image_cutoff`. A potential with no cutoff in any of these forms raises `ValueError` when the calculator is built. Assuming 0 would skip tiling, and a minimum-image kernel would then give the wrong energy in a short cell. The cluster box of a kernel that neither lists nor publishes a cutoff is the 100 Angstrom cube while the cluster spans less than 50 Angstrom, and the first multiple of 50 Angstrom above twice the extent beyond that. `ljcluster`, D3 and D4 have free boundaries and raise `ValueError` for a periodic or partly periodic structure. Other kernels accept fully periodic, partly periodic and non-periodic ASE geometries.

### Caching

ASE's `check_state` decides when to call the kernel. A change of positions, cell, `pbc`, atomic numbers, initial charges or initial magnetic moments recomputes; anything else returns the stored results. One kernel call fills energy, forces and stress together, so `get_potential_energy()`, `get_forces()` and `get_stress()` on unchanged atoms cost one call. `calculate` with no properties list fills every implemented property. `get_property` still asks for one name, so an energy request does not run a numerical stress or a per-atom evaluation. An empty `system_changes` list replaces `results`. A key this call did not produce does not remain.

### Copies, pickling and parameters

`pickle`, `copy.copy` and `copy.deepcopy` rebuild the potential from its class name and parameters. The copy has its own kernel instance and the same results. A calculator over a bound object is rebuilt from that object's `config()`, or from its no-argument constructor. A calculator over anything else, or over a bound object that has neither (`ExprPot`, the engine potentials), raises `TypeError` when pickled; build it from a kind string with its parameters instead. `IPIPot` always raises `TypeError` on pickle and copy because it owns a live socket; construct a new calculator with the same address. `Atoms.copy()` does not copy a calculator, as everywhere in ASE.

`calc.set(u0`…)= rebuilds the potential with the new parameter and resets the results. `calc.todict()` holds the class name under `potential` and the parameters. `ase.db` stores the calculator name `rgpot`, the name passed to `register_calculator`.

NEB images may each carry their own calculator, or share one with `NEB(..., allow_shared_calculator=True)`.

`protocol_reentrant` is True for `__rg_evaluate__` only. `calculate` stores `atoms` and `results` on the calculator, so two threads need two calculators.

### Timings

`scripts/bench_ase_calculators.py` times `atoms.get_forces()` under each pair of calculators above, on fcc crystals displaced by fresh Gaussian noise (0.02 Angstrom) before every call. Each round times both calculators once in random order; the table is the median of 21 rounds. rgpot ran with `OMP_NUM_THREADS` unset, which is one thread, on an 8-CPU x86<sub>64</sub> Xeon with Python 3.12 and NumPy 2.5. The last column is the largest relative energy or force difference between the pair at one geometry.

| Atoms | Potential | ASE reference | rgpot ms | ASE ms | ASE / rgpot | Max rel. diff. |
|----|----|----|----|----|----|----|
| 64 | LJ (Ar) | `LennardJones` | 0.521 | 1.674 | 3.2 | 1.2e-14 |
| 64 | Morse (Cu) | `MorsePotential` | 7.025 | 110.775 | 15.8 | 5.1e-14 |
| 64 | EAM-Al | `EAM` (analytic) | 1.978 | 116.120 | 58.7 | 4.4e-13 |
| 1024 | LJ (Ar) | `LennardJones` | 1.380 | 23.320 | 16.9 | 2.4e-14 |
| 1024 | Morse (Cu) | `MorsePotential` | 10.886 | 734.790 | 67.5 | 2.0e-14 |
| 1024 | EAM-Al | `EAM` (analytic) | 8.539 | 1880.010 | 220.2 | 4.7e-13 |
| 8192 | LJ (Ar) | `LennardJones` | 8.910 | 192.526 | 21.6 | 3.5e-14 |
| 8192 | Morse (Cu) | `MorsePotential` | 43.953 | 3920.955 | 89.2 | 1.8e-14 |
| 8192 | EAM-Al | `EAM` (analytic) | 71.224 | 14602.657 | 205.0 | 4.8e-13 |

Some cells are narrower than twice the cutoff. The timed runs leave `tile_short_cells` at its default, so rgpot evaluates a tiled supercell where ASE's neighbour list walks the images: at 64 atoms LJ, Morse and EAM-Al run 4, 18 and 4 copies, and at 1024 atoms Morse runs 2. The rgpot column includes that cost.

### Batches

`calculate_many` evaluates a list of `Atoms` in one batch. The default properties are energy and forces. Pass `attach=True` to store a `SinglePointCalculator` on each structure. The inputs are not modified. Stress follows `calculate`. A cell with fewer than three nonzero lattice vectors omits it, and a request for stress or stresses raises `PropertyNotImplementedError`.

### Conformance checks

`tests/python/test_ase_all_potentials.py` parameterises the same ASE contract over every potential type that `available_kinds()` advertises in the current build. For each type it checks `implemented_properties` against the kernel capabilities, forces against `calculate_numerical_forces`, claimed stress against `calculate_numerical_stress`, energy/free-energy handling, all ASE geometry state changes, reset, pickle/copy, `FixAtoms`, and short BFGS runs over both the atoms and `FrechetCellFilter`. It also checks that partial periodicity either evaluates or raises the explicit free-boundary error. The socket-backed `IPIPot` case uses ASE's `SocketClient` and an ASE `LennardJones` driver, including the driver virial.

### RPC calculator

`RgpotRpcCalculator` is the Cap'n Proto calculator. One connection belongs to one calculator. A second thread that enters `calculate` while the first still holds the connection gets `RuntimeError`. The old import `ase_calculator.RgpotCalculator` warns and re-exports this class.

The calculator needs pycapnp. A build of rgpot with RPC loads the installed Cap'n Proto, and the pycapnp wheel embeds another copy. Two copies in one process abort when a calculator closes, also when both have the same version. Link pycapnp to the installed copy:

``` bash
pip install --no-binary=pycapnp -C force-system-libcapnp=True pycapnp
```

The calculator sends a full cell as it is, also when `pbc` is false, because an electronic structure server uses it as its simulation box. It names the open axes of `pbc` beside the cell, and what follows depends on what the server says in `Capabilities.openAxes`:

- `supported`: no atom meets an image across an open axis. `LJPot`, `MorsePot`, `BuckinghamPot`, `StillingerWeberSi`, `ZBLPot`, `MiePot`, `BornPot` and `D2Pot` widen an open axis by their cutoff, and a composite of such terms does the same.
- `simulationBox`: the server solves its equations in the cell, whatever `pbc` says. CPMD, CP2K and QMC servers do.
- `unsupported`: the calculator raises `CalculatorError`.
- `unknown`, which is also what an older server means by not naming the field: the calculator sends no flags and warns once that the server may count images across an open axis.

Without a full cell, the calculator makes a box that keeps the images of the structure apart, for every server.

The calculator reads the server capabilities when it connects, and again before each stress and before each call with an open axis in a full cell. An energy or a force takes one RPC round trip. It always provides `energy`, `free_energy` and `forces`. `free_energy` equals `energy`. It provides `stress` when the server potential reports that capability.

Stress uses ASE Voigt order, units and sign. It is available only for a fully periodic three-dimensional cell. A non-periodic cell raises `PropertyNotImplementedError`. A server potential without stress raises the same error. `Capabilities.periodic` records whether the potential applies periodic boundaries. `unsupported` means that it evaluates the atoms as an open molecule. A structure that `pbc` repeats along any axis then raises `CalculatorError`, because the server would return the energy of the molecule. Set `pbc` to false for a molecule in a box. When a server predates the field, the client reads the missing field as `unknown`. The calculator then requests stress on a fully periodic cell whenever the server reports the stress operation. Cell filters and barostats can use a stress-capable remote potential.

A request that includes stress uses `calculateStress`. Its reply also carries energy and forces. Energy, forces and stress therefore take one RPC round trip for one geometry. The calculator stores all three results in ASE's cache.

`calculate_many` takes a list of `Atoms`, which may differ in size, and returns one dict per frame with the energy and forces of single calls. It sends the requests without waiting for each reply, so many cheap frames pay for one round trip. `calculate_hvp_many` does the same for analytic Hessian-vector products, with one direction for each frame. Any server that serves single calls serves a batch.

### Annealing helper

`AnnealRunner` calls `anneal.global_optimize` and writes the best geometry back onto the atoms. It is not an `ase.optimize.Optimizer`. `AnnealOptimizer` is the old name and warns on construction.
