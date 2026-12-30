# LAMMPS

## LAMMPS

`pair_style rgpot` is a LAMMPS plugin that evaluates an rgpot potential and returns the energy, the forces and the global virial, and for LJ, Morse, ZBL, Born, Buckingham, SuttonChen, EAMTable, EMT and StillingerWeber the per-atom energy and virial. On several MPI ranks, a potential with a finite range and the staged evaluation of `rgpot/Staged.hpp` is evaluated by domain: each rank works on its own atoms, on the LAMMPS neighbour list. Other potentials see the whole periodic box on rank 0. It works under `fix nve`, `fix npt` and `fix box/relax` like a native style. `compute pe/atom` and `compute stress/atom` work with LJ, Morse, ZBL, Born, Buckingham, SuttonChen, EAMTable, EMT and StillingerWeber. `compute centroid/stress/atom` works for those potentials, except StillingerWeber with the angle term. It can use Lennard-Jones through its own coefficients, a library that exports `rgpot_engine_force`, or any potential in :doc:\`../reference/potential<sub>names</sub>\`. Native pair styles that evaluate the same kernels are listed in :doc:\`../reference/lammps<sub>parity</sub>\`.

### Build the plugin

A plugin has to be compiled against the same LAMMPS sources as the `lmp` that loads it. A conda-forge `liblammps` does not ship `pair.h`, and a plugin built from a different tree will not see the coefficient arrays the library checks.

Build LAMMPS with the PLUGIN package and shared libraries, with or without MPI. The plugin was tested against `stable_22Jul2025_update2` built with `-D PKG_PLUGIN=on -D PKG_MANYBODY=on -D BUILD_MPI=on -D BUILD_SHARED_LIBS=on` and Open MPI 5, and with Open MPI 4.1 and GCC 13. MANYBODY only provides the `eam/alloy` reference used by the tests. The plugin includes `mpi.h` through the LAMMPS headers, so the C++ compiler has to find the same MPI headers LAMMPS used. An MPI-less LAMMPS uses its own `STUBS` header: when `lmp -h` at `lammps_exe` reports the LAMMPS MPI STUBS, the build puts `src/STUBS` ahead of any system `mpi.h`, and the gather and scatter bind to the stubs in that `liblammps`. The tests with bonded atoms also need `-D PKG_MOLECULE=on` and skip without it. Like LAMMPS, the plugin is compiled with `OMPI_SKIP_MPICXX` and `MPICH_SKIP_MPICXX`, so the MPI C++ bindings of Open MPI 4 are not referenced.

Then configure rgpot with the LAMMPS source tree and binary:

``` bash
meson setup bld -Dwith_lammps=enabled \
    -Dlammps_src=$LAMMPS/src -Dlammps_exe=$PREFIX/bin/lmp \
    -Dwith_eam_table=true -Dwith_tests=true
meson compile -C bld
```

This builds `bld/engines/libpair_rgpot.so` and the helper `rgpot-eval`. The integer layout is `LAMMPS_SMALLBIG`, which the plugin compile flag repeats. `with_eam_table` is only needed for the `EAMTable` potential.

### Load it

``` lammps
plugin load libpair_rgpot.so
units metal
boundary p p p
atom_modify map array
pair_style rgpot 8.5
pair_coeff * * 0.0104 3.40
```

`pair_style rgpot cutoff [virial auto|fd] [mode auto|gather|domain]` takes the cutoff in Angstrom. It is the default cutoff of the potential. On the gather path it is also the ghost cutoff of the communication, and the style requests no neighbour list. On the domain path the cutoff of the potential sets the neighbour list and the ghosts (see MPI below). `virial` is described under pressure below and `mode` under MPI.

### pair<sub>coeff</sub> forms

All forms use `* *`; the style is set once for every type.

- `pair_coeff * * u0 psi` is the shifted Lennard-Jones potential `LJ`. `u0` is the well depth in eV and `psi` the zero crossing in Angstrom. It is truncated at the `pair_style` cutoff. It matches `pair_style lj/cut` with `pair_modify shift yes`.
- `pair_coeff * * engine /path/to/libengine.so [El ...]` dlopens an engine. The engine is a plugin such as Metatomic or the in-tree `liblj_engine.so`. The element words are optional; without them the engine sees the LAMMPS type numbers as atomic numbers.
- `pair_coeff * * Name [key value ...] El ...` builds an rgpot potential by name and maps each LAMMPS type to an element.

The names and their options are listed in :doc:\`../reference/potential<sub>names</sub>\`, which PLUMED's `RGPOT` shares. `cutoff` defaults to the `pair_style` cutoff. An unknown element symbol stops the run.

After the options comes one word per LAMMPS type: an element symbol, or `NULL` for a type the style should not see. The symbol sets the atomic number passed to the potential. `NULL` types are left out of the box the potential sees, so they are only useful under `pair_style hybrid/overlay`, where another style handles them.

``` lammps
pair_style rgpot 6.0
pair_coeff * * EAMTable file CuNi.eam.alloy Cu Ni
```

``` lammps
pair_style rgpot 7.0
pair_coeff * * SuttonChen preset platinum cutoff 7.0 Pt
```

### Units and boundaries

The style needs `units metal`; any other unit style stops at `init` with `pair_style rgpot needs units metal`. It needs atom IDs and `boundary p p p`. Orthogonal and triclinic boxes both work. The potential sees the true cell: rows `(xprd,0,0)`, `(xy,yprd,0)` and `(xz,yz,zprd)`, with positions wrapped into the box and shifted by `boxlo`.

A step whose energy or forces are not finite stops the run, for example with `pair_style rgpot: the forces are not finite`.

### MPI

The style has two ways to evaluate a step. `init` writes the one it uses to the screen and the log; these lines come from two runs:

``` example
pair_style rgpot: domain decomposition, cutoff 6.3943324, densities 1, reach 1
pair_style rgpot: gather on rank 0; the rgpot potential EMT declares no finite range
```

#### Gather

Every rank sends its own atoms (tag, atomic number, position) to rank 0. Rank 0 sorts them by tag, evaluates the whole box once, and sends each rank the forces on its atoms. The energy and the virial are tallied once, on rank 0. The result does not depend on the number of ranks or the domain decomposition.

The cost is that of a serial evaluation plus a gather and a scatter of all atoms every step. More ranks do not make the potential faster; they only spread the rest of the LAMMPS work. The atom count must fit in a 32-bit int.

Rank 0 hands the potential the atoms in tag order on every step, so a potential that keeps its own pair list (`LJ`, `Morse`, `SuttonChen`, `EAMTable` and the other potentials on `nlist::Neighbours`) reuses it across steps. The list holds the pairs within the cutoff plus the potential's skin, 1 Å for `LJ` and `EAMTable` (`skin` in `pair_coeff * * EAMTable ...`), and is kept while every atom stays within half the skin of where it was at the last build. That move is measured to the nearest periodic image, so the atoms that the gather wraps back into the box through a face keep the list. A new box, as under `fix npt`, `fix deform`, `change_box` or the strains of `virial fd`, or another atom count rebuilds it, except where the box is longer than the atoms by more than the range of the list on each side that changes. The list does not change the result: `EAMTable` with its skin gives the bits of `skin 0`, which rebuilds whenever an atom moves.

#### Domain

A potential can declare a finite range: its energy is a sum of site energies, and each site energy depends only on the atoms within the cutoff of that atom. For a pair potential the force on an atom then depends on the atoms within the cutoff. For a many-body potential such as EAM it also depends on the densities at those atoms, and so on atoms up to twice the cutoff away. `pair_style eam` does not widen its ghost shell for that. It sums the densities in one pass over its neighbour list, exchanges them between the ranks, and takes the forces in a second pass. The domain path runs every rgpot potential that has these two stages the same way (see the C++ interface under per-atom energy below).

| Name | Range | Densities per atom |
|----|----|----|
| `LJ`, `u0 psi`, `Morse`, `ZBL` | cutoff, pairwise, half list | 0 |
| `SuttonChen` | cutoff, if positive, half list | 1 |
| `EAMTable` | cutoff of the table, half list | 1 |
| `SWSi1985` | twice the cutoff, full list | 0 |
| `TersoffSi` | twice the silicon outer cutoff, full | 0 |

`init_one` returns `Locality::ghostReach()`. For a pair potential and a density potential that reach is one cutoff, and the style requests a half neighbour list. LAMMPS keeps the atoms within that reach plus the neighbour skin of a rank's atoms as ghosts, and rebuilds the list when an atom has moved half the skin. `SWSi1985` and `TersoffSi` set the reach to twice the cutoff and request the full list that `pair_sw` and `pair_tersoff` use. The style then requires `newton on`, because the force stage writes the copy's force for LAMMPS to reverse communicate. The kernel keeps pairs inside its own cutoff, so the longer list does not add interactions. On every step:

1.  The density stage adds the contribution of each listed pair to the densities of its atoms. Under `newton on` a pair with a ghost is listed on one rank only, which writes the ghost's share; reverse communication adds it to the owner.
2.  Forward communication copies the completed densities of each atom to its ghosts.
3.  The force stage takes the embedding energy $`F(\rho)`$ and its derivative $`F'(\rho)`$ of every atom, ghosts included, and adds the pair forces to the LAMMPS force array. Under `newton on` it also writes forces on ghosts, which LAMMPS returns to their owners as it does for any pair style.

A pair potential has no densities, so the style skips both exchanges and runs the force stage alone. A three-body kernel also has no densities. Its force stage evaluates owned centres on the full list and writes the forces on ghosts for the same reverse communication.

`pair_style eam` sends $`F'(\rho)`$ instead of $`\rho`$. Sending $`\rho`$ and taking $`F'`$ of the ghosts on every rank means a potential needs two stages, not a third one between the reverse and the forward exchange. The messages are the same size, one value per density and atom, and the extra work is one spline evaluation per ghost.

Energies and virials follow the convention of the native styles. A pair that one rank lists counts fully there. Under `newton off` a pair of an owned atom and a ghost is listed on both ranks, and each counts half. The site energy, $`F(\rho_i)`$ for EAM, counts on the rank that owns the atom. LAMMPS sums the energy and the virial over the ranks. A rank that owns no atoms still takes part in the exchanges.

Results agree with the gather path to rounding, not bit for bit: the sums run in another order.

#### Choosing the path

`mode auto`, the default, takes the domain path when all of these hold:

- the run has more than one rank;
- the potential is built by name or with `u0 psi`, not an engine;
- it declares a finite range;
- it has the density and force stages (`LJ`, `u0 psi`, `Morse`, `ZBL`, `SuttonChen`, `EAMTable`, `SWSi1985` and `TersoffSi` do);
- the virial is not `virial fd`, which strains the whole box.

`mode gather` always gathers. `mode domain` takes the domain path even on one rank, and stops at `init` when the potential cannot use it.

The gather path sees the periodic box, not the neighbour list, so it does not know which pairs LAMMPS keeps off that list. `mode auto` therefore takes the domain path on one rank too when

- the run is two dimensional (`dimension 2`), where LAMMPS has no images along z;
- `special_bonds` has a zero weight, the default, and the atom style has bonds, which a fix can add during the run;
- `neigh_modify exclude` covers a pair of atoms the style sees, or can cover one later because it names groups or molecules;
- under `pair_style hybrid` a later `pair_coeff` gives another style a pair of types the style sees.

When such a setting leaves out pairs of the style, `mode gather`, and `mode auto` with a potential that has no domain path, stop with the reason. They check it at `init` and each time LAMMPS builds its lists, because a fix can add bonds or molecules. An atom that a fix excludes from all others during the run is left out of the box. `fix gcmc` and `fix widom` do this under `full_energy` to get the energy of the box without that atom. Atoms of a `NULL` type do not count: a rigid molecule beside a metal can keep its `neigh_modify exclude` under `pair_style hybrid/overlay`. `pair_coeff I J none` between two types that the style sees also stops at `init`, because LAMMPS leaves such pairs on the list of a many-body style.

#### Timings

`engines/lammps/bench_pair_rgpot.py` times one `lmp` process per case under `mpirun -np N --bind-to core`. Each case is an fcc box at 300 K under NVE, with a warm-up run and then a timed run; the time is the LAMMPS loop time of the timed run. Lennard-Jones uses `lj/cut` at 8.5 Å with shifted energy, CuNi uses `eam/alloy`, and `rgpot` uses `LJ` and `EAMTable` with the same parameters. Strong scaling keeps the box; weak scaling adds 8 x 16 x 16 cells along x per rank.

The table is milliseconds per step, the median of 3 repeats, 100 steps for Lennard-Jones and 50 for CuNi. It was taken on an 8-core Intel Xeon virtual machine (one thread per core, AVX-512, 47 GB), with LAMMPS 22 Jul 2025 Update 2 built by GCC 13 and Open MPI 4.1.6, from

``` bash
python engines/lammps/bench_pair_rgpot.py --lmp lmp --plugin libpair_rgpot.so \
    --eam CppCore/tests/data/eam_table/CuNi.eam.alloy --repeats 3 --eam-steps 50
```

The one-rank `domain` column is `mode domain`; `mode auto` gathers there.

| Scaling | System | Atoms | Ranks | Native | Gather | Domain |
|---------|--------|-------|-------|--------|--------|--------|
| strong  | LJ     | 16384 | 1     | 8.38   | 15.10  | 8.27   |
| strong  | LJ     | 16384 | 2     | 4.30   | 15.34  | 4.20   |
| strong  | LJ     | 16384 | 4     | 2.21   | 15.44  | 2.16   |
| strong  | LJ     | 16384 | 8     | 1.16   | 15.76  | 1.14   |
| strong  | CuNi   | 32000 | 1     | 44.47  | 70.10  | 46.84  |
| strong  | CuNi   | 32000 | 2     | 24.09  | 71.17  | 24.95  |
| strong  | CuNi   | 32000 | 4     | 12.84  | 72.17  | 13.52  |
| strong  | CuNi   | 32000 | 8     | 7.14   | 74.70  | 7.06   |
| weak    | LJ     | 8192  | 1     | 4.24   | 7.66   | 4.16   |
| weak    | LJ     | 16384 | 2     | 4.33   | 15.53  | 4.52   |
| weak    | LJ     | 32768 | 4     | 4.65   | 30.80  | 4.54   |
| weak    | LJ     | 65536 | 8     | 4.56   | 63.17  | 4.64   |
| weak    | CuNi   | 8192  | 1     | 13.19  | 19.11  | 13.27  |
| weak    | CuNi   | 16384 | 2     | 13.10  | 40.88  | 13.42  |
| weak    | CuNi   | 32768 | 4     | 12.82  | 74.91  | 15.00  |
| weak    | CuNi   | 65536 | 8     | 15.70  | 151.82 | 13.91  |

The three repeats of a case differ by up to 28 % (largest minus smallest, over the median), most on 8 ranks, where every core runs a rank, and up to 15 % on the gather path. Columns closer than that are within the noise.

The domain path runs on the neighbour list of LAMMPS, as the native styles do, and its time follows theirs. Lennard-Jones takes the time of `lj/cut` on every rank count, and under weak scaling stays between 4.1 and 4.7 ms per step from 8192 to 65536 atoms. CuNi takes up to 17 % longer than `eam/alloy` on four ranks or fewer, 46.84 against 44.47 ms on one rank. The stages check every pair for coincident atoms and for types the table lacks, which `eam/alloy` does not. The force stage also takes $`F'(\rho)`$ of the 26825 ghosts, which `eam/alloy` receives from their owners. A perf profile of the one-rank run puts 92 % of the samples in the two stages; mapping the atom types to the elements of the table takes 0.12 %.

The gather path does not get faster with ranks: rank 0 evaluates the whole box while the other ranks wait, so its time depends on the atom count alone, and under weak scaling it doubles with the atoms. The potential keeps its own pair list across steps (see Gather above). In the one-rank strong runs, `LJ` built its list in 3 of 112 calls and `EAMTable` in 1 of 62. A perf profile puts 86 % of the `EAMTable` samples in the EAM sums and 8 % in the list build; for `LJ` it is 64 % in the pair sum and 24 % in the builds.

While a wrapped atom still rebuilt the list, and `EAMTable` built a list with no skin on every call, the gather path was about five times slower. The same machine and command, with `--ranks 1 2 4 --scaling strong`, gave the gather path 83.46, 78.53 and 83.68 ms per Lennard-Jones step on 1, 2 and 4 ranks before, and 15.22, 15.65 and 15.81 ms after. For CuNi they were 338.63, 360.29 and 370.46 ms before, and 70.74, 72.93 and 78.70 ms after. Before, the one-rank `EAMTable` profile had 79.5 % of its samples in the list build (72.6 % in its scan, 5.4 % in sorting its rows, 1.6 % in counting its candidates) and 16 % in the EAM sums. `LJ` rebuilt its list in 40 of 112 calls: the gather wraps every atom into the box, and each atom that crossed a face looked as if it had moved a box length.

The CuNi deck sets both masses to 60. `eam/alloy` replaces them in `pair_coeff` with the masses in the potential file, so the native CuNi runs follow another trajectory than the `rgpot` runs and end at another energy. The cost of a step does not depend on the masses.

### Pressure, NPT and box relaxation

The style fills the global virial in the LAMMPS order `xx yy zz xy xz yz`, in eV, as $`W = -V\sigma`$. The plugin sets `compute_stress` only on a step where LAMMPS wants the global virial, not when that virial is the strain difference, and only from a potential whose `caps().stress` is set. A per-atom virial buffer is passed whenever LAMMPS asks for a per-atom virial. That buffer does not set `compute_stress`. With `virial fd` the global virial is the strain difference and the per-atom virial stays analytic. On the domain path `StageTally::stress` is set for a global or per-atom virial when the potential advertises stress. The strain difference is not a domain step. When the potential does not advertise stress, `mode domain` errors at `init`, as it does for any potential that cannot use that path. Only `mode auto` falls back to the gather path. When the potential returns a stress, that stress is the global virial. Otherwise, and always with `pair_style rgpot cutoff virial fd`, each component is a central difference of the energy under a strain of $`10^{-5}`$ applied to the cell and the positions. That costs twelve extra evaluations of the box on every step that needs the virial, which under NPT or `box/relax` is every step. On the gather path, the engine form and the potentials that do not advertise stress, such as XTB, take the strain-difference path. `compute pressure`, `thermo_style` pressure columns, `fix npt` and `fix box/relax` then work unchanged.

### Per-atom energy and virial

`compute pe/atom` and `compute stress/atom` work with the potentials that split their energy and virial over the atoms. `compute centroid/stress/atom` works for the same potentials, except one with an angle term:

| Name | Per-atom energy |
|----|----|
| `LJ`, `u0 psi`, `Morse`, `ZBL`, `Born` | half of each pair term |
| `Buckingham` | half of each pair term |
| `StillingerWeber` | half of each pair term and a third of each angle term |
| `SuttonChen` | $`-\epsilon c \sqrt{\rho_i}`$ plus half of each pair term |
| `EAMTable` | $`F_a(\rho_i)`$ plus half of each $`\phi_{ab}`$ |
| `EMT` | `Ec + Eas - E0` on that atom |

The per-atom virial of every pair, with the force on atom $`i`$ equal to $`f\,\mathbf{d}`$ for $`\mathbf{d} = \mathbf{r}_i - \mathbf{r}_j`$, is $`f\,\mathbf{d}\otimes\mathbf{d}/2`$ on each atom. For EAM $`f`$ includes the embedding derivatives, so the split is that of `pair_style eam`, `eam/alloy` and `eam/fs`. For `LJ`, `Morse`, `Born`, `Buckingham`, `SuttonChen` and `EAMTable` every force is a central pair force, so the centroid stress is the same tensor. With the angle term, `StillingerWeber` leaves `compute centroid/stress/atom` unavailable. `threebody 0` keeps the centroid stress, and it is then the virial.

On the gather path rank 0 fills the per-atom arrays on the gathered box and they are scattered by tag like the forces. On the domain path, `LJ`, `Morse`, `SuttonChen` and `EAMTable` fill them in the force stage with the same split, and under `newton on` LAMMPS adds the halves written to ghosts to their owners. Either way they do not depend on the number of ranks. They sum to the energy and to the global virial. With `virial fd` the global virial is the strain difference while the per-atom virial stays analytic, so the two agree only to the accuracy of the difference. `Born` and `Buckingham` have a finite range and no staged evaluation, so `mode domain` stops for them and `mode auto` gathers.

`EMT` fills `pe/atom` and `stress/atom` from `EMTPot::forcePerAtom`. The energy of an atom is its own `Ec + Eas - E0`. `EMTPot` copies that value from `EMT::GetPotentialEnergies`, which returns `Ec + Eas - E0` because `subtractE0` stays true. The virial is the negation of that atom's share of the strain derivative. `EMTPot` recovers the share by multiplying each component from `EMT::GetStresses` by 4.1887902048 times the cube of that element's `seq`, which undoes the atomic-volume division in that function, and then negates the component. The per-atom virials sum to minus the cell volume times the stress. The plugin sets `centroidstressflag` to `CENTROID_SAME` for a potential with a per-atom virial and no angle term, `EMT` included. `compute centroid/stress/atom` therefore returns the six components of `stress/atom` and then `yx`, `zx` and `zy` copied from `xy`, `xz` and `yz`. The copy is exact because the EMT contributions are central forces. Each contribution adds the scalar times the bond vector on one atom and the opposite vector on the other, and puts half of that scalar times the outer product of the bond vector on each atom. `CENTROID_SAME` is exact for EMT. The plugin does not accumulate a separate centroid stress. `EMT` declares no finite range, so `mode domain` stops for it and `mode auto` gathers.

The engine form and the other potentials (`SWSi1985`, `TersoffSi`, `EAMCell` and the Fortran potentials) have no per-atom split. A per-atom request with them stops the run with an error that names the potential, for example `pair_style rgpot: the rgpot potential TersoffSi has no per-atom energy or virial`.

In C++ the split is the non-virtual member `forcePerAtom(const ForceInput &, ForceOut *, const PerAtomOut &)` of `BornPot`, `BuckinghamPot`, `EAMTablePot`, `EMTPot`, `LJClusterPot`, `LJPot`, `MorsePot`, `StillingerWeberPot`, `SuttonChenPot` and `ZBLPot`. It fills the `ForceOut` as `forceImpl` does and writes `PerAtomOut::energy` (one per atom) and `PerAtomOut::virial` (six per atom, `xx yy zz yz xz xy`, summing to $`-V\sigma`$); either pointer may be null. The concept `rgpot::PerAtomPotential` in `rgpot/PerAtom.hpp` tells whether a potential type has it.

The range is the non-virtual member `Locality locality() const noexcept` of `LJPot`, `MorsePot`, `ZBLPot`, `BornPot`, `BuckinghamPot`, `SuttonChenPot`, `EAMTablePot`, `StillingerWeberPot`, `StillingerWeberSi` and `TersoffSiC`, in `rgpot/Locality.hpp`. `Locality::cutoff` is the range of a site energy in the potential's length unit, 0 when there is none, and `Locality::pairwise` is set when every energy term is a function of one pair distance. `Locality::full` asks for a full neighbour list, and `Locality::reach` is the number of cutoffs of ghosts. `Locality::ghostReach()` is that product. `Locality::forceRange()` is the cutoff for a pairwise potential and twice it otherwise. `Locality::densities` is the number of densities per atom that the stages below exchange, 0 for a pairwise potential and for `StillingerWeberSi` and `TersoffSiC`. The concept `rgpot::LocalPotential` tells whether a potential type declares one, and `rgpot::spec::Built::locality` carries it for a potential built by name.

The stages are the non-virtual members `densityStage` and `forceStage` of the same classes, in `rgpot/Staged.hpp`; :doc:\`../reference/cpp<sub>potentials</sub>\` gives their signatures. `HalfList` is a host's neighbour list over its own atoms and their copies, in the layout of a LAMMPS `NeighList`, with or without `newton`. The host zeroes the densities and runs the density stage. It then completes them: with `newton` it adds the entries of the copies to their owners, and it copies the values of each owner to its copies. The force stage adds the forces, and the host's share of the energy and virial and the per-atom split go to a `StageTally` when one is passed. The concept `rgpot::StagedPotential` tells whether a potential type has the stages, and `rgpot::spec::Built::densityStage` and `forceStage` carry them for a potential built by name. Like `forcePerAtom`, the range and the stages add no virtual function and no field to `PotCaps`, so the C++ layout stamp of `librgpot` does not change. The engine C interface (`RgpotEngineCaps`) has no range field: an engine has no stages, so the domain path could not use one.

### Tests

The meson test `lammps_lj` runs LAMMPS `pair_style lj/cut` with `pair_modify shift yes` on a dimer and compares the energy and the forces with `rgpot-lj`.

With `lammps_exe` set and pytest installed, the test `lammps_pair_rgpot` runs. It drives `engines/lammps/test_pair_rgpot.py` against that binary. The numbers below are from one run; the tests assert looser bounds.

- Jiggled fcc Lennard-Jones against `lj/cut` with shifted energy. The parameters are $`u_0 = 0.0104`$ eV, $`\psi = 3.40`$ Å and an 8.5 Å cutoff. In orthogonal and triclinic cells the energies agree within 5e-14 eV. The forces agree within 3e-15 eV/Å. All six pressure components agree within 7e-12 bar. With `virial fd` the pressure is within 8e-6 bar.
- A finite-difference strain derivative of the LAMMPS energy gives the same pressure within 2e-5 bar.
- CuNi through `EAMTable`, mapping Cu and Ni, against native `eam/alloy`. The energy agrees within 7e-12 eV and the forces within 3e-14 eV/Å. The pressure agrees within 3e-10 bar. Against `rgpot-eval` on the same box the energy agrees within 7e-13 eV.
- Pt with `SuttonChen` and `Morse`: pressure within 2e-10 bar of `rgpot-eval`.
- Lennard-Jones and CuNi after 20 NVE steps under `mpirun -np 1, 2, 4`. `mode auto` gathers on one rank and takes the domain path on two and four. Energies agree within 6e-12 eV and forces by tag within 4e-14 eV/Å. The pressure agrees within 3e-10 bar. These cases need an MPI `lmp` and skip against a serial one.
- `fix box/relax` from a strained fcc cell, iso and with a 0.25 triclinic tilt. It finds $`a = 5.26865164`$ Å, as `lj/cut` and the analytic lattice sum do.
- The engine form with `liblj_engine.so` uses the finite-difference virial. Its pressure is within 3e-7 bar of the named LJ and its analytic stress.
- EMT Cu advertises stress, so the plugin requests it and the pressure is $`-\sigma`$ as `rgpot-eval` prints it. `test_global_virial_comes_from_the_requested_stress` asserts `dp < 1e-9 * max(1.0, max(abs(p) for p in virial_p))` on a compressed cell. With `virial fd` the pressure is within 7e-6 bar of an independent difference from `rgpot-eval`.
- A `NULL` type under `hybrid/overlay` with `lj/cut` matches `lj/cut` alone, on two ranks, on both paths and with `newton on` and `off`.
- `compute pe/atom` and `compute stress/atom` against `lj/cut` and `eam/alloy`. Atoms are compared in tag order, in both cell shapes, on 1, 2 and 4 ranks. Lennard-Jones per-atom energies agree within 2e-16 eV. Its per-atom stress agrees within 3e-9 bar Å<sup>3</sup> of values up to 9e4. CuNi per-atom energies agree within 2e-14 eV. Its per-atom stress agrees within 3e-8 bar Å<sup>3</sup> of values up to 2e6. On two and four ranks, where `mode auto` takes the domain path, the CuNi per-atom energies equal those of `eam/alloy` to the last bit. `Morse` is checked against `pair_style morse` with `pair_modify shift yes`. It agrees within 9e-15 eV and 9e-8 bar Å<sup>3</sup> of 3.5e6.
- The per-atom energies sum to the energy within 2e-13 eV for Lennard-Jones. The bound is 2e-11 eV for CuNi, `SuttonChen` and `Morse`. The per-atom stress sums to $`-PV`$ within 1e-13 of its largest component. `centroid/stress/atom` equals `stress/atom`. With the angle term, `StillingerWeber` leaves that compute unavailable. `threebody 0` keeps it.
- EMT Cu on a jiggled triclinic cell. `pe/atom` sums to the energy exactly. `stress/atom` sums to $`-PV`$ within 3e-8 bar Å<sup>3</sup> of a component of 7.4e7. `centroid/stress/atom` equals `stress/atom`.
- Other units, free boundaries, per-atom requests with `TersoffSi` or an engine, unknown names and unknown symbols each stop with an error.
- The domain path against the gather path and the native style, with `newton on` and `off`. Lennard-Jones against `lj/cut` and CuNi against `eam/alloy`, orthogonal and triclinic, on 1, 2 and 4 ranks, with `processors * 1 1`. One set keeps every atom. The other keeps the atoms in the lower 43 % of the box along x, so the upper ranks own none; the test checks that one rank owns none. `Morse` against `pair_style morse` and `SuttonChen` against the gather path run on that set in the triclinic cell. Energy, forces, pressure, `pe/atom` and `stress/atom` are compared. Against the gather path the domain path is within 1.3e-11 eV in the energy and 3e-10 bar in the pressure, and against the native styles within 2.1e-11 eV and 2.3e-10 bar. Its forces are within 7e-14 eV/Å of the gather path and 2.1e-15 eV/Å of the native styles. Per-atom energies agree within 2e-14 eV. Per-atom stress agrees within 3e-8 bar Å<sup>3</sup> of values up to 7.4e6.
- 200 NVE steps from 1200 K on four ranks, triclinic, with `newton on` and `off` and a 0.5 Å skin, so that LAMMPS rebuilds the lists 9 to 11 times. The domain path follows the gather path within 2e-14 Å in the positions. Energies agree within 3e-12 eV and forces within 2e-13 eV/Å.
- 120 NVE steps from 1200 K on the gather path, on one and two ranks, with a `change_box` between runs and 20 steps of `fix deform`, so that atoms wrap through the faces, move past the 1 Å skin of the potential's own list, and the box changes. `EAMTable` with its default skin gives the energy, forces, positions and pressure of `skin 0` to the bit. `LJ` follows the domain path within 4e-14 Å in the positions, 9e-14 eV/Å in the forces and 9e-11 bar in the pressure.
- Two dimensional, bonded and excluded atoms (`neigh_modify exclude` by group, type and molecule) against `lj/cut`, on one and two ranks. The energy agrees within 4e-15 eV and the forces within 8e-17 eV/Å.
- The log names the path `mode auto` takes and why, on one rank and on two. For `SuttonChen` with a 7 Å cutoff the ghosts reach 9 Å, the cutoff plus the skin. `mode domain` stops with an error for `EMT`.
- `LocalityTest` (C++) evaluates half of a periodic box with every image within the force range in a padded box. The owned atoms keep the periodic forces, site energies and per-atom virials within 1e-12 relative, for LJ, Morse, SuttonChen and EAMTable. With only one cutoff of images, EAM forces differ, which is why its force range is twice the cutoff.
- `StagedTest` (C++) splits a periodic box into one to three slabs and adds a host that owns no atoms. Each host holds the images within the cutoff and a 1 Å skin as copies, and builds a half list as LAMMPS does, with `newton` on and off, in shuffled order and with marked entries. The two stages with the exchange between them give the owned atoms the forces, site energies and per-atom virials of the whole box within 1e-12 relative, and the tallies of the hosts add up to its energy and virial within 1e-12, for LJ, Morse, SuttonChen and EAMTable, orthogonal and triclinic. Without the exchange, Sutton-Chen forces near a slab boundary are off by more than 1e-3 of the largest force.
- `Staged3BodyTest` (C++) splits periodic silicon and silicon carbide cells into 2, 4 and 8 slabs, and adds a triclinic cell and a slab thinner than two cutoffs. Each host holds the images within twice the cutoff plus a skin, and builds a full list with `nlist::build`. Summing the owned energies and reverse summing the forces on the copies matches `forceImpl` to a relative tolerance of 1e-10 for `StillingerWeberSi` and `TersoffSiC`.

### Limitations

- Engines and potentials without a finite range or the two stages are evaluated on rank 0 alone; see the MPI section.
- On one rank `mode auto` gathers, although the domain path is faster there for the potentials that have it (see the timings); `mode domain` selects it.
- Per-atom energy and virial only for `LJ`, `Morse`, `Born`, `Buckingham`, `SuttonChen`, `EAMTable`, `EMT` and `StillingerWeber`; see the per-atom section.
- `units metal` and `boundary p p p` only.
- A `special_bonds` weight between 0 and 1 is not applied, as in the many-body styles of LAMMPS: such a pair counts in full. The same holds for a zero weight that LAMMPS leaves to the pair style, as it does with a KSpace solver or when only one of the LJ and Coulomb weights is 0.
- The bonds are read at `init`, so a bond that `fix bond/create` makes during a run on the gather path counts from the next `run`.
- On the gather path a new box rebuilds the potential's pair list, so under `fix npt`, `fix box/relax` or `fix deform` it is built on every step.
- The finite-difference virial is only as smooth as the potential's energy. Changing the strain step around $`10^{-5}`$ moved that difference by tens of bar.
- `single` is not provided, so `pair_write` and `compute pair/local` do not work.
- `SWSi1985`, `TersoffSi`, `EAMCell` and the Fortran potentials are accepted but are not covered by the LAMMPS tests.

### Public constructor

`rgpot_lammps_potential` is the entry a caller uses. The plugin stays the backend: the constructor dlopens `liblammps_engine.so` or `liblj_engine.so` and calls `rgpot_engine_force`. `u0`, `cutoff` and `psi` are the host units, eV and Angstrom. `rgpot_external_potential_energy_forces` writes the energy and the forces. `rgpot_external_potential_free` releases the potential. The dimer in `engines/compare_geom.txt` is -0.3203213355 eV.

``` c
#include "rgpot/ExternalPot/external_potentials.h"

char err[256];
rgpot_external_potential *pot = rgpot_lammps_potential(
    "liblj_engine.so", 1.0, 8.0, 1.0, err, sizeof err);
double xyz[6] = {0, 0, 0, 1.5, 0, 0};
int z[2] = {1, 1};
double box[9] = {20, 0, 0, 0, 20, 0, 0, 0, 20};
double forces[6], energy;
rgpot_external_potential_energy_forces(pot, xyz, z, 2, box, forces, &energy,
                                       err, sizeof err);
rgpot_external_potential_free(pot);
```

``` python
import numpy as np
import rgpot

pot = rgpot.rgpot_lammps_potential(1.0, 8.0, 1.0, engine_path="liblj_engine.so")
energy, forces, variance = pot(
    np.array([[0.0, 0.0, 0.0], [1.5, 0.0, 0.0]]),
    [1, 1],
    np.diag([20.0, 20.0, 20.0]),
)
```

``` cpp
rgpot::ExternalLjConfig cfg;
cfg.u0 = 1.0;
cfg.cutoff = 8.0;
cfg.psi = 1.0;
cfg.engine_path = "liblj_engine.so";
auto pot = rgpot::rgpot_lammps_potential(cfg);
```

#### Lammpc-backed LAMMPS (\`pair<sub>style</sub>\` and \`pair<sub>coeff</sub>\` from \`LammpsParams\`)

The same `LammpsPot` type also has a lammpc-backed path for full LAMMPS `pair_style` support (for example `eam/alloy`, `tersoff`, `snap`, `meam`, `reaxff`). The constructor takes a flat `PotentialConfig` message with the `lammps` arm, keeps one lammpc session, and evaluates through `lammpc_session_calculate_result`.

``` python
import rgpot

# config_bytes must encode PotentialConfig{ lammps = LammpsParams{...} }.
pot = rgpot.rgpot_lammps_potential(config_bytes, engine_path="liblammpc.so")
```

``` c
rgpot_external_potential *pot = rgpot_lammpc_potential(
    "liblammpc.so", config_bytes, config_size, err, sizeof err);
```
