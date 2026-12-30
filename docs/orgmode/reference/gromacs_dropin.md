# GROMACS QM/MM drop-in reference

## GROMACS QM/MM drop-in reference

`librgpot_gromacs` implements the C API of the CP2K library, which GROMACS calls for its QM group when built with `-DGMX_CP2K=ON`. The steps are in [GROMACS QM/MM drop-in](../howto/engine-gromacs-qmmm.md), and why it implements the CP2K interface is in [GROMACS QM/MM through the CP2K interface](../explanation/gromacs-qmmm.md).

### The `&RGPOT` section

The run uses `qmmm-cp2k-qmmethod = INPUT` and a `-qmi` file with an `&RGPOT` section. The keys `grompp` checks stay as CP2K has them. The `&RGPOT` keys are:

| Key                   | Value                                               |
|-----------------------|-----------------------------------------------------|
| `POTENTIAL` Name      | a name from :doc:\`potential<sub>names</sub>\`      |
| `OPTIONS` key value … | its options in Angstrom and eV; may repeat          |
| `ENGINE` path         | an `rgpot_engine_*` library, instead of `POTENTIAL` |
| `CONFIG` path         | the engine's Cap'n Proto parameters message         |
| `CELL` value          | PERIODIC, XY or NONE: see Units and cell            |
| `EMBEDDING` NONE      | accept charged MM atoms that do not act on QM atoms |

Exactly one of `POTENTIAL` and `ENGINE` is required. `OPTIONS` go with `POTENTIAL` and `CONFIG` with `ENGINE`. An engine's configuration is the flat message the engine ABI takes.

### Atoms, charge and multiplicity

`mdrun` writes the PDB file itself and passes its name in place of `COORD_FILE_NAME`. The PDB file gives each atom its element and marks it QM or MM. Only QM atoms are passed to the potential; MM atoms get zero force from it and keep whatever the GROMACS force field gives them. `grompp` already removes the QM-QM nonbonded pairs and bonded terms, so the QM region interacts only through rgpot. A `POTENTIAL` needs `CHARGE 0` and `MULTIPLICITY 1`. An `ENGINE` keeps a spin its `CONFIG` set explicitly when the qmi `MULTIPLICITY` is 1, the value `grompp` writes unless it is changed. That covers `CHARGE -1` with `MULTIPLICITY 1` as well as the default pair `CHARGE 0` and `MULTIPLICITY 1`. `rgpot_engine_set_charge_spin` takes the charge and the spin together and the ABI has no getter, so the drop-in reads that spin back out of the `CONFIG` message it already loaded. A `CHARGE` other than 0 is applied with the configured spin. The default pair is left on the `CONFIG`, so the call is skipped and the configured spin stays. Only a `MULTIPLICITY` other than 1 replaces the spin, and it is sent with the qmi charge. When the `CONFIG` leaves the spin at its schema default, the qmi charge and multiplicity are both applied. A spin the `CONFIG` sets below the least its engine accepts is refused at start-up and never rewritten: 0 is valid for `uma`, and `metatomic`, `skala` and `nwchem` need 1 or more. When the engine lacks `rgpot_engine_set_charge_spin` or the call returns 3, a charge other than 0 or a multiplicity other than 1 is refused and the file needs `CHARGE 0` and `MULTIPLICITY 1`.

### Errors

Nothing can be returned through the libcp2k API, so every error stops `mdrun` with status 1. The message starts with `rgpot-gromacs:` on standard error and is repeated in the `md_cp2k.out` file GROMACS names. Examples are an unknown potential or option, a missing `&RGPOT` section (as with a generated method such as `PBE`), a QM atom without an element, a `&LINK` section, a charged MM atom without `EMBEDDING NONE`, and a failed or non-finite evaluation at any step.

### Units and cell

GROMACS sends positions in Bohr and takes energies and forces in atomic units. It converts them with the constants of its `units.h`, which `qmmm_units.hpp` copies expression for expression. So GROMACS reports the rgpot energy times 96.48533212331002 kJ/mol per eV and the forces times 964.8533212331002 kJ/(mol nm) per eV/Angstrom, up to rounding.

With a periodic potential and `pbc = xyz`, the default is `CELL PERIODIC`: each step the QM atoms are wrapped into the GROMACS box, which goes to the potential as the cell, triclinic or not. GROMACS 2024 and 2025 send the box transposed and 2026 does not; a GROMACS box is lower triangular, so the library tells the two apart from the zeros. A run with `pbc = xy` and two walls needs `CELL XY`. GROMACS does not tell the library which `pbc` it uses, so with the default the slab interacts with its own images along z, without an error. `CELL XY` keeps the first two vectors of the box and gives the potential a third one along z, of at least 100 Angstrom and of twice the height of the QM atoms plus the cutoff plus 10 Angstrom. `CELL NONE`, the default for a potential with free boundaries, takes the QM region as isolated. The first step makes a region split by the box whole: it grows from the first QM atom, and each time the atom closest to one already placed joins at its nearest image. Every link of the region has to be shorter than the gap between the region and its own image; otherwise the wrong image can join. After that each QM atom stays at the image nearest its previous position, whatever the shape of the box. When an atom lies further from there than an eighth of the least width of the box, as between the frames of `mdrun -rerun`, the region is made whole again. The region is centred in a cube with sides of at least 100 Angstrom and of twice the region's extent plus the cutoff plus 10 Angstrom.

### Limits

- No virial: pressure, NPT and `gmx energy` pressure terms exclude rgpot.
- No electrostatic embedding: MM charges do not act on the QM region, and no link atoms, so the QM group must be whole molecules or a whole crystal.
- One thread-MPI rank (`-ntmpi 1`); OpenMP threads are fine. `cp2k_create_force_env_comm` stops with an error.
- GROMACS main reads `cp2k_get_version` into a buffer of 100 bytes and logs the reported version on its CP2K support line. A non-empty report is logged as enabled, with the report in parentheses. `RGPOT_HOST_RELEASE` set to `1` makes that line read `enabled (CP2K version 2026.1)`. A lib-MPI build, compiled with `GMX_LIB_MPI`, checks the line before it creates the force environment, including a run of one rank. `disabled` does not require `MPI_THREAD_MULTIPLE`. `enabled (CP2K version 2026.1)` does not require it. A recognized release matches `enabled (CP2K version <major>.<minor>)`, optionally with `.<patch>` after the minor, and either form may end with a space and the marker `(Development Version)` before the closing parenthesis. Such a release does not require `MPI_THREAD_MULTIPLE` except when the major is 2027 or later, the version is 2026 with a minor above 2, or the version is 2026.2 with that development marker. The 2026.2 development marker requires `MPI_THREAD_MULTIPLE` with a patch component as well, so `2026.2.1 (Development Version)` requires it. Unrecognized text requires `MPI_THREAD_MULTIPLE`, including `2026.1-dev`. Every other line requires `MPI_THREAD_MULTIPLE`, including the default `enabled (rgpot <version>)`. The released sources checked, GROMACS 2024.6, 2025.5 and 2026.4, do not apply this check. The library still does not call MPI.
- Tested with double-precision GROMACS only.
- The shim wraps atoms every step, as the LAMMPS pair style does. A kernel whose neighbour list has a Verlet skin rebuilds it whenever an atom crosses a cell face, so the cost per MD step exceeds that of repeated calls on one geometry; the benchmark in [GROMACS QM/MM drop-in](../howto/engine-gromacs-qmmm.md) measures both.

### C API

`engines/gromacs/libcp2k.h` declares the functions with CP2K's signatures (`cp2k/src/start/libcp2k.h`), leaving out those GROMACS does not call. `engines/gromacs/rgpot_gromacs.cpp` implements them. Positions and cells are in Bohr, energies in Hartree and forces in Hartree/Bohr, as in CP2K. Every `n_el` is three values per atom of the PDB file, QM and MM, in its order. A call that fails stops `mdrun` as described under Errors.

#### `force_env_t`

Inputs  
none; an `int` handle.

Units  
none.

Outputs  
`cp2k_create_force_env` returns handles 1 to 16, one per live force environment of the process.

Errors  
a handle that names no live force environment stops `mdrun` with `<function>: no force environment <handle>`.

#### `cp2k_get_version`

``` c
void cp2k_get_version(char *version_str, int str_length);
```

Inputs  
`version_str`, a buffer of `str_length` bytes. `RGPOT_HOST_RELEASE` is read from the environment on each call.

Units  
none.

Outputs  
`rgpot <version>` by default, cut to fit and NUL-terminated. `<version>` is the Meson project version `librgpot_gromacs` was built from. When `RGPOT_HOST_RELEASE` is exactly `1`, the text is `CP2K version 2026.1`. GROMACS main logs the reported version on its CP2K support line, so that value makes the line read `enabled (CP2K version 2026.1)`. Any other value, including an empty value, keeps the default text. The stored energy, in Hartree, and the stored forces, in Hartree/Bohr, do not depend on this choice.

Errors  
none. A null buffer or a length of zero or less writes nothing.

#### `cp2k_init`

``` c
void cp2k_init(void);
```

Inputs  
none.

Units  
none.

Outputs  
none; the call does nothing.

Errors  
none.

#### `cp2k_init_without_mpi`

``` c
void cp2k_init_without_mpi(void);
```

Inputs  
none.

Units  
none.

Outputs  
none; the call does nothing.

Errors  
none.

#### `cp2k_finalize`

``` c
void cp2k_finalize(void);
```

Inputs  
none.

Units  
none.

Outputs  
none; the call does nothing.

Errors  
none.

#### `cp2k_finalize_without_mpi`

``` c
void cp2k_finalize_without_mpi(void);
```

Inputs  
none.

Units  
none.

Outputs  
none; the call does nothing.

Errors  
none.

#### `cp2k_create_force_env`

``` c
void cp2k_create_force_env(force_env_t *new_force_env, const char *input_file_path,
                           const char *output_file_path);
```

Inputs  
`input_file_path`, the CP2K input `mdrun` writes from the `-qmi` file; `output_file_path`, the log file, or NULL or empty for none.

Units  
none.

Outputs  
`*new_force_env`, a new handle. The `&RGPOT` section selects the potential or engine, which is opened here, and the PDB file the input names gives the atoms. The log file gets the library version, the backend, the atom counts, the energy of the first step in eV and, when the force environment is destroyed, the number of evaluations.

Errors  
more than 16 live force environments, a null or empty `input_file_path`, an input or PDB file that does not parse, a backend that does not open, a charge or multiplicity the backend does not take, `CELL PERIODIC` or `CELL XY` with a backend that has free boundaries, and charged MM atoms without `EMBEDDING NONE`.

#### `cp2k_create_force_env_comm`

``` c
void cp2k_create_force_env_comm(force_env_t *new_force_env, const char *input_file_path,
                                const char *output_file_path, int mpi_comm);
```

Inputs  
as `cp2k_create_force_env`, and `mpi_comm`, a Fortran MPI communicator.

Units  
none.

Outputs  
none.

Errors  
always stops `mdrun`, with a message asking for a thread-MPI GROMACS with one rank (`-ntmpi 1`).

#### `cp2k_destroy_force_env`

``` c
void cp2k_destroy_force_env(force_env_t force_env);
```

Inputs  
`force_env`, a handle.

Units  
none.

Outputs  
none; the engine object is destroyed, the log file closed and the handle freed. An engine library stays loaded, because a tensor runtime keeps process-wide state.

Errors  
an unknown handle, as under `force_env_t`.

#### `cp2k_set_positions`

``` c
void cp2k_set_positions(force_env_t force_env, const double *new_pos, int n_el);
```

Inputs  
`force_env`; `new_pos`, `n_el` coordinates of every QM and MM atom.

Units  
Bohr.

Outputs  
none; the positions are kept for the next evaluation.

Errors  
an unknown handle, or an `n_el` other than three times the atoms of the PDB file.

#### `cp2k_set_cell`

``` c
void cp2k_set_cell(force_env_t force_env, const double *new_cell);
```

Inputs  
`force_env`; `new_cell`, nine values, the GROMACS box row by row from GROMACS 2026 and transposed from 2024 and 2025.

Units  
Bohr.

Outputs  
none; the box rows are kept for the next evaluation. A cell of zeros counts as no box.

Errors  
an unknown handle, or a cell that is neither lower nor upper triangular.

#### `cp2k_get_natom`

``` c
void cp2k_get_natom(force_env_t force_env, int *natom);
```

Inputs  
`force_env`; `natom`, where the count goes.

Units  
none.

Outputs  
`*natom`, the number of atoms in the PDB file, QM and MM.

Errors  
an unknown handle.

#### `cp2k_get_positions`

``` c
void cp2k_get_positions(force_env_t force_env, double *pos, int n_el);
```

Inputs  
`force_env`; `pos`, a buffer of `n_el` doubles.

Units  
Bohr.

Outputs  
the positions of the last `cp2k_set_positions`, unchanged, because the library moves no atom.

Errors  
an unknown handle, or a wrong `n_el`.

#### `cp2k_get_forces`

``` c
void cp2k_get_forces(force_env_t force_env, double *force, int n_el);
```

Inputs  
`force_env`; `force`, a buffer of `n_el` doubles.

Units  
Hartree/Bohr.

Outputs  
the forces of the last evaluation on every atom; MM atoms get zero.

Errors  
an unknown handle, a wrong `n_el`, or a call before the first evaluation.

#### `cp2k_get_potential_energy`

``` c
void cp2k_get_potential_energy(force_env_t force_env, double *e_pot);
```

Inputs  
`force_env`; `e_pot`, where the energy goes.

Units  
Hartree.

Outputs  
`*e_pot`, the energy of the last evaluation.

Errors  
an unknown handle, or a call before the first evaluation.

#### `cp2k_calc_energy_force`

``` c
void cp2k_calc_energy_force(force_env_t force_env);
```

Inputs  
`force_env`.

Units  
positions and cell in Bohr in, the stored energy in Hartree and forces in Hartree/Bohr; the potential itself sees Angstrom and returns eV.

Outputs  
none; one rgpot evaluation of the QM atoms, with the cell chosen as under Units and cell.

Errors  
an unknown handle, a call before `cp2k_set_positions`, a singular box, `CELL PERIODIC` or `CELL XY` without a box, a failed evaluation, or an energy or a force that is not finite.

#### `cp2k_calc_energy`

``` c
void cp2k_calc_energy(force_env_t force_env);
```

Inputs  
`force_env`.

Units  
as `cp2k_calc_energy_force`.

Outputs  
as `cp2k_calc_energy_force`, forces included.

Errors  
as `cp2k_calc_energy_force`.
