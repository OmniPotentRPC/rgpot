# Python API

## Python API

The extension module is `rgpot._core`. `import rgpot` re-exports its public names. Stubs live in `rgpot/_core.pyi` and the package ships `py.typed`. A class or function whose build flag is off is `None` in `rgpot`, for example `rgpot.D3Pot` when `rgpot.has_dftd3` is false. The `rgpot.has_*` entries below name the flag for each one.

### Calculators

| Symbol | Role |
|----|----|
| `rgpot.ase.RgpotCalculator` | In-process ASE calculator |
| `rgpot.ase.RgpotRpcCalculator` | Cap'n Proto ASE calculator |
| `rgpot.ase.AnnealRunner` | Portfolio relaxation, not an ASE optimizer |
| `rgpot.ase.AnnealOptimizer` | Deprecated alias of `AnnealRunner` |
| `rgpot.ase.available_kinds()` | Kind strings `RgpotCalculator` accepts in this build |
| `rgpot.lammps.FixExternal` | LAMMPS `fix external` frontend |

Importing `rgpot.ase` registers `RgpotCalculator` as `"rgpot"` and `RgpotRpcCalculator` as `"rgpot_rpc"` in ASE's calculator registry. Thus `ase.calculators.calculator.get_calculator_class("rgpot")` and the `rgpot_rpc` lookup return those classes. Installed wheels also expose `rgpot.ase` through the `ase.plugins` entry-point group. On ASE 3.29 its lazy `__ase_plugins__` set contains a `CalculatorPlugin` for each class; earlier ASE releases keep the set empty.

`RgpotCalculator.calculate_many(frames)` returns one dict per frame. `threads` selects the worker count; 0 uses the hardware concurrency. Results for energy and forces match one call per frame, bit for bit. The worker count is not part of the result.

See the [ASE how-to](../howto/ase.md), the [LAMMPS how-to](../howto/lammps-fix-external.md), and the [thread-safety](../explanation/thread-safety.md) page.

### Conventions

Every call that takes `positions`, `atom_types` and `box` reads them the same way.

- `positions` is a NumPy array of shape `(N, 3)`, dtype float64, C-contiguous, in Angstrom.
- `box` is a `(3, 3)` float64 C-contiguous array in Angstrom, row-major, one cell vector per row.
- `atom_types` holds one atomic number per atom. It is a list or tuple of Python integers, or a one-dimensional C-contiguous int32 or int64 array. Values are copied into int32.
- The energy is eV, forces are eV/Angstrom and equal minus the gradient, and stress is eV/Angstrom<sup>3</sup>.
- The variance is eV<sup>2</sup>; kernels that do not estimate one return 0.0.
- Returned arrays are new float64 (or int32) C-contiguous NumPy arrays owned by the caller.

The checks run in this order and raise these exceptions:

- `positions` or `box` that is not a float64 C-contiguous NumPy array (a list, float32, a strided view) raises `TypeError` from the argument conversion.
- `positions` that is not two-dimensional with 3 columns raises `ValueError`, for example `positions: expected shape (N, 3), got (2, 2)`.
- `box` that is not `(3, 3)` raises `ValueError` `box: expected shape (3, 3), got ...`.
- `atom_types` whose length is not `N` raises `ValueError` `atom_types: expected shape (N,), got (M,)`.
- `atom_types` that is not a sequence of integers (floats, booleans) or an int32/int64 array raises `TypeError`.
- An atomic number outside the int32 range raises `ValueError`.
- A kernel that rejects its input with `std::invalid_argument` raises `ValueError`; a kernel that fails with `std::runtime_error` raises `RuntimeError`. The message is the kernel's own text.
- A non-finite energy or force, or a kernel `std::domain_error`, raises `rgpot.NumericalError`, except where an entry says otherwise.

``` python
import numpy as np
import rgpot

pot = rgpot.LJPot()
positions = np.array([[0.0, 0.0, 0.0], [1.1, 0.0, 0.0]])
box = np.eye(3) * 20.0
energy, forces, variance = pot(positions, [1, 1], box)
print(f"{energy:.10f}", forces.shape, forces.dtype, variance)
result = pot.evaluate(positions, [1, 1], box, compute_stress=True)
print(sorted(result), result["stress"].shape)
```

``` example
-0.9833720982 (2, 3) float64 0.0
['energies', 'energy', 'forces', 'stress', 'variance'] (3, 3)
```

``` python
import numpy as np
import rgpot

pot = rgpot.LJPot()
box = np.eye(3) * 20.0
try:
    pot(np.zeros((2, 3), dtype=np.float32), [1, 1], box)
except TypeError:
    print("TypeError")
try:
    pot(np.zeros((2, 2)), [1, 1], box)
except ValueError as err:
    print(err)
try:
    pot(np.zeros((2, 3)), [1], box)
except ValueError as err:
    print(err)
try:
    pot(np.zeros((2, 3)), [1, 1], box)
except rgpot.NumericalError as err:
    print(err)
```

``` example
TypeError
positions: expected shape (N, 3), got (2, 2)
atom_types: expected shape (2,), got (1,)
LJPot force is undefined for coincident atoms (0 and 1)
```

### Module attributes

#### `rgpot.__version__`

Inputs  
none.

Units  
none.

Outputs  
the package version string. The extension sets it from `RGPOT_PY_VERSION` at build time, or `"0.0.0"` when the build did not define it.

Errors  
none.

#### `rgpot.has_cache`

Inputs  
none.

Units  
none.

Outputs  
`True` when the extension was compiled with `RGPOT_HAS_CACHE`, so `rgpot.PotentialCache` is a class.

Errors  
none.

#### `rgpot.has_dftd3`

Inputs  
none.

Units  
none.

Outputs  
`True` when the extension was compiled with `RGPOT_HAS_DFTD3`, so `rgpot.D3Pot` is a class and `ExprPot` accepts the `"d3"` kind.

Errors  
none.

#### `rgpot.has_dftd4`

Inputs  
none.

Units  
none.

Outputs  
`True` when the extension was compiled with `RGPOT_HAS_DFTD4`, so `rgpot.D4Pot` is a class and `ExprPot` accepts the `"d4"` kind.

Errors  
none.

#### `rgpot.has_eam_table`

Inputs  
none.

Units  
none.

Outputs  
`True` when the extension was compiled with `RGPOT_HAS_EAM_TABLE`, so `rgpot.EAMTablePot` is a class. The wheel build sets `-Dwith_eam_table=true`.

Errors  
none.

#### `rgpot.has_expr`

Inputs  
none.

Units  
none.

Outputs  
`True` when the extension was compiled with `RGPOT_HAS_EXPR`, so `rgpot.ExprPot` is a class.

Errors  
none.

#### `rgpot.has_fortran_pots`

Inputs  
none.

Units  
none.

Outputs  
`True` when the extension was compiled with `RGPOT_HAS_FORTRAN_POTS`. The Fortran kernel classes `SWPot`, `EDIPPot`, `LenoskyPot`, `TersoffPot`, `EAMAlPot`, `FeHePot`, `CuH2Pot` and `WaterHPot` exist only then.

Errors  
none.

#### `rgpot.has_ipi`

Inputs  
none.

Units  
none.

Outputs  
`True` when the extension was compiled with `RGPOT_HAS_IPI`, so `rgpot.IPIPot` is a class.

Errors  
none.

#### `rgpot.has_metatomic_dlopen`

Inputs  
none.

Units  
none.

Outputs  
`True` in every build. `MetatomicDlopen` is linked into every `librgpot`, so `rgpot.evaluate_metatomic_dlopen` is a function. The flag does not follow `RGPOT_HAS_METATOMIC`, which records the torch link. The engine plugin stays optional and is opened at runtime.

Errors  
none.

#### `rgpot.has_xckernel`

Inputs  
none.

Units  
none.

Outputs  
`True` when the extension was compiled with `RGPOT_HAS_XCKERNEL`, so `rgpot.XcKernel` is a class.

Errors  
none.

#### `rgpot.PotentialCache`

Inputs  
none.

Units  
none.

Outputs  
the `rgpot._core.PotentialCache` class when `rgpot.has_cache` is true, otherwise `None`. The class is not in the stub. Its constructor is `PotentialCache(path, create_if_missing=True)` and opens a RocksDB database at `path`. `counts()` returns `(computed, served)`, the results the kernel produced and the results the cache answered since construction or the last `reset_counts()`. In a cache build `LJPot` also has `set_cache(cache)`, which takes a `PotentialCache` or `None`.

Errors  
raises `RuntimeError` with the database path and RocksDB status message when the database cannot be opened (for example when another live writer holds the RocksDB lock, or when `create_if_missing=False` is passed for a missing path). An existing writer on that path and its counters are unaffected.

#### `rgpot.SccNotConverged`

Inputs  
the message string.

Units  
none.

Outputs  
an exception class, a subclass of `RuntimeError`. `rgpot.XTBDlopen` raises it when the SCC does not converge and the rescue is off.

Errors  
none.

#### `rgpot.EVAL_SCC_RESCUED`

Inputs  
none.

Units  
none.

Outputs  
the integer 1, the bit of `rgpot.XTBDlopen.last_eval_flags` that marks an energy from the smeared-occupation SCC rescue.

Errors  
none.

#### `rgpot.EVAL_SCC_RETRIED`

Inputs  
none.

Units  
none.

Outputs  
the integer 2, the bit that marks an SCC that converged on a second attempt from xtb's own guess.

Errors  
none.

#### `rgpot.EVAL_CACHED`

Inputs  
none.

Units  
none.

Outputs  
the integer 4, the bit that marks an answer a result cache served. `rgpot.XTBDlopen` has no cache and never sets it.

Errors  
none.

#### `rgpot.NumericalError`

Inputs  
the message string.

Units  
none.

Outputs  
an exception class, a subclass of `ArithmeticError`. Potential calls raise it when the energy or a force is not finite, or a kernel rejects a singular geometry with `std::domain_error`. `hvp` and `hvp_centre` also raise it when a force or a product is not finite.

Errors  
none.

### Functions

#### `rgpot.atomic_number`

``` python
atomic_number(symbol)
```

Inputs  
a case-sensitive element symbol.

Units  
none.

Outputs  
its integer atomic number from rgpot's shared element table.

Errors  
an unknown symbol raises `ValueError`.

#### `rgpot.unit_conversion_factor`

``` python
unit_conversion_factor(from_unit, to_unit)
```

Inputs  
two compatible unit-expression strings. The table of accepted spellings, with those whose letter case counts, is in [Architecture reference](architecture.md).

Units  
the returned factor converts a value in `from_unit` to `to_unit`.

Outputs  
the multiplicative conversion factor as a float, from rgpot's runtime unit parser.

Errors  
unknown units or dimensions that do not match raise `ValueError`.

#### `rgpot.evaluate_lj`

``` python
evaluate_lj(positions, atom_types, box)
```

Inputs  
`positions` `(N, 3)`, `atom_types` (`N` integers, not used by the kernel), `box` `(3, 3)`, as in the conventions.

Units  
positions and box in Angstrom; energy eV; forces eV/Angstrom.

Outputs  
a tuple `(energy, forces, variance)`: a float, a `(N, 3)` float64 array and the float 0.0. Each call builds an `LJPot` with the default parameters, `u0` 1 eV, `cutoff` 15 Angstrom and `psi` 1 Angstrom.

Errors  
the conventions list; a non-finite energy or force raises `rgpot.NumericalError`.

#### `rgpot.neighbor_list`

``` python
neighbor_list(positions, cell, cutoff, quantities='ijd', full=False, offsets=False)
```

Inputs  
`positions` `(natoms, 3)` and `cell` `(3, 3)`, float64 C-contiguous, the cell periodic in all three directions. `cutoff` is the pair cutoff. `quantities` is a string of the letters `i`, `j`, `d`, `D` and `S`, and sets which arrays come back and in which order. `full=False` lists each pair once; `full=True` lists both `(i, j)` and `(j, i)`. `offsets=True` sorts the pairs by `i`, then `j`, and appends a row pointer.

Units  
positions, cell, cutoff, `d` and `D` in Angstrom; `i`, `j`, `S` and the row pointer are counts.

Outputs  
one array when a single array is requested, otherwise a tuple in the order of `quantities`, with the row pointer last. `i` and `j` are int32 of shape `(npairs,)`; `d` is the float64 distance, `(npairs,)`; `D` is `r_j - r_i`, float64 `(npairs, 3)`; `S` is the int32 cell shift, `(npairs, 3)`. The row pointer is int32 of length `natoms + 1`. A cutoff longer than the cell lists periodic images, including an atom with its own image.

Errors  
`positions` or `cell` that is not a float64 C-contiguous array raises `TypeError`. A wrong shape, a letter outside `ijdDS`, a negative or non-finite cutoff, or a cell with zero volume raises `ValueError`.

``` python
import numpy as np
import rgpot

positions = np.array([[0.0, 0.0, 0.0], [1.1, 0.0, 0.0], [0.0, 2.5, 0.0]])
cell = np.eye(3) * 10.0
i, j, d = rgpot.neighbor_list(positions, cell, 2.0)
print(i, j, d)
i, j, offsets = rgpot.neighbor_list(positions, cell, 2.0, "ij", full=True, offsets=True)
print(i, j, offsets)
```

``` example
[0] [1] [1.1]
[0 1] [1 0] [0 1 2 2]
```

#### `rgpot.evaluate_metatomic`

``` python
evaluate_metatomic(positions, atom_types, box, *, model_path, engine_path=None, device='cpu')
```

Inputs  
`positions`, `atom_types` (atomic numbers) and `box` as in the conventions. `model_path` (keyword only) is the exported model file. `engine_path` `None` uses `rgpot.default_metatomic_engine_path()`, or an empty string when that is `None`. `device` is the torch device string.

Units  
positions and box in Angstrom; energy eV; forces eV/Angstrom; variance eV<sup>2</sup> from the model uncertainty, else eV<sup>2</sup> per Angstrom squared.

Outputs  
the tuple `(energy, forces, variance)` of `rgpot.evaluate_metatomic_dlopen`. The function imports `torch` first when it is installed, so the engine resolves the same `libtorch`.

Errors  
the errors of `rgpot.evaluate_metatomic_dlopen`. The frontend is present in every build.

#### `rgpot.evaluate_metatomic_dlopen`

``` python
evaluate_metatomic_dlopen(positions, atom_types, box, model_path, engine_path='', device='cpu')
```

Inputs  
`positions`, `atom_types` and `box` as in the conventions. `model_path` is the exported model. The frontend tries `engine_path` when it is not empty, then `RGPOT_METATOMIC_ENGINE`, `METATOMIC_ENGINE`, `libmetatomic_engine.so` on the loader path, and `libmetatomic_engine.so` in each directory of `EON_POTENTIALS_PATH` and `RGPOT_ENGINE_PATH`. It does not search the engines bundled with the package; `rgpot.evaluate_metatomic` does. An empty `device` means `"cpu"`.

Units  
positions and box in Angstrom; energy eV; forces eV/Angstrom; variance eV<sup>2</sup> from the model uncertainty, else eV<sup>2</sup> per Angstrom squared.

Outputs  
a tuple `(energy, forces, variance)`: a float, a `(N, 3)` float64 array and a float. Each call builds and drops its own frontend.

Errors  
an empty `model_path` raises `ValueError`. No candidate library that opens raises `RuntimeError` `MetatomicDlopen: libmetatomic_engine.so not found ...`. An ABI version mismatch, missing engine symbols, or a model the engine cannot create also raise `RuntimeError` with a `MetatomicDlopen:` message. A non-finite energy or force raises `rgpot.NumericalError`; the conventions list the input errors.

#### `rgpot.default_metatomic_engine_path`

``` python
default_metatomic_engine_path()
```

Inputs  
none.

Units  
none.

Outputs  
the path of the first engine library found, as a string, or `None`. The search order is `rgpot/lib/torch-X.Y/` for the installed torch major, then every `rgpot/lib/torch-*/` directory, then the legacy single-engine locations, then the `RGPOT_METATOMIC_ENGINE` and `METATOMIC_ENGINE` environment variables. In each directory `librgpot_metatomic_engine.so` comes before `libmetatomic_engine.so`.

Errors  
none; a missing torch or missing files give `None`.

#### `rgpot.available_metatomic_engine_abis`

``` python
available_metatomic_engine_abis()
```

Inputs  
none.

Units  
none.

Outputs  
a list of torch `X.Y` strings, one per `rgpot/lib/torch-X.Y/` directory that holds an engine library, in sorted order. The list is empty when the package has no `lib` directory.

Errors  
none.

#### `rgpot.rgpot_lammps_potential`

``` python
rgpot_lammps_potential(u0=1.0, cutoff=8.0, psi=1.0, engine_path='')
rgpot_lammps_potential(config_bytes, engine_path='')
```

Inputs  
two overloads. The shifted 12-6 one takes `u0` (well depth), `cutoff` and `psi` (zero crossing), and `engine_path`. An empty `engine_path` tries `RGPOT_LAMMPS_ENGINE`, `LAMMPS_ENGINE`, `liblammps_engine.so` and `liblj_engine.so`, in that order. The lammpc one takes `config_bytes`, a flat `PotentialConfig` with the `lammps` arm, and `engine_path`. A non-empty `engine_path` is the only library tried. An empty `engine_path` tries `LAMMPC_LIBRARY` and `RGPOT_LAMMPC_ENGINE` when either is set and not empty, and nothing after them; with neither set it tries `liblammpc.so`.

Units  
`u0` eV; `cutoff` and `psi` Angstrom. The lammpc overload uses the units of `LammpsParams.unitsStyle`.

Outputs  
a `rgpot.LammpsPot`. The first overload keeps the engine plugin it opened. The second keeps one lammpc session.

Errors  
`u0`, `cutoff` or `psi` that is not positive and finite raises `ValueError`. No engine library that opens and exports `rgpot_engine_force` raises `RuntimeError` `engine library was not opened: ...`, listing each path tried. The lammpc overload raises `ValueError` for `config_bytes` that are missing, misaligned, truncated, or not a `PotentialConfig` with the `lammps` arm. It raises `RuntimeError` when `liblammpc` does not load, fails the `Capabilities` handshake, reports unavailable, or refuses the session. A non-empty `engine_path` that does not open raises `RuntimeError` naming it.

#### `rgpot.rgpot_gromacs_potential`

``` python
rgpot_gromacs_potential(u0=1.0, cutoff=8.0, psi=1.0, engine_path='')
```

Inputs  
the shifted 12-6 Lennard-Jones parameters `u0`, `cutoff` and `psi`, and `engine_path`. An empty `engine_path` evaluates the potential in process. A path names a library whose `rgpot_md_native_force` works in nanometres and kJ/mol.

Units  
`u0` eV; `cutoff` and `psi` Angstrom. The object stores them once in kJ/mol and nanometres; `native_u0`, `native_cutoff` and `native_psi` read the stored values.

Outputs  
a `rgpot.GromacsPot`.

Errors  
`u0`, `cutoff` or `psi` that is not positive and finite raises `ValueError`. A library that does not open or lacks `rgpot_md_native_force` raises `RuntimeError`.

#### `rgpot.rgpot_openmm_potential`

``` python
rgpot_openmm_potential(u0=1.0, cutoff=8.0, psi=1.0, engine_path='')
```

Inputs  
as `rgpot.rgpot_gromacs_potential`; an example library is `libopenmm_engine.so`.

Units  
`u0` eV; `cutoff` and `psi` Angstrom, stored once in kJ/mol and nanometres.

Outputs  
a `rgpot.OpenMMPot`.

Errors  
as `rgpot.rgpot_gromacs_potential`.

The in-process GROMACS and OpenMM objects give the same energy. The dimer at 1.5 Angstrom with `u0` 1, cutoff 8 and `psi` 1:

``` python
import numpy as np
import rgpot

dimer = np.array([[0.0, 0.0, 0.0], [1.5, 0.0, 0.0]])
box = np.eye(3) * 20.0
for make in (rgpot.rgpot_gromacs_potential, rgpot.rgpot_openmm_potential):
    pot = make(u0=1.0, cutoff=8.0, psi=1.0)
    energy, forces, variance = pot(dimer, [1, 1], box)
    print(type(pot).__name__, f"{energy:.10f}", pot.native_u0(), pot.native_cutoff(), pot.native_psi())
```

``` example
GromacsPot -0.3203213355 96.48533212331002 0.8 0.1
OpenMMPot -0.3203213355 96.48533212331002 0.8 0.1
```

### Potential classes

Each class entry gives the constructor. The methods are in the shared-method entries further down, and each lists the classes that have it. Only the twenty-two classes `LJPot`, `LJClusterPot`, `MorsePot`, `QSCPot`, `MullerBrownPot`, `D2Pot`, `D2CpmdPot`, `SWPot`, `EDIPPot`, `LenoskyPot`, `TersoffPot`, `EAMAlPot`, `EAMTablePot`, `FeHePot`, `CuH2Pot`, `WaterHPot`, `D3Pot`, `D4Pot`, `ExprPot`, `SumPot`, `EMTPot` and `MEAMPot` have `hvp` and `evaluate_batch`. `StillingerWeberSi`, `TersoffSiC`, `IPIPot`, `LammpsPot`, `GromacsPot` and `OpenMMPot` do not have `evaluate_batch` or `hvp`.

The twenty-one classes build their kernel in the constructor. A constructor argument the kernel rejects raises there, not at the first call. They keep one kernel instance per calling thread, except for kernels that share one instance.

#### `rgpot.LJPot`

``` python
rgpot.LJPot(u0=1.0, cutoff=15.0, psi=1.0, switch_width=0.0, tail_correction=False)
```

Inputs  
`u0` is the well depth, `cutoff` the pair cutoff and `psi` the zero crossing of the 12-6 term. `switch_width` 0 keeps the shifted truncation. A positive `switch_width` replaces the shift with the C<sup>2</sup> quintic switch over `[cutoff - switch_width, cutoff]`. `tail_correction` adds the continuum long-range correction on a periodic cell and leaves the pair term unshifted. Atom types are read but the kernel does not use them; every atom is the same species.

Units  
`u0` eV; `cutoff`, `psi` and `switch_width` Angstrom.

Outputs  
a periodic Lennard-Jones potential. While twice the cutoff is at most every face spacing, each partner contributes its minimum image. A narrower face sums every periodic image inside the cutoff. `evaluate` returns the stress only when `compute_stress` is true. It has an analytic Hessian-vector product: `has_analytic_hvp()` is true.

Errors  
a nonzero `switch_width` outside `0 < switch_width <` cutoff= raises `ValueError` `QuinticSwitch: switch width must satisfy 0 < width <` cutoff=, and `tail_correction` with a `switch_width` that is not below `cutoff` raises `ValueError`. Coincident atoms raise `rgpot.NumericalError`.

#### `rgpot.LJClusterPot`

``` python
rgpot.LJClusterPot(u0=1.0, cutoff=15.0, psi=1.0, switch_width=0.0)
```

Inputs  
as `rgpot.LJPot`.

Units  
`u0` eV; `cutoff`, `psi` and `switch_width` Angstrom.

Outputs  
a free-boundary Lennard-Jones potential. The cell is read but does not fold pair vectors, so the energy does not depend on `box`. `caps()` reports `periodic` false and `stress` true. `evaluate` returns the Cauchy stress, in eV/Angstrom<sup>3</sup>, when `compute_stress` is true and the cell volume is positive, and `stress` `None` otherwise.

Errors  
as `rgpot.LJPot`.

#### `rgpot.MorsePot`

``` python
rgpot.MorsePot(De=0.7102, a=1.6047, re=2.897, cutoff=9.5, switch_width=0.0)
```

Inputs  
`De` is the well depth, `a` the range parameter, `re` the equilibrium distance, `cutoff` the pair cutoff. The defaults are the platinum parameters. `switch_width` works as for `rgpot.LJPot`. Atom types are not used by the kernel.

Units  
`De` eV; `a` 1/Angstrom; `re`, `cutoff` and `switch_width` Angstrom.

Outputs  
a periodic shifted Morse pair potential on an orthogonal or sheared cell. While twice the cutoff is at most every face spacing, each partner contributes its minimum image. A narrower face sums every periodic image inside the cutoff, including an atom's own lattice translations. On a diagonal cell an axis with a zero diagonal entry does not wrap. A negative entry wraps like its positive length. `evaluate` returns the stress only when `compute_stress` is true. It has an analytic Hessian-vector product: `has_analytic_hvp()` is true.

Errors  
as `rgpot.LJPot`; on a sheared cell a singular or non-finite `box` raises `ValueError`.

#### `rgpot.D2Pot`

``` python
rgpot.D2Pot(s6=1.2, d=20.0, sr=1.1, cutoff=150.0, functional=None)
```

Inputs  
the parameters of `rgpot::D2Config`. The defaults are BLYP. A `functional` (a dftd3 `-func` name, as for `rgpot::d2_config_for`) takes `s6` and `d` from dftd3's D2 table and ignores the two arguments. Atom types are atomic numbers, 1 to 86. An all-zero `box` is a molecule.

Units  
`cutoff` Angstrom; the others none.

Outputs  
Grimme's DFT-D2 dispersion as a lattice sum over every image within `cutoff`, as `rgpot::D2Pot`. `evaluate` returns the stress only when `compute_stress` is true and the cell is periodic.

Errors  
`ValueError` for an unknown `functional`, a `cutoff` that is not positive and finite, or `sr` not positive and finite; a call raises `ValueError` for an atomic number outside 1 to 86, a singular non-zero cell or a cutoff that reaches more than 256 lattice images along a cell vector.

#### `rgpot.D2CpmdPot`

``` python
rgpot.D2CpmdPot(s6=1.2, alpha=20.0, vdweps=0.01, functional=None, symmetry=-1)
```

Inputs  
the parameters of `rgpot::D2CpmdConfig`. The defaults are CPMD's for BLYP. A `functional` (`BLYP`, `B3LYP`, `BP86`, `TPSS`, `PBE`, `REVPBE` or `PBE0`) takes `s6` from CPMD's `set_s6` and ignores the argument. `symmetry` is the `SYMMETRY` code of the run (1 to 8, 12 or 14), which picks the branch of CPMD's `pbc3`; -1 reads the branch from the box, which cannot name 12. Atom types are atomic numbers, 1 to 99.

Units  
none.

Outputs  
OpenCPMD's empirical D2 with its minimum image, as `rgpot::D2CpmdPot`, for subtracting it from a CPMD run. `evaluate` returns the stress only when `compute_stress` is true and the box is not all zero.

Errors  
`ValueError` for an unknown `functional`, a `vdweps` that is not positive or a `symmetry` that is not -1, 1 to 8, 12 or 14; a call raises `ValueError` for an atomic number outside 1 to 99, a singular non-zero cell or a box that does not have the shape of `symmetry`.

#### `rgpot.EAMTablePot`

``` python
rgpot.EAMTablePot(file, format, periodic=True, stress=False, skin=1.0)
```

Inputs  
`file` is a DYNAMO table path. `format` is `"funcfl"` (or `"eam"`), `"setfl"` (`"alloy"`, `"eam/alloy"`) or `"fs"` (`"eam/fs"`, `"finnis-sinclair"`); it has no default, as a wrong guess gives wrong energies. `periodic` takes the nearest image on the cell, and `False` makes the atoms a free cluster. `stress` makes `evaluate` return the stress, and `skin` is the pair-list skin of `rgpot::EAMTableConfig`. An atom takes its element from its atomic number, which `atom_types` carries.

Units  
energy eV, lengths Angstrom, `skin` Angstrom; `cutoff` is read in the length unit of the table.

Outputs  
the tabulated embedded-atom or Finnis-Sinclair potential of [Tabulated EAM and Finnis-Sinclair potentials](eam_table.md), in process, with the interpreter released during the kernel. The `cutoff` property is the radial cutoff of the table. It agrees with LAMMPS `pair_style eam`, `eam/alloy` and `eam/fs` to rounding.

Errors  
`ValueError` for an unknown `format`, an unreadable or malformed file, a negative or non-finite `skin`, a periodic call whose cell has a face spacing not above twice the cutoff, or an atomic number that is in no element line. A non-finite energy or force raises `rgpot.NumericalError`.

#### `rgpot.MEAMPot`

``` python
rgpot.MEAMPot(library, parameters="", elements=[], atomic_numbers=[], periodic=True, stress=False)
```

Inputs  
`library` is a LAMMPS meam library file. `parameters` is the parameter file, empty for none. `elements` selects and orders the library entries. An empty list loads every library entry and validates each one, including a later row that repeats a name. The first entry is kept when that row passes. The shipped library.meam then fails on the Vac row, whose t0 is 0. `atomic_numbers` overrides the atomic number of each loaded entry. It does not select a subset: with an empty `elements` the whole file is still loaded, and the list must hold one number per loaded entry. An empty `atomic_numbers` reads each number from the leading symbol of the name, and from the ielement column when the name has none. A zero entry uses the `ielement` column of that library row. `periodic` counts every image inside the screening reach. `stress` makes `evaluate` return the Cauchy stress. The defaults are the class defaults.

Units  
energy eV, lengths Angstrom, forces eV/Angstrom, stress eV/Angstrom<sup>3</sup>.

Outputs  
the modified embedded-atom potential of [Modified embedded-atom method](meam.md). `config` returns `library`, `parameters`, `elements`, `atomic_numbers`, `periodic` and `stress`. The `cutoff` property is the radial cutoff rc. The kernel sums every image itself, so `RgpotCalculator` does not tile a short cell.

Errors  
`ValueError` for a file that cannot be opened or parsed, for an element the library lacks, for `atomic_numbers` of the wrong length, and for an atom whose number no element has. A singular periodic cell raises `ValueError`.

#### `rgpot.QSCPot`

``` python
rgpot.QSCPot(cutoff=8.0, verlet_skin=0.5, periodic=True, stress=False)
```

Inputs  
`cutoff` is the pair cutoff (values \<= 0 keep every pair when `periodic` is false), `verlet_skin` is the Verlet neighbour-list skin, `periodic` sums every periodic image inside the cutoff, and `stress` enables Cauchy stress output. `atom_types` selects each atom's element from the Quantum Sutton-Chen table (Ni 28, Cu 29, Rh 45, Pd 46, Ag 47, Ir 77, Pt 78, Au 79, plus any element added with `set_element_parameter`).

Units  
`cutoff` and `verlet_skin` Angstrom; energy eV, forces eV/Angstrom, stress eV/Angstrom<sup>3</sup>.

Outputs  
a multi-element Quantum Sutton-Chen potential (Qi, Cagin, Kimura and Goddard, Phys. Rev. B 59, 3527, 1999; Rafii-Tabar and Sutton, Philos. Mag. Lett. 63, 217, 1991). When `stress` is true and the box has positive volume, `evaluate` returns the Cauchy stress. It has an analytic Hessian-vector product: `has_analytic_hvp()` is true.

Errors  
`ValueError` when `cutoff` or `verlet_skin` is not finite, when `verlet_skin < 0`, when `periodic` is true with `cutoff <` 0= or a zero-volume cell, or when an atomic number is not in the element table. Coincident atoms raise `rgpot.NumericalError`.

#### `rgpot.MullerBrownPot`

``` python
rgpot.MullerBrownPot(amplitude=[-200, -100, -170, 15], a=[-1, -1, -6.5, 0.7], b=[0, 0, 11, 0.6], c=[-10, -10, -6.5, 0.7], x0=[1, 0, -0.5, -1], y0=[0, 0.5, 1.5, 1])
```

Inputs  
each parameter is four finite numbers or an empty sequence. The [Muller-Brown arm](potential_config.md) has the rule. Positions need at least one atom; only its x and y coordinates are active. Defaults are `amplitude=(-200, -100, -170, 15)`, `a=(-1, -1, -6.5, 0.7)`, `b=(0, 0, 11, 0.6)`, `c=(-10, -10, -6.5, 0.7)`, `x0=(1, 0, -0.5, -1)` and `y0=(0, 0.5, 1.5, 1)`.

Units  
reduced surface coordinates and energies. The generic rgpot interface carries them as Angstrom and eV.

Outputs  
the standard Muller-Brown surface. The first atom's z force and every force on later atoms are zero. `hvp` uses the analytic product.

Errors  
a length other than 0 or 4 raises `ValueError`. So does a non-finite value.

#### `rgpot.EMTPot`

``` python
rgpot.EMTPot(rasmussen=False)
```

Inputs  
`rasmussen` selects the parameter provider. False is the Asap default provider, which covers H (1), Mg (12), Al (13), Ni (28), Cu (29), Pd (46), Ag (47), Pt (78) and Au (79). True is the Rasmussen provider, which covers Al, Cu, Ag and Au. `atom_types` are atomic numbers and the kernel uses them.

Units  
energy eV, forces eV/Angstrom, lengths Angstrom.

Outputs  
the effective-medium theory energy and forces of the vendored Asap kernel, on a cell that is periodic in every direction. Each cell height has to exceed twice 1.1 times 1.045 times the Fermi cutoff of the widest element present: 10.97 Angstrom for copper and 13.71 Angstrom for magnesium. `RgpotCalculator` tiles a narrower cell, and the kernel refuses it. `caps()["stress"]` is true. `evaluate` returns the stress only when `compute_stress` is true. `evaluate_per_atom` adds `energies`, one value per atom. Each value is that atom's own `Ec + Eas - E0`, and the values sum to `energy`. With `compute_stress` true it also adds `virials`, shape `(N, 6)`, whose rows sum to minus the cell volume times the stress. Each virial is that atom's share of the strain derivative, negated. Without that flag `virials` is `None` and the stress is absent. The energy, forces and stress match `evaluate`. The kernel keeps its neighbour list for one cell and one list of atomic numbers, reuses it while atoms only move, and builds a new one when either changes. The four-atom copper cluster of `EMTPotTest` gives 5.129167 eV and a largest force norm of 1.914263 eV/Angstrom with the default provider. ASE's `EMT` has the same parameters for the elements both cover, and agrees to 1e-6 when it is built with `asap_cutoff=True`.

Errors  
an element the provider does not cover, and a cell too thin for the kernel, raise `ValueError` with a message that starts `EMTPot:` and drop the cached kernel. A singular or non-finite cell, and positions that are not finite, raise `ValueError` with a message that starts `EMTPot:` before the kernel runs, and keep a kernel cached by an earlier successful call. No atoms raises `ValueError` (`invalid parameter: nAtoms must be positive`) and keeps that kernel too. Two atoms at the same position raise `rgpot.NumericalError`, as does a non-finite energy or force, and both keep the cached kernel. Any other failure from the kernel drops the cached kernel.

#### `rgpot.SWPot`

``` python
rgpot.SWPot()
```

Inputs  
none. Every entry of `atom_types` has to be 14, silicon.

Units  
energy eV, lengths Angstrom. Epsilon is eOn's 2.3149945 eV, not the published 2.16723920 eV of `rgpot.StillingerWeberSi`.

Outputs  
the Fortran Stillinger-Weber silicon kernel. `evaluate` returns the stress only when `compute_stress` is true. `evaluate_batch` has no `compute_stress` argument, so the request stays false and that call returns no stress.

Errors  
a kernel failure raises `RuntimeError` `SW potential failed (status K): ...` with the kernel's message. A box that is not finite or has zero volume is such a failure. An atom that is not silicon raises `ValueError`.

#### `rgpot.EDIPPot`

``` python
rgpot.EDIPPot()
```

Inputs  
none. Every entry of `atom_types` has to be 14, silicon.

Units  
energy eV, lengths Angstrom, stress eV/Angstrom<sup>3</sup>.

Outputs  
the Fortran environment-dependent interatomic potential for silicon. `caps()["stress"]` is true. `evaluate` returns the stress only when `compute_stress` is true.

Errors  
`RuntimeError` `EDIP potential failed (status K): ...`, for example when the box has zero volume. An atom that is not silicon raises `ValueError`.

#### `rgpot.LenoskyPot`

``` python
rgpot.LenoskyPot()
```

Inputs  
none. Every entry of `atom_types` has to be 14, silicon.

Units  
energy eV, lengths Angstrom.

Outputs  
the Fortran Lenosky silicon kernel. `caps()["stress"]` is true. `evaluate` returns the stress only when `compute_stress` is true. `evaluate_batch` has no `compute_stress` argument, so the request stays false and that call returns no stress.

Errors  
`RuntimeError` `Lenosky potential failed (status K): ...`, for example for a zero-volume box. An atom that is not silicon raises `ValueError`.

#### `rgpot.TersoffPot`

``` python
rgpot.TersoffPot()
```

Inputs  
none. When every atomic number is 14 the Fortran silicon kernel runs. Any other atomic number sends the call to the 1989 silicon-carbon kernel of `rgpot.TersoffSiC`, which accepts 6 and 14.

Units  
energy eV, lengths Angstrom.

Outputs  
a Tersoff potential. `caps()["stress"]` is true. `evaluate` returns the stress only when `compute_stress` is true and the cell volume is positive, from the gather path or the silicon-carbon path. A cell vector of length zero is an open direction, and `stress` is then `None`.

Errors  
an atomic number other than 6 or 14 raises `ValueError` `TersoffSiC: atomic number Z is neither carbon (6) nor silicon (14)`. An all-silicon call with a non-finite cell or a cell of zeros raises `RuntimeError` `Tersoff potential failed (status 4): rgpot_neighbors: box must be finite, and a periodic box must have positive volume and vectors that are not slanted beyond the precision of a double`. A mixed-species call with a non-finite cell raises `ValueError` `periodic cell must be finite`. A mixed-species call with a singular skewed cell raises `ValueError` `periodic cell must be nonsingular`. No atoms raises `ValueError` `invalid parameter: nAtoms must be positive`. Any other failure of the silicon kernel raises `RuntimeError` `Tersoff potential failed (status K): ...`.

#### `rgpot.EAMAlPot`

``` python
rgpot.EAMAlPot()
```

Inputs  
none. Every entry of `atom_types` has to be 13, aluminium.

Units  
energy eV, lengths Angstrom, forces eV/Angstrom, stress eV/Angstrom<sup>3</sup>.

Outputs  
the Fortran double-exponential embedded-atom aluminium kernel. `caps()["stress"]` is true. `evaluate` returns the stress only when `compute_stress` is true. A force-only call returns `stress` `None`. `evaluate_batch` has no `compute_stress` argument, so the request stays false and that call returns no stress.

Errors  
`RuntimeError` `EAM-Al potential failed (status K): ...`, for example for a zero-volume box. An atom that is not aluminium raises `ValueError`.

#### `rgpot.FeHePot`

``` python
rgpot.FeHePot()
```

Inputs  
none. Atomic numbers must be 26 (iron) or 2 (helium).

Units  
energy eV, lengths Angstrom, forces eV/Angstrom, stress eV/Angstrom<sup>3</sup>.

Outputs  
the Fortran Fe-He embedded-atom kernel. `caps()["stress"]` is true. `evaluate` returns the stress only when `compute_stress` is true. A force-only call returns `stress` `None`.

Errors  
any other atomic number raises `RuntimeError` `FeHe potential failed (status 2): rgpot_fehe: unsupported atomic number Z on atom K; ...`. Other kernel failures raise `RuntimeError` too.

#### `rgpot.CuH2Pot`

``` python
rgpot.CuH2Pot()
```

Inputs  
none. Atomic numbers must be 29 (copper) or 1 (hydrogen), in any order.

Units  
energy eV, lengths Angstrom.

Outputs  
the Fortran copper-hydrogen embedded-atom kernel. It publishes stress when a stress is requested. It has an analytic Hessian-vector product: `has_analytic_hvp()` is true.

Errors  
any other atomic number raises `RuntimeError` `CuH2 potential failed (status 2): rgpot_cuh2: atom K has atomic number Z; ...`. Two atoms at the same position also raise `RuntimeError`.

#### `rgpot.WaterHPot`

``` python
rgpot.WaterHPot()
```

Inputs  
none. The atoms must be whole water molecules (atomic numbers 8 and 1) plus one extra hydrogen, and that hydrogen must be the last atom. A zero cell means an isolated cluster.

Units  
energy eV, lengths Angstrom; the kernel holds its parameters in kJ/mol and converts the result.

Outputs  
the Fortran potential of one H atom in the field of water molecules. No stress.

Errors  
`RuntimeError` `Water-H potential failed (status K): ...` for fewer than 4 atoms, an element other than H and O, a composition that is not whole waters plus one H, or an atom on top of the lone H.

#### `rgpot.StillingerWeberSi`

``` python
rgpot.StillingerWeberSi()
```

Inputs  
none. Every entry of `atom_types` has to be 14, silicon.

Units  
energy eV, lengths Angstrom. Epsilon is the published 2.16723920 eV of Stillinger and Weber, Phys. Rev. B 31, 5262 (1985).

Outputs  
the C++ Stillinger-Weber silicon kernel. It has `__call__`, `caps`, `evaluate` (the stress only when `compute_stress` is true) and `energy_gradient`, and no `evaluate_batch` or `hvp`. See the [Stillinger-Weber reference](sw_si.md).

Errors  
as the conventions list. An atom that is not silicon raises `ValueError`. With two or more atoms a coordinate that is not finite raises `ValueError`. A lone atom has no pair to check, so such a coordinate can return energy 0.0.

#### `rgpot.TersoffSiC`

``` python
rgpot.TersoffSiC()
```

Inputs  
none. Atomic numbers must be 6 (carbon) or 14 (silicon).

Units  
energy eV, lengths Angstrom.

Outputs  
the 1989 Tersoff silicon-carbon kernel, Phys. Rev. B 39, 5566 (1989), with the 1990 erratum. `caps` reports analytic stress, and `evaluate` returns it only when `compute_stress` is true. It has no `evaluate_batch` or `hvp`. See the [Tersoff SiC reference](tersoff_sic.md).

Errors  
another atomic number raises `ValueError` `TersoffSiC: atomic number Z is neither carbon (6) nor silicon (14)`.

#### `rgpot.D3Pot`

``` python
rgpot.D3Pot(damping='bj', functional='pbe', atm=True)
```

Inputs  
`damping` `"bj"` or `"BJ"` selects rational (Becke-Johnson) damping and `"zero"` or `"Zero"` selects zero damping. `functional` is the s-dftd3 method key. `atm` switches the Axilrod-Teller-Muto three-body term. `atom_types` are atomic numbers.

Units  
positions in Angstrom, converted to bohr for s-dftd3; the Hartree energy is returned in eV and forces in eV/Angstrom.

Outputs  
Grimme DFT-D3 dispersion. The structure is passed to s-dftd3 as non-periodic in all three directions, so the cell does not add periodic images. `evaluate` returns the stress only when `compute_stress` is true. `None` when `rgpot.has_dftd3` is false.

Errors  
an empty `functional` raises `ValueError`; a key s-dftd3 rejects raises `RuntimeError` from the constructor. Any other `damping` string raises `ValueError` `D3 damping must be 'bj' or 'zero', got 'NAME'`, also for a `"d3"` term of `ExprPot`. s-dftd3 errors during a call raise `RuntimeError`.

#### `rgpot.D4Pot`

``` python
rgpot.D4Pot(functional='pbe', charge=0.0, atm=True, periodic=False)
```

Inputs  
`functional` is the dftd4 method key for rational damping (`"blyp"` for BLYP); `charge` is the total charge of the system; `atm` switches the many-body term; `periodic` passes the box as a 3D lattice. `atom_types` are atomic numbers.

Units  
`charge` in elementary charges; positions in Angstrom, converted to bohr; energy eV; forces eV/Angstrom; stress eV/Angstrom<sup>3</sup>.

Outputs  
Grimme DFT-D4 dispersion. Without `periodic` the box is ignored and there is no stress. With `periodic`, `evaluate` returns the stress from dftd4's virial only when `compute_stress` is true. `None` when `rgpot.has_dftd4` is false.

Errors  
an empty `functional` raises `ValueError`; dftd4 errors raise `RuntimeError`.

#### `rgpot.ExprPot`

``` python
rgpot.ExprPot(expression, terms)
```

Inputs  
`expression` is a Lepton expression over the term names, for example `"a + 0.5*b"`. `terms` maps each name to a kind string, `"lj"`, `"morse"`, `"d2"`, `"d2cpmd"`, `"d3"` or `"d4"`, or to a dict with a `"kind"` key (or `"type"`) plus that kind's fields. The fields are `u0`, `cutoff`, `psi`, `switch_width`, `tail_correction` for `"lj"`; `De`, `a`, `re`, `cutoff`, `switch_width` for `"morse"`; `s6`, `d`, `sr`, `cutoff`, `functional` for `"d2"`, where a `functional` sets `s6` and `d` first and the other keys then override them; `s6`, `alpha`, `vdweps`, `functional`, `symmetry` for `"d2cpmd"`, in the same way; `functional`, `damping`, `atm` for `"d3"`; `functional`, `charge`, `atm`, `periodic` for `"d4"`. A missing field keeps the default of that kind's class.

Units  
the fields have the units of `LJPot`, `MorsePot`, `D2Pot`, `D2CpmdPot`, `D3Pot` and `D4Pot`; the expression combines child energies in eV.

Outputs  
the energy `f(E_a, E_b, ...)` with forces from the chain rule. `"d3"` and `"d4"` are available only when `has_dftd3` and `has_dftd4` are true. `evaluate` returns `stress` `None`.

Errors  
`ValueError` for an empty expression, no terms, a term that is not a string or a dict with `"kind"`, an unknown kind, a parse failure, an identifier with no term, a term the expression does not use, or a duplicate name.

``` python
import numpy as np
import rgpot

pot = rgpot.ExprPot("a + 0.5*b", {"a": "lj", "b": {"kind": "morse", "De": 1.0}})
positions = np.array([[0.0, 0.0, 0.0], [2.5, 0.0, 0.0]])
energy, forces, _ = pot(positions, [1, 1], np.eye(3) * 20.0)
print(pot.expression, pot.d_energy_d_term("a"), pot.d_energy_d_term("b"))
```

``` example
a + 0.5*b 1.0 0.5
```

#### `rgpot.SumPot`

``` python
rgpot.SumPot(terms)
```

Inputs  
`terms` is a list. Each item is a kind string, as for `ExprPot`, or a dict with `"kind"` plus that kind's fields and three more keys: `"name"` (default `"term<i>"`, the index in the list), `"weight"` (default 1.0, any finite value, the sign allowed) and `"enabled"` (default `True`).

Units  
the fields have the units of the kind's class; `weight` has none.

Outputs  
the sum of weight times energy over the enabled terms, with the same weights on the forces and the stress, as `rgpot::SumPot`. A disabled term is not built and not evaluated, so its kind need not be available. `caps()` is the intersection of the enabled terms, and `stress` is false when none are enabled. `evaluate` returns `stress` when at least one term ran and every evaluated term reports one.

Errors  
`ValueError` for a term that is not a string or a dict with `"kind"`, an unknown kind on an enabled term, or a weight that is not finite. A term that raises during a call stops the call with its own error.

``` python
import numpy as np
import rgpot

pot = rgpot.SumPot([
    {"kind": "lj", "name": "lj", "weight": 2.0},
    {"kind": "morse", "name": "morse", "enabled": False},
])
positions = np.array([[0.0, 0.0, 0.0], [1.5, 0.0, 0.0]])
energy, forces, _ = pot(positions, [18, 18], np.eye(3) * 40.0)
parts = pot.components()
print(energy == 2.0 * parts[0]["energy"], [p["evaluated"] for p in parts])
```

``` example
True [True, False]
```

#### `rgpot.IPIPot`

``` python
rgpot.IPIPot(address, timeout_s=30.0)
```

Inputs  
`address` is `unix:/absolute/path`, `unix:<name>` (the i-PI default socket prefix plus the name), `tcp:<host>:<port>` or `tcp:<port>` (host 127.0.0.1). Port 0 lets the system choose; `endpoint` reports the port. `timeout_s` covers waiting for the driver to connect plus one force exchange. `atom_types` are checked but not sent; the driver keeps its own species list.

Units  
`timeout_s` seconds. Positions, box, energy and forces are Angstrom, eV and eV/Angstrom on the Python side; the wire carries bohr and hartree.

Outputs  
an i-PI socket server that a driver (CP2K, Quantum ESPRESSO, FHI-aims, LAMMPS, i-pi-py<sub>driver</sub>) connects to. The constructor binds the socket. It has `__call__`, `stress` and `endpoint`. `None` when `rgpot.has_ipi` is false.

Errors  
an address without `unix:` or `tcp:`, a bad port, or a negative or non-finite `timeout_s` raises `ValueError`. A call with no atoms, non-finite positions or cell, or a singular cell raises `ValueError`. A timeout, a disconnect or a protocol error raises `RuntimeError` `IPIPot: ...`, for example `IPIPot: timed out waiting for an i-PI driver`.

#### `rgpot.LammpsPot`

Inputs  
none; the class has no Python constructor and `rgpot.LammpsPot()` raises `TypeError`. `rgpot.rgpot_lammps_potential` returns instances.

Units  
positions and box in Angstrom, energy eV, forces eV/Angstrom.

Outputs  
the potential of the overload that built it. The shifted 12-6 overload evaluates a shifted 12-6 Lennard-Jones potential in the engine plugin. The lammpc overload evaluates the `pair_style` of its `PotentialConfig` in one lammpc session. Dropping the last instance on a lammpc backend calls its `lammpc_finalize`. It has `__call__`, `caps` and `evaluate`. `__call__` returns energy, forces and variance. `caps()["stress"]` is true only when a lammpc profile declares the stress operation. The shifted 12-6 engine reports none, and `evaluate` then returns `stress` `None`.

Errors  
`TypeError` on direct construction; calls raise as the conventions list, and an engine or lammpc failure raises `RuntimeError`.

#### `rgpot.GromacsPot`

Inputs  
none; the class has no Python constructor and `rgpot.GromacsPot()` raises `TypeError`. `rgpot.rgpot_gromacs_potential` returns instances.

Units  
positions and box in Angstrom, energy eV, forces eV/Angstrom; the stored parameters are kJ/mol and nanometres.

Outputs  
a shifted 12-6 Lennard-Jones potential, in process or through a native-unit library. It has `__call__`, `caps`, `evaluate`, `native_u0`, `native_cutoff` and `native_psi`. `caps()["stress"]` is true for the in-process kernel and false when a native engine library is loaded. The in-process `evaluate` returns the Cauchy stress when the cell volume is positive and the call reaches the kernel. In process, a skew cell that is too ill conditioned to bin raises `ValueError` `periodic cell is too ill conditioned to bin`, including when that volume is positive. The rows (1, 0, 0), (1, 1e-10, 0) and (0, 0, 1) are that cell. A native engine raises `RuntimeError` `rgpot_md_native_force failed` for that cell. An orthorhombic cell of edge 1e8 still returns a finite energy equal to an ordinary cell that holds the same pair. In process the call returns a stress. A native engine returns that energy and `stress` `None`. In process, when more than one atom is passed and the atoms do not coincide, a zero-volume orthorhombic cell, including an all-zero box, returns `stress` `None`. In process, coincident atoms raise `rgpot.NumericalError` `LJPot force is undefined for coincident atoms (0 and 1)`, with the two atoms, first, on that cell and on a cell of positive volume. An orthorhombic cell has zero off-diagonal entries and non-negative diagonal entries. One or two zero rows are open directions, in a cell of any shape. The energy and the forces are those of `rgpot.LJPot` for that slab or wire, and `stress` is `None`, in process and when a native engine is loaded. When every entry is finite and more than one atom is passed, any other skew cell is singular in two cases. Each raises `ValueError` `periodic cell must be nonsingular` from `evaluate` and `__call__`, in process and when a native engine is loaded, before that engine is called. One decision is the determinant after each row is scaled to unit length. An infinite stored determinant is not singular when that determinant is finite and larger than the bound, and neither is a stored determinant that is not a number. A uniform scale does not change the row-normalized determinant. The gate accepts the cell while every row's absolute sum is finite. That covers the scales 1e103, 1e106, 1e120 and 1e200, including a scale that makes the stored determinant infinite and a scale that makes it not a number. A cell whose row sum overflows is rejected as singular even when every entry is finite and the row-normalized determinant is above the bound. The neighbour list does not accept every cell the gate accepts. Those four scales raise `ValueError` `linkcell: singular or non-positive cell` from `evaluate` and `__call__`, and the call does not return an energy. A native engine raises `RuntimeError` `rgpot_md_native_force failed`. The cell with rows (1e-200, 0, 0), (0, 0, 1e200) and (0, 1e200, 0) passes the gate. The MinimumImage constructor rejects it. In process the call raises `ValueError` `periodic cell must be nonsingular`. A native engine raises `RuntimeError` `rgpot_md_native_force failed`. With cutoff 8 and skin 1, a scale such as 1e20 returns a finite energy equal to an ordinary cell that holds the same pair. linkcell returns `linked-cell mesh is too fine` and the energy is the all-pairs walk. With atoms at 0 and 2.7, the unit triangle still bins at 470 and the mesh is too fine at 471, through 1e20. The row-shear cell still bins at 2313 and the mesh is too fine at 2314, through 1e20. The in-process call returns a stress. A native engine returns that energy and `stress` `None`. A row sum that is not finite is singular, including when the row-normalized determinant is finite and larger than the bound. The check runs before the engine. A well-conditioned skew cell scaled by 1e-110 has a stored determinant of zero, a finite row sum and a normalized determinant near one, so it is not singular. Atoms that lie inside that cell reach the kernel, and a non-finite energy raises `rgpot.NumericalError` `energy is not finite`. The last case is a row-normalized determinant whose absolute value is at most the bound, 32 times double epsilon. The stored determinant is not read. A rank-1 cell built from one row times scalars, a rank-2 cell whose third row is a rounded combination of the other two, and equal rows are this case. The rank-2 cell has stored determinant 2.220446049250313e-16. Equal rows of size 1e200 have a stored determinant that is not a number and a row-normalized determinant of zero, so the comparison rejects them. Without that comparison the cell raises `linkcell: singular or non-positive cell` and LJPot, GromacsPot and OpenMMPot return no energy. A zero row whose other rows are size 1e200 raises `ValueError` `a periodic cell vector is zero or not finite`, because their squares overflow. In process, when more than one atom is passed, an entry that is not finite raises `ValueError` `periodic cell must be finite` from `evaluate` and `__call__`. That check runs before the orthorhombic branch, so a diagonal of positive infinity raises the same `ValueError`. The same entry raises that `ValueError` when a native engine is loaded, and the engine is not called. With one atom the singular-cell check returns without raising, because it runs only when more than one atom is passed. A finite positive volume returns energy 0 and a zero stress. A volume that is not positive returns `stress` `None`. A native engine returns `stress` `None` when the call reaches it. When more than one atom is passed, the singular-cell check runs before the engine. It raises `ValueError` from `evaluate` and `__call__`, and the engine is not called, for an entry that is not finite or for the non-orthorhombic gate. Otherwise the check returns and the engine runs. A finite orthorhombic cell is that return.

Errors  
`TypeError` on direct construction; a native library that returns a non-zero status raises `RuntimeError` `rgpot_md_native_force failed`. No atoms raises `ValueError` `invalid parameter: nAtoms must be positive`. A call with more than one atom and a singular cell that is not orthorhombic raises `ValueError` `periodic cell must be nonsingular` from `evaluate` and `__call__` in process. A native engine raises it for the gate cases.

#### `rgpot.OpenMMPot`

Inputs  
none; the class has no Python constructor and `rgpot.OpenMMPot()` raises `TypeError`. `rgpot.rgpot_openmm_potential` returns instances.

Units  
as `rgpot.GromacsPot`.

Outputs  
as `rgpot.GromacsPot` for the in-process cell rules and for the check that runs before a native engine. That check raises for an entry that is not finite or for the non-orthorhombic gate, and otherwise the engine runs. In process, when more than one atom is passed and the atoms do not coincide, `evaluate` returns the Cauchy stress for a positive cell volume and `stress` `None` for a zero-volume orthorhombic cell, including an all-zero box. In process, a skew cell that is too ill conditioned to bin raises `ValueError` `periodic cell is too ill conditioned to bin`, including when that volume is positive. The rows (1, 0, 0), (1, 1e-10, 0) and (0, 0, 1) are that cell. A native engine raises `RuntimeError` `rgpot_md_native_force failed` for that cell. An orthorhombic cell of edge 1e8 still returns a finite energy equal to an ordinary cell that holds the same pair. In process the call returns a stress. A native engine returns that energy and `stress` `None`. In process, coincident atoms raise `rgpot.NumericalError` `LJPot force is undefined for coincident atoms (0 and 1)`, with the two atoms, first. When more than one atom is passed, a singular skew cell raises `ValueError` `periodic cell must be nonsingular` from `evaluate` and `__call__` in process. A native engine raises it for the gate cases. A cell with one or two zero rows is not that case: the rows are open directions, as for `rgpot.GromacsPot`. In process and when a native engine is loaded, `evaluate` returns `stress` `None` for that cell, and the engine is called. A skew cell raises that `ValueError` before the engine when a row sum is not finite, or when the absolute row-normalized determinant is at most the bound. An infinite stored determinant does not make the gate reject a cell whose infinity norm is finite and whose row-normalized determinant is finite and larger than the bound. The cell with rows (1e-200, 0, 0), (0, 0, 1e200) and (0, 1e200, 0) meets that test and is still rejected. MinimumImage scales the whole cell by its infinity norm, that scale underflows the first row to zero, and the scaled matrix is singular. In process the call raises `ValueError` `periodic cell must be nonsingular`. A native engine raises `RuntimeError` `rgpot_md_native_force failed`. In process, when more than one atom is passed, an entry that is not finite raises `ValueError` `periodic cell must be finite` from `evaluate` and `__call__`, including a diagonal of positive infinity. With one atom the singular-cell check returns without raising. A finite positive volume returns energy 0 and a zero stress. A volume that is not positive returns `stress` `None`. It has `__call__`, `caps`, `evaluate`, `native_u0`, `native_cutoff` and `native_psi`.

Errors  
as `rgpot.GromacsPot`.

### Shared methods

#### `.__call__`

``` python
__call__(positions, atom_types, box)
```

Applies to  
rgpot.LJPot, rgpot.LJClusterPot, rgpot.MorsePot, rgpot.QSCPot, rgpot.MullerBrownPot, rgpot.D2Pot, rgpot.D2CpmdPot, rgpot.SWPot, rgpot.EDIPPot, rgpot.LenoskyPot, rgpot.TersoffPot, rgpot.EAMAlPot, rgpot.EAMTablePot, rgpot.FeHePot, rgpot.CuH2Pot, rgpot.WaterHPot, rgpot.D3Pot, rgpot.D4Pot, rgpot.ExprPot, rgpot.SumPot, rgpot.StillingerWeberSi, rgpot.TersoffSiC, rgpot.IPIPot, rgpot.LammpsPot, rgpot.GromacsPot, rgpot.OpenMMPot, rgpot.EMTPot, rgpot.MEAMPot

Inputs  
`positions` `(N, 3)`, `atom_types` (`N` integers) and `box` `(3, 3)`, as in the conventions.

Units  
positions and box in Angstrom; energy eV; forces eV/Angstrom; variance eV<sup>2</sup>.

Outputs  
a tuple `(energy, forces, variance)`: a float, a new `(N, 3)` float64 array and a float. The kernel runs with the interpreter released.

Errors  
the conventions list, plus each class's kernel errors. A non-finite energy or force raises `rgpot.NumericalError`.

#### `.caps`

``` python
caps()
```

Applies to  
rgpot.LJPot, rgpot.LJClusterPot, rgpot.MorsePot, rgpot.QSCPot, rgpot.MullerBrownPot, rgpot.D2Pot, rgpot.D2CpmdPot, rgpot.SWPot, rgpot.EDIPPot, rgpot.LenoskyPot, rgpot.TersoffPot, rgpot.EAMAlPot, rgpot.EAMTablePot, rgpot.FeHePot, rgpot.CuH2Pot, rgpot.WaterHPot, rgpot.D3Pot, rgpot.D4Pot, rgpot.ExprPot, rgpot.SumPot, rgpot.StillingerWeberSi, rgpot.TersoffSiC, rgpot.LammpsPot, rgpot.GromacsPot, rgpot.OpenMMPot, rgpot.EMTPot, rgpot.MEAMPot, rgpot.XTBDlopen

Inputs  
none.

Units  
none.

Outputs  
a dict with the keys `reentrancy` (`"shared"`, `"per_instance"` or `"process_serial"`), `per_image`, `batched`, `periodic`, `cell_optional`, `group_collective` and `stress` (booleans). `stress` true means `evaluate(..., compute_stress=True)` returns a stress tensor. `cell_optional` true means the kernel takes a periodic cell and also evaluates an open system when the cell is all zero. `D2Pot`, `D2CpmdPot` and `ZBLPot` report it.

Errors  
none.

#### `.config`

``` python
config()
```

Applies to  
rgpot.LJPot, rgpot.LJClusterPot, rgpot.MorsePot, rgpot.QSCPot, rgpot.MullerBrownPot, rgpot.D2Pot, rgpot.D2CpmdPot, rgpot.D4Pot, rgpot.EMTPot, rgpot.MEAMPot, rgpot.ExprPot, rgpot.SumPot

Inputs  
none.

Units  
eV for `u0` and `De`, 1/Angstrom for `a`, and Angstrom for the lengths, for a class whose constructor takes those fields. `MEAMPot` returns `library`, `parameters`, `elements`, `atomic_numbers`, `periodic` and `stress`.

Outputs  
a dict of the constructor parameters. `LJPot` and `LJClusterPot` give `u0`, `cutoff`, `psi`, `switch_width`; `MorsePot` gives `De`, `a`, `re`, `cutoff`, `switch_width`; `QSCPot` gives `cutoff`, `verlet_skin`, `periodic`, `stress`; `D2Pot` gives `s6`, `d`, `sr`, `cutoff` and `D2CpmdPot` gives `s6`, `alpha`, `vdweps`, `symmetry`, after any functional was applied; `D4Pot` gives `functional`, `charge`, `atm`, `periodic`. `MullerBrownPot` gives `amplitude`, `a`, `b`, `c`, `x0` and `y0`. `EMTPot` gives `rasmussen`. `MEAMPot` gives `library`, `parameters`, `elements`, `atomic_numbers`, `periodic` and `stress`. `ExprPot` gives `children`, a list with one dict per term, in term order. `SumPot` gives the same list for its enabled terms. An `lj` term gives `tail_correction`, the boolean stored on that child. A term of another kind gives an empty dict. A disabled term is omitted.

Errors  
none.

#### `.evaluate`

``` python
evaluate(positions, atom_types, box, compute_stress=False)
```

Applies to  
rgpot.LJPot, rgpot.LJClusterPot, rgpot.MorsePot, rgpot.QSCPot, rgpot.MullerBrownPot, rgpot.D2Pot, rgpot.D2CpmdPot, rgpot.SWPot, rgpot.EDIPPot, rgpot.LenoskyPot, rgpot.TersoffPot, rgpot.EAMAlPot, rgpot.EAMTablePot, rgpot.FeHePot, rgpot.CuH2Pot, rgpot.WaterHPot, rgpot.D3Pot, rgpot.D4Pot, rgpot.ExprPot, rgpot.SumPot, rgpot.StillingerWeberSi, rgpot.TersoffSiC, rgpot.LammpsPot, rgpot.GromacsPot, rgpot.OpenMMPot, rgpot.EMTPot, rgpot.MEAMPot

Inputs  
`positions`, `atom_types` and `box` as in the conventions; `compute_stress`, true to request the Cauchy stress.

Units  
energy eV; forces eV/Angstrom; variance eV<sup>2</sup>; stress eV/Angstrom<sup>3</sup>, the Cauchy stress (1/V) dE/dε.

Outputs  
a dict with `energy` (float), `forces` (`(N, 3)` float64), `variance` (float), `stress` and `energies`. `stress` is a `(3, 3)` float64 array when the kernel published one, and `None` otherwise. `compute_stress` true requests it. `EAMTablePot` and `MEAMPot` also publish when their constructor `stress` flag is true, with `compute_stress` left false. `caps()["stress"]` says whether the kernel can. A force-only call returns the same energy and forces. `energies` is always `None`. The kernel runs with the interpreter released.

Errors  
the conventions list; a non-finite energy or force raises `rgpot.NumericalError`.

#### `.cutoff`

``` python
cutoff
```

Applies to  
rgpot.EAMTablePot, rgpot.MEAMPot

Inputs  
none; a read-only property.

Units  
Angstrom for `rgpot.MEAMPot`. For `rgpot.EAMTablePot`, the length unit of the table, Angstrom for the tables of LAMMPS.

Outputs  
the radial cutoff rc of the model, or the radial cutoff of the table, as a float.

Errors  
none.

#### `.evaluate_per_atom`

``` python
evaluate_per_atom(positions, atom_types, box, compute_stress=False)
```

Applies to  
rgpot.LJPot, rgpot.LJClusterPot, rgpot.MorsePot, rgpot.QSCPot, rgpot.EAMTablePot, rgpot.EMTPot

Inputs  
as `evaluate`.

Units  
as `evaluate`; `energies` and `virials` eV.

Outputs  
the dict of `evaluate`, with `energies` a `(N,)` float64 array. `virials` is `None` unless `compute_stress` is true. When `compute_stress` is true, `virials` is a `(N, 6)` float64 array in the Voigt order `xx yy zz yz xz xy`, and its rows sum to -dE/dε, which is `-V` times the stress, with `V` the cell volume, for a kernel that returns a stress. `energies` sums to `energy`, up to rounding. For `LJPot`, `LJClusterPot`, `MorsePot` and `EAMTablePot`, a pair term goes half to each atom. `EAMTablePot` also gives each atom its embedding term. `EMTPot` writes each atom's own `Ec + Eas - E0`. Its virial is that atom's share of the strain derivative, negated. The kernel runs with the interpreter released.

Errors  
as `evaluate`.

``` python
import numpy as np
import rgpot

pot = rgpot.LJPot(u0=0.0104, cutoff=8.5, psi=3.4)
positions = np.array([[0.0, 0.0, 0.0], [3.8, 0.0, 0.0], [0.0, 3.8, 0.4]])
box = np.eye(3) * 20.0
out = pot.evaluate_per_atom(positions, [18, 18, 18], box, compute_stress=True)
s = out["stress"]
voigt = np.array([s[0, 0], s[1, 1], s[2, 2], s[1, 2], s[0, 2], s[0, 1]])
volume = np.linalg.det(box)
print(out["energies"].shape, out["virials"].shape)
print(
    np.isclose(out["energies"].sum(), out["energy"]),
    np.allclose(out["virials"].sum(axis=0), -volume * voigt),
)
```

``` example
(3,) (3, 6)
True True
```

#### `.evaluate_batch`

``` python
evaluate_batch(positions, atom_types, box, n_threads=0)
```

Applies to  
rgpot.LJPot, rgpot.LJClusterPot, rgpot.MorsePot, rgpot.QSCPot, rgpot.MullerBrownPot, rgpot.D2Pot, rgpot.D2CpmdPot, rgpot.SWPot, rgpot.EDIPPot, rgpot.LenoskyPot, rgpot.TersoffPot, rgpot.EAMAlPot, rgpot.EAMTablePot, rgpot.FeHePot, rgpot.CuH2Pot, rgpot.WaterHPot, rgpot.D3Pot, rgpot.D4Pot, rgpot.ExprPot, rgpot.SumPot, rgpot.EMTPot, rgpot.MEAMPot

Inputs  
three lists of equal length: `positions` arrays, `atom_types` sequences and `box` arrays, one entry per configuration, each as in the conventions. `n_threads` is the worker count; 0 uses the hardware concurrency. The count is capped at the number of configurations, and each worker builds its own kernel instance.

Units  
as `evaluate`.

Outputs  
a list with one dict per configuration, with keys `energy`, `forces` and `variance` (no `stress`). Entry `i` equals a serial call on configuration `i`, bit for bit. Empty lists return an empty list.

Errors  
lists of different lengths raise `ValueError` `evaluate_batch: positions, atom_types, and box lengths differ`. A positions or box entry that is not a float64 C-contiguous array raises `TypeError` `evaluate_batch: positions[I] must be a C-contiguous float64 array` (`box[I]` for a box). Shape and `atom_types` errors are those of the conventions; a non-finite energy raises `rgpot.NumericalError`.

``` python
import numpy as np
import rgpot

pot = rgpot.SWPot()
si = np.array([[0.0, 0.0, 0.0], [2.35, 0.0, 0.0], [0.0, 2.35, 0.0]])
box = np.eye(3) * 20.0
frames = [si, si + 0.01]
rows = pot.evaluate_batch(frames, [[14, 14, 14]] * 2, [box, box], n_threads=2)
serial = [pot(p, [14, 14, 14], box)[0] for p in frames]
print(sorted(rows[0]), [r["energy"] for r in rows] == serial)
```

``` example
['energy', 'forces', 'variance'] True
```

#### `.hvp`

``` python
hvp(positions, atom_types, box, direction, step=0.0, scheme='auto')
```

Applies to  
rgpot.LJPot, rgpot.LJClusterPot, rgpot.MorsePot, rgpot.QSCPot, rgpot.MullerBrownPot, rgpot.D2Pot, rgpot.D2CpmdPot, rgpot.SWPot, rgpot.EDIPPot, rgpot.LenoskyPot, rgpot.TersoffPot, rgpot.EAMAlPot, rgpot.EAMTablePot, rgpot.FeHePot, rgpot.CuH2Pot, rgpot.WaterHPot, rgpot.D3Pot, rgpot.D4Pot, rgpot.ExprPot, rgpot.SumPot, rgpot.EMTPot, rgpot.MEAMPot

Inputs  
`positions`, `atom_types` and `box` as in the conventions; `direction` is a float64 C-contiguous `(N, 3)` array. `step` is the length of the displacement along the unit direction; 0 means 1e-3 Angstrom. `scheme` is `"forward"`, `"central"`, `"analytic"`, `"ad"`, `"exact"` or `"auto"`. `"forward"` displaces once and reuses the forces of the centre, the last geometry this object evaluated through `hvp` or `hvp_centre`; it is first order in `step`. `"central"` displaces both ways, two force calls a product, second order in `step`. `"analytic"` uses the kernel's own product, available for `MorsePot`, `MullerBrownPot`, `LJPot`, `QSCPot` and `CuH2Pot`. `"ad"` uses the kernel's dual-number product, available for `LJPot`. `"exact"` is `"analytic"`, else `"ad"`, and never differences. `"auto"` is `"analytic"` when `has_analytic_hvp()` is true and `"forward"` otherwise; `hvp_resolved` reports which ran.

Units  
positions, box and `step` in Angstrom. The product is linear in `direction`: H is eV/Angstrom<sup>2</sup>, so a direction in Angstrom gives eV/Angstrom.

Outputs  
`H @ direction` as a new float64 array of shape `(N, 3)`. A zero direction returns zeros without a force call. The kernel runs with the interpreter released.

Errors  
`direction` not of shape `(N, 3)` raises `ValueError` `direction: expected shape (N, 3), got ...`. An unknown `scheme`, `"analytic"`, `"ad"` or `"exact"` on a class without what it needs, a negative or non-finite `step`, or non-finite positions or direction raise `ValueError`. A non-finite energy, force or product raises `rgpot.NumericalError`. The conventions list the other input errors.

The centre is keyed on the bits of the positions, atomic numbers and cell. Another geometry is a new centre, and `invalidate_hvp()` drops it. A Lanczos loop of `k` forward products at one geometry costs `k + 1` force calls. The products follow `rgpot_potential_hvp`; see the [C ABI reference](c_abi.md) for the error terms of each scheme.

``` python
import numpy as np
import rgpot

pot = rgpot.LJPot()
positions = np.array([[0.0, 0.0, 0.0], [1.1, 0.0, 0.0], [0.0, 1.2, 0.0]])
types = [1, 1, 1]
box = np.eye(3) * 20.0
rng = np.random.default_rng(0)
energy, forces, _ = pot.hvp_centre(positions, types, box)
for _ in range(3):
    v = rng.standard_normal(positions.shape)
    hv = pot.hvp(positions, types, box, v, scheme="forward")
    assert hv.shape == positions.shape
print(pot.hvp_counts())
pot.reset_hvp_counts()
pot.hvp(positions, types, box, v, scheme="central")
print(pot.hvp_counts())
print(pot.has_analytic_hvp(), rgpot.MorsePot().has_analytic_hvp())
```

``` example
{'products': 3, 'force_calls': 4, 'centre_reused': 3, 'analytic': 0}
{'products': 1, 'force_calls': 2, 'centre_reused': 0, 'analytic': 0}
True True
```

#### `.hvp_resolved`

``` python
hvp_resolved(positions, atom_types, box, direction, step=0.0, scheme='auto')
```

Applies to  
rgpot.LJPot, rgpot.LJClusterPot, rgpot.MorsePot, rgpot.QSCPot, rgpot.MullerBrownPot, rgpot.D2Pot, rgpot.D2CpmdPot, rgpot.SWPot, rgpot.EDIPPot, rgpot.LenoskyPot, rgpot.TersoffPot, rgpot.EAMAlPot, rgpot.EAMTablePot, rgpot.FeHePot, rgpot.CuH2Pot, rgpot.WaterHPot, rgpot.D3Pot, rgpot.D4Pot, rgpot.ExprPot, rgpot.SumPot, rgpot.EMTPot, rgpot.MEAMPot

Inputs  
those of `hvp`.

Units  
those of `hvp`.

Outputs  
a tuple `(product, scheme)`: the product of `hvp`, and the name of the scheme that computed it. `"auto"` reports `"analytic"` or `"forward"`, `"exact"` reports `"analytic"` or `"ad"`, and any other scheme reports itself. The product is counted under that scheme in `derivative_counts()`.

Errors  
those of `hvp`.

#### `.hessian`

``` python
hessian(positions, atom_types, box, scheme, step=0.0)
```

Applies to  
rgpot.LJPot, rgpot.LJClusterPot, rgpot.MorsePot, rgpot.QSCPot, rgpot.MullerBrownPot, rgpot.D2Pot, rgpot.D2CpmdPot, rgpot.SWPot, rgpot.EDIPPot, rgpot.LenoskyPot, rgpot.TersoffPot, rgpot.EAMAlPot, rgpot.EAMTablePot, rgpot.FeHePot, rgpot.CuH2Pot, rgpot.WaterHPot, rgpot.D3Pot, rgpot.D4Pot, rgpot.ExprPot, rgpot.SumPot, rgpot.EMTPot, rgpot.MEAMPot

Inputs  
`positions`, `atom_types` and `box` as in the conventions. `scheme` has no default: `"analytic"` uses the kernel's closed-form Hessian, available for `LJPot` and `MorsePot`; `"ad"` its dual-number Hessian, available for `LJPot`; `"exact"` is `"analytic"`, else `"ad"`; `"central"` differences the forces at `x +- step` along every coordinate. `step` is that displacement; 0 means 1e-3 Angstrom.

Units  
positions, box and `step` in Angstrom; the Hessian in eV/Angstrom<sup>2</sup>.

Outputs  
a tuple `(hessian, scheme)`: a new float64 array of shape `(3N, 3N)`, row and column `3 i + k` for axis `k` of atom `i`, and the name of the scheme that computed it, `"exact"` reporting `"analytic"` or `"ad"`. `"central"` makes `6 N` force calls, which bypass the centre of `hvp` and are counted in `derivative_counts()`, and returns a symmetric matrix. The kernel runs with the interpreter released.

Errors  
an unknown `scheme`, `"analytic"`, `"ad"` or `"exact"` on a class without what it needs, or a negative or non-finite `step` raise `ValueError` before any force call; a missing `scheme` raises `TypeError`. A non-finite energy, force or Hessian raises `rgpot.NumericalError`. The conventions list the other input errors.

The Hessians follow `rgpot_potential_hessian`; see the [C ABI reference](c_abi.md).

#### `.hvp_centre`

``` python
hvp_centre(positions, atom_types, box)
```

Applies to  
rgpot.LJPot, rgpot.LJClusterPot, rgpot.MorsePot, rgpot.QSCPot, rgpot.MullerBrownPot, rgpot.D2Pot, rgpot.D2CpmdPot, rgpot.SWPot, rgpot.EDIPPot, rgpot.LenoskyPot, rgpot.TersoffPot, rgpot.EAMAlPot, rgpot.EAMTablePot, rgpot.FeHePot, rgpot.CuH2Pot, rgpot.WaterHPot, rgpot.D3Pot, rgpot.D4Pot, rgpot.ExprPot, rgpot.SumPot, rgpot.EMTPot, rgpot.MEAMPot

Inputs  
`positions`, `atom_types` and `box` as in the conventions.

Units  
energy eV; forces eV/Angstrom; variance eV<sup>2</sup>.

Outputs  
a tuple `(energy, forces, variance)` at the geometry. The geometry becomes the centre that forward `hvp` products reuse; a geometry equal to the current centre is served without a force call. A force call that raised is stored like a result: the same bits raise the same error without another call, until `invalidate_hvp` or a new geometry.

Errors  
non-finite positions raise `ValueError`; a non-finite energy or force raises `rgpot.NumericalError`; the conventions list the other input errors.

#### `.invalidate_hvp`

``` python
invalidate_hvp()
```

Applies to  
rgpot.LJPot, rgpot.LJClusterPot, rgpot.MorsePot, rgpot.QSCPot, rgpot.MullerBrownPot, rgpot.D2Pot, rgpot.D2CpmdPot, rgpot.SWPot, rgpot.EDIPPot, rgpot.LenoskyPot, rgpot.TersoffPot, rgpot.EAMAlPot, rgpot.EAMTablePot, rgpot.FeHePot, rgpot.CuH2Pot, rgpot.WaterHPot, rgpot.D3Pot, rgpot.D4Pot, rgpot.ExprPot, rgpot.SumPot, rgpot.EMTPot, rgpot.MEAMPot

Inputs  
none.

Units  
none.

Outputs  
`None`; the next `hvp` or `hvp_centre` call computes a new centre. The counters stay.

Errors  
none.

#### `.hvp_counts`

``` python
hvp_counts()
```

Applies to  
rgpot.LJPot, rgpot.LJClusterPot, rgpot.MorsePot, rgpot.QSCPot, rgpot.MullerBrownPot, rgpot.D2Pot, rgpot.D2CpmdPot, rgpot.SWPot, rgpot.EDIPPot, rgpot.LenoskyPot, rgpot.TersoffPot, rgpot.EAMAlPot, rgpot.EAMTablePot, rgpot.FeHePot, rgpot.CuH2Pot, rgpot.WaterHPot, rgpot.D3Pot, rgpot.D4Pot, rgpot.ExprPot, rgpot.SumPot, rgpot.EMTPot, rgpot.MEAMPot

Inputs  
none.

Units  
none; the values are counts.

Outputs  
a dict with `products` (products answered), `force_calls` (force evaluations made), `centre_reused` (requests served from the centre) and `analytic` (products from the kernel's own product), counted over `hvp` and `hvp_centre`.

Errors  
none.

#### `.reset_hvp_counts`

``` python
reset_hvp_counts()
```

Applies to  
rgpot.LJPot, rgpot.LJClusterPot, rgpot.MorsePot, rgpot.QSCPot, rgpot.MullerBrownPot, rgpot.D2Pot, rgpot.D2CpmdPot, rgpot.SWPot, rgpot.EDIPPot, rgpot.LenoskyPot, rgpot.TersoffPot, rgpot.EAMAlPot, rgpot.EAMTablePot, rgpot.FeHePot, rgpot.CuH2Pot, rgpot.WaterHPot, rgpot.D3Pot, rgpot.D4Pot, rgpot.ExprPot, rgpot.SumPot, rgpot.EMTPot, rgpot.MEAMPot

Inputs  
none.

Units  
none.

Outputs  
`None`; every `hvp_counts()` and `derivative_counts()` value becomes 0. The centre stays.

Errors  
none.

#### `.has_analytic_hvp`

``` python
has_analytic_hvp()
```

Applies to  
rgpot.LJPot, rgpot.LJClusterPot, rgpot.MorsePot, rgpot.QSCPot, rgpot.MullerBrownPot, rgpot.D2Pot, rgpot.D2CpmdPot, rgpot.SWPot, rgpot.EDIPPot, rgpot.LenoskyPot, rgpot.TersoffPot, rgpot.EAMAlPot, rgpot.EAMTablePot, rgpot.FeHePot, rgpot.CuH2Pot, rgpot.WaterHPot, rgpot.D3Pot, rgpot.D4Pot, rgpot.ExprPot, rgpot.SumPot, rgpot.EMTPot, rgpot.MEAMPot

Inputs  
none.

Units  
none.

Outputs  
`True` when the kernel has its own Hessian-vector product, so `scheme`'auto'= uses it. Of these classes `MorsePot`, `MullerBrownPot`, `LJPot`, `QSCPot` and `CuH2Pot` return `True`. The query is read-only and reads `primary().caps()`, as for `caps()`.

Errors  
none.

#### `.derivative_caps`

``` python
derivative_caps()
```

Applies to  
rgpot.LJPot, rgpot.LJClusterPot, rgpot.MorsePot, rgpot.QSCPot, rgpot.MullerBrownPot, rgpot.D2Pot, rgpot.D2CpmdPot, rgpot.SWPot, rgpot.EDIPPot, rgpot.LenoskyPot, rgpot.TersoffPot, rgpot.EAMAlPot, rgpot.EAMTablePot, rgpot.FeHePot, rgpot.CuH2Pot, rgpot.WaterHPot, rgpot.D3Pot, rgpot.D4Pot, rgpot.ExprPot, rgpot.SumPot, rgpot.EMTPot, rgpot.MEAMPot

Inputs  
none.

Units  
none; flags and counts of force calls.

Outputs  
a dict with the flags `hvp_analytic`, `hvp_ad`, `hvp_fd`, `hessian_analytic`, `hessian_ad` and `hessian_fd`, the schemes `hvp` and `hessian` have for this kernel, and the costs `hvp_forward_force_calls` (1, plus 1 for a new centre), `hvp_central_force_calls` (2) and `hessian_central_force_calls_per_atom` (6). The finite-difference flags are always `True`; an analytic or dual-number scheme makes no force call. The query is read-only and reads `primary().caps()`, as for `caps()`.

Errors  
none.

#### `.derivative_counts`

``` python
derivative_counts()
```

Applies to  
rgpot.LJPot, rgpot.LJClusterPot, rgpot.MorsePot, rgpot.QSCPot, rgpot.MullerBrownPot, rgpot.D2Pot, rgpot.D2CpmdPot, rgpot.SWPot, rgpot.EDIPPot, rgpot.LenoskyPot, rgpot.TersoffPot, rgpot.EAMAlPot, rgpot.EAMTablePot, rgpot.FeHePot, rgpot.CuH2Pot, rgpot.WaterHPot, rgpot.D3Pot, rgpot.D4Pot, rgpot.ExprPot, rgpot.SumPot, rgpot.EMTPot, rgpot.MEAMPot

Inputs  
none.

Units  
none; the values are counts.

Outputs  
a dict with `hvp_forward`, `hvp_central`, `hvp_analytic` and `hvp_ad`, the products each scheme answered, a zero direction under the scheme its request resolved to; `hessian_central`, `hessian_analytic` and `hessian_ad`, the Hessians each scheme answered; and `hessian_force_calls`, the force calls of central Hessians. A refused request counts nowhere.

Errors  
none.

#### `.energy_gradient`

``` python
energy_gradient(positions, atom_types, box)
```

Applies to  
rgpot.StillingerWeberSi, rgpot.TersoffSiC

Inputs  
`positions` of shape `(n_atoms, 3)`, or `(n_config, n_atoms, 3)` for a batch, float64 C-contiguous. A batch shares `atom_types` (`n_atoms` integers) and `box` `(3, 3)`, and enters the library once.

Units  
positions and box in Angstrom; energy eV; gradient eV/Angstrom.

Outputs  
for one configuration, a tuple of the energy (float) and dE/dx, a `(n_atoms, 3)` float64 array. For a batch, a tuple of a `(n_config,)` energy array and a `(n_config, n_atoms, 3)` gradient array. The gradient is minus the forces of `__call__`. The kernel runs with the interpreter released.

Errors  
`box` not `(3, 3)` raises `ValueError` `box must have shape (3, 3)`. `positions` of another rank, or whose last axis is not 3, raises `ValueError`. A non-float64 or non-contiguous array raises `TypeError`; `atom_types` errors are those of the conventions. `TersoffSiC` raises `ValueError` for an atomic number other than 6 or 14. The energy is not checked for non-finite values.

``` python
import numpy as np
import rgpot

pot = rgpot.StillingerWeberSi()
si = np.array([[0.0, 0.0, 0.0], [2.35, 0.0, 0.0], [0.0, 2.35, 0.0]])
box = np.eye(3) * 20.0
energy, gradient = pot.energy_gradient(si, [14, 14, 14], box)
energies, gradients = pot.energy_gradient(np.stack([si, si]), [14, 14, 14], box)
print(type(energy).__name__, gradient.shape, energies.shape, gradients.shape)
_, forces, _ = pot(si, [14, 14, 14], box)
print(np.array_equal(forces, -gradient))
```

``` example
float (3, 3) (2,) (2, 3, 3)
True
```

#### `.native_u0`

``` python
native_u0()
```

Applies to  
rgpot.GromacsPot, rgpot.OpenMMPot

Inputs  
none.

Units  
kJ/mol.

Outputs  
the well depth stored for the engine, `u0` converted from eV.

Errors  
none.

#### `.native_cutoff`

``` python
native_cutoff()
```

Applies to  
rgpot.GromacsPot, rgpot.OpenMMPot

Inputs  
none.

Units  
nanometres.

Outputs  
the cutoff stored for the engine, `cutoff` converted from Angstrom.

Errors  
none.

#### `.native_psi`

``` python
native_psi()
```

Applies to  
rgpot.GromacsPot, rgpot.OpenMMPot

Inputs  
none.

Units  
nanometres.

Outputs  
the zero crossing stored for the engine, `psi` converted from Angstrom.

Errors  
none.

### Class-specific members

#### `rgpot.QSCPot.set_element_parameter`

``` python
set_element_parameter(z, n, m, epsilon, c, a)
```

Inputs  
`z` (atomic number, integer), `n` (repulsive exponent), `m` (density exponent), `epsilon` (energy scale), `c` (embedding coefficient) and `a` (lattice length scale).

Units  
`epsilon` eV; `a` Angstrom; `z`, `n`, `m` and `c` dimensionless.

Outputs  
`None`; adds or replaces the Quantum Sutton-Chen parameter row of atomic number `z` and drops any cached Hessian-vector centre.

Errors  
`ValueError` when `z < 1`, `n < 1`, `m < 1`, when `epsilon`, `c` or `a` is not positive, or when any parameter is not finite.

#### `rgpot.ExprPot.expression`

Inputs  
none; a read-only property.

Units  
none.

Outputs  
the expression string given to the constructor.

Errors  
none.

#### `rgpot.ExprPot.cutoff`

Inputs  
none; a read-only property.

Units  
Angstrom.

Outputs  
the largest cutoff among the terms: the periodic cell width the expression needs to exceed twice for a minimum-image kernel to see every neighbour. A term given as a kind string or as a dict with no `"cutoff"` key counts the default cutoff of its class. A `"d2"`, `"d2cpmd"`, `"d3"` or `"d4"` term needs no wider cell and counts 0. An expression of only those terms reports 0.0.

Errors  
none; an unknown kind already raised `ValueError` in the constructor.

#### `rgpot.ExprPot.image_cutoff`

Inputs  
none; a read-only property.

Units  
Angstrom.

Outputs  
the largest distance at which a term counts a periodic image. It equals `cutoff` unless a `"d2"` term has a larger cutoff: that term sums its images in any cell, so `cutoff` counts it as 0. `RgpotCalculator` keeps the images of an open structure this far apart.

Errors  
none.

#### `rgpot.ExprPot.d_energy_d_term`

``` python
d_energy_d_term(name)
```

Inputs  
`name`, a term name.

Units  
none; the derivative of the expression with respect to one child energy is eV/eV.

Outputs  
the float df/dE<sub>name</sub> from the derivative compiled at construction, evaluated at the child energies of this thread's last force call (all zero before the first call). A call through `evaluate_batch` does not update it.

Errors  
a name that is not a term raises `ValueError` `ExprPot name 'NAME' is not a term`.

#### `rgpot.SumPot.cutoff`

Inputs  
none; a read-only property.

Units  
Angstrom.

Outputs  
the largest cutoff among the enabled terms, counted as for `ExprPot.cutoff`. A disabled term is not counted. A sum with no enabled term, or only terms that need no wider cell, reports 0.0.

Errors  
none; an unknown kind on an enabled term already raised `ValueError` in the constructor.

#### `rgpot.SumPot.image_cutoff`

Inputs  
none; a read-only property.

Units  
Angstrom.

Outputs  
the largest distance at which an enabled term counts a periodic image, as `ExprPot.image_cutoff`.

Errors  
none.

#### `rgpot.SumPot.components`

``` python
components()
```

Inputs  
none.

Units  
`energy` eV, `forces` eV/Angstrom, `variance` eV<sup>2</sup>, `stress` eV/Angstrom<sup>3</sup>, each the term's own value before its weight.

Outputs  
a list with one dict per term, in order, from this thread's last call: `name`, `weight`, `enabled`, `evaluated`, `energy`, `forces` (an `(N, 3)` array, `(0, 3)` for a term that was not evaluated), `variance` and `stress` (a `(3, 3)` array, or `None` when the term reported none). A call through `evaluate_batch` does not update it.

Errors  
none.

#### `rgpot.IPIPot.stress`

``` python
stress()
```

Inputs  
none.

Units  
eV/Angstrom<sup>3</sup>.

Outputs  
the Cauchy stress of the last call, a `(3, 3)` float64 array, from the driver's virial; `None` before a call that published one.

Errors  
none.

#### `rgpot.IPIPot.endpoint`

Inputs  
none; a read-only property.

Units  
none.

Outputs  
the bound address as a string, for example `tcp:127.0.0.1:PORT` with the port the system chose for `tcp:0`.

Errors  
none.

#### `rgpot.XcKernel`

``` python
rgpot.XcKernel(name)
```

Inputs  
`name`, a contraction kernel from `XcKernel.catalog()`, for example `"xck_lda_r_o1"`.

Units  
none.

Outputs  
an exchange-correlation contraction kernel. It is not a geometry potential: it takes basis-function values on a grid and Libxc derivative arrays that the host evaluates, and returns an AO matrix. `None` when `rgpot.has_xckernel` is false.

Errors  
an unknown name raises `ValueError` `unknown XcKernel: NAME`.

#### `rgpot.XcKernel.catalog`

``` python
catalog()
```

Inputs  
none; a static method.

Units  
none.

Outputs  
a list of the kernel names: LDA, GGA, meta-GGA with tau and meta-GGA with the Laplacian, at orders 1 and 2.

Errors  
none.

#### `rgpot.XcKernel.name`

Inputs  
none; a read-only property.

Units  
none.

Outputs  
the kernel name given to the constructor.

Errors  
none.

#### `rgpot.XcKernel.scal_names`

``` python
scal_names()
```

Inputs  
none.

Units  
none.

Outputs  
the list of keys `contract` reads from `scal`, in the kernel's operand order.

Errors  
none.

#### `rgpot.XcKernel.contract`

``` python
contract(chi, dchi=None, scal=None, lapl_chi=None, hess_chi=None)
```

Inputs  
`chi` is the basis values, float64 C-contiguous `(nbf, npts)`. `dchi` is the gradients `(3, nbf, npts)`, or `None`; only the LDA kernels accept `None`. `scal` is required although the stub writes it as `None`: a dict from each `scal_names()` key to a float64 array of shape `(npts,)` or `(npts, 1)`. `lapl_chi` `(nbf, npts)` is required by the `xck_mgga_lapl_` kernels; `hess_chi` is `(6, nbf, npts)` or `None`. `k.contract(chi, None, scal)` and `k.contract(chi, scal=scal)` both leave `dchi` unset.

Units  
none are converted; the result has the units of the host's arrays (atomic units for Libxc output).

Outputs  
a new float64 `(nbf, nbf)` array, the contraction accumulated into zeros. The kernel runs with the interpreter released.

Errors  
`scal` omitted or `None` raises `TypeError`. A wrong shape of `dchi`, `lapl_chi`, `hess_chi` or a `scal` array raises `ValueError` naming it. `chi` that is not two-dimensional raises `ValueError`; `chi` of the wrong dtype or order raises `TypeError`. A missing gradient or Laplacian, or a missing `scal` key, raises `RuntimeError` `XcKernel.contract rc=K`.

``` python
import numpy as np
import rgpot

name = "xck_lda_r_o1"
assert name in rgpot.XcKernel.catalog()
k = rgpot.XcKernel(name)
nbf, npts = 2, 4
chi = np.ones((nbf, npts))
scal = {s: np.ones(npts) for s in k.scal_names()}
out = k.contract(chi, scal=scal)
assert out.shape == (nbf, nbf)
assert np.array_equal(out, k.contract(chi, None, scal))
```

#### `rgpot.XcKernel.fields_from_density`

``` python
fields_from_density(chi, dchi, density, lapl_chi=None, hess_chi=None)
```

Inputs  
a static method. `chi` `(nbf, npts)`, `dchi` `(3, nbf, npts)` or `None`, `lapl_chi` and `hess_chi` as for `contract`. `density` is the AO density matrix, float64 C-contiguous `(nbf, nbf)`, symmetric or a transition density.

Units  
none are converted; the fields have the units of the inputs.

Outputs  
a dict with `rho`, `sigma`, `tau` and `lapl`, each a float64 `(npts, 1)` array, and `grad_rho`, a `(3, npts)` array. With `dchi` `None` every field is zero. `lapl` is zero without `lapl_chi`.

Errors  
`density` not `(nbf, nbf)` raises `ValueError`; the shape errors of `contract` apply to the other arrays. `chi` or `density` of the wrong dtype or order raises `TypeError`.

#### `rgpot.XTBDlopen`

``` python
rgpot.XTBDlopen(engine_path='', method='GFN2-xTB', accuracy=1.0, electronic_temperature=300.0, max_iterations=250, charge=0.0, uhf=0, scc_rescue=True)
```

Inputs  
`engine_path`, as `rgpot::XTBDlopenConfig`: when empty the frontend searches `RGPOT_XTB_ENGINE`, `XTB_ENGINE`, the bare soname, then `EON_POTENTIALS_PATH` and `RGPOT_ENGINE_PATH`. `method` is `"GFN2-xTB"`, `"GFN1-xTB"`, `"GFN0-xTB"` or `"GFN-FF"`. The other arguments are the `rgpot::XTBConfig` fields of the same name.

Units  
`electronic_temperature` K; `charge` elementary charges.

Outputs  
a GFN-xTB potential over `libxtb_engine` opened with `dlopen`. Calling it with `positions`, `atom_types` and `box` returns `(energy, forces, variance)` as in the conventions. Calls on one object are serialized. The molecule is open: a call does not read `box`, and `caps()` reports `periodic` and `stress` false. For GFN1-xTB or GFN2-xTB on a periodic cell use a `potserv` that has tblite, as `TBLiteGFN1` or `TBLiteGFN2`, with `rgpot.ase.RgpotRpcCalculator`.

Errors  
an unknown `method` raises `ValueError`. No engine library, an ABI mismatch, a failed create, or `scc_rescue` false with an engine that cannot switch the rescue off raise `RuntimeError`. A call whose SCC does not converge with the rescue off raises `rgpot.SccNotConverged`; any other failed call raises `RuntimeError`.

#### `rgpot.XTBDlopen.__call__`

``` python
__call__(positions, atom_types, box)
```

Inputs  
`positions`, `atom_types` and `box` as in the conventions.

Units  
energy eV; forces eV/Angstrom.

Outputs  
`(energy, forces, variance)`; the variance is 0.0.

Errors  
as `rgpot.XTBDlopen`.

#### `rgpot.XTBDlopen.last_eval_flags`

Inputs  
none; a read-only property.

Units  
none.

Outputs  
the `rgpot.EVAL_*` bits of the last successful call, 0 for a plain SCC, before the first call and after a failed one.

Errors  
none.

#### `rgpot.XTBDlopen.last_scc_rescued`

Inputs  
none; a read-only property.

Units  
none.

Outputs  
true when `last_eval_flags` has `rgpot.EVAL_SCC_RESCUED`.

Errors  
none.

#### `rgpot.XTBDlopen.scc_rescue`

``` python
scc_rescue(arg, /)
```

Inputs  
a bool to set; a read-write property.

Units  
none.

Outputs  
whether the engine retries a nonconverged SCC with a smeared occupation.

Errors  
setting it on an engine without `rgpot_xtb_set_scc_rescue` raises `RuntimeError`.

#### `rgpot.XTBDlopen.reports_eval_flags`

Inputs  
none; a read-only property.

Units  
none.

Outputs  
false for an engine that predates evaluation flags, whose `last_eval_flags` is always 0.

Errors  
none.

#### `rgpot.XTBDlopen.engine_revision`

Inputs  
none; a read-only property.

Units  
none.

Outputs  
the source revision the engine was built from, or the empty string when the engine does not say.

Errors  
none.

### ASE module

`rgpot.ase` imports ASE; `import rgpot` does not. `RgpotRpcCalculator` is resolved on first access, so the package imports without `pycapnp`. Units are ASE units: energy in eV, forces in eV/Angstrom and stress in eV/Angstrom<sup>3</sup>. The how-to is [ASE how-to](../howto/ase.md).

#### `rgpot.ase.RgpotCalculator`

``` python
rgpot.ase.RgpotCalculator(potential, *, numerical_stress=False, stress_step=1e-6, tile_short_cells=True, **kwargs)
```

Inputs  
`potential`, an rgpot potential object or a kind string naming a potential class of this build (see `available_kinds`); other keyword arguments are ASE calculator arguments (`label`, `directory`, …) or, for a kind string, the constructor arguments of the potential class, for example `u0`, `cutoff`, `psi`, `switch_width` for `"lj"`. `numerical_stress` adds `stress` for a kernel that writes none, from a central difference of the energy under six cell strains of `stress_step`; each stress then costs twelve energy calls. `tile_short_cells` defaults to true, and a periodic cell whose perpendicular width is at most twice the cutoff is then tiled. Set it false to pass that cell to the kernel. Which kernels then match the tiled energy is listed with the calculator below.

Units  
eV, eV/Angstrom, eV/Angstrom<sup>3</sup>; `stress` is ASE Voigt order `(xx, yy, zz, yz, xz, xy)` with ASE's sign, and the per-atom `stresses` sum to `stress`. `free_energy` equals `energy`.

Outputs  
an ASE calculator over the potential. `implemented_properties` is `energy`, `free_energy` and `forces`, plus `stress` when the kernel reports one or `numerical_stress` is set, plus `energies` when the potential has `evaluate_per_atom` and `stresses` when it also reports stress. With the constructor defaults, the kernels that supply each property are:

| Potential | `stress` | `energies` |
|----|----|----|
| `LJPot` | yes | yes |
| `MorsePot` | yes | yes |
| `LJClusterPot` | yes | yes |
| `D2Pot` | yes | no |
| `D2CpmdPot` | yes | no |
| `StillingerWeberSi` | yes | no |
| `TersoffSiC` | yes | no |
| `SWPot` | yes | no |
| `TersoffPot` | yes | no |
| `IPIPot` | yes | no |
| `SumPot` | when at least one term is enabled and every enabled term reports it | no |
| `EAMTablePot` | yes | yes |
| `MEAMPot` | yes | no |
| `D4Pot` | only with `periodic` true (default false) | no |
| `EMTPot` | yes | yes |
| `EDIPPot` | yes | no |
| `LenoskyPot` | yes | no |
| `EAMAlPot` | yes | no |
| `FeHePot` | yes | no |
| `CuH2Pot` | yes | no |
| `WaterHPot` | no | no |
| `MullerBrownPot` | no | no |
| `D3Pot` | yes | no |
| `ExprPot` | no | no |
| `GromacsPot` | yes in process, no through a native engine | no |
| `OpenMMPot` | yes in process, no through a native engine | no |
| `LammpsPot` | only when a lammpc profile declares it | no |

`stresses` is listed for `LJPot`, `LJClusterPot`, `MorsePot`, `EMTPot` and a default `EAMTablePot`. That `EAMTablePot` kernel has `evaluate_per_atom` and advertises stress with the constructor flag left false. `EMTPot` has no such flag and always advertises stress. `SumPot` reports stress only when at least one term is enabled and every enabled term reports it. `IPIPot` has no `caps()`. `RgpotCalculator` lists `stress` because `stress()` is callable. On a cell of positive volume the kernel records the driver virial as a stress. ASE `SocketClient.run` with `use_stress` false sends a zero virial, so `get_stress` returns zeros. `GromacsPot` and `OpenMMPot` report stress in process and none when a native engine library evaluates the call. `LammpsPot` reports stress only when a lammpc profile declares it. None of the three splits the energy per atom. `MEAMPot` publishes stress when its constructor `stress` flag is true or when `compute_stress` is true. ASE sets `compute_stress` because `caps().stress` is true, so a default `MEAMPot` lists `stress`. It has no per-atom energies. The table lists every kernel. A kernel absent from a build is `None` in the module. `PotentialCache` is `None` when `has_cache` is false, `D3Pot` when `has_dftd3` is false, `D4Pot` when `has_dftd4` is false, `ExprPot` when `has_expr` is false, `XcKernel` when `has_xckernel` is false, `EAMTablePot` when `has_eam_table` is false, and `IPIPot` when `has_ipi` is false. `SWPot`, `EDIPPot`, `LenoskyPot`, `TersoffPot`, `EAMAlPot`, `FeHePot`, `CuH2Pot` and `WaterHPot` are `None` when `has_fortran_pots` is false. A kernel without `stress` raises `PropertyNotImplementedError` from `get_stress`; it does not return a zero tensor. With `tile_short_cells` left true, a periodic cell whose perpendicular width is at most twice its cutoff is tiled. Set `tile_short_cells` false to pass that cell to the kernel. The short cell matches the tiled energy and forces only for a kernel that sums every image inside the cutoff, including an atom's own images. A kernel that keeps one minimum image does not. A kernel that refuses a short cell raises. `LJPot`, `MorsePot` and `EAMTablePot` still use one minimum image when every periodic face is wider than twice the cutoff.

These kernels sum every image inside the cutoff. Where the calculator tiles the cell, the short cell matches the tiled energy and forces.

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

These kernels keep one image.

- `D2CpmdPot` folds each pair once (`CppCore/rgpot/D2Pot/D2CpmdPot.cc`). The calculator does not tile it, because its cutoff entry is 0. The energy is that one image.
- `WaterHPot` wraps each leg to the nearest image and has no cutoff (`CppCore/rgpot/fortran/rgpot_water_h.f90`). The calculator does not tile it.

These kernels are not periodic, so a periodic cell raises and is not tiled.

- `LJClusterPot` does not fold pair vectors (`CppCore/rgpot/LennardJones/LJClusterPot.hpp`).
- `D3Pot` leaves every periodicity flag false (`CppCore/rgpot/D3Pot/D3Pot.cc` and `CppCore/rgpot/D3Pot/D3Pot.hpp`).
- `MullerBrownPot` reports that it is not periodic (`CppCore/rgpot/Models/ModelPots.cc`).

These kernels hand the cell to code outside this image walk.

- `D4Pot` passes the lattice and the periodic flag to `dftd4_get_dispersion` (`CppCore/rgpot/D4Pot/D4Pot.cc`). The image sum is not in this repository.
- `IPIPot` sends the positions and the cell to the driver (`CppCore/rgpot/IPIPot/IPIPot.cc`).
- `LammpsPot` sends the geometry to the legacy engine or a lammpc profile (`CppCore/rgpot/ExternalPot/ExternalPot.cc`).

A built-in cutoff entry of 0 means the calculator does not build a supercell. That entry is not an image rule. An open cell is padded to a cubic box of at least 100 Angstrom whose side is a multiple of 50 Angstrom, and a slab or wire cell is orthogonalised. The calculator pickles and copies when it was built from a kind string or a bound rgpot potential.

Errors  
an unknown kind raises `ValueError` listing the kinds of the build; a constructor argument the class does not accept raises `ValueError` listing the accepted names; keyword arguments with a potential object raise `ValueError`; an object that is neither a potential nor a kind string raises `TypeError`. A non-periodic kernel with a periodic `pbc` raises `ValueError` asking for `pbc=False`. Pickling a calculator over a potential it cannot rebuild raises `TypeError`. `calculate` is not reentrant; only `__rg_evaluate__` may run on several threads.

#### `rgpot.ase.RgpotCalculator.potential`

Inputs  
none; a read-only property.

Units  
none.

Outputs  
the rgpot potential object the calculator evaluates.

Errors  
none.

#### `rgpot.ase.RgpotCalculator.set`

``` python
set(**kwargs)
```

Inputs  
ASE calculator keywords, or constructor arguments of the potential.

Units  
those of the argument.

Outputs  
the dict of changed parameters, as ASE returns. A changed potential argument rebuilds the potential and resets the stored results.

Errors  
a potential argument on a calculator that cannot rebuild its potential raises `ValueError`, and so does a new `potential` (build a new calculator to change the kind).

#### `rgpot.ase.RgpotCalculator.calculate`

``` python
calculate(atoms=None, properties=None, system_changes=all_changes)
```

Inputs  
the `Atoms`, the requested properties and the ASE change flags.

Units  
eV, eV/Angstrom, eV/Angstrom<sup>3</sup>.

Outputs  
nothing; `self.results` holds `energy`, `free_energy` and `forces` and, when reported, `stress`, `energies` and `stresses`.

Errors  
a request through `get_property` for `stress` on a kernel without one, with `numerical_stress` off, raises ASE's `PropertyNotImplementedError`. Numerical stress on a cell of zero volume raises `ValueError`.

#### `rgpot.ase.RgpotCalculator.get_hessian`

``` python
get_hessian(atoms)
```

Inputs  
`atoms`, ignored.

Units  
none.

Outputs  
nothing; no bound potential reports an analytic Hessian.

Errors  
always raises `NotImplementedError` naming the potential class.

#### `rgpot.ase.RgpotCalculator.calculate_many`

``` python
calculate_many(frames, properties=("energy", "forces"), *, attach=False, threads=0)
```

Inputs  
`frames`, an iterable of `Atoms`; `properties`; `attach`, which writes a `SinglePointCalculator` onto each `Atoms`; `threads`, the `BatchEvaluator` worker count, where 0 selects the hardware concurrency.

Units  
eV, eV/Angstrom, eV/Angstrom<sup>3</sup>.

Outputs  
a list with one dict per frame holding the requested `energy`, `free_energy`, `forces` and, on an analytic kernel, `stress`. Energy and forces match one `calculate` call per frame bit for bit, and the worker count is not part of the result. The frames are not mutated.

Errors  
the geometry errors of the constructor, per frame.

#### `rgpot.ase.RgpotRpcCalculator`

``` python
rgpot.ase.RgpotRpcCalculator(host="localhost", port=12345, *, server_proc=None, orbital_key=None, **kwargs)
```

Inputs  
`host` and `port` of a running `potserv`. `server_proc` is an optional managed process this calculator stops on `close` (prefer `spawn`). `orbital_key` is the optional image or bead key sent with each calculation. Other keywords are ASE calculator arguments.

Units  
the `ForceInput` defaults, Angstrom and eV, which are ASE's units. A full cell is sent as it is, and `pbc` goes with it as `ForceInput.periodic` when it leaves an axis open and the server reads it. Without one, each axis that has no lattice vector is open. A cluster is sent in a 100 Angstrom cube, or a larger one when it spans 50 Angstrom or more, and a slab or a wire keeps its periodic vectors.

Outputs  
a calculator whose `implemented_properties` are `energy`, `free_energy` and `forces`, plus `stress` when the server potential reports that capability; `free_energy` equals `energy`. `stress` stays listed when `Capabilities.periodic` is `unsupported`. The constructor reads the server capabilities once connected and keeps them. They are read again before each stress, before each call with an open axis in a full cell, before a refusal of forces, after a failed call, and when a reply does not fit them: forces from a server that declared none, no forces from one that declared them, or a stress that was not asked for. A server that `configure` changes behind the connection is noticed there. `implemented_properties` lists the capabilities of the last reading. It retries the connection 120 times, 0.25 s apart.

Errors  
a server that cannot be reached raises `RuntimeError` naming the address; a missing `pycapnp` raises its import error. A second thread that enters `calculate` or `close` while the first is inside raises `RuntimeError`.

#### `rgpot.ase.RgpotRpcCalculator.spawn`

``` python
spawn(server_bin, potential="CuH2", port=None, *, startup_timeout=30.0, **kwargs)
```

Inputs  
`server_bin`, the `potserv` path, or `None` to read `RGPOT_POTSERV_BIN`; `potential`, the name passed to `potserv`; `port`, or `None` for a free one; `startup_timeout`, accepted and ignored.

Units  
none.

Outputs  
a calculator bound to a `potserv` it launched; a class method. Closing the calculator kills that process. The standard error of `potserv`, with its warnings and the messages of the engine, is that of the Python process; its standard output is discarded.

Errors  
a missing binary raises `FileNotFoundError`; a failed connection kills the process and re-raises.

#### `rgpot.ase.RgpotRpcCalculator.calculate_many`

``` python
calculate_many(frames)
```

Inputs  
`frames`, an iterable of `Atoms`, which may differ in size. `atoms.info["rgpot_orbital_key"]` counts for each frame.

Units  
eV and eV/Angstrom.

Outputs  
a list with one dict per frame holding `energy`, `free_energy` and `forces`, equal to those of one `calculate` call per frame bit for bit. A server whose energy is an estimate gives `energy_uncertainty` and `energy_samples` in place of `forces`. A frame whose engine said something also has `engine_message`. The requests go to the server without waiting for the replies before them. At most 64 requests, and at most 8 MiB of them unless one frame is larger, wait for a reply at one time. The `atoms` and `results` of the calculator keep their values.

Errors  
`RuntimeError` when a request fails. The message names the first frame that failed, counted from 0. `CalculatorError` when a frame leaves an axis of a full cell open and the server cannot; then no frame is sent.

#### `rgpot.ase.RgpotRpcCalculator.calculate_hvp_many`

``` python
calculate_hvp_many(frames, directions)
```

Inputs  
`frames` as for `calculate_many`; `directions`, one `(N, 3)` array for each frame. Several directions at one geometry take the same frame several times.

Units  
eV/Angstrom<sup>2</sup> times the unit of the direction.

Outputs  
a list with one `(N, 3)` array per frame, the analytic second derivative of the energy times the direction.

Errors  
`PropertyNotImplementedError` when the potential of the server has no analytic product, `ValueError` when the directions do not fit the frames, and `CalculatorError` and `RuntimeError` as for `calculate_many`.

#### `rgpot.ase.RgpotRpcCalculator.select_orbitals`

``` python
select_orbitals(key)
```

Inputs  
`key`, the image or bead whose orbitals later calculations use.

Units  
none.

Outputs  
nothing; the key is sent with each later `ForceInput`. `atoms.info["rgpot_orbital_key"]` overrides it for that calculation.

Errors  
conversion of a value that is not integer-like raises `TypeError` or `ValueError`.

#### `rgpot.ase.RgpotRpcCalculator.energy_stochastic`

``` python
energy_stochastic
```

Inputs  
none; a read-only property.

Units  
none.

Outputs  
`True` when the server declares its energy a statistical estimate (`Capabilities.energyStochastic`), as the QMCPACK backend does. The calculator then implements `energy` and `free_energy` only, because such a server returns no forces. A server that predates the field reads as `False`.

Errors  
none.

#### `rgpot.ase.RgpotRpcCalculator.get_energy_uncertainty`

``` python
get_energy_uncertainty(atoms=None)
```

Inputs  
`atoms`, the frame to evaluate; `None` uses the calculator's own.

Units  
eV.

Outputs  
one standard error of the energy (`PotentialResult.energyUncertainty`), evaluating the energy first when there is no current result. The `GPR` backend samples nothing, and the number is the standard deviation of the energy that its model predicts. It is 0.0 for a server that states none. The same number is `results["energy_uncertainty"]` after a calculation against a server that states one.

Errors  
as `calculate`.

#### `rgpot.ase.RgpotRpcCalculator.get_engine_message`

``` python
get_engine_message(atoms=None)
```

Inputs  
`atoms`, the frame to evaluate; `None` uses the calculator's own.

Units  
none.

Outputs  
what an engine library of the server said with the result (`PotentialResult.engineMessage`), one line `<engine>: <message>` for each message, evaluating the energy first when there is no current result. It is empty when the engine said nothing and for a server that predates the field. The same text is `results["engine_message"]` when there is one. The first time that the process gets a line, the calculator writes it to standard error as `rgpot: <engine>: <message>`. It does not after `spawn`, because the server writes there itself.

Errors  
as `calculate`.

#### `rgpot.ase.RgpotRpcCalculator.get_energy_samples`

``` python
get_energy_samples(atoms=None)
```

Inputs  
`atoms`, the frame to evaluate; `None` uses the calculator's own.

Units  
none.

Outputs  
the effective independent samples behind the energy (`PotentialResult.energySamples`), or 0 for a server whose energy is not sampled. The same number is `results["energy_samples"]` after a calculation against a server that states an uncertainty.

Errors  
as `calculate`.

#### `rgpot.ase.RgpotRpcCalculator.calculate`

``` python
calculate(atoms=None, properties=("energy",), system_changes=all_changes)
```

Inputs  
the `Atoms`, properties and change flags, as ASE passes them.

Units  
Angstrom in, eV and eV/Angstrom out.

Outputs  
nothing; `self.results` holds `energy`, `free_energy` and `forces`. A request that includes `stress` on a server potential that reports it calls `calculateStress`, and `self.results` also holds `stress` in ASE Voigt order, in eV/Angstrom<sup>3</sup>. The one reply fills energy, forces and stress together.

Errors  
`RuntimeError` when another thread is inside the calculator or an RPC fails. A server that stopped, also one restarted on the same port, is such a failure for each later call: the calculator does not connect again. A request for `stress` raises `PropertyNotImplementedError` when the cell is not fully periodic and three-dimensional, when the server potential does not report stress, or when `Capabilities.periodic` is `unsupported` on a fully periodic cell. When the client reads `unknown`, including when a server predates the field, it keeps the previous stress behaviour. A full cell with an axis that `pbc` leaves open raises `CalculatorError` when `Capabilities.openAxes` is `unsupported`. When it is `unknown`, the calculator gives one `UserWarning` and sends the cell without flags, so the server may count images across the open axis.

#### `rgpot.ase.RgpotRpcCalculator.get_property`

``` python
get_property(name, atoms=None, allow_calculation=True)
```

Inputs  
the property `name`, the `Atoms` and the ASE `allow_calculation` flag.

Units  
the units of the property: eV for energies, eV/Angstrom for forces, eV/Angstrom<sup>3</sup> for stress.

Outputs  
the cached or newly calculated property, as ASE returns it. For `stress` the call first reads the server capabilities again, so a server potential that no longer reports stress is detected before ASE consults its cache.

Errors  
`PropertyNotImplementedError` for `stress` when the server potential does not report it, and when `Capabilities.periodic` is `unsupported` on a fully periodic cell. The call reads capabilities before ASE consults its cache, so both refusals happen before a cached stress is returned. `unknown` keeps the previous behaviour. Other errors are those of `calculate`.

#### `rgpot.ase.RgpotRpcCalculator.close`

``` python
close()
```

Inputs  
none.

Units  
none.

Outputs  
nothing; the connection closes and a managed server is killed. A second call does nothing to the connection. The calculator is also a context manager that calls `close` on exit.

Errors  
`RuntimeError` when another thread is inside the calculator.

#### `rgpot.ase.AnnealRunner`

``` python
rgpot.ase.AnnealRunner(atoms, *, budget=20000, seed=0, pad=3.0, use_forces=True)
```

Inputs  
`atoms`, with a calculator attached; `budget`, the combined objective and gradient evaluation budget; `seed`, the RNG seed; `pad`, the search-box half-width around the starting coordinates in Angstrom; `use_forces`, which passes the calculator forces to the optimizer as the analytic gradient.

Units  
`pad` in Angstrom; energies in eV.

Outputs  
a runner that relaxes the `Atoms` with the global optimizer of the `anneal` package. It is not an `ase.optimize.Optimizer`. `result` holds the optimizer's result dict after `run`, and is `None` before.

Errors  
atoms without a calculator raise `ValueError`.

#### `rgpot.ase.AnnealRunner.run`

``` python
run()
```

Inputs  
none.

Units  
Angstrom positions, eV energies.

Outputs  
the `Atoms`, with the best geometry found written back in place.

Errors  
a missing `anneal` package raises `ImportError`.

#### `rgpot.ase.AnnealRunner.get_potential_energy`

``` python
get_potential_energy()
```

Inputs  
none.

Units  
eV.

Outputs  
the best energy found, a float.

Errors  
`RuntimeError` (`call run() first`) before `run`.

#### `rgpot.ase.AnnealRunner.nevals`

Inputs  
none; a read-only property.

Units  
none.

Outputs  
the number of objective plus gradient evaluations of the last `run`, and 0 before it.

Errors  
none.

#### `rgpot.ase.AnnealOptimizer`

``` python
rgpot.ase.AnnealOptimizer(atoms, *, budget=20000, seed=0, pad=3.0, use_forces=True)
```

Inputs  
those of `AnnealRunner`.

Units  
those of `AnnealRunner`.

Outputs  
an `AnnealRunner` under its deprecated name, with the same methods.

Errors  
emits `DeprecationWarning` on construction; the errors of `AnnealRunner` otherwise.

#### `rgpot.ase.available_kinds`

``` python
rgpot.ase.available_kinds()
```

Inputs  
none.

Units  
none.

Outputs  
the sorted list of kind strings `RgpotCalculator` accepts in this build. Each potential class that is callable is reachable by its lower-case name with or without the `Pot` suffix, ignoring `_`, `-`, `.` and spaces, and `lennardjones` names `LJPot`.

Errors  
none.
