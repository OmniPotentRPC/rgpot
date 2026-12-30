# Potential names and options

## Potential names and options

`pair_style rgpot` in LAMMPS (`pair_coeff * * Name [key value ...] El ...`), the PLUMED action `RGPOT` (`POTENTIAL=Name OPTIONS={key value ...}`) and the `rgpot-eval` tool build a potential from the same name and options. `engines/pot_spec.hpp` does the parsing for all three.

Names are matched without case. Option values are Angstrom and eV, whatever units the host uses. Options come as `key value` pairs separated by spaces.

| Name | Options | Stress |
|----|----|----|
| `LJ` | `u0`, `psi`, `cutoff`, `switch_width`, `tail_correction` | yes |
| `Morse` | `de`, `a`, `re`, `cutoff`, `switch_width` | yes |
| `Buckingham` | `a`, `rho`, `c`, `cutoff`, `shift`, `table` | yes |
| `Born` | `A`, `rho`, `sigma`, `C`, `D`, `cutoff`, `shift`, `table` | yes |
| `Mie` | `epsilon`, `sigma`, `n`, `m`, `cutoff`, `shift`, `table` | yes |
| `SuttonChen` | `preset` (`platinum` or `gold`), `epsilon`, `c`, `a`, `n`, `m`, `cutoff` | yes |
| `QSC` | `cutoff`, `verlet_skin` | yes |
| `MEAM` | `library`, `parameters`, `elements`, `periodic`, `stress` | yes |
| `EAMTable` | `file`, `format` (`funcfl`, `setfl` or `fs`), `skin` | yes |
| `SWSi1985` | none | yes |
| `StillingerWeber` | `file`, `threebody` (`0` or `1`) | yes |
| `TersoffSi` | none | yes |
| `EMT` | `parameters` (`asap` or `rasmussen`) | yes |
| `EAMCell` | none | yes |
| `CPMD` | `params`, a serialized `CPMDParams` file | no |
| `potlibc` | `id`, `atoms` (0 for a fixed-size surface) | no |

A build with the Fortran potentials also accepts `SWSi`, `LenoskySi`, `CuH2`, `EAMAl`, `FeHe` and `EDIP` (with a stress). `SWSi1985` is `StillingerWeberSi` and `SWSi` is the Fortran `SWPot`. `TersoffSi` is `TersoffSiC`, which runs the 1989 kernel on every call, including an all-silicon one. `preset` also accepts `pt` and `au`. `EAMTable` needs `-Dwith_eam_table=true`. `CPMD` is present in RPC-enabled builds and loads `libcpmdc` from `CPMDParams.enginePath` or `CPMDC_LIBRARY`. `potlibc` loads `libpotlibc_engine.so` at run time. `id` is a catalog id such as `h3lsth`. `atoms` is the count for a variable-size surface and defaults to 0. `RGPOT_POTLIBC_ENGINE` names the engine file. potlibc uses `POTLIBC_PLUGIN_DIR` to find `libpotlibc-<id>.so` and ignores the install directory when that variable is set. The host uses that directory for the engine only when the engine path is unset, and only when the directory also contains the engine. A bare engine path is refused, and the directory is not tried. The call uses the engine ABI. Positions are Angstrom. Energy is eV. Forces are eV/Angstrom. The plugin converts to Bohr and Hartree. A cell pointer is required. The plugin does not fold coordinates. There is no periodic boundary, cutoff or stress. `pair_style rgpot` refuses this potential, because it is not periodic. The PLUMED `RGPOT` action errors unless `NOPBC` is set.

See [the potlibc engine page](../howto/potlibc-engine.md).

`EAMTable` is the tabulated potential. Its `format` also accepts `eam`, `alloy`, `eam/alloy` and `eam/fs`. Without `format`, the suffix decides: `.eam.alloy` or `.setfl` is `setfl`, `.eam.fs` is `fs`, and `.eam` is `funcfl`. `skin` is the Verlet skin of its own pair list in Angstrom, 1 by default (see :doc:\`eam<sub>table</sub>\`); it changes how often the list is rebuilt, not the result. `SuttonChen` and `EAMTable` are built periodic. The host asks for the stress because `caps().stress` is true. Their config stress flag stays off, so a force-only call skips the virial. `MEAM` is built periodic and with stress on. `QSC` is built periodic and with stress on. `MEAM` needs `library`, a LAMMPS meam library file. `parameters` is the optional parameter file. `elements` is a comma-separated list of library entries. An empty value loads every entry and validates each one, including a later row that repeats a name, so the shipped library.meam fails on the Vac row, whose t0 is 0. The first entry is kept when that later row passes. Clearing `periodic` makes a cluster. Clearing `stress` leaves the advertisement set. A force-only call overwrites a non-null stress buffer with zeros and sets `has_stress` to 0. A `compute_stress` request publishes even when that flag is off, which is what `pair_style rgpot` sets for `MEAM`. Python `evaluate` returns stress None on a force-only call. The same `compute_stress` request returns the tensor even when the flag is off. The cutoff a host reads from `MEAM` is the screening reach, which is at least the radial cutoff. See :doc:\`meam\`.

`cutoff` defaults to the host's cutoff: the `pair_style` cutoff in LAMMPS. PLUMED and `rgpot-eval` have none, so there the potential's own default is used (15 Angstrom for `LJ`, 9.5 for `Morse`, 10 for `Born`, 10 for `Mie`, 40 for `SuttonChen`, 8.0 for `QSC`, and the default of `BuckinghamConfig` for `Buckingham`). `Buckingham` reads `a`, `rho` and `c` as the uniform exponential prefactor, range and attraction. `shift` is `0` or `1`. `1` subtracts the pair energy at the cutoff from the energy and leaves the force unchanged. A Buckingham `table` is a comma-separated list of `Z1-Z2:A:rho:C` with no spaces. `Z1` and `Z2` are element symbols or positive integers. A non-empty Buckingham `table` replaces `a`, `rho` and `c`. `Mie` reads `n` and `m` as real numbers, and `shift` as 0 or 1. A Mie `table` lists rows as `Z1-Z2:epsilon:sigma:n:m`, separated by commas. A Mie row may use an element symbol in place of an atomic number. `StillingerWeber` reads `file`, a triplet table, and `threebody`. `threebody` defaults to `1`. `0` drops the angle term and reports a pairwise range. The cutoff a host reads is the largest pair cutoff in the file. A host cutoff is not an option. An unknown name stops with a message that lists the names this build accepts. An option the potential does not take, an option given twice, or a value that is not a number (or not an integer, for SuttonChen `n` and `m`, for MEAM `periodic` and `stress`, for Buckingham, Born and Mie `shift`, and for StillingerWeber `threebody`) stops with a message that names the option. A Buckingham, Born or Mie `shift` other than `0` or `1` is rejected. A StillingerWeber `threebody` other than `0` or `1` throws "StillingerWeber: threebody is 0 or 1". MEAM names such an option before it opens the library file. `Born` takes `shift` as 0 or 1. Its `table` is a comma-separated list of `Z1-Z2:A:rho:sigma:C:D`. Each side of the dash is an element symbol or an atomic number. A non-empty table replaces `A`, `rho`, `sigma`, `C` and `D`. An empty table does not read atomic numbers. `periodic=1.5` for MEAM is rejected with "MEAM: periodic must be an integer".

The stress column is whether the named potential advertises a Cauchy stress (`caps().stress`). LAMMPS asks for that stress when the column is yes. A potential that does not advertise one is evaluated by a strain difference. PLUMED stops instead, unless the action has `NOPBC`.

Species are element symbols (`Cu`, case as printed). `RGPOT` also takes atomic numbers.

The table above is for named built-in potentials parsed by `engines/pot_spec.hpp`. The lammpc-backed LAMMPS path is configured through `PotentialConfig.lammps` (`LammpsParams`) and is not selected by one of these name tokens.
