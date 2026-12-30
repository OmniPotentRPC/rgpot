# External engine C ABI

## External engine C ABI

`CppCore/rgpot/ExternalPot/external_potentials.h` declares the C constructors of the LAMMPS, GROMACS and OpenMM shifted Lennard-Jones potentials. `CppCore/rgpot/ExternalPot/ExternalPot.cc` implements them in `librgpot`. Positions and cells are Angstrom, energies eV and forces eV/Angstrom at this interface. A box is nine doubles, the lattice vectors as rows. Every call that can fail takes `err` and `err_len`. On failure it writes a message of at most `err_len - 1` characters and a terminating null into `err`; a null `err` or an `err_len` of 0 writes nothing.

### Types

#### `rgpot_external_potential`

Inputs  
none; an opaque handle from one of the constructors.

Units  
none.

Outputs  
none.

Errors  
none.

One handle holds one potential. Each potential serialises the force calls of its own instance with a mutex.

An engine library stays resident once a constructor opens it. The first successful open is kept and marked `RTLD_NODELETE`, so the mapping stays resident after `dlclose` and a later constructor of the same file reuses that open instead of taking another reference. An open that does not become the resident engine is closed after the constructor releases its table lock. `rgpot_external_potential_free` destroys the engine instance and leaves the library mapped. A backend may keep OpenMP, CUDA, MPI, GROMACS, LAMMPS or OpenMM state that does not survive an unload. A later constructor that opens the same file gets the dynamic linker's existing handle.

### Unit factors

#### `rgpot_md_kj_per_ev`

``` c
double rgpot_md_kj_per_ev(void);
```

Inputs  
none.

Units  
kJ/mol per eV.

Outputs  
the elementary charge times the Avogadro number divided by 1000, from the exact 2019 SI values in `CppCore/rgpot/ExternalPot/md_units.hpp`.

Errors  
none; the call cannot fail.

#### `rgpot_md_nm_per_angstrom`

``` c
double rgpot_md_nm_per_angstrom(void);
```

Inputs  
none.

Units  
nm per Angstrom.

Outputs  
0.1.

Errors  
none; the call cannot fail.

### Constructors

#### `rgpot_lammps_potential`

``` c
rgpot_external_potential *rgpot_lammps_potential(const char *engine_path,
                                                double u0, double cutoff,
                                                double psi, char *err,
                                                size_t err_len);
```

Inputs  
`engine_path`, the engine library, or null or empty to search. `u0` is the well depth, `cutoff` the cutoff and `psi` the zero crossing of the 12-6 potential. `err` and `err_len` receive a failure message.

Units  
`u0` is eV; `cutoff` and `psi` are Angstrom.

Outputs  
a new handle, freed with `rgpot_external_potential_free`. The constructor opens the engine library, resolves `rgpot_engine_create`, `rgpot_engine_destroy` and `rgpot_engine_force`, and calls `rgpot_engine_create` with the three doubles `u0`, `cutoff`, `psi` in eV and Angstrom. Every force call goes to `rgpot_engine_force`. A non-empty `engine_path` is the only library tried. Otherwise the constructor tries `RGPOT_LAMMPS_ENGINE`, then `LAMMPS_ENGINE` when they are set and not empty, then `liblammps_engine.so` and `liblj_engine.so` through the dynamic linker's search path (`.dylib` on macOS, `.dll` on Windows).

Errors  
returns null and writes `err` when `u0`, `cutoff` or `psi` is not positive and finite ("u0, cutoff and psi must be positive and finite (eV and Angstrom)"). Returns null and writes `err` when no candidate opens with all three symbols ("engine library was not opened: " and the reason for each candidate) or when `rgpot_engine_create` returns null (its message, or "rgpot<sub>enginecreate</sub> failed"). Returns null and writes `err`, without trying the next candidate, when the opened file cannot be identified through `dladdr` and `realpath`, or when its canonical path was loaded before and now names another inode ("was replaced after it was loaded").

#### `rgpot_lammpc_potential`

``` c
rgpot_external_potential *rgpot_lammpc_potential(const char *engine_path,
                                                const void *config_capnp,
                                                size_t config_capnp_size,
                                                char *err, size_t err_len);
```

Inputs  
`engine_path`, the lammpc library, or null or empty to search. `config_capnp` and `config_capnp_size` are a flat `PotentialConfig` with the `lammps` arm. `err` and `err_len` receive a failure message.

Units  
those of `LammpsParams.unitsStyle`; `metal` is eV and Angstrom.

Outputs  
a new handle, freed with `rgpot_external_potential_free`. Freeing the last handle on a lammpc backend calls `lammpc_finalize`. The constructor loads `liblammpc`, resolves the lammpc profile, checks its `Capabilities` with the profile handshake, and calls `lammpc_session_create_from_config`. A non-empty `engine_path` is the only library tried. Otherwise the constructor tries `LAMMPC_LIBRARY`, then `RGPOT_LAMMPC_ENGINE`, when either is set and not empty, and nothing after them. With neither set it tries `liblammpc.so`.

Errors  
returns null and writes `err` when the config bytes are missing, not word-aligned, truncated, or not a `PotentialConfig` with the `lammps` arm, when no library opens, when its `Capabilities` fail the handshake (an incompatible protocol, schema or DLPack revision), when the backend reports unavailable, or when `lammpc_session_create_from_config` returns null. A non-empty `engine_path` that does not open writes a message that names it.

#### `rgpot_gromacs_potential`

``` c
rgpot_external_potential *rgpot_gromacs_potential(const char *engine_path,
                                                 double u0, double cutoff,
                                                 double psi, char *err,
                                                 size_t err_len);
```

Inputs  
`engine_path`, a library, or null or empty to evaluate in process; `u0`, `cutoff`, `psi`, `err` and `err_len` as in `rgpot_lammps_potential`.

Units  
`u0` is eV; `cutoff` and `psi` are Angstrom. The constructor stores them once as kJ/mol and nm.

Outputs  
a new handle, freed with `rgpot_external_potential_free`. Without a library the force is the in-process `LJPot` with `u0`, `cutoff` and `psi`. With a library the constructor resolves `rgpot_engine_create`, `rgpot_engine_destroy` and `rgpot_md_native_force`, and calls `rgpot_engine_create` with the three doubles in kJ/mol and nm. Each force call then passes positions and box in nm to `rgpot_md_native_force` and converts the kJ/mol energy and the (kJ/mol)/nm forces back to eV and eV/Angstrom.

Errors  
returns null and writes `err` for a `u0`, `cutoff` or `psi` that is not positive and finite, a library that does not open or lacks one of the three symbols, a library that cannot be identified or was replaced, or a failed `rgpot_engine_create`, with the messages of `rgpot_lammps_potential`.

#### `rgpot_openmm_potential`

``` c
rgpot_external_potential *rgpot_openmm_potential(const char *engine_path,
                                                double u0, double cutoff,
                                                double psi, char *err,
                                                size_t err_len);
```

Inputs  
as `rgpot_gromacs_potential`.

Units  
`u0` is eV; `cutoff` and `psi` are Angstrom, stored once as kJ/mol and nm.

Outputs  
a new handle that behaves as the one from `rgpot_gromacs_potential`, with the OpenMM potential type.

Errors  
as `rgpot_gromacs_potential`.

### Evaluation

#### `rgpot_external_potential_free`

``` c
void rgpot_external_potential_free(rgpot_external_potential *pot);
```

Inputs  
`pot`, a handle from a constructor, or null.

Units  
none.

Outputs  
destroys the potential, calls the engine's `rgpot_engine_destroy` when there is one, and leaves its library mapped.

Errors  
none; a null `pot` is ignored.

#### `rgpot_external_potential_energy_forces`

``` c
int rgpot_external_potential_energy_forces(
    rgpot_external_potential *pot, const double *xyz, const int *atomic_numbers,
    size_t n, const double *box9, double *forces, double *energy, char *err,
    size_t err_len);
```

Inputs  
`pot`, `xyz` (`3 * n` doubles, row-major `x y z` per atom), `atomic_numbers` (`n` ints), `box9` (nine doubles, lattice vectors as rows), `forces` (room for `3 * n` doubles), `energy`, `err` and `err_len`. `box9` must not be null, also when `n` is 0.

Units  
`xyz` and `box9` are Angstrom, `*energy` is eV and `forces` eV/Angstrom.

Outputs  
returns 0 and writes `*energy` and the `3 * n` forces, row-major like `xyz`. The variance the engine reports is not returned.

Errors  
returns 1 and writes "energy<sub>forces</sub> needs a potential and a geometry" for a null `pot`, `energy` or `box9`, or, when `n > 0`, a null `xyz`, `atomic_numbers` or `forces`. Returns 1 and writes the message when the evaluation throws, for example "rgpot<sub>engineforce</sub> failed" or "rgpot<sub>mdnativeforce</sub> failed" when the engine returns nonzero, and "the engine energy is not finite" when it returns 0 with a NaN, as OpenMM does for two atoms on one point. The engine's own reason follows after a colon when its library exports `rgpot_engine_last_error`.

### Example

The GROMACS potential evaluated in process, a dimer 1.5 Angstrom apart.

``` c
#include <stdio.h>
#include "rgpot/ExternalPot/external_potentials.h"

int main(void) {
  char err[256] = "";
  rgpot_external_potential *pot = rgpot_gromacs_potential(NULL, 1.0, 8.0, 1.0, err, sizeof err);
  if (pot == NULL) {
    fprintf(stderr, "%s\n", err);
    return 1;
  }
  const double xyz[6] = {0.0, 0.0, 0.0, 1.5, 0.0, 0.0};
  const int z[2] = {1, 1};
  const double box9[9] = {20.0, 0.0, 0.0, 0.0, 20.0, 0.0, 0.0, 0.0, 20.0};
  double forces[6];
  double energy = 0.0;
  const int rc = rgpot_external_potential_energy_forces(pot, xyz, z, 2, box9, forces, &energy,
                                                        err, sizeof err);
  rgpot_external_potential_free(pot);
  if (rc != 0) {
    fprintf(stderr, "%s\n", err);
    return 1;
  }
  if (!(energy < 0.0) || forces[0] != -forces[3]) {
    return 1;
  }
  printf("%.10f eV, %.6f eV/Angstrom\n", energy, forces[0]);
  printf("%.6f kJ/mol per eV, %.1f nm per Angstrom\n", rgpot_md_kj_per_ev(),
         rgpot_md_nm_per_angstrom());
  return 0;
}
```

### Generic MD sessions

The `rgpot_md_session_*` interface lets any dynamics backend (OpenMM, GROMACS nblib, LAMMPS) implement one vtable in rgpot units: positions and plane/wall coordinates in Angstrom, velocities in Angstrom/ps, forces in eV/Angstrom, energies and `kT` in eV, `time_step` in ps, `friction` in ps<sup>-1</sup>, masses in amu, and the periodic box in Angstrom (nine doubles, the lattice vectors as rows).

A sampler such as a hyperplane, PAFI, OH-TST, Bennett-Chandler or forward-flux driver needs only these calls, and none of them is special to one engine: positions, velocities and the box are set and read; `rgpot_md_session_run_langevin` steps Langevin dynamics with a time step, a friction and a seed, on a hyperplane with a holonomic constraint force reported per step, between planar walls that reflect or reject the drift; `rgpot_md_session_reseed_velocities` draws Maxwell-Boltzmann velocities; and the energies and forces are read back. The random stream is the same on every engine: the draws are made by rgpot, not by the backend.

#### Random streams

`seed` names a stream. A call with the seed of the previous call continues the stream, with its Box-Muller spare, so a run split in chunks equals one long run. A different seed starts a new stream. Setting positions or velocities ends the stream, so the same seed after a new state replays the same noise. Two sessions given the same states and seeds draw the same numbers.

#### Constraint force

With a plane `n . (x - p) = 0`, run<sub>langevin</sub> reports for each step the Lagrange multiplier `lambda = -(n . M^-1 F) / (n . M^-1 n)` for the unit normal `n` over the `3N` coordinates and the mass matrix `M`, in eV/Angstrom: the mean of the two force kicks of the step. The constraint force on the system is `lambda n`. For a plane of fixed normal the mean of `lambda` over the constrained ensemble is `dF/dc` for the plane offset `c = n . p`, which PAFI integrates and the Bennett-Chandler transmission coefficient needs. A backend with distance constraints of its own topology holds them along with the plane, and the multiplier of the plane accounts for them.

#### `rgpot_md_session`

Inputs  
none; an opaque handle from `rgpot_md_session_from_ops` or `rgpot_md_session_create`.

Units  
none.

Outputs  
none.

Errors  
none.

#### `rgpot_md_session_ops`

Inputs  
`struct_size` (`sizeof(rgpot_md_session_ops)`) and backend callbacks `set_positions`, `set_velocities`, `step_langevin`, `step_nve`, `get_state`, `get_masses`, and `destroy`, followed by the optional `set_periodic_box`, `get_periodic_box`, `initialize`, `run_langevin`, `get_neighbors`, `set_neighbors`, and `get_source_indices`. The macro `RGPOT_MD_OPS_HAS(ops, member)` tests that a vtable carries an optional member.

Units  
rgpot host units (Angstrom, eV, ps, amu).

Outputs  
vtable consumed by `rgpot_md_session_from_ops` and exported by engine plugins implementing `rgpot_md_session_engine_create_fn`.

Errors  
`rgpot_md_session_from_ops` rejects null required callbacks or a `struct_size` that ends before `destroy`. A vtable that ends earlier than an optional member, or leaves it null, makes that call fail with a message naming the missing callback.

#### `rgpot_md_langevin_request`

Inputs  
`struct_size`, `kT`, `friction`, `time_step`, `steps`, `seed`, `n3`, `plane_point` and `plane_normal` (both null for no plane), `n_walls` with `wall_points` and `wall_normals` of `n_walls * n3` doubles, and `wall_mode` (`RGPOT_MD_WALL_REFLECT` or `RGPOT_MD_WALL_REJECT`).

Units  
`kT` in eV, `friction` in ps<sup>-1</sup>, `time_step` in ps, points in Angstrom.

Outputs  
none; the argument of `rgpot_md_session_run_langevin`.

Errors  
a `struct_size` below `sizeof(rgpot_md_langevin_request)` is rejected.

#### `rgpot_md_langevin_result`

Inputs  
`struct_size`, and `constraint_force` with its length `constraint_force_len`, or null.

Units  
`constraint_force` in eV/Angstrom.

Outputs  
`wall_hits`, and one multiplier per step in `constraint_force` when a plane is set; nothing is written without a plane.

Errors  
a `constraint_force_len` below the number of steps is rejected.

#### `rgpot_md_session_engine_create_fn`

``` c
typedef int (*rgpot_md_session_engine_create_fn)(
    const void *spec, size_t spec_len, const char *options,
    rgpot_md_session_ops *ops, void **ctx, size_t *n_atoms, char *err,
    size_t err_len);
```

Inputs  
opaque backend specification `spec` of length `spec_len` and backend `options` string.

Units  
the returned callbacks speak rgpot units.

Outputs  
returns 0 and populates `*ops`, `*ctx`, and `*n_atoms`.

Errors  
returns 1 and writes `err` on failure.

#### `rgpot_md_session_from_ops`

``` c
rgpot_md_session *rgpot_md_session_from_ops(void *ctx,
                                            const rgpot_md_session_ops *ops,
                                            size_t n_atoms, char *err,
                                            size_t err_len);
```

Inputs  
backend context `ctx`, vtable `ops`, atom count `n_atoms`, and error buffer `err` of length `err_len`.

Units  
none.

Outputs  
a new `rgpot_md_session *` handle freed by `rgpot_md_session_destroy`.

Errors  
returns null and writes `err` when `ctx` is null, `ops` is invalid, or `n_atoms` is 0.

#### `rgpot_md_session_create`

``` c
rgpot_md_session *rgpot_md_session_create(const char *engine,
                                          const char *engine_path,
                                          const void *spec, size_t spec_len,
                                          const char *options, char *err,
                                          size_t err_len);
```

Inputs  
`engine` name (such as `"openmm"`), optional explicit `engine_path`, opaque `spec` buffer of length `spec_len`, optional `options`, and `err=/=err_len`.

Units  
the returned session speaks rgpot units (Angstrom, eV, ps, amu).

Outputs  
opens the engine plugin (`engine_path`, else `RGPOT_<ENGINE>_ENGINE`, else `<ENGINE>_ENGINE`, else `lib<engine>_engine`), resolves `rgpot_md_session_engine_create`, and returns a new `rgpot_md_session *`.

Errors  
returns null and writes `err` if no library opens or engine initialization fails. The OpenMM engine refuses a System that carries a barostat, an `AndersenThermostat` or a `CMMotionRemover`, and names it. On its platform `Reference`, the default, it also refuses a slanted cell of a periodic System, here and in `rgpot_md_session_set_periodic_box`.

#### `rgpot_md_session_n_atoms`

``` c
size_t rgpot_md_session_n_atoms(const rgpot_md_session *session);
```

Inputs  
`session`, or null.

Units  
none.

Outputs  
the atom count of `session`, or 0 if null.

Errors  
none.

#### `rgpot_md_session_get_masses`

``` c
int rgpot_md_session_get_masses(rgpot_md_session *session, double *masses,
                                size_t n_atoms, char *err, size_t err_len);
```

Inputs  
`session`, output buffer `masses` of length `n_atoms`, and `err=/=err_len`.

Units  
amu.

Outputs  
returns 0 and writes `n_atoms` particle masses.

Errors  
returns 1 and writes `err` on null pointers or size mismatch.

#### `rgpot_md_session_get_source_indices`

``` c
int rgpot_md_session_get_source_indices(rgpot_md_session *session,
                                        int *indices, size_t n_atoms,
                                        char *err, size_t err_len);
```

Inputs  
`session`, output buffer `indices` of length `n_atoms`, and `err=/=err_len`.

Units  
none. Each entry is a 0-based source atom index. For a TPR the index is the topology atom index, and the first atom in the file is 0. The entries follow the same order as the positions and the masses.

Outputs  
returns 0 and writes one source index per packed site. A selected index that is not among the values written is a virtual site and has no packed slot.

Errors  
returns 1 and writes `err` on null pointers, a size mismatch, a backend without the callback, or backend failure.

#### `rgpot_md_session_set_positions`

``` c
int rgpot_md_session_set_positions(rgpot_md_session *session,
                                   const double *positions, size_t n3,
                                   char *err, size_t err_len);
```

Inputs  
`session`, flat xyz `positions` of length `n3 = 3 * n_atoms`, and `err=/=err_len`.

Units  
Angstrom.

Outputs  
returns 0 on success.

Errors  
returns 1 and writes `err` on null pointers, wrong length, or non-finite coordinates.

#### `rgpot_md_session_set_velocities`

``` c
int rgpot_md_session_set_velocities(rgpot_md_session *session,
                                    const double *velocities, size_t n3,
                                    char *err, size_t err_len);
```

Inputs  
`session`, flat xyz `velocities` of length `n3 = 3 * n_atoms`, and `err=/=err_len`.

Units  
Angstrom/ps.

Outputs  
returns 0 on success.

Errors  
returns 1 and writes `err` on null pointers, wrong length, or non-finite velocities.

#### `rgpot_md_session_step_langevin`

``` c
int rgpot_md_session_step_langevin(
    rgpot_md_session *session, double kT, double friction, double time_step,
    const double *plane_point, const double *plane_normal,
    const double *wall_points, const double *wall_normals, size_t n_walls,
    size_t n3, size_t steps, uint64_t seed, uint64_t *wall_hits, char *err,
    size_t err_len);
```

Inputs  
`session`, `kT`, `friction`, `time_step`, hyperplane vectors `plane_point` and `plane_normal` of length `n3`, `n_walls` flat wall pairs `wall_points` and `wall_normals` each of length `n_walls * n3`, step count `steps`, 64-bit `seed` naming the random stream, optional `wall_hits` output, and `err=/=err_len`. It reflects at walls and reports no constraint force; `rgpot_md_session_run_langevin` does both.

Units  
`kT` in eV, `friction` in ps<sup>-1</sup>, `time_step` in ps, positions and wall points in Angstrom.

Outputs  
returns 0 and writes the total specular wall reflection count to `*wall_hits` when non-null.

Errors  
returns 1 and writes `err` on invalid controls, buffer mismatch, non-finite inputs, or backend failure.

#### `rgpot_md_session_step_nve`

``` c
int rgpot_md_session_step_nve(rgpot_md_session *session, double time_step,
                              size_t steps, char *err, size_t err_len);
```

Inputs  
`session`, `time_step`, `steps`, and `err=/=err_len`.

Units  
`time_step` in ps.

Outputs  
returns 0 after advancing unconstrained velocity-Verlet dynamics.

Errors  
returns 1 and writes `err` on null session, invalid `time_step`, or backend failure.

#### `rgpot_md_session_get_state`

``` c
int rgpot_md_session_get_state(rgpot_md_session *session, double *positions,
                               double *velocities, double *forces, size_t n3,
                               double *potential_energy, double *kinetic_energy,
                               char *err, size_t err_len);
```

Inputs  
`session`, optional flat xyz output arrays `positions`, `velocities`, and `forces` of length `n3`, optional scalar pointers `potential_energy` and `kinetic_energy`, and `err=/=err_len`.

Units  
`positions` in Angstrom, `velocities` in Angstrom/ps, `forces` in eV/Angstrom, energies in eV.

Outputs  
returns 0 and fills any non-null output buffers.

Errors  
returns 1 and writes `err` on null session, length mismatch, backend failure, or a requested value that is not finite, such as "the MD engine returned energies that are not finite" for two atoms on one point.

#### `rgpot_md_session_set_periodic_box`

``` c
int rgpot_md_session_set_periodic_box(rgpot_md_session *session,
                                      const double *box9, char *err,
                                      size_t err_len);
```

Inputs  
`session`, nine finite doubles `box9` (the lattice vectors as rows), and `err=/=err_len`.

Units  
Angstrom.

Outputs  
returns 0 after the backend stores the box.

Errors  
returns 1 and writes `err` on a null session or box, non-finite values, a backend without the callback, or backend failure.

#### `rgpot_md_session_get_periodic_box`

``` c
int rgpot_md_session_get_periodic_box(rgpot_md_session *session, double *box9,
                                      char *err, size_t err_len);
```

Inputs  
`session`, a buffer `box9` of nine doubles, and `err=/=err_len`.

Units  
Angstrom.

Outputs  
returns 0 and writes the lattice vectors as rows.

Errors  
returns 1 and writes `err` on null pointers, a backend without the callback, or backend failure.

#### `rgpot_md_session_initialize`

``` c
int rgpot_md_session_initialize(rgpot_md_session *session, char *err,
                                size_t err_len);
```

Inputs  
`session` and `err=/=err_len`.

Units  
none.

Outputs  
returns 0 once the backend has evaluated its first forces at the box and positions set. A backend without the callback has nothing to prepare and also returns 0.

Errors  
returns 1 and writes `err` on a null session or backend failure, such as an atom outside the neighbour grid, or from OpenMM an energy that is not finite.

#### `rgpot_md_session_run_langevin`

``` c
int rgpot_md_session_run_langevin(rgpot_md_session *session,
                                  const rgpot_md_langevin_request *request,
                                  rgpot_md_langevin_result *result, char *err,
                                  size_t err_len);
```

Inputs  
`session`, a `request` and a `result` (see above), and `err=/=err_len`.

Units  
`kT` in eV, `friction` in ps<sup>-1</sup>, `time_step` in ps, positions and wall points in Angstrom, `constraint_force` in eV/Angstrom.

Outputs  
returns 0 after advancing BAOAB Langevin dynamics, writes `result->wall_hits`, and with a plane and a buffer writes the constraint force of every step.

Errors  
returns 1 and writes `err` on a null argument, a short struct, invalid controls, a buffer mismatch, non-finite inputs, a start outside a wall, a backend without the callback, an energy or a force that is not finite at any step, or backend failure.

#### `rgpot_md_session_reseed_velocities`

``` c
int rgpot_md_session_reseed_velocities(rgpot_md_session *session, double kT,
                                       uint64_t seed,
                                       const double *plane_normal, size_t n3,
                                       char *err, size_t err_len);
```

Inputs  
`session`, `kT`, `seed`, an optional `plane_normal` of length `n3`, and `err=/=err_len`.

Units  
`kT` in eV; the velocities set are in Angstrom/ps.

Outputs  
returns 0 after setting Maxwell-Boltzmann velocities of variance `kT/m` per coordinate, conditioned on `n . v = 0` when a normal is given. The draw is made from the session masses, so it is the same on every engine.

Errors  
returns 1 and writes `err` on a null session, a wrong `n3`, a negative or non-finite `kT`, a normal that acts on no massive atom, or backend failure.

#### `rgpot_md_session_get_positions`

``` c
int rgpot_md_session_get_positions(rgpot_md_session *session,
                                   double *positions, size_t n3, char *err,
                                   size_t err_len);
```

Inputs  
`session`, an output array `positions` of length `n3`, and `err=/=err_len`.

Units  
Angstrom.

Outputs  
returns 0 and fills the positions.

Errors  
returns 1 and writes `err` on a null buffer, length mismatch, or backend failure.

#### `rgpot_md_session_get_velocities`

``` c
int rgpot_md_session_get_velocities(rgpot_md_session *session,
                                    double *velocities, size_t n3, char *err,
                                    size_t err_len);
```

Inputs  
`session`, an output array `velocities` of length `n3`, and `err=/=err_len`.

Units  
Angstrom/ps.

Outputs  
returns 0 and fills the velocities.

Errors  
returns 1 and writes `err` on a null buffer, length mismatch, or backend failure.

#### `rgpot_md_session_get_forces`

``` c
int rgpot_md_session_get_forces(rgpot_md_session *session, double *forces,
                                size_t n3, double *potential_energy,
                                char *err, size_t err_len);
```

Inputs  
`session`, an output array `forces` of length `n3`, an optional `potential_energy` pointer, and `err=/=err_len`.

Units  
eV/Angstrom and eV.

Outputs  
returns 0 and fills the forces at the current positions and, if given, the potential energy.

Errors  
returns 1 and writes `err` on a null buffer, length mismatch, or backend failure.

#### `rgpot_md_session_get_energy`

``` c
int rgpot_md_session_get_energy(rgpot_md_session *session,
                                double *potential_energy,
                                double *kinetic_energy, char *err,
                                size_t err_len);
```

Inputs  
`session`, optional `potential_energy` and `kinetic_energy` pointers, and `err=/=err_len`.

Units  
eV.

Outputs  
returns 0 and writes the non-null energies.

Errors  
returns 1 and writes `err` on a null session or backend failure.

#### `rgpot_md_session_get_neighbors`

``` c
int rgpot_md_session_get_neighbors(rgpot_md_session *session,
                                   const rgpot_nlist_request *request,
                                   rgpot_nlist_soa *out, size_t *count,
                                   size_t *needed, char *err, size_t err_len);
```

Inputs  
`session`, neighbour `request` in the shared `rgpot_nlist_request` shape, optional output `out` (`rgpot_nlist_soa`), optional `count` and `needed`, and `err=/=err_len`.

Units  
position and cell units follow the session ABI (Angstrom).

Outputs  
returns `RGPOT_MD_NLIST_OK` and forwards the engine's pair list using the shared neighbour columns and semantics.

Errors  
returns `RGPOT_MD_NLIST_UNSUPPORTED` when the engine has no neighbour query slot, or `RGPOT_MD_NLIST_ERROR` with `err` on invalid input or backend failure.

#### `rgpot_md_session_set_neighbors`

``` c
int rgpot_md_session_set_neighbors(rgpot_md_session *session,
                                   const rgpot_nlist_request *request,
                                   const rgpot_nlist_soa *pairs, size_t count,
                                   char *err, size_t err_len);
```

Inputs  
`session`, neighbour `request`, shared neighbour columns `pairs` containing `count` rows, and `err=/=err_len`.

Units  
pair geometry is Angstrom in the same shared neighbour convention.

Outputs  
returns `RGPOT_MD_NLIST_OK` when the engine accepted the supplied pair list.

Errors  
returns `RGPOT_MD_NLIST_UNSUPPORTED` when the engine has no setter slot, or `RGPOT_MD_NLIST_ERROR` with `err` on invalid input or backend failure.

#### `rgpot_md_session_destroy`

``` c
void rgpot_md_session_destroy(rgpot_md_session *session);
```

Inputs  
`session`, or null.

Units  
none.

Outputs  
destroys the backend session and closes any loaded plugin library.

Errors  
none; null is ignored.
