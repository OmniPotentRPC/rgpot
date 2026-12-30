# Pair and shifted potentials

## Pair and shifted potentials

This page covers the classical pair potentials of rgpot and the three host wrappers around the shifted Lennard-Jones form. `LJ`, `LJCluster`, `Morse`, `Born`, `ZBL`, `Buckingham`, `Mie`, `SuttonChen` and `QSC` are C++ kernels in `CppCore/rgpot/`. `Lammps`, `Gromacs` and `OpenMM` are the shifted Lennard-Jones potential seen through a molecular dynamics engine, in that engine's units where it has any. Each section gives the functional form read from the kernel, every parameter with its source, a program that runs against the library, and the literature. Constructors, configuration structs and error cases are listed in [C++ potentials](../reference/cpp_potentials.md). The names that `pair_coeff`, PLUMED and `rgpot-eval` accept are in [Potential names](../reference/potential_names.md). Energies are eV, lengths are Angstrom, forces are eV/Angstrom and stresses are eV/Angstrom<sup>3</sup> unless a section says otherwise.

### `LJ` Lennard-Jones pair potential

#### What it is and how to reach it

`LJ` is the 12-6 Lennard-Jones potential, cut and shifted at a cutoff, periodic in all three directions. Use it for noble-gas style systems and as a stiff, cheap reference pair potential in periodic cells. In C++ it is `rgpot::LJPot`, built from `rgpot::LJConfig` (header `CppCore/rgpot/LennardJones/LJPot.hpp`). In Python it is `rgpot.LJPot(u0, cutoff, psi, switch_width)`. `pair_coeff * * LJ`, the PLUMED action and `rgpot-eval LJ` take the options `u0`, `psi`, `cutoff` and `switch_width`. `potserv <port> LJ` serves the default configuration. The constructors and their errors are in the [C++ potentials](../reference/cpp_potentials.md) reference, the option names in [Potential names](../reference/potential_names.md).

#### Functional form

With `r` the pair distance, the kernel in `CppCore/rgpot/LennardJones/LJPot.cc` computes, for every pair with `r` up to the cutoff:

- the bare pair energy `v(r) = 4 u0 [(psi/r)^12 - (psi/r)^6]`, evaluated as `4 u0 a (a - 1)` with `a = (psi^2 / r^2)^3`;
- with `switch_width` 0, the pair energy `v(r) - v(cutoff)`, so the energy is zero at the cutoff and the force jumps there;
- with `switch_width` `w` above 0, the pair energy `v(r) S(t)` and no shift, where `t = clamp((r - (cutoff - w)) / w, 0, 1)` and `S(t) = 1 - 10 t^3 + 15 t^4 - 6 t^5` (the C<sup>2</sup> quintic of `CppCore/rgpot/PairSwitch.hpp`);
- the force on atom `i` along `d = r_i - r_j` is `fscale * d` with `fscale = 24 u0 a (2 a - 1) / r^2`; with the switch on, `fscale` is that value times `S(t)` minus `v(r) S'(r) / r`, where `S'` is the derivative of `S` with respect to `r`.

Pairs beyond the cutoff contribute nothing. The cell must be given. Every periodic image inside the cutoff contributes, an atom's own images included. A cell vector of length zero is an open direction. The call writes the stress only when `ForceInput::compute_stress` is set. Atomic numbers are not read.

#### Parameters

| Parameter      | Value | Unit     | Where it is set          |
|----------------|-------|----------|--------------------------|
| `u0`           | 1.0   | eV       | `LJConfig::u0`           |
| `psi`          | 1.0   | Angstrom | `LJConfig::psi`          |
| `cutoff`       | 15.0  | Angstrom | `LJConfig::cutoff`       |
| `switch_width` | 0.0   | Angstrom | `LJConfig::switch_width` |

The values are the defaults of `LJConfig` in `CppCore/rgpot/LennardJones/LJPot.hpp`. When `configure()` replaces a served `LJPot` or `LJClusterPot`, a `switchWidth` of 0 on the wire keeps the switch of the pot being replaced. Each field has an option of the same name in `pair_coeff` and `rgpot-eval` (`engines/pot_spec.cpp`), where `cutoff` defaults to the host's cutoff. `u0` is the well depth, `psi` the zero crossing, so the unshifted minimum is at `2^(1/6) psi` and has depth `u0`. The defaults are reduced units, not a fitted material. No paper supplies them: they are a convention of the code. The program below passes its own values (`u0` 0.0104 eV, `psi` 3.40 Angstrom, `cutoff` 8.5 Angstrom), which are the numbers of the LAMMPS input in [LAMMPS](engine-lammps.md) and are not a cited argon fit.

#### Example

The program evaluates one dimer at four separations with the shifted and the switched kernel, next to the bare pair energy computed from the formula above. The switch starts at 6.5 Angstrom, so the first two rows are unchanged by it and the last row is almost zero.

``` cpp
#include <cmath>
#include <cstdio>

#include "rgpot/LennardJones/LJPot.hpp"

int main() {
  const double u0 = 0.0104;
  const double psi = 3.40;
  const double cutoff = 8.5;
  rgpot::LJPot shifted({.u0 = u0, .cutoff = cutoff, .psi = psi});
  rgpot::LJPot switched(
      {.u0 = u0, .cutoff = cutoff, .psi = psi, .switch_width = 2.0});

  const int z[2] = {18, 18};
  const double box[9] = {40.0, 0.0, 0.0, 0.0, 40.0, 0.0, 0.0, 0.0, 40.0};
  const double rmin = std::pow(2.0, 1.0 / 6.0) * psi;
  const double rs[4] = {rmin, 6.0, 7.5, 8.4};

  std::printf("   r (A)   bare (eV)  shifted (eV)  switched (eV)\n");
  for (const double r : rs) {
    const double pos[6] = {0.0, 0.0, 0.0, r, 0.0, 0.0};
    double forces[6] = {};
    rgpot::ForceInput in{2, pos, z, box};
    rgpot::ForceOut out{};
    out.F = forces;
    shifted.forceImpl(in, &out);
    const double e_shift = out.energy;
    switched.forceImpl(in, &out);
    const double s6 = std::pow(psi / r, 6.0);
    std::printf("%8.4f %11.6f %13.6f %14.6f\n", r, 4.0 * u0 * s6 * (s6 - 1.0),
                e_shift, out.energy);
  }
  return 0;
}
```

``` example
 r (A)   bare (eV)  shifted (eV)  switched (eV)
3.8164   -0.010400     -0.010230      -0.010400
6.0000   -0.001332     -0.001162      -0.001332
7.5000   -0.000358     -0.000188      -0.000179
8.4000   -0.000182     -0.000012      -0.000000
```

The shifted column is the bare column plus the constant 0.000170 eV, the negative of `v(cutoff)` at 8.5 Angstrom. The switched column equals the bare one up to 6.5 Angstrom and goes to zero smoothly at the cutoff.

#### Literature

- Goswami papers: none of those read for this page uses this kernel, so none is listed.
- J. E. Jones, Proc. R. Soc. A 106, 463-477 (1924), <doi:10.1098/rspa.1924.0082>, the 12-6 form (the registry lists the single author as J. E. Jones).
- Parameters: the defaults and the argon-like values of the example have no paper. They are a convention of the code.

### `LJCluster` Lennard-Jones for free clusters

#### What it is and how to reach it

`LJCluster` is the `LJ` pair kernel with no minimum image and no periodic cell, so a cluster in a box that is too small, or in no box at all, is not folded. Use it for gas-phase clusters and global-optimization landscapes. In C++ it is `rgpot::LJClusterPot`, built from `rgpot::LJClusterConfig` (header `CppCore/rgpot/LennardJones/LJClusterPot.hpp`). In Python it is `rgpot.LJClusterPot(u0, cutoff, psi, switch_width)`. `potserv <port> LJCluster` serves the default configuration. It has no `pair_coeff` or `rgpot-eval` name. The class is documented in [C++ potentials](../reference/cpp_potentials.md). The kernel is ported from eOn, as the header says.

#### Functional form

The pair energy, the shift, the switch and the force are those of `LJ` (see above), computed from `CppCore/rgpot/LennardJones/LJClusterPot.cc`. What differs:

- pair vectors come straight from the coordinates; the cell is never used to fold them, and `caps().periodic` is false;
- `caps().stress` is true. A requested stress is the Cartesian pair virial divided by the cell volume, in eV/Angstrom<sup>3</sup>, and only when that volume is positive. It uses the same unwrapped vectors and force scale as the energy, including a quintic switch. No periodic image enters the sum, so the tensor describes the isolated cluster and scales as one over the volume the caller passes. A missing or singular cell writes `has_stress` 0 and a zero tensor. A force-only call leaves the energy and the forces unchanged;
- a box with a non-positive diagonal entry, or none, is replaced by a cube of 1e6 Angstrom;
- when no switch is set and the whole cluster fits inside the cutoff, the kernel sums every pair directly; otherwise it walks the shared cell list. Both include the same pairs.

A `cutoff` of exactly 0 is not usable for the energy. The shift is `4 u0 a (a - 1)` with `a = (psi / cutoff)^6`, which is infinite for a zero cutoff, and the energy printed is `-inf` while the forces are finite. Use a large positive cutoff to keep every pair of a small cluster.

#### Parameters

| Parameter      | Value | Unit     | Where it is set                 |
|----------------|-------|----------|---------------------------------|
| `u0`           | 1.0   | eV       | `LJClusterConfig::u0`           |
| `psi`          | 1.0   | Angstrom | `LJClusterConfig::psi`          |
| `cutoff`       | 15.0  | Angstrom | `LJClusterConfig::cutoff`       |
| `switch_width` | 0.0   | Angstrom | `LJClusterConfig::switch_width` |

The values are the defaults in `CppCore/rgpot/LennardJones/LJClusterPot.hpp`. They are reduced units with no paper behind them, as for `LJ`.

#### Example

The first part puts a dimer 9 Angstrom apart in a 10 Angstrom box. `LJPot` sees the neighbour image at 1 Angstrom and `LJClusterPot` sees the atoms 9 Angstrom apart, beyond the 4 Angstrom cutoff. The second part builds the 13-atom icosahedron (a centre atom and the 12 vertices of `(0, +-1, +-phi)` and its cyclic permutations), finds the radius with the lowest energy by ternary search, and removes the 78 pair shifts to compare with the literature value.

``` cpp
#include <cmath>
#include <cstdio>
#include <vector>

#include "rgpot/LennardJones/LJClusterPot.hpp"
#include "rgpot/LennardJones/LJPot.hpp"

int main() {
  const int z[2] = {18, 18};
  const double pos[6] = {0.0, 0.0, 0.0, 9.0, 0.0, 0.0};
  const double box[9] = {10.0, 0.0, 0.0, 0.0, 10.0, 0.0, 0.0, 0.0, 10.0};
  double forces[6] = {};
  rgpot::ForceInput in{2, pos, z, box};
  rgpot::ForceOut out{};
  out.F = forces;

  rgpot::LJPot periodic({.u0 = 1.0, .cutoff = 4.0, .psi = 1.0});
  periodic.forceImpl(in, &out);
  std::printf("periodic: energy %.6f eV\n", out.energy);

  rgpot::LJClusterPot cluster({.u0 = 1.0, .cutoff = 4.0, .psi = 1.0});
  cluster.forceImpl(in, &out);
  std::printf("cluster:  energy %.6f eV\n", out.energy);

  const double phi = 0.5 * (1.0 + std::sqrt(5.0));
  const double raw[12][3] = {
      {0, 1, phi}, {0, -1, phi}, {0, 1, -phi}, {0, -1, -phi},
      {1, phi, 0}, {-1, phi, 0}, {1, -phi, 0}, {-1, -phi, 0},
      {phi, 0, 1}, {-phi, 0, 1}, {phi, 0, -1}, {-phi, 0, -1}};
  const double norm = std::sqrt(1.0 + phi * phi);
  const double cutoff = 15.0;
  rgpot::LJClusterPot lj13({.u0 = 1.0, .cutoff = cutoff, .psi = 1.0});
  const int z13[13] = {18, 18, 18, 18, 18, 18, 18, 18, 18, 18, 18, 18, 18};

  auto energy = [&](double r) {
    std::vector<double> p(39, 0.0);
    std::vector<double> f(39, 0.0);
    for (int i = 0; i < 12; ++i) {
      for (int d = 0; d < 3; ++d) {
        p[3 * (i + 1) + d] = r * raw[i][d] / norm;
      }
    }
    rgpot::ForceInput in13{13, p.data(), z13, box};
    rgpot::ForceOut out13{};
    out13.F = f.data();
    lj13.forceImpl(in13, &out13);
    return out13.energy;
  };

  double lo = 0.9;
  double hi = 1.3;
  for (int k = 0; k < 80; ++k) {
    const double m1 = lo + (hi - lo) / 3.0;
    const double m2 = hi - (hi - lo) / 3.0;
    if (energy(m1) < energy(m2)) {
      hi = m2;
    } else {
      lo = m1;
    }
  }
  const double r = 0.5 * (lo + hi);
  const double a = std::pow(1.0 / cutoff, 6.0);
  const double shift = 4.0 * a * (a - 1.0);
  std::printf("LJ13 icosahedron: centre-vertex %.5f, shifted %.6f eV\n", r,
              energy(r));
  std::printf("pair sum without the 78 shifts: %.6f eV\n",
              energy(r) + 78.0 * shift);
  return 0;
}
```

``` example
periodic: energy 0.000976 eV
cluster:  energy 0.000000 eV
LJ13 icosahedron: centre-vertex 1.08184, shifted -44.326774 eV
pair sum without the 78 shifts: -44.326801 eV
```

The periodic energy is the zero crossing at 1 Angstrom minus the shift, which is -0.000976 eV, and the cluster energy is 0 because the pair lies beyond the cutoff. The last value is the 13-atom Ih entry, -44.326801, of the table of Wales and Doye, to all six printed decimals.

#### Literature

- Goswami and coauthors, eOn v3.6.0, Zenodo (2026), <doi:10.5281/zenodo.18529495>, the software release of eOn, from which the header of `LJClusterPot.hpp` says the kernel was ported. No Goswami paper read for this page uses the kernel by name.
- J. E. Jones, Proc. R. Soc. A 106, 463-477 (1924), <doi:10.1098/rspa.1924.0082>, the 12-6 form.
- Wales and Doye, J. Phys. Chem. A 101, 5111-5116 (1997), <doi:10.1021/jp970984n>, the Lennard-Jones potential in reduced units and the lowest energy clusters; its table lists -44.326801 for the 13-atom Ih cluster, the check above.
- Parameters: the defaults are reduced units and have no paper.

### `Morse` Morse pair potential with platinum parameters

#### What it is and how to reach it

`Morse` is the pairwise Morse potential, cut and shifted at 9.5 Angstrom, with the platinum parameter set as its default. Use it for fast metallic surface and cluster work, such as the Pt(111) heptamer island benchmark, and as a smooth pair reference that is softer than Lennard-Jones. In C++ it is `rgpot::MorsePot`, built from `rgpot::MorseConfig` (header `CppCore/rgpot/Morse/MorsePot.hpp`). In Python it is `rgpot.MorsePot(De, a, re, cutoff, switch_width)`. `pair_coeff * * Morse`, the PLUMED action and `rgpot-eval Morse` take the options `de`, `a`, `re`, `cutoff` and `switch_width`, with 9.5 Angstrom as the cutoff when the host has none. `potserv <port> Morse` loads the platinum defaults. The class is documented in [C++ potentials](../reference/cpp_potentials.md) and the names in [Potential names](../reference/potential_names.md).

#### Functional form

From `CppCore/rgpot/Morse/MorsePot.hpp` and `MorsePot.cc`, for every pair with `r` up to the cutoff:

- the bare pair energy is `De [1 - exp(-a (r - re))]^2 - De`, so the well has depth `De` at `re` and the energy tends to 0 at large `r`;
- with `switch_width` 0, the pair energy is the bare one minus its value at the cutoff (the constructor stores it, and `MorsePot::energyShift()` returns it);
- with `switch_width` above 0 the shift is replaced by the same C<sup>2</sup> quintic switch as in `LJ`, applied to the bare energy;
- with `x = a (r - re)` the derivative of the bare energy is `2 De a (1 - e^-x) e^-x`, and the force on the pair is minus that along the pair.

Every periodic image inside the cutoff contributes, on an orthogonal or sheared cell, an atom's own images included. A cell vector of length zero is an open direction. The call writes the stress only when `ForceInput::compute_stress` is set. Atomic numbers are not read.

#### Parameters

| Parameter      | Value  | Unit       | Where it is set                |
|----------------|--------|------------|--------------------------------|
| `De`           | 0.7102 | eV         | `MorseConfig::De`, option `de` |
| `a`            | 1.6047 | 1/Angstrom | `MorseConfig::a`, option `a`   |
| `re`           | 2.8970 | Angstrom   | `MorseConfig::re`, option `re` |
| `cutoff`       | 9.5    | Angstrom   | `MorseConfig::cutoff`          |
| `switch_width` | 0.0    | Angstrom   | `MorseConfig::switch_width`    |

The values are the defaults in `CppCore/rgpot/Morse/MorsePot.hpp`, where the field comments call them the platinum set. The same numbers are in the Python binding (`python/bind/bind_module.cpp`), the Cap'n Proto schema default (`rgpot-core/schema/Potentials.capnp`) and the Rust test `rgpot-core/tests/potential_config.rs`.

**Origin of the numbers.** The source names no paper for them. The comments in `MorsePot.hpp` say only "platinum", and the header says the kernel is ported from eOn, whose original attribution names A. Pedersen or G. Henkelman, revised by J.-C. C. Berthet. Two papers print the same three numbers. Sheppard, Terrell and Henkelman use a pairwise Morse potential for a heptamer island on an fcc(111) surface with `De` 0.7102 eV, `alpha` 1.6047 per Angstrom and `r0` 2.8970 Angstrom, "parameters fit to Pt", cut and shifted to zero at 9.5 Angstrom, and cite Bassett and Webber for the Pt fit. Chill and coauthors give C = 0.7102 eV, a = 1.6047 per Angstrom and r0 = 2.8970 Angstrom for the Morse systems of their benchmark, "chosen to describe Pt", with the same citation. Bassett and Webber was not consulted for this page. The reference page [C++ potentials](../reference/cpp_potentials.md) attributes the defaults to Sheppard and coauthors. That matches the numbers in the paper, but the source does not say it.

#### Example

The program prints the stored parameters, the shift, and the shifted energy and force of a platinum dimer at four separations, next to the bare Morse energy computed from the formula.

``` cpp
#include <cmath>
#include <cstdio>

#include "rgpot/Morse/MorsePot.hpp"

int main() {
  rgpot::MorsePot pot;
  const rgpot::MorseConfig &cfg = pot.config();
  std::printf("De %.4f eV, a %.4f 1/A, re %.4f A, cutoff %.1f A\n", cfg.De,
              cfg.a, cfg.re, cfg.cutoff);
  std::printf("energy shift %.12f eV\n", pot.energyShift());

  const int z[2] = {78, 78};
  const double box[9] = {40.0, 0.0, 0.0, 0.0, 40.0, 0.0, 0.0, 0.0, 40.0};
  const double rs[4] = {2.50, cfg.re, 3.30, 9.40};
  std::printf("   r (A)   bare (eV)  shifted (eV)  force on atom 1 (eV/A)\n");
  for (const double r : rs) {
    const double pos[6] = {0.0, 0.0, 0.0, r, 0.0, 0.0};
    double forces[6] = {};
    rgpot::ForceInput in{2, pos, z, box};
    rgpot::ForceOut out{};
    out.F = forces;
    pot.forceImpl(in, &out);
    const double d = 1.0 - std::exp(-cfg.a * (r - cfg.re));
    std::printf("%8.4f %11.6f %13.6f %24.6f\n", r, cfg.De * d * d - cfg.De,
                out.energy, forces[3]);
  }
  return 0;
}
```

``` example
De 0.7102 eV, a 1.6047 1/A, re 2.8970 A, cutoff 9.5 A
energy shift -0.000035537997 eV
   r (A)   bare (eV)  shifted (eV)  force on atom 1 (eV/A)
  2.5000   -0.146481     -0.146446                 3.839898
  2.8970   -0.710200     -0.710164                 0.000000
  3.3000   -0.549133     -0.549098                -0.568541
  9.4000   -0.000042     -0.000006                -0.000067
```

At `re` the force is zero, and the shifted energy is the bare -0.7102 eV plus the 3.5538e-05 eV that `energyShift()` reports with a negative sign. Inside `re` the force on atom 1 is positive (repulsive) and outside it is negative.

#### Literature

- Goswami, Gunde and Jónsson, Front. Chem. 14, 1807063 (2026), <doi:10.3389/fchem.2026.1807063>: the enhanced climbing image NEB paper runs the OptBench Pt(111) heptamer island benchmark with an analytic Morse potential it calls `morse pt`. The text of that paper does not print the parameters; the benchmark paper below prints the three numbers of the table above.
- Goswami and coauthors, eOn v3.6.0, Zenodo (2026), <doi:10.5281/zenodo.18529495>, the software release of eOn, from which the header of `MorsePot.hpp` says the kernel was ported.
- Morse, Phys. Rev. 34, 57-64 (1929), <doi:10.1103/PhysRev.34.57>, the form.
- Sheppard, Terrell and Henkelman, J. Chem. Phys. 128, 134106 (2008), <doi:10.1063/1.2841941>, which prints the three numbers and the 9.5 Angstrom cut and shift.
- Chill and coauthors, J. Chem. Theory Comput. 10, 5476-5482 (2014), <doi:10.1021/ct5008718>, the benchmark paper that prints the same numbers for the Pt heptamer island.
- Bassett and Webber, Surf. Sci. 70, 520-531 (1978), <doi:10.1016/0039-6028(78)90429-6>, the paper that both of the above cite for the Pt parameters; it was not consulted.

### `Born` Born-Mayer-Huggins pair

#### What it is and how to reach it

`Born` is the Born-Mayer-Huggins pair, the form LAMMPS calls `pair_style born`. Use it for a short-range ionic repulsion, an attraction in r to the minus 6 and a term in r to the minus 8, inside a cutoff. Coulomb is not part of this pair. In C++ it is `rgpot::BornPot`, built from `rgpot::BornConfig` (header `CppCore/rgpot/Born/BornPot.hpp`). Python has no Born class. `pair_coeff * * Born`, the PLUMED action and `rgpot-eval Born` take `A`, `rho`, `sigma`, `C`, `D`, `cutoff`, `shift` and `table`. The constructors and their errors are in the [C++ potentials](../reference/cpp_potentials.md) reference, the option names in [Potential names](../reference/potential_names.md).

#### Functional form

From `CppCore/rgpot/Born/BornPot.cc`, for every pair with distance `r` up to the cutoff:

- the unshifted pair energy is `A exp((sigma - r) / rho) - C / r^6 + D / r^8`;
- with `shift` set, the pair energy subtracts that expression at the cutoff, and the force is still the derivative of the unshifted pair;
- the force on atom `i` is `fscale * (r_i - r_j)`, with `fscale = (A / rho) exp((sigma - r) / rho) / r - 6 C / r^8 + 8 D / r^10`;
- a zero `C` or a zero `D` omits that term;
- a pair beyond the cutoff contributes nothing.

A used `rho` must be positive, and its reciprocal must be finite. `A`, `sigma`, `C` and `D` may be any finite value, so a positive `D` is a repulsion and a negative `D` is an attraction. The constructor rejects a cutoff at which the pair energy or the pair force is not finite, whether or not `shift` is set. A non-finite energy, force or stress throws. Every periodic image inside the cutoff contributes, an atom's own images included. A cell vector of length zero is an open direction. With fewer than two million atoms the neighbour list is stored, and its skin is one fifth of the cutoff. An empty `pairs` list uses the five uniform coefficients and does not read atomic numbers. A non-empty list replaces those five fields: each entry is one unordered species pair, and a second entry for the same pair is an error. A call writes the stress only when `ForceInput::compute_stress` is set and the cell volume is positive. The stress is eV/Angstrom<sup>3</sup>.

#### Parameters

| Parameter | Role | Unit |
|----|----|----|
| `A` | exponential prefactor | eV |
| `rho` | exponential softness | Angstrom |
| `sigma` | length inside the exponential | Angstrom |
| `C` | coefficient of `r` to the minus 6 | eV Angstrom<sup>6</sup> |
| `D` | coefficient of `r` to the minus 8 | eV Angstrom<sup>8</sup> |
| `cutoff` | truncation distance | Angstrom |
| `shift` | subtract the pair energy at the cutoff | none |
| `table` | `Z1-Z2:A:rho:sigma:C:D` rows, comma separated | none |

The uniform defaults are the example coefficients on the LAMMPS `pair_style born` page, with a cutoff of 10 Angstrom and no shift. The program below prints them. `table` accepts an element symbol or an atomic number on each side of the dash. A symbol must match the case of `rgpot::elements::symbols`. An empty table leaves the uniform coefficients in force.

#### Example

The program builds the default potential and evaluates one pair at 2.5 Angstrom in a cube of side 30 Angstrom. It then repeats the call with the energy shift on.

``` cpp
#include <cstdio>

#include "rgpot/Born/BornPot.hpp"

int main() {
  rgpot::BornPot pot;
  const rgpot::BornConfig &cfg = pot.config();
  std::printf("A %.2f eV, rho %.3f A, sigma %.3f A\n", cfg.A, cfg.rho, cfg.sigma);
  std::printf("C %.2f, D %.2f, cutoff %.1f A, shift %d\n", cfg.C, cfg.D,
              cfg.cutoff, cfg.shift ? 1 : 0);

  const int z[2] = {11, 17};
  const double pos[6] = {0.0, 0.0, 0.0, 2.5, 0.0, 0.0};
  const double box[9] = {30.0, 0.0, 0.0, 0.0, 30.0, 0.0, 0.0, 0.0, 30.0};
  double forces[6] = {};
  rgpot::ForceInput in{2, pos, z, box, true};
  rgpot::ForceOut out{};
  out.F = forces;
  pot.forceImpl(in, &out);
  std::printf("energy %.10f eV\n", out.energy);
  std::printf("force on atom 1 %.10f eV/A\n", forces[3]);
  std::printf("stress_xx %.10e eV/A^3, has_stress %d\n", out.stress[0], out.has_stress);

  rgpot::BornConfig shifted = cfg;
  shifted.shift = true;
  const rgpot::BornPot moved(shifted);
  double shifted_f[6] = {};
  rgpot::ForceOut shifted_out{};
  shifted_out.F = shifted_f;
  moved.forceImpl(in, &shifted_out);
  std::printf("shifted energy %.10f eV\n", shifted_out.energy);
  std::printf("shifted force on atom 1 %.10f eV/A\n", shifted_f[3]);
  return 0;
}
```

``` example
A 6.08 eV, rho 0.317 A, sigma 2.340 A
C 24.18, D 11.51, cutoff 10.0 A, shift 0
energy 3.5787998295 eV
force on atom 1 11.3646660117 eV/A
stress_xx -1.0522838900e-03 eV/A^3, has_stress 1
shifted energy 3.5788238943 eV
shifted force on atom 1 11.3646660117 eV/A
```

#### Literature

- Goswami, Masterov, Kamath, Peña-Torres and Jónsson, J. Chem. Theory Comput. 21, 7935-7943 (2025), <doi:10.1021/acs.jctc.5c00866>: Gaussian-process accelerated saddle searches. The surfaces there are Hartree-Fock energies, not this pair.
- Goswami and Jónsson, ChemPhysChem 27, e202500730 (2026), <doi:10.1002/cphc.202500730>: adaptive pruning for the same searches. It does not define this pair.
- Fumi and Tosi, J. Phys. Chem. Solids 25, 31-43 (1964), <doi:10.1016/0022-3697(64)90159-3>, and Tosi and Fumi, the same journal, 25, 45-52 (1964), <doi:10.1016/0022-3697(64)90160-x>: ionic sizes and Born repulsive parameters for NaCl-type alkali halides.
- Born and Mayer, Z. Phys. 75, 1-18 (1932), <doi:10.1007/bf01340511>: the lattice theory of ionic crystals.
- The kernel follows the LAMMPS `pair_style born` energy, including the sign of the `r` to the minus 8 term and the optional energy shift. The Coulomb styles of that page are not this potential.

### `ZBL` Screened nuclear repulsion

#### What it is and how to reach it

`ZBL` is the universal Ziegler-Biersack-Littmark screened Coulomb repulsion between nuclei, taken to zero at a cutoff with a polynomial switch. Use it for short-range repulsion at small separations, for example under another potential in radiation damage work. In C++ it is `rgpot::ZBLPot`, built from `rgpot::ZBLConfig` (header `CppCore/rgpot/ZBL/ZBLPot.hpp`). Python has no ZBL class and `pair_coeff` has no ZBL name. `potserv <port> ZBL` serves the default configuration. The class is documented in [C++ potentials](../reference/cpp_potentials.md). The kernel is ported from eOn, which adapts the LAMMPS `pair_zbl` code, as the headers say.

#### Functional form

From `CppCore/rgpot/ZBL/ZBLPot.cc`, for a pair of atomic numbers `Zi` and `Zj` (read from the atomic numbers of the call) and every pair with `r` up to `cut_global`:

- the screening length is `a_ij = 0.46850 / (Zi^0.23 + Zj^0.23)` Angstrom and `x = r / a_ij`;
- the unswitched energy is `Zi Zj e2 / r * (0.18175 exp(-3.19980 x) + 0.50986 exp(-0.94229 x)` `+ 0.28022 exp(-0.40290 x) + 0.02817 exp(-0.20162 x))`, with `e2 = 14.399645` eV Angstrom;
- the pair energy adds a constant `sw5` everywhere, and above `cut_inner` the cubic and quartic terms `t^3 (sw3 + sw4 t)` with `t = r - cut_inner`;
- with `tc = cut_global - cut_inner` and `fc`, `fcp`, `fcpp` the unswitched energy and its first and second derivatives at `cut_global`: `swa = (-3 fcp + tc fcpp) / tc^2`, `swb = (2 fcp - tc fcpp) / tc^3`, `sw3 = swa / 3`, `sw4 = swb / 4` and `sw5 = -fc + (tc / 2) fcp - (tc^2 / 12) fcpp`. Energy and force are then both zero at `cut_global`;
- pairs beyond `cut_global` contribute nothing.

An atomic number below 1 is refused. Without a cell, or with a cell of zeros, the boundaries are free. Any other cell is periodic along its three vectors: a pair counts every image within `cut_global`, and one atom meets its own images. A slab or a wire, with a cell vector of zeros beside others, is refused. The call writes the stress only when `ForceInput::compute_stress` is set and the cell volume is positive. The source comments that its screening exponents are those carried by the LAMMPS source and differ from the published values in the last digits.

#### Parameters

| Parameter        | Value     | Unit        | Where it is set |
|------------------|-----------|-------------|-----------------|
| `cut_inner`      | 2.0       | Angstrom    | `ZBLConfig`     |
| `cut_global`     | 2.5       | Angstrom    | `ZBLConfig`     |
| weight 1 (`c`)   | 0.18175   | none        | `kC4`           |
| weight 2         | 0.50986   | none        | `kC3`           |
| weight 3         | 0.28022   | none        | `kC2`           |
| weight 4         | 0.02817   | none        | `kC1`           |
| exponent 1 (`d`) | 3.19980   | none        | `kD1`           |
| exponent 2       | 0.94229   | none        | `kD2`           |
| exponent 3       | 0.40290   | none        | `kD3`           |
| exponent 4       | 0.20162   | none        | `kD4`           |
| power of `Z`     | 0.23      | none        | `kPZBL`         |
| length prefactor | 0.46850   | Angstrom    | `kA0`           |
| `e2`             | 14.399645 | eV Angstrom | `kQQR2E`        |

The cutoffs are the defaults of `ZBLConfig` in `CppCore/rgpot/ZBL/ZBLPot.hpp`, matching eOn's `[ZBLPot]` options (the comment in the header). The constants are those of `ZBLPot.cc`, where the comments name them the universal screening function coefficients (`pair_zbl_const.h` of LAMMPS) and the LAMMPS metal-unit Coulomb conversion. The four `c` weights sum to 1. The book cited below was not consulted for this page, so the constants are given as the source carries them.

#### Example

The program evaluates homonuclear dimers of H, Si and Pt at four separations, two of them inside the switching region. It reads the atomic numbers to build the coefficients, so a different `Z` needs no setup.

``` cpp
#include <cmath>
#include <cstdio>

#include "rgpot/ZBL/ZBLPot.hpp"

int main() {
  rgpot::ZBLPot pot;
  const rgpot::ZBLConfig &cfg = pot.config();
  std::printf("cut_inner %.1f A, cut_global %.1f A\n", cfg.cut_inner,
              cfg.cut_global);

  const double box[9] = {40.0, 0.0, 0.0, 0.0, 40.0, 0.0, 0.0, 0.0, 40.0};
  const int zs[3] = {1, 14, 78};
  const double rs[4] = {0.5, 1.0, 2.2, 2.49};
  std::printf("  Z-Z   r (A)   energy (eV)  force on atom 1 (eV/A)\n");
  for (const int zz : zs) {
    const int z[2] = {zz, zz};
    for (const double r : rs) {
      const double pos[6] = {0.0, 0.0, 0.0, r, 0.0, 0.0};
      double forces[6] = {};
      rgpot::ForceInput in{2, pos, z, box};
      rgpot::ForceOut out{};
      out.F = forces;
      pot.forceImpl(in, &out);
      std::printf("%3d-%-3d %5.2f %14.6f %20.6f\n", zz, zz, r, out.energy,
                  forces[3]);
    }
  }
  return 0;
}
```

``` example
cut_inner 2.0 A, cut_global 2.5 A
  Z-Z   r (A)   energy (eV)  force on atom 1 (eV/A)
  1-1    0.50       5.851709            26.135385
  1-1    1.00       0.964123             2.944889
  1-1    2.20       0.010804             0.097809
  1-1    2.49       0.000001             0.000153
 14-14   0.50     469.268591          2615.591909
 14-14   1.00      49.749855           189.796219
 14-14   2.20       0.298981             2.761733
 14-14   2.49       0.000014             0.004082
 78-78   0.50    6614.171853         43013.531125
 78-78   1.00     458.722043          2089.530609
 78-78   2.20       1.707216            15.985966
 78-78   2.49       0.000076             0.022703
```

An independent evaluation of the formula above in double precision gives 49.749855 eV for Si-Si at 1.0 Angstrom, 0.298981 eV at 2.2 Angstrom and 6614.171853 eV for Pt-Pt at 0.5 Angstrom, matching the rows printed here. At 2.49 Angstrom, 0.01 Angstrom inside the cutoff, the energy is at most 7.6e-5 eV in the rows above.

#### Literature

- Goswami and coauthors, eOn v3.6.0, Zenodo (2026), <doi:10.5281/zenodo.18529495>, the software release of eOn, from which the header of `ZBLPot.hpp` says the kernel was ported. No Goswami paper read for this page uses the kernel by name.
- Ziegler, Biersack and Littmark, The Stopping and Range of Ions in Matter, Pergamon (1985), the universal screening function; the book has no DOI and was not consulted.
- Thompson and coauthors, Comput. Phys. Commun. 271, 108171 (2022), <doi:10.1016/j.cpc.2021.108171>, LAMMPS, whose `pair_zbl` the eOn kernel adapts and whose constants `ZBLPot.cc` carries.
- The cutoffs 2.0 and 2.5 Angstrom have no paper: they are eOn defaults.

### `Buckingham` Exp-6 pair potential

#### What it is and how to reach it

`Buckingham` is the Buckingham exp-6 pair potential: an exponential repulsion and an `r^-6` attraction, cut at a finite range, periodic in all three directions. Use it where a host asks for `pair_style buck` and the coefficients are known for each species pair. In C++ it is `rgpot::BuckinghamPot`, built from `rgpot::BuckinghamConfig` (header `CppCore/rgpot/Buckingham/BuckinghamPot.hpp`). Python has no Buckingham class. `pair_coeff * * Buckingham`, the PLUMED action and `rgpot-eval Buckingham` take `a`, `rho`, `c`, `cutoff`, `shift` and `table`. `potserv <port> Buckingham` serves the default configuration. The constructors and their errors are in [C++ potentials](../reference/cpp_potentials.md), and the option names in [Potential names](../reference/potential_names.md).

#### Functional form

From `CppCore/rgpot/Buckingham/BuckinghamPot.cc`, for every pair with `r` up to the cutoff:

- the bare pair energy is `A exp(-r/rho) - C/r^6`;
- with `shift` false, that energy is the pair energy;
- with `shift` true, the pair energy is the bare energy minus its value at the cutoff, and the force is still the derivative of the bare energy;
- the force on atom `i` along `d = r_i - r_j` is `fscale * d` with `fscale = (A/rho) exp(-r/rho) / r - 6 C / r^8`.

The attraction is evaluated from powers of `1/r^2`, and it is skipped when `C` is 0. As `r` goes to 0 that attraction and its force are undefined. A separation of 0, or any pair that makes the energy or a force component non-finite, throws `std::domain_error`.

Pairs with `r` above the cutoff contribute nothing. A pair at exactly the cutoff is included. The cell is required. The neighbour layer folds an orthorhombic cell with round-to-nearest images and a cell that is not orthorhombic with the general minimum image. A cell with a face spacing below twice the cutoff sums every image inside the cutoff instead, an atom's own images included. A cell vector of length zero is an open direction. The call writes the stress only when `ForceInput::compute_stress` is set and the cell volume is positive. An empty species list does not read atomic numbers. A non-empty list selects `A`, `rho` and `C` by the unordered pair of atomic numbers and does not mix missing pairs. In the stored neighbour mode the skin is one fifth of the cutoff. Below two million atoms, `Auto` asks the neighbour layer for a stored list. At two million atoms and above it passes `Auto` through. On a cell narrower than twice the cutoff, `Auto` streams from 4096 atoms up. The layer stores the pair index when that index fits in a 32-bit offset and in the memory reported as available, and it streams when the index does not fit. When available memory is not reported the layer still stores the index that fits the 32-bit bound. A stored request is held to the same fit test, so the atom count does not by itself switch the walk to a stream.

#### Parameters

| Parameter | Value | Unit                    | Where it is set    |
|-----------|-------|-------------------------|--------------------|
| `cutoff`  | 10.0  | Angstrom                | `BuckinghamConfig` |
| `A`       | 0.0   | eV                      | `BuckinghamConfig` |
| `rho`     | 1.0   | Angstrom                | `BuckinghamConfig` |
| `C`       | 0.0   | eV Angstrom<sup>6</sup> | `BuckinghamConfig` |
| `shift`   | false | none                    | `BuckinghamConfig` |

The values are the defaults of `BuckinghamConfig` in `CppCore/rgpot/Buckingham/BuckinghamPot.hpp`. They are a code convention, not a fit to a material: the uniform pair is zero. The example below prints these defaults as 10.0, 0.0, 1.0, 0.0 and shift 0. `pair_coeff` and `rgpot-eval` use the same names in lower case, and `cutoff` defaults to the host cutoff when that cutoff is positive. `table` replaces the uniform `A`, `rho` and `C`. The LAMMPS `pair_style buck` page gives one example coefficient set, `A` 100 eV, `rho` 1.5 Angstrom and `C` 200 eV Angstrom<sup>6</sup>, with a style cutoff of 2.5 Angstrom. Those numbers are an example, not a default of this class.

#### Example

The program builds the LAMMPS example coefficients at a cutoff of 10 Angstrom, which holds the pair at 2 Angstrom, and prints the default cutoff beside the energy, the force and the xx stress.

``` cpp
#include <cstdio>

#include "rgpot/Buckingham/BuckinghamPot.hpp"

int main() {
  const rgpot::BuckinghamPot defaults;
  const rgpot::BuckinghamConfig &d = defaults.config();
  std::printf("default cutoff %.1f Angstrom  A %.1f eV  rho %.1f "
              "Angstrom  C %.1f eV Angstrom^6  shift %d\n",
              d.cutoff, d.A, d.rho, d.C, d.shift ? 1 : 0);

  rgpot::BuckinghamConfig cfg;
  cfg.A = 100.0;
  cfg.rho = 1.5;
  cfg.C = 200.0;
  cfg.cutoff = 10.0;
  const rgpot::BuckinghamPot pot(cfg);
  const double box[9] = {40.0, 0.0, 0.0, 0.0, 40.0, 0.0, 0.0, 0.0, 40.0};
  const int z[2] = {1, 1};
  const double pos[6] = {0.0, 0.0, 0.0, 2.0, 0.0, 0.0};
  double forces[6] = {};
  rgpot::ForceInput in{2, pos, z, box, true};
  rgpot::ForceOut out{};
  out.F = forces;
  pot.forceImpl(in, &out);
  std::printf("energy %.12f eV\n", out.energy);
  std::printf("force_x atom1 %.12f eV/Angstrom\n", forces[3]);
  std::printf("stress_xx %.12e eV/Angstrom^3\n", out.stress[0]);
  std::printf("has_stress %d\n", out.has_stress);
  return 0;
}
```

``` example
default cutoff 10.0 Angstrom  A 0.0 eV  rho 1.0 Angstrom  C 0.0 eV Angstrom^6  shift 0
energy 23.234713811573 eV
force_x atom1 8.198142541048 eV/Angstrom
stress_xx -2.561919544078e-04 eV/Angstrom^3
has_stress 1
```

An independent evaluation of the formula, in double precision, prints the same energy 23.234713811573 eV, the same force on atom 1, 8.198142541048 eV/Angstrom, and the same `stress_xx`, -2.561919544078e-04 eV/Angstrom<sup>3</sup>. The cell side in the program is 40.0 Angstrom.

#### Literature

- Buckingham, Proc. R. Soc. Lond. A 168, 264 (1938), <doi:10.1098/rspa.1938.0173>, the exp-6 equation of state for helium, neon and argon. The kernel here is the pair term of that form, not a fit from the paper.
- Thompson and coauthors, Comput. Phys. Commun. (2022), <doi:10.1016/j.cpc.2021.108171>, LAMMPS. `pair_style buck` is the form implemented in `BuckinghamPot.cc`, including the optional energy shift.
- Abraham and coauthors, SoftwareX (2015), <doi:10.1016/j.softx.2015.06.001>, GROMACS. The manual writes the same pair with `B = 1/rho` and states that `gmx mdrun` no longer runs it.
- No paper of Rohit Goswami read for this page defines this kernel. The Gaussian-process saddle search, <doi:10.1021/acs.jctc.5c00866>, and the eOn release, <doi:10.5281/zenodo.18529495>, are his and are already separate parts of the library.

### `Mie` Mie pair potential

#### What it is and how to reach it

`Mie` is the Mie pair of LAMMPS `pair_style mie/cut`. The pair energy inside the cutoff is C epsilon ((sigma/r)<sup>n</sup> - (sigma/r)<sup>m</sup>), and C is (n/(n-m)) (n/m)<sup>(m/(n-m))</sup>. Energies are eV and lengths are Angstrom. In C++ it is `rgpot::MiePot`, built from `rgpot::MieConfig` (header `CppCore/rgpot/Mie/MiePot.hpp`). `pair_coeff * * Mie` takes `epsilon`, `sigma`, `n`, `m`, `cutoff`, `shift` and `table`. The PLUMED action and `rgpot-eval Mie` take those options. An empty `pairs` list uses `epsilon`, `sigma`, `n` and `m` for every pair. A filled list gives one coefficient set to each unordered species pair, and the call reads atomic numbers.

#### Functional form

Pairs beyond the cutoff contribute nothing. This differs from LAMMPS mie/cut, which uses r \< rc. With `shift` set, the energy subtracts the unshifted pair energy evaluated at the cutoff. The force is the derivative of the unshifted pair, so the shift leaves it unchanged. The call writes the Cauchy stress when `ForceInput::compute_stress` is true and the cell volume is positive. A return from that request carries the tensor. Every periodic image inside the cutoff contributes. A cell vector of length zero is an open direction. Below 2000000 atoms the kernel requests a stored list and falls back to streaming when the pair-index bound or memory does not fit. On a face narrower than twice the cutoff it streams from 4096 atoms up. The stored list keeps a skin of one fifth of the cutoff. `forceImpl`, `operator()` and `forcePerAtom` share one publish path. A guard throw is `std::invalid_argument`. A null output, a null force pointer, a null cell or a missing species row leaves the caller energy, variance, forces, per-atom arrays, `has_stress` and the stress tensor as they were. `operator()` takes the cell by reference. A separation of 0 throws `std::domain_error`. A result that is not finite throws the same error, which happens when a power of sigma/r or the force overflows as `r` goes to 0. The same error is thrown when a per-atom virial or the stress overflows and the energy and the force stay finite. That throw publishes nothing. The caller energy, variance, forces, per-atom arrays, `has_stress` and the stress tensor stay as they were.

#### Parameters

| Field   | Role                                    | Unit          |
|---------|-----------------------------------------|---------------|
| cutoff  | truncation distance                     | Angstrom      |
| epsilon | well depth                              | eV            |
| sigma   | finite diameter                         | Angstrom      |
| n       | repulsive exponent                      | dimensionless |
| m       | attractive exponent                     | dimensionless |
| shift   | subtract the pair energy at the cutoff  | 0 or 1        |
| pairs   | one row for each unordered species pair | see below     |

Each row carries `z1`, `z2`, `epsilon`, `sigma`, `n` and `m`. `z1` and `z2` are atomic numbers, and their order does not matter. The host `table` writes a row as `Z1-Z2:epsilon:sigma:n:m`. Rows are separated by commas. An element symbol may stand in for the atomic number. The symbol is the one in `CppCore/rgpot/elements.hpp`, with that case. A passed `cutoff` is the truncation distance. Otherwise a positive host cutoff is used. A host cutoff of 0 keeps the default printed below. `shift` is 0 or 1.

#### A uniform pair

``` cpp
#include "rgpot/Mie/MiePot.hpp"

#include <cmath>
#include <cstdio>

int main() {
  const rgpot::MiePot defaults;
  const rgpot::MieConfig d = defaults.config();
  std::printf("cutoff %.1f\n", d.cutoff);
  std::printf("epsilon %.1f\n", d.epsilon);
  std::printf("sigma %.1f\n", d.sigma);
  std::printf("n %.1f\n", d.n);
  std::printf("m %.1f\n", d.m);
  std::printf("shift %d\n", static_cast<int>(d.shift));

  const double n = 12.0;
  const double m = 6.0;
  const double gap = n - m;
  const double prefactor = (n / gap) * std::pow(n / m, m / gap);
  std::printf("prefactor %.1f\n", prefactor);

  rgpot::MieConfig c;
  c.epsilon = 0.72;
  c.sigma = 3.40;
  c.n = n;
  c.m = m;
  c.cutoff = 10.0;
  c.shift = true;
  const rgpot::MiePot pot(c);
  const double pos[6] = {0.0, 0.0, 0.0, 3.5, 0.0, 0.0};
  const int z[2] = {18, 18};
  const double box[9] = {30.0, 0.0, 0.0, 0.0, 30.0, 0.0, 0.0, 0.0, 30.0};
  double forces[6] = {};
  rgpot::ForceInput in{2, pos, z, box, true};
  rgpot::ForceOut out{};
  out.F = forces;
  pot.forceImpl(in, &out);
  std::printf("pair epsilon %.2f sigma %.2f n %.0f m %.0f\n",
              c.epsilon, c.sigma, c.n, c.m);
  std::printf("pair cutoff %.1f shift %d r %.1f box %.1f z %d\n", c.cutoff,
              static_cast<int>(c.shift), pos[3], box[0], z[0]);
  std::printf("energy %.12f\n", out.energy);
  std::printf("force_x %.12f\n", forces[3]);
  std::printf("stress_xx %.12e\n", out.stress[0]);
  std::printf("has_stress %d\n", out.has_stress);
  return 0;
}
```

``` example
cutoff 10.0
epsilon 0.0
sigma 1.0
n 12.0
m 6.0
shift 0
prefactor 4.0
pair epsilon 0.72 sigma 3.40 n 12 m 6
pair cutoff 10.0 shift 1 r 3.5 box 30.0 z 18
energy -0.381924955768
force_x 2.824288802660
stress_xx -3.661115114559e-04
has_stress 1
```

The printed prefactor is the 12-6 value of C, so that pair is the shifted Lennard-Jones form. The energy line is eV and the force line is eV/Angstrom. The stress line is eV/Angstrom<sup>3</sup>.

#### Literature

- Gustav Mie, Annalen der Physik (1903), <doi:10.1002/andp.19033160802>, Zur kinetischen Theorie der einatomigen Körper.
- Carlos Avendaño and coauthors, The Journal of Physical Chemistry B (2011), <doi:10.1021/jp204908d>, the coarse-grained Mie site used for this pair form.
- Thompson and coauthors, Computer Physics Communications (2022), <doi:10.1016/j.cpc.2021.108171>, LAMMPS, whose `pair_style mie/cut` this kernel evaluates.

### `SuttonChen` Sutton-Chen many-body potential

#### What it is and how to reach it

`SuttonChen` is the Sutton-Chen embedded-atom style potential: a repulsive pair term and a square-root embedding of a pair density, with exponents 10 and 8 and reduced units by default, plus the platinum and gold rows in eV and Angstrom. Use it for fcc transition metal clusters and crystals. In C++ it is `rgpot::SuttonChenPot`, built from `rgpot::SuttonChenConfig` (header `CppCore/rgpot/SuttonChen/SuttonChenPot.hpp`); the presets are `rgpot::sutton_chen_platinum()` and `rgpot::sutton_chen_gold()` (`CppCore/rgpot/SuttonChen/SuttonChenScales.hpp`). There is also a C entry point, `rgpot_sutton_chen_energy_forces`. Python has no class for it and `potserv` has no type for it. `pair_coeff * * SuttonChen`, the PLUMED action and `rgpot-eval SuttonChen` take `preset` (`platinum` or `gold`), `epsilon`, `c`, `a`, `n`, `m` and `cutoff`, and build it periodic. The host asks for the stress because `caps().stress` is true. The config stress flag stays off, so a force-only call skips the virial. The convention, the stress, the thread rules and the checks are in the [Sutton-Chen reference](../reference/sutton_chen.md) and are not repeated here. A crystal run is in [the stress how-to](sutton-chen-stress.md), and the LAMMPS route is in [LAMMPS](engine-lammps.md).

#### Functional form

From the header of `CppCore/rgpot/SuttonChen/SuttonChenPot.cc` and the kernel:

- `E = epsilon * [ S_pair - c * sum_i sqrt(rho_i) ]` with `S_pair = sum over pairs i < j of (a / r_ij)^n`, so each unordered pair contributes `epsilon (a / r)^n` once;
- `rho_i = sum over j other than i of (a / r_ij)^m` (no factor 1/2);
- only pairs with `r_ij` up to `cutoff` enter, in the density and the pair term, with no energy shift; an atom with `rho_i` not above 0 has no embedding term;
- the force on atom `i` along `d = r_i - r_j` is `fscale * d` with `fscale = -(dE/dr) / r`, including the embedding weight `epsilon c / (2 sqrt(rho))` of both atoms;
- `epsilon` sets the energy unit and `a` the length unit, so a reduced result is rescaled by multiplying the energy by `epsilon` and the coordinates by `a`.

With `periodic` set, the sum runs over every image within the cutoff, and a cutoff that is not positive throws `std::invalid_argument`. A cell vector of length zero is then an open direction. Without it no cell folding happens.

#### Parameters

| Parameter  | Default | Pt row     | Au row     | Unit             |
|------------|---------|------------|------------|------------------|
| `epsilon`  | 1.0     | 1.98330e-2 | 1.27930e-2 | eV (energy unit) |
| `a`        | 1.0     | 3.92       | 4.08       | Angstrom         |
| `c`        | 34.408  | 34.408     | 34.408     | none             |
| `n`        | 10      | 10         | 10         | none             |
| `m`        | 8       | 8          | 8          | none             |
| `cutoff`   | 40.0    | 40.0       | 40.0       | coordinate unit  |
| `periodic` | false   | false      | false      | none             |
| `stress`   | false   | false      | false      | none             |

The rows are the fields of `rgpot::SuttonChenConfig`, in that order. `a` is the length unit and the cutoff is in the coordinate unit.

The defaults are in `CppCore/rgpot/SuttonChen/SuttonChenPot.hpp`. The two rows are the functions `sutton_chen_platinum()` and `sutton_chen_gold()` in `CppCore/rgpot/SuttonChen/SuttonChenScales.cc`, which set `c`, `n` and `m` to the table values and take only `epsilon` and `a` from the row.

In the Rust pair kernels, `fcc_power_sum` uses the `Sum2` accumulator from [rgsafemath](https://rgsafemath.rgoswami.me/). For an inverse power of 104, each of the six second neighbours contributes less than one spacing between floating point numbers at 12. Together they change the rounded lattice sum. The cutoff and the FCC site selection are the same for each power.

The `pair_coeff` and `rgpot-eval` route sets `periodic` true and leaves `stress` false (`engines/pot_spec.cpp`).

The numbers agree with the literature. Table I of Çağın, Dereli, Uludoğan and Tomak (arXiv:cond-mat/9709114) lists, as `a`, `D` (in units of 1e-2 eV), `c`, `m`, `n`: Pt 3.92, 1.98330, 34.408, 8, 10 and Au 4.08, 1.27930, 34.408, 8, 10. Doye and Wales write that for Au and Pt `n` is 10, `m` is 8 and `c` is 34.408, that their tables are in reduced units with `epsilon` and `a` equal to 1, and that the energy is rescaled by `epsilon` and the coordinates by `a`. The first line of the deposited point file read by the example below carries the same five numbers. The header of `SuttonChenPot.hpp` also records that the cutoff 40 matches the cutoff of the optbench globalopt Lennard-Jones problems, a convention of the code and not a paper value.

#### Example

The program reads the deposited 38-atom Oh cluster from `CppCore/tests/data/sc108/pt38`, evaluates it in reduced units, then scales it to the platinum row, and prints the bulk scales of that row. Run it from the repository root, since the file name is relative.

``` cpp
#include <cstdio>
#include <fstream>
#include <vector>

#include "rgpot/SuttonChen/SuttonChenPot.hpp"
#include "rgpot/SuttonChen/SuttonChenScales.hpp"

int main() {
  std::ifstream file("CppCore/tests/data/sc108/pt38");
  double header[5];
  for (double &h : header) {
    file >> h;
  }
  std::vector<double> pos;
  for (double x; file >> x;) {
    pos.push_back(x);
  }
  const std::size_t n = pos.size() / 3;
  const std::vector<int> z(n, 78);
  const double box[9] = {80.0, 0.0, 0.0, 0.0, 80.0, 0.0, 0.0, 0.0, 80.0};
  std::vector<double> forces(pos.size());

  rgpot::SuttonChenPot reduced;
  rgpot::ForceInput in{n, pos.data(), z.data(), box};
  rgpot::ForceOut out{};
  out.F = forces.data();
  reduced.forceImpl(in, &out);
  std::printf("file header: %g %g %g %g %g\n", header[0], header[1],
              header[2], header[3], header[4]);
  std::printf("Pt%zu, reduced 10-8: %.4f epsilon\n", n, out.energy);

  const rgpot::SuttonChenConfig pt = rgpot::sutton_chen_platinum();
  for (double &x : pos) {
    x *= pt.a;
  }
  rgpot::SuttonChenPot physical(pt);
  rgpot::ForceInput in_pt{n, pos.data(), z.data(), box};
  physical.forceImpl(in_pt, &out);
  std::printf("Pt%zu, platinum row: %.4f eV (epsilon %.5e eV, a %.2f A)\n", n,
              out.energy, pt.epsilon, pt.a);

  const rgpot::SuttonChenScales s = rgpot::sutton_chen_scales(pt);
  std::printf("bulk nearest neighbour %.4f A, well depth %.4f eV\n",
              s.nearest_neighbor, s.well_depth);
  return 0;
}
```

``` example
file header: 1 34.408 1 10 8
Pt38, reduced 10-8: -10117.2454 epsilon
Pt38, platinum row: -200.6553 eV (epsilon 1.98330e-02 eV, a 3.92 A)
bulk nearest neighbour 2.7719 A, well depth 5.8599 eV
```

The reduced energy is the -10117.2454 that Doye and Wales tabulate for the 38-atom Oh cluster of the 10-8 potential. The platinum energy is that value times `epsilon` 1.98330e-2 eV. The nearest-neighbour distance is `a / sqrt(2)` at the static fcc minimum, and the well depth is minus the energy per atom there.

#### Literature

- Goswami papers: none of those read for this page uses this potential, so none is listed.
- Sutton and Chen, Philos. Mag. Lett. 61, 139-146 (1990), <doi:10.1080/09500839008206493>, the functional form.
- Çağın, Dereli, Uludoğan and Tomak, arXiv:cond-mat/9709114 (1997), <doi:10.48550/arXiv.cond-mat/9709114>, whose Table I gives the platinum and gold rows.
- Doye and Wales, New J. Chem. 22, 733-744 (1998), <doi:10.1039/a709249k>, the 10-8 cluster minima and the reduced-unit convention, source of the Pt38 energy checked above.

### `QSC` Quantum Sutton-Chen multi-element potential

#### What it is and how to reach it

`QSC` is the Quantum Sutton-Chen many-body potential for fcc transition metals and their alloys. Each element has its own row, and an unlike pair mixes the two rows. In C++ it is `rgpot::QSCPot`, built from `rgpot::QSCConfig` (header `CppCore/rgpot/QSC/QSCPot.hpp`). In Python it is `rgpot.QSCPot(cutoff=8.0, verlet_skin=0.5, periodic=True, stress=False)`. `pair_coeff * * QSC` and `rgpot-eval QSC` take `cutoff` and `verlet_skin`, and build it periodic with the stress flag on. The default table, the mixing rules and the reference data are in the [Quantum Sutton-Chen reference](../reference/qsc.md).

#### Functional form

- `E = sum_{i < j} epsilon_ab * (a_ab / r_ij)^(n_ab) - sum_i c_a * epsilon_aa * sqrt(rho_i)`
- `rho_i = sum_{j !` i} (a<sub>ab</sub> / r<sub>ij</sub>)<sup>(m<sub>ab</sub>)</sup>=
- unlike pairs use `epsilon_ab = sqrt(epsilon_a * epsilon_b)` and the arithmetic means of `a`, `n` and `m`.
- only pairs with `r_ij` up to `cutoff` enter.

With `periodic` set, the sum runs over every image inside the cutoff.

#### Parameters

| Parameter     | Default | Unit     |
|---------------|---------|----------|
| `cutoff`      | 8.0     | Angstrom |
| `verlet_skin` | 0.5     | Angstrom |
| `periodic`    | true    | none     |
| `stress`      | false   | none     |

The rows are the fields of `rgpot::QSCConfig`. The default element table covers Ni (28), Cu (29), Rh (45), Pd (46), Ag (47), Ir (77), Pt (78) and Au (79). `setElementParameter(z, n, m, epsilon, c, a)` overrides a row or adds an atomic number.

#### Example

A nickel dimer at the nickel row's `a` has energy `epsilon * (1 - 2 c)`.

``` cpp
#include <cstdio>
#include <vector>

#include "rgpot/QSC/QSCPot.hpp"

int main() {
  const double a = 3.5157;
  const std::vector<double> pos{0.0, 0.0, 0.0, a, 0.0, 0.0};
  const std::vector<int> z{28, 28};
  const double box[9] = {40.0, 0.0, 0.0, 0.0, 40.0, 0.0, 0.0, 0.0, 40.0};
  std::vector<double> forces(pos.size());
  rgpot::QSCConfig cfg;
  cfg.periodic = false;
  rgpot::QSCPot pot(cfg);
  rgpot::ForceInput in{z.size(), pos.data(), z.data(), box};
  rgpot::ForceOut out{};
  out.F = forces.data();
  pot.forceImpl(in, &out);
  std::printf("Ni dimer: %.10f eV\n", out.energy);
  return 0;
}
```

``` example
Ni dimer: -1.2429001830 eV
```

#### Literature

- Qi, Cagin, Kimura and Goddard, Phys. Rev. B 59, 3527 (1999), <doi:10.1103/PhysRevB.59.3527>, the Quantum Sutton-Chen form and the Ni and Cu rows.
- Rafii-Tabar and Sutton, Philos. Mag. Lett. 63, 217 (1991), <doi:10.1080/09500839108205994>, the combination rules.
- Özdemir Kart, Tomak, Uludogan and Cagin, J. Non-Cryst. Solids 337, 101 (2004), <doi:10.1016/j.jnoncrysol.2004.03.121>, the other rows of the eight-metal table.

### `Lammps` Shifted Lennard-Jones through the engine plugin

#### What it is and how to reach it

`Lammps` is the shifted 12-6 Lennard-Jones potential evaluated by a dynamically loaded engine plugin, the route a LAMMPS-side or other external host uses. Use it to exercise the engine ABI with a known, cheap potential and to compare a host with the in-tree kernel. In C++ it is `rgpot::LammpsPot`, made by `rgpot::rgpot_lammps_potential` from an `rgpot::ExternalLjConfig` (header `CppCore/rgpot/ExternalPot/ExternalPot.hpp`). In Python it is `rgpot.rgpot_lammps_potential(u0, cutoff, psi, engine_path)` returning `rgpot.LammpsPot`, which has `__call__`, `caps` and `evaluate`. The C ABI is `rgpot_lammps_potential` in `CppCore/rgpot/ExternalPot/external_potentials.h`. It has no `pair_coeff`, `rgpot-eval` or `potserv` name. Inside LAMMPS, `pair_coeff * * u0 psi` under `pair_style rgpot` is the shifted Lennard-Jones `LJ` kernel; see [LAMMPS](engine-lammps.md). The ABI is in [External ABI](../reference/external_abi.md).

#### Functional form

The constructor opens an engine library and keeps it as the backend. The library is searched in this order, from `lammps_paths` in `CppCore/rgpot/ExternalPot/ExternalPot.cc`: `engine_path` alone when it is set; otherwise `RGPOT_LAMMPS_ENGINE`, `LAMMPS_ENGINE`, `liblammps_engine.so` and `liblj_engine.so` (with the platform's suffix). The in-tree `liblj_engine.so` (`engines/lj_engine.cpp`) passes the three parameters to `rgpot_lj_eval2` (`engines/lj_eval.cpp`), which builds an `LJ` kernel with `switch_width` 0. So the energy is that of `LJ` with the shift: for every pair with `r` up to the cutoff, every periodic image included, `4 u0 [(psi/r)^12 - (psi/r)^6]` minus the same at the cutoff. The positions, cell, energy and forces cross the plugin boundary in Angstrom and eV. A call writes no stress (`has_stress` is 0), the potential reports `caps().periodic` true, and every call is serialised by a mutex.

#### Parameters

| Parameter     | Value | Unit     | Where it is set                 |
|---------------|-------|----------|---------------------------------|
| `u0`          | 1.0   | eV       | `ExternalLjConfig::u0`          |
| `cutoff`      | 8.0   | Angstrom | `ExternalLjConfig::cutoff`      |
| `psi`         | 1.0   | Angstrom | `ExternalLjConfig::psi`         |
| `engine_path` | empty | none     | `ExternalLjConfig::engine_path` |

The values are the defaults in `CppCore/rgpot/ExternalPot/ExternalPot.hpp` and the Python stub `python/rgpot/_core.pyi`. The constructor throws `std::invalid_argument` unless `u0`, `cutoff` and `psi` are positive and finite, and `std::runtime_error` when no engine library opens. The defaults are a convention of the code and no paper supplies them.

#### Example

The program builds the potential with an empty engine path, so the search above finds `liblj_engine.so`, and evaluates an argon-like dimer at the minimum. It needs that library to be built and findable, which meson does by default for the tests and the how-to pages. The energy equals the shifted column of the `LJ` example at 3.8164 Angstrom (-0.010230 eV) to the precision of the 3.816 Angstrom separation used here.

``` cpp
#include <cstdio>

#include "rgpot/ExternalPot/ExternalPot.hpp"

int main() {
  rgpot::ExternalLjConfig cfg;
  cfg.u0 = 0.0104;
  cfg.cutoff = 8.5;
  cfg.psi = 3.40;
  auto pot = rgpot::rgpot_lammps_potential(cfg);

  const int z[2] = {18, 18};
  const double pos[6] = {0.0, 0.0, 0.0, 3.816, 0.0, 0.0};
  const double box[9] = {40.0, 0.0, 0.0, 0.0, 40.0, 0.0, 0.0, 0.0, 40.0};
  double forces[6] = {};
  rgpot::ForceInput in{2, pos, z, box};
  rgpot::ForceOut out{};
  out.F = forces;
  pot->forceImpl(in, &out);
  std::printf("energy %.8f eV\n", out.energy);
  return 0;
}
```

``` example
energy -0.01023030 eV
```

To run a real LAMMPS engine, set `RGPOT_LAMMPS_ENGINE` or `engine_path` to a library that exports `rgpot_engine_create`, `rgpot_engine_destroy` and `rgpot_engine_force` (`CppCore/rgpot/engine_c_abi.h`). Building the `pair_style rgpot` plugin needs a LAMMPS source tree; see [LAMMPS](engine-lammps.md) and [Engine plugins](engine-plugins.md).

#### Literature

- Goswami papers: none of those read for this page uses this wrapper, so none is listed.
- J. E. Jones, Proc. R. Soc. A 106, 463-477 (1924), <doi:10.1098/rspa.1924.0082>, the 12-6 form.
- Thompson and coauthors, Comput. Phys. Commun. 271, 108171 (2022), <doi:10.1016/j.cpc.2021.108171>, LAMMPS, the host of `pair_style rgpot`.
- The parameters `u0` 1, `cutoff` 8 and `psi` 1 have no paper: they are a convention of the code.

### `Gromacs` Shifted Lennard-Jones in nanometres and kJ/mol

#### What it is and how to reach it

`Gromacs` is the same shifted Lennard-Jones potential, with the parameters stored once in GROMACS units. Use it to check a GROMACS-side evaluation in nanometres and kJ/mol against the eV and Angstrom kernel. In C++ it is `rgpot::GromacsPot`, made by `rgpot::rgpot_gromacs_potential` from an `rgpot::ExternalLjConfig` (header `CppCore/rgpot/ExternalPot/ExternalPot.hpp`). In Python it is `rgpot.rgpot_gromacs_potential(u0, cutoff, psi, engine_path)` returning `rgpot.GromacsPot`, which also has `caps`, `evaluate`, `native_u0`, `native_cutoff` and `native_psi`. The C ABI is `rgpot_gromacs_potential` in `CppCore/rgpot/ExternalPot/external_potentials.h`. It has no `pair_coeff`, `rgpot-eval` or `potserv` name. The constructor, the units and the test with GROMACS itself are in [GROMACS](engine-gromacs.md); the drop-in library is in [the GROMACS drop-in reference](../reference/gromacs_dropin.md).

#### Functional form

The constructor multiplies `u0` by `rgpot_md_kj_per_ev()` (96.48533212331 kJ/mol per eV) and the two lengths by 0.1 nm per Angstrom (`CppCore/rgpot/ExternalPot/md_units.hpp`). With an empty `engine_path` the call runs an `LJ` kernel with `switch_width` 0 in Angstrom and eV, so the energy is the shifted `4 u0 [(psi/r)^12 - (psi/r)^6]` minus its value at the cutoff, over every periodic image inside it, and the call writes the stress when `ForceInput::compute_stress` is set. With an `engine_path` the library must export `rgpot_engine_create`, `rgpot_engine_destroy` and `rgpot_md_native_force`; every call converts positions and cell to nanometres, passes them on, and converts the energy and forces back to eV and eV/Angstrom, and the native call clears `has_stress` and the tensor. The in-tree `engines/native_lj_engine.cpp` is such a library.

#### Parameters

| Parameter     | Value | Unit     | Where it is set                 |
|---------------|-------|----------|---------------------------------|
| `u0`          | 1.0   | eV       | `ExternalLjConfig::u0`          |
| `cutoff`      | 8.0   | Angstrom | `ExternalLjConfig::cutoff`      |
| `psi`         | 1.0   | Angstrom | `ExternalLjConfig::psi`         |
| `engine_path` | empty | none     | `ExternalLjConfig::engine_path` |

The stored forms are `nativeU0()` in kJ/mol, `nativeCutoff()` and `nativePsi()` in nanometres. The values are the defaults in `CppCore/rgpot/ExternalPot/ExternalPot.hpp`. They are a convention of the code and no paper supplies them.

#### Example

The program stores the defaults in GROMACS units and evaluates a dimer at 1.5 Angstrom in process. The energy is the value that `engine-gromacs.org` quotes for these parameters.

``` cpp
#include <cstdio>

#include "rgpot/ExternalPot/ExternalPot.hpp"

int main() {
  rgpot::ExternalLjConfig cfg;
  cfg.u0 = 1.0;
  cfg.cutoff = 8.0;
  cfg.psi = 1.0;
  auto pot = rgpot::rgpot_gromacs_potential(cfg);
  std::printf("stored: %.11f kJ/mol, %.1f nm, %.1f nm\n", pot->nativeU0(),
              pot->nativeCutoff(), pot->nativePsi());

  const int z[2] = {1, 1};
  const double pos[6] = {0.0, 0.0, 0.0, 1.5, 0.0, 0.0};
  const double box[9] = {20.0, 0.0, 0.0, 0.0, 20.0, 0.0, 0.0, 0.0, 20.0};
  double forces[6] = {};
  rgpot::ForceInput in{2, pos, z, box};
  in.compute_stress = true;
  rgpot::ForceOut out{};
  out.F = forces;
  pot->forceImpl(in, &out);
  std::printf("energy %.10f eV, force on atom 1 %.10f eV/A\n", out.energy,
              forces[3]);
  std::printf("has_stress %d\n", out.has_stress);
  return 0;
}
```

``` example
stored: 96.48533212331 kJ/mol, 0.8 nm, 0.1 nm
energy -0.3203213355 eV, force on atom 1 -1.1580288310 eV/A
has_stress 1
```

Running GROMACS itself needs `gmx` and the PLUMED module, which are not required for this program; the zero-step and Sutton-Chen runs are in [GROMACS](engine-gromacs.md).

#### Literature

- Goswami papers: none of those read for this page uses this wrapper, so none is listed.
- J. E. Jones, Proc. R. Soc. A 106, 463-477 (1924), <doi:10.1098/rspa.1924.0082>, the 12-6 form.
- Abraham and coauthors, SoftwareX 1-2, 19-25 (2015), <doi:10.1016/j.softx.2015.06.001>, GROMACS, whose units the factors follow.
- The parameters `u0` 1, `cutoff` 8 and `psi` 1 have no paper: they are a convention of the code.

### `OpenMM` Shifted Lennard-Jones through an OpenMM engine

#### What it is and how to reach it

`OpenMM` is the same shifted Lennard-Jones potential with the parameters stored once in nanometres and kJ/mol, and an optional engine library that evaluates it as an OpenMM `CustomNonbondedForce`. Use it to compare an OpenMM context with the eV and Angstrom kernel. In C++ it is `rgpot::OpenMMPot`, made by `rgpot::rgpot_openmm_potential` from an `rgpot::ExternalLjConfig` (header `CppCore/rgpot/ExternalPot/ExternalPot.hpp`). In Python it is `rgpot.rgpot_openmm_potential(u0, cutoff, psi, engine_path)` returning `rgpot.OpenMMPot`, which also has `caps`, `evaluate`, `native_u0`, `native_cutoff` and `native_psi`. The C ABI is `rgpot_openmm_potential` in `CppCore/rgpot/ExternalPot/external_potentials.h`. It has no `pair_coeff`, `rgpot-eval` or `potserv` name. The constructor, the engine library and its test are in [OpenMM](engine-openmm.md).

#### Functional form

The conversions and the in-process path are those of `Gromacs`: `u0` times 96.48533212331 kJ/mol per eV, lengths times 0.1 nm per Angstrom, and an empty `engine_path` runs the `LJ` kernel in Angstrom and eV with `switch_width` 0. With an `engine_path` the library has to export `rgpot_engine_create`, `rgpot_engine_destroy` and `rgpot_md_native_force`. The in-tree `engines/openmm/openmm_engine.cpp` builds a `CustomNonbondedForce` with the expression `4*sqrt(eps1*eps2)*((sqrt(sig1*sig2)/r)^12-(sqrt(sig1*sig2)/r)^6)` minus the same expression at `r = rc`, per-particle `eps` equal to `u0` in kJ/mol and `sig` equal to `psi` in nanometres, a global `rc` equal to the cutoff in nanometres, the `CutoffPeriodic` method and the CPU platform. With equal parameters on every atom the geometric combination reduces to `u0` and `psi`.

#### Parameters

| Parameter     | Value | Unit     | Where it is set                 |
|---------------|-------|----------|---------------------------------|
| `u0`          | 1.0   | eV       | `ExternalLjConfig::u0`          |
| `cutoff`      | 8.0   | Angstrom | `ExternalLjConfig::cutoff`      |
| `psi`         | 1.0   | Angstrom | `ExternalLjConfig::psi`         |
| `engine_path` | empty | none     | `ExternalLjConfig::engine_path` |

The stored forms are `nativeU0()` in kJ/mol, `nativeCutoff()` and `nativePsi()` in nanometres. The values are the defaults in `CppCore/rgpot/ExternalPot/ExternalPot.hpp`. They are a convention of the code and no paper supplies them.

#### Example

The first program is a trimer in a 14 Angstrom cell, where the third atom reaches the first through the periodic boundary at 3.5 Angstrom. It evaluates the potential in process and the `LJ` kernel with the same parameters and prints both. OpenMM itself is not involved, so it runs anywhere.

``` cpp
#include <cstdio>

#include "rgpot/ExternalPot/ExternalPot.hpp"
#include "rgpot/LennardJones/LJPot.hpp"

int main() {
  rgpot::ExternalLjConfig cfg;
  cfg.u0 = 0.0104;
  cfg.cutoff = 8.5;
  cfg.psi = 3.40;
  auto omm = rgpot::rgpot_openmm_potential(cfg);
  rgpot::LJPot host({.u0 = cfg.u0, .cutoff = cfg.cutoff, .psi = cfg.psi});
  std::printf("stored: %.6f kJ/mol, %.2f nm, %.2f nm\n", omm->nativeU0(),
              omm->nativeCutoff(), omm->nativePsi());

  const int z[3] = {18, 18, 18};
  const double pos[9] = {0.0, 0.0, 0.0, 3.8, 0.0, 0.0, 10.5, 0.0, 0.0};
  const double box[9] = {14.0, 0.0, 0.0, 0.0, 14.0, 0.0, 0.0, 0.0, 14.0};
  double f_omm[9] = {};
  double f_host[9] = {};
  rgpot::ForceInput in{3, pos, z, box};
  rgpot::ForceOut out_omm{};
  rgpot::ForceOut out_host{};
  out_omm.F = f_omm;
  out_host.F = f_host;
  omm->forceImpl(in, &out_omm);
  host.forceImpl(in, &out_host);
  std::printf("OpenMMPot energy %.10f eV, LJPot energy %.10f eV\n",
              out_omm.energy, out_host.energy);
  std::printf("force on atom 0, x: %.10f and %.10f eV/A\n", f_omm[0],
              f_host[0]);
  return 0;
}
```

``` example
stored: 1.003447 kJ/mol, 0.85 nm, 0.34 nm
OpenMMPot energy -0.0161629635 eV, LJPot energy -0.0161629635 eV
force on atom 0, x: 0.0399147328 and 0.0399147328 eV/A
```

The second program passes an engine path, so the evaluation goes through OpenMM. This machine has no OpenMM, so it is only compiled. Running it needs the `openmm` Python package or libraries, a build with `-Dwith_openmm=enabled` that produces `libopenmm_engine.so`, and the library on the path given (or in `RGPOT_OPENMM_ENGINE` for the meson test).

``` cpp
#include <cstdio>
#include <exception>

#include "rgpot/ExternalPot/ExternalPot.hpp"

int main() {
  rgpot::ExternalLjConfig cfg;
  cfg.u0 = 1.0;
  cfg.cutoff = 8.0;
  cfg.psi = 1.0;
  cfg.engine_path = "libopenmm_engine.so";
  try {
    auto pot = rgpot::rgpot_openmm_potential(cfg);
    const int z[2] = {1, 1};
    const double pos[6] = {0.0, 0.0, 0.0, 1.5, 0.0, 0.0};
    const double box[9] = {20.0, 0.0, 0.0, 0.0, 20.0, 0.0, 0.0, 0.0, 20.0};
    double forces[6] = {};
    rgpot::ForceInput in{2, pos, z, box};
    rgpot::ForceOut out{};
    out.F = forces;
    pot->forceImpl(in, &out);
    std::printf("%.10f eV\n", out.energy);
  } catch (const std::exception &error) {
    std::fprintf(stderr, "%s\n", error.what());
    return 1;
  }
  return 0;
}
```

For these parameters `engine-openmm.org` quotes -0.3203213355 eV from `rgpot-lj`, the value the engine has to reproduce.

#### Literature

- Goswami papers: none of those read for this page uses this wrapper, so none is listed.
- J. E. Jones, Proc. R. Soc. A 106, 463-477 (1924), <doi:10.1098/rspa.1924.0082>, the 12-6 form.
- Eastman and coauthors, PLoS Comput. Biol. 13, e1005659 (2017), <doi:10.1371/journal.pcbi.1005659>, OpenMM, which supplies the `CustomNonbondedForce`.
- The parameters `u0` 1, `cutoff` 8 and `psi` 1 have no paper: they are a convention of the code.
