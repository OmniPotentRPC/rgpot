# C++ potentials

## C++ potentials

Every potential derives from `rgpot::Potential<Derived>`, which derives from `rgpot::PotentialBase`. Energies are eV. Lengths are Angstrom and forces are eV/Angstrom unless an entry says otherwise. This page lists the constructors, their configuration structs and the members each class adds. The members every potential inherits (`forceImpl`, `forceBatch`, `caps`, `setCache`, …) are on [C++ API](cpp_api.md). How the classes fit together is on [Architecture](architecture.md).

### CppCore/rgpot/Models/ModelPots.hpp: analytic models

#### `rgpot::AnalyticModelPot`

The common `rgpot::Potential` implementation for Eckart, Muller-Brown, modified Muller-Brown, LEPS H + H2 / H + Cl2 / F + H2, the generic quartic double well and the coupled proton well. Forces are minus the energy gradient; all models advertise and implement an exact Hessian-vector product.

Inputs  
constructed through one of its concrete model classes.

Units  
the non-LEPS constructors use eV and Angstrom. LEPS evaluates the published hartree/bohr formulas and converts at the rgpot boundary.

Outputs  
a built-in potential with energy, force and analytic HVP calls.

Errors  
model-specific invalid parameters and nondifferentiable LEPS geometries throw.

#### `rgpot::AnalyticModelPot::paramsKey`

``` cpp
[[nodiscard]] uint64_t paramsKey() const noexcept override;
```

Inputs  
none.

Units  
none.

Outputs  
a 64-bit FNV-1a hash of the constructor parameters. The LEPS surfaces that take no parameters return 0: each has its own potential type, which the result-cache key also holds. Instances that differ in one of these values get different result-cache keys.

Errors  
none.

#### `rgpot::MullerBrownConfig`

Inputs  
six four-entry arrays: `amplitude`, `a`, `b`, `c`, `x0` and `y0`. They default to the published parameters.

Units  
reduced energy and coordinate units. The rgpot boundary carries them as eV and Angstrom.

Outputs  
constructor settings for `MullerBrownPot`. It is the standard Muller-Brown surface on the first atom's x and y. The first atom's z force and all coordinates of later atoms have zero force. The product hook is the analytic Hessian-vector product.

Errors  
a non-finite parameter throws `std::invalid_argument`.

Parameter source: Müller and Brown, Theoretica Chimica Acta 53, 75-93 (1979), <doi:10.1007/BF00547608>.

#### `rgpot::AnalyticModelPot::dimensions`

``` cpp
[[nodiscard]] std::size_t dimensions() const noexcept;
```

Inputs  
none.

Units  
none.

Outputs  
the natural coordinate count, including counts not divisible by three.

Errors  
none.

#### `rgpot::AnalyticModelPot::evaluateCoordinates`

``` cpp
[[nodiscard]] ModelEvaluation
evaluateCoordinates(std::span<const double> coordinates,
                    std::span<const double> direction) const;
```

Inputs  
natural coordinates and a same-sized direction.

Units  
Angstrom for coordinates and direction; eV for energy.

Outputs  
energy, the energy gradient, and the analytic product `H direction`.

Errors  
throws `std::invalid_argument` for a wrong coordinate count or an invalid model parameter, and `std::domain_error` at a nondifferentiable LEPS geometry.

#### `rgpot::ModelEvaluation`

Inputs  
none; a struct returned by `evaluateCoordinates`.

Units  
as the model: eV for `energy`, eV/Angstrom for `gradient` and eV Angstrom<sup>-2</sup> times the direction for `product`.

Outputs  
`energy`, `gradient` (the energy gradient, one entry per natural coordinate) and `product` (the Hessian-vector product for the direction that was passed).

Errors  
none.

The concrete model classes share the force convention of `AnalyticModelPot`. The natural coordinates are the first `dimensions()` doubles of `ForceInput.pos`. `F` is the negative gradient in those entries and zero in the rest of the 3 \* `nAtoms` carrier, so the carrier must hold at least `dimensions()` doubles or the call throws `std::invalid_argument`. `caps()` reports a non-periodic potential with an analytic Hessian-vector product.

#### `rgpot::EckartPot`

``` cpp
explicit EckartPot(double v0 = 1.0, double width = 1.0);
```

Inputs  
`v0`, the barrier height in eV, and `width`, the length scale in Angstrom.

Units  
eV and Angstrom.

Outputs  
the one-dimensional barrier V(x) = v0 sech<sup>2</sup>(x / width). The potential type is `PotType::Eckart`.

Errors  
a zero `width` throws `std::invalid_argument` when the model is evaluated.

#### `rgpot::MullerBrownPot`

``` cpp
MullerBrownPot();
explicit MullerBrownPot(MullerBrownConfig config);
```

Inputs  
none for the default constructor, or a `MullerBrownConfig` for the explicit constructor.

Units  
eV and Angstrom, as the constants are written in the source.

Outputs  
the two-dimensional surface V(x, y) = sum<sub>i</sub> A<sub>i</sub> exp(a<sub>i</sub> (x - x0<sub>i</sub>)<sup>2</sup> + b<sub>i</sub> (x - x0<sub>i</sub>)(y - y0<sub>i</sub>) + c<sub>i</sub> (y - y0<sub>i</sub>)<sup>2</sup>) over four terms with A = (-200, -100, -170, 15), a = (-1, -1, -6.5, 0.7), b = (0, 0, 11, 0.6), c = (-10, -10, -6.5, 0.7), x0 = (1, 0, -0.5, -1) and y0 = (0, 0.5, 1.5, 1). The potential type is `PotType::MullerBrown`.

Errors  
a coordinate count other than 2 throws `std::invalid_argument`.

#### `rgpot::ModifiedMullerBrownPot`

``` cpp
explicit ModifiedMullerBrownPot(double amplitude = 9.0, double waveNumber = 5.0);
```

Inputs  
`amplitude`, the height of a ripple, and `waveNumber`, its spatial frequency in cycles per Angstrom.

Units  
eV and Angstrom.

Outputs  
the Muller-Brown surface plus the ripple amplitude \* sin(2 pi waveNumber x) sin(2 pi waveNumber y). The potential type is `PotType::ModifiedMullerBrown`.

Errors  
a coordinate count other than 2 throws `std::invalid_argument`.

#### `rgpot::LepsSystem`

Inputs  
none; an enum.

Units  
none.

Outputs  
`HH2`, `HCl2` and `FH2`, which select the three Morse curves of `LepsPot`.

Errors  
none.

#### `rgpot::LepsCollinearPreset`

Inputs  
none; an enum.

Units  
none.

Outputs  
`Historical`, the collinear constants in `LepsCollinearParams::preset`.

Errors  
none.

#### `rgpot::LepsCollinearParams`

Inputs  
`ab`, `bc` and `ac`, one bond each. A bond holds `d` (well depth), `alpha` (range), `re` (equilibrium distance) and `s` (Sato parameter).

Units  
eV, per Angstrom, Angstrom and a dimensionless Sato parameter. These are the units of the historical constants, not Hartree or Bohr.

Outputs  
`preset` returns the `Historical` set: every bond has `alpha` 1.942 and `re` 0.742, `ab` and `bc` have `d` 4.746, `ac` has `d` 3.445, and the Sato parameters are 0.05, 0.30 and 0.05 on `ab`, `bc` and `ac`.

Errors  
`preset` throws `std::invalid_argument` for a value that is not `Historical`. The parameter check itself is in the `LepsPot` constructor.

#### `rgpot::LepsPot`

``` cpp
explicit LepsPot(LepsSystem system);
explicit LepsPot(const LepsCollinearParams &params);
explicit LepsPot(LepsCollinearPreset preset);
```

Inputs  
`system` for a Morse preset, or `params` / `preset` for the collinear surface. `evaluateCollinear` takes `rAB` and `rBC`.

Units  
the Morse presets evaluate their published formulas in Hartree and Bohr and convert coordinates, energy, gradient and product at the rgpot boundary, so the caller uses Angstrom and eV. The collinear surface is already in eV and Angstrom and is not converted.

Outputs  
the London-Eyring-Polanyi-Sato surface of three atoms, nine coordinates ordered atom by atom, with E = sum<sub>p</sub> Q<sub>p</sub> - sqrt(sum<sub>p</sub> J<sub>p</sub><sup>2</sup> - J<sub>1</sub> J<sub>2</sub> - J<sub>2</sub> J<sub>3</sub> - J<sub>3</sub> J<sub>1</sub>) over the pairs (0, 1), (1, 2) and (0, 2). For a Morse preset each pair has a curve (De, re, exponent, Sato parameter S) and t = exp(-exponent (r - re)). The singlet is De (t<sup>2</sup> - 2 t) and the triplet is (De / 2) (1 - S) / (1 + S) (t<sup>2</sup> + 2 t). Q is half their sum and J is half their difference. The potential types are `PotType::LepsHH2`, `LepsHCl2` and `LepsFH2`. Atom 0 is the single atom of H + H2, H + Cl2 and F + H2 for `HH2`, `HCl2` and `FH2`: atom 0 is the first H, a hydrogen and a fluorine respectively, and the pair (1, 2) is the diatom. For `LepsCollinearParams`, v = alpha (r - re) and t = exp(-v). This kernel is not the Morse kernel above. Both Q and J carry the shared divisor (1 + S): Q = 0.5 D (1.5 t<sup>2</sup> - t) / (1 + S) and J = 0.25 D (t<sup>2</sup> - 6 t) / (1 + S). An isolated diatom sits at -D / (1 + S) when D is positive and at 1.5 D / (1 + S) when D is negative. The Morse kernel leaves the singlet unscaled and multiplies only the triplet by (1 - S) / (1 + S). The potential type is `PotType::LepsCollinear`. `paramsKey` is 0 for a Morse preset and a hash of the twelve collinear parameters otherwise. `evaluateCollinear` places atoms at (0, 0, 0), (r<sub>AB</sub>, 0, 0) and (r<sub>AB</sub> + r<sub>BC</sub>, 0, 0) and returns `energy`, `dEdrAB` and `dEdrBC`, with dE/dr<sub>AB</sub> = gradient<sub>x</sub> of atom 1 plus gradient<sub>x</sub> of atom 2 and dE/dr<sub>BC</sub> = gradient<sub>x</sub> of atom 2. It is defined for every `LepsPot`.

Errors  
a coordinate count other than 9 throws `std::invalid_argument`; a zero bond length or a vanishing exchange root throws `std::domain_error`. A collinear parameter that is not finite, an `alpha` or `re` that is not positive, or a Sato parameter with 1 + S \<= 0 throws `std::invalid_argument`. `evaluateCollinear` throws `std::invalid_argument` when a distance is not finite and `std::domain_error` when a distance is not positive.

#### `rgpot::DoubleWellPot`

``` cpp
DoubleWellPot(std::size_t dimensions, double v0, double x0, double omega, double coupling);
```

Inputs  
`dimensions`, the natural coordinate count; `v0`, the barrier height in eV; `x0`, the well position in Angstrom; `omega`, whose square is the transverse force constant in eV/Angstrom<sup>2</sup>; `coupling`, which bends the transverse minimum along the first coordinate.

Units  
eV and Angstrom.

Outputs  
V = v0 ((x<sub>0</sub> / x0)<sup>2</sup> - 1)<sup>2</sup> + sum<sub>i \>= 1</sub> (omega<sup>2</sup> / 2) (x<sub>i</sub> - coupling x<sub>0</sub>)<sup>2</sup>. The potential type is `PotType::DoubleWell`.

Errors  
zero `dimensions`, a zero `x0`, or a mismatched coordinate count throws `std::invalid_argument`.

#### `rgpot::CoupledProtonWellPot`

``` cpp
CoupledProtonWellPot(double v0, double x0, double spring);
```

Inputs  
`v0`, the barrier in eV; `x0`, the well position in Angstrom; `spring`, the transverse force constant in eV/Angstrom<sup>2</sup>.

Units  
eV and Angstrom.

Outputs  
the two-dimensional surface V = v0 ((x / x0)<sup>2</sup> - 1)<sup>2</sup> + (spring /

1.  (y - x<sup>2</sup> / x0)<sup>2</sup>.

The potential type is `PotType::CoupledProtonWell`.

Errors  
a zero `x0` or a coordinate count other than 2 throws `std::invalid_argument`.

#### `rgpot::CBEPot`

The optional linked frontend to the CH5 2008 (H + CH4) surface, `ch52008`, of the external `potlibc` library.

Inputs  
exactly six Cartesian atoms ordered as required by `ch52008`.

Units  
positions in Angstrom, energy in eV, force and HVP result in eV/Angstrom.

Outputs  
energy, force and potlibc's analytic Hessian-vector product.

Errors  
throws for the wrong atom count or a non-success `potlibc` status. It is built only with `with_cbe` / `RGPOT_WITH_CBE` and does not compile a local PES library: the surface is the one potlibc generates from the PotLib 2023 deposit, loaded as a private plugin image per handle. It evaluates a batch of systems in one `potlibc_evaluate` call and reports `PotCaps::batched`; the bits equal the per-system answers. potlibc permits concurrent use of distinct handles and forbids overlapping calls on one handle. Each handle serializes its own potlibc calls, and `caps().reentrancy` is `Reentrancy::PerInstance`.

#### `rgpot::CBEPot::maxJetOrder`

``` cpp
[[nodiscard]] int maxJetOrder() const noexcept override;
```

Inputs  
none.

Units  
none.

Outputs  
`POTLIBC_JET_MAX_ORDER` of `potlibc`, 3.

Errors  
none; the method is `noexcept`.

#### `rgpot::CBEPot::gradientJet`

``` cpp
DerivativeReport gradientJet(std::size_t systems, std::size_t nAtoms,
                             const double *positions, const int *atomicNrs,
                             const double *boxes, const double *directions,
                             int order, double *jet) const override;
```

Inputs  
`systems` systems of six atoms, `directions` of 18 entries per system and an `order` in 1 to 3.

Units  
positions and directions in Angstrom; every block of `jet` is eV/Angstrom.

Outputs  
`jet` receives `order * systems * 18` values laid out `[order][system][18]`, the exact derivatives with respect to the line parameter of the gradient at `positions + t * directions` (block 0 is the Hessian-vector product), from one `potlibc_gradient_jet` call for the whole batch; the returned `DerivativeReport` holds the summed operation count of `potlibc` and its largest magnitude in eV/Angstrom.

Errors  
throws `std::invalid_argument` for the wrong atom count or an order outside 1 to 3, and `std::runtime_error` for a non-success `potlibc` status.

A force call takes a `rgpot::ForceInput`: `nAtoms`, `pos` (3 \* nAtoms doubles, x y z per atom, Angstrom), `atmnrs` (one atomic number per atom) and `box` (nine doubles, one cell vector per row, Angstrom). It writes a `rgpot::ForceOut`: `F` (3 \* nAtoms doubles, same layout as `pos`, eV/Angstrom), `energy` (eV), `variance`, and optional `stress` with `has_stress`.

### Opt-in stress

Set `ForceInput::compute_stress` to true to request the row-major 3 by 3 Cauchy stress. The default is false. The C struct `rgpot_force_input_t` keeps its minor-6 layout and carries no request. A C caller requests the stress with `rgpot_potential_calculate_stress` or `rgpot_rpc_calculate_stress`, which write it to an `rgpot_stress_out_t`. The C++ wrapper does the same for an `InputSpec` after `with_stress()`. In Rust, `rpc::RpcClient::calculate_stress` asks a server for it. The Python `evaluate(..., compute_stress=True)` keyword makes the same request. On the RPC wire, `ForceInput.wantStress` requests the same tensor in `PotentialResult.stress`. The ASE calculator requests it for a `stress` or `stresses` property when the kernel advertises analytic stress.

The convention is

``` example
sigma = (1 / abs(det(box))) dE / d epsilon
```

for the homogeneous right strain that maps both Cartesian positions and the cell rows as `r -> r (I + epsilon)`. Energy is in eV, lengths and cell volume are in Angstrom and Angstrom<sup>3</sup>, and stress is in eV/Angstrom<sup>3</sup>. Positive diagonal stress is tension; static pressure is `-trace(sigma)/3`. The reported tensor contains no kinetic contribution.

When requested and computed, `ForceOut::has_stress` is 1 and all nine tensor entries are filled. Otherwise it is 0 and the tensor is zero. In particular, a missing or singular cell and an enabled term that cannot provide stress leave `has_stress` at 0. Turning the request on does not change the energy or forces.

Native support is available for periodic Lennard-Jones, free-boundary Lennard-Jones, Morse, ZBL, EAM, tabulated EAM/Finnis–Sinclair, MEAM, EMT, Sutton–Chen, Stillinger–Weber, Lenosky silicon, Tersoff Si/C, D2, CPMD's D2, D3, periodic D4, QDO and NLH dispersion, and DSF, Ewald and SPME electrostatics. A sum reports stress only when every summand does. TBLite reports it for GFN1 only, from the strain derivative of its energy. XTB does not: a request throws, because its molecule is not periodic and the library returns no virial. CPMD and i-PI report it only when their backend returned a complete virial. MBD, other external, plugin, water and analytic-coordinate potentials currently leave `has_stress` at 0. Coulomb and dispersion terms with a geometry-dependent charge or ratio response also leave it at 0 until that response supplies its chain-rule strain derivative.

The program below evaluates a Lennard-Jones dimer with the default parameters. It links against `librgpot`.

``` cpp
#include <cstdio>

#include "rgpot/LennardJones/LJPot.hpp"

int main() {
  rgpot::LJPot pot({.u0 = 1.0, .cutoff = 15.0, .psi = 1.0});
  const double pos[6] = {0.0, 0.0, 0.0, 1.5, 0.0, 0.0};
  const int z[2] = {18, 18};
  const double box[9] = {40.0, 0.0, 0.0, 0.0, 40.0, 0.0, 0.0, 0.0, 40.0};
  double forces[6] = {};
  rgpot::ForceInput in{2, pos, z, box};
  in.compute_stress = true;
  rgpot::ForceOut out{};
  out.F = forces;
  pot.forceImpl(in, &out);
  std::printf("energy %.6f eV\n", out.energy);
  std::printf("force on atom 1, x: %.6f eV/Angstrom\n", forces[3]);
  return 0;
}
```

### Two atoms on one point

A pair at zero separation has no direction, so no force is defined for it. Every potential made of pairs or of a neighbour list refuses such a geometry with `std::domain_error`, and so do the machine-learned potentials and the frontends of the electronic-structure codes. Python reports it as `rgpot.NumericalError`. The message ends with both atoms, counted from zero:

``` example
MorsePot force is undefined for coincident atoms (0 and 1)
```

In a periodic cell an atom on a lattice image of another counts as well. Rounding keeps those two from a separation of zero, so two atoms closer than 1e-10 Angstrom count as coincident. A separation below 1e-20 Angstrom that is not zero is no rounding error, and it is evaluated. An image of the atom itself is a full lattice vector away and is an ordinary pair.

The frontends of the electronic-structure codes compare the positions alone and leave the images to the code. The analytic models, `rgpot::GPRPot` and the engine adapters add no check of their own. The kernels of the Gupta, cluster Lennard-Jones and Cambridge Morse C functions have no error channel for a pair and keep the outputs that their pages give.

### Configuration structs

Each struct is a plain aggregate with inline defaults. Construct it with designated initializers and pass it to the constructor of its class.

#### `rgpot::LJConfig`

Inputs  
`u0` (well depth, default 1.0), `cutoff` (truncation distance, default 15.0), `psi` (zero-crossing distance, default 1.0), `switch_width` (quintic switch width, default 0.0) and `tail_correction` (default `false`, `LennardJonesParams.tailCorrection` on the wire).

Units  
`u0` in eV; `cutoff`, `psi` and `switch_width` in Angstrom.

Outputs  
the parameters of `rgpot::LJPot`.

Errors  
the constructor throws `std::invalid_argument` when `switch_width` is non-zero and not in (0, cutoff\], or when `tail_correction` is enabled and a non-zero `switch_width` is not below `cutoff`. No other field is checked.

#### `rgpot::LJClusterConfig`

Inputs  
`u0` 1.0, `cutoff` 15.0, `psi` 1.0, `switch_width` 0.0, with the same defaults as `rgpot::LJConfig`.

Units  
`u0` in eV; `cutoff`, `psi` and `switch_width` in Angstrom.

Outputs  
the parameters of `rgpot::LJClusterPot`.

Errors  
the constructor throws `std::invalid_argument` when `switch_width` is non-zero and not in (0, cutoff\]. A `cutoff` of 0 or less is accepted, and the pair kernel then keeps every pair, but the energy shift is computed from the configured value, so a `cutoff` of 0 gives an infinite energy. Give a positive `cutoff`.

#### `rgpot::MieConfig`

Inputs  
`cutoff` (truncation distance, default 10.0), `epsilon` (uniform well depth, default 0.0), `sigma` (uniform finite diameter, default 1.0), `n` (uniform repulsive exponent, default 12.0), `m` (uniform attractive exponent, default 6.0), `shift` (subtract the pair energy at `cutoff`, default false), `pairs` (species rows; empty selects the uniform fields). Each row of `pairs` carries `z1`, `z2`, `epsilon`, `sigma`, `n` and `m`.

Units  
`epsilon` in eV. `cutoff` and `sigma` are in Angstrom. `n` and `m` are dimensionless. `z1` and `z2` are atomic numbers.

Outputs  
the parameters of `rgpot::MiePot`.

Errors  
the constructor throws `std::invalid_argument` when `cutoff` is not positive or not finite, when `epsilon`, `sigma`, `n` or `m` is not finite, when `sigma` is not positive, when `m` is not positive, when `n` does not exceed `m`, and when the pair prefactor is not finite. A positive infinite cutoff is rejected because it is not finite. A non-finite energy at the cutoff throws only when `shift` is on. An atomic number that is not positive throws, and so does one unordered species pair listed twice. Uniform coefficients are checked even when a species table is set.

#### `rgpot::MorseConfig`

Inputs  
`De` (well depth, default 0.7102), `a` (range, default 1.6047), `re` (equilibrium distance, default 2.8970), `cutoff` (default 9.5), `switch_width` (default 0.0). The defaults are the platinum set of the header.

Units  
`De` in eV, `a` in 1/Angstrom, `re`, `cutoff` and `switch_width` in Angstrom.

Outputs  
the parameters of `rgpot::MorsePot`.

Errors  
the constructor throws `std::invalid_argument` when `switch_width` is non-zero and not in (0, cutoff\]. No other field is checked.

#### `rgpot::BuckinghamConfig`

Inputs  
`cutoff` (truncation distance), `A` (exponential prefactor), `rho` (exponential range), `C` (attraction prefactor), `shift` (subtract the pair energy at `cutoff` when true) and `pairs` (species coefficients). An empty `pairs` list applies `A`, `rho` and `C` to every pair and does not read atomic numbers. A non-empty list replaces those three fields. Each entry names atomic numbers `z1` and `z2`, in either order, and its own `A`, `rho` and `C`. The header defaults are a uniform zero pair. A default instance prints `cutoff` 10.0 Angstrom, `A` 0.0, `rho` 1.0 Angstrom, `C` 0.0 and `shift` 0.

Units  
`A` in eV, `rho` and `cutoff` in Angstrom, `C` in eV Angstrom<sup>6</sup>.

Outputs  
the parameters of `rgpot::BuckinghamPot`.

Errors  
the constructor throws `std::invalid_argument` when `cutoff` is not positive and finite, when a used `rho` is not positive, when a used `A`, `rho` or `C` is not finite, when an atomic number in `pairs` is not positive, and when one unordered species pair is listed twice.

#### `rgpot::BornConfig`

Inputs  
`cutoff` (default 10.0), `A` (default 6.08), `rho` (default 0.317), `sigma` (default 2.340), `C` (default 24.18), `D` (default 11.51), `shift` (default false) and `pairs` (default empty). An empty `pairs` list applies the five uniform coefficients to every pair. A non-empty list replaces them. Each entry names one unordered species pair by atomic number.

Units  
`A` in eV, `rho` and `sigma` and `cutoff` in Angstrom, `C` in eV Angstrom<sup>6</sup>, `D` in eV Angstrom<sup>8</sup>.

Outputs  
the parameters of `rgpot::BornPot`.

Errors  
the constructor throws `std::invalid_argument` when `cutoff` is not positive, when a used `rho` is not positive or has no finite reciprocal, when a coefficient is not finite, when the energy or the force at the cutoff is not finite, when an atomic number is not positive, and when one unordered species pair is listed twice.

#### `rgpot::ZBLConfig`

Inputs  
`cut_inner` (where the switch starts, default 2.0), `cut_global` (truncation distance, default 2.5).

Units  
Angstrom.

Outputs  
the parameters of `rgpot::ZBLPot`.

Errors  
the constructor throws `std::invalid_argument` unless 0 \< `cut_inner` \< `cut_global`.

#### `rgpot::SuttonChenConfig`

Inputs  
`epsilon` (default 1.0), `c` (default 34.408), `a` (default 1.0), `n` (repulsive exponent, default 10), `m` (density exponent, default 8), `cutoff` (default 40.0; 0 or less keeps every pair), `periodic` (minimum image, default false), `stress` (legacy compatibility request, default false; new callers use `ForceInput::compute_stress`). The defaults are the reduced platinum and gold 10-8 potential.

Units  
`epsilon` sets the energy unit and `a` the length unit; `cutoff` is in the coordinate unit; `c`, `n` and `m` are dimensionless.

Outputs  
the parameters of `rgpot::SuttonChenPot`.

Errors  
the constructor throws `std::invalid_argument` when `n` or `m` is below 1, when `a` is not positive, when `epsilon`, `c` or `cutoff` is not finite, and when `periodic` is set with a `cutoff` that is not positive.

#### `rgpot::QSCConfig`

Inputs  
`cutoff` (truncation distance, default 8.0; 0 or less keeps every pair), `verlet_skin` (Verlet neighbour-list skin, default 0.5), `periodic` (sum periodic images inside the cutoff, default true), `stress` (write the Cauchy stress, default false).

Units  
`cutoff` and `verlet_skin` in Angstrom; `periodic` and `stress` are boolean flags.

Outputs  
the parameters of `rgpot::QSCPot`.

Errors  
the constructor throws `std::invalid_argument` when `cutoff` or `verlet_skin` is not finite, when `verlet_skin` is negative, and when `periodic` is set with a `cutoff` that is not positive.

#### `rgpot::EAMCellConfig`

Inputs  
none; the struct has no fields.

Units  
none.

Outputs  
the argument of `rgpot::EAMPot`, whose element table is built into the kernel.

Errors  
none.

#### `rgpot::EAMTableConfig`

Inputs  
`path` (the table file, no default), `format` (`EAMTableFormat::Funcfl`, `Setfl` or `FinnisSinclair`, default `Setfl`), `periodic` (sum over periodic images, default true), `stress` (legacy compatibility request, default false; new callers use `ForceInput::compute_stress`), `skin` (Verlet skin of the potential's own pair list, default 1.0).

Units  
none; the table carries its own units, eV and Angstrom for the LAMMPS metal files. `skin` is in the length unit of the table.

Outputs  
the parameters of `rgpot::EAMTablePot`.

Errors  
the constructor throws `std::invalid_argument` when `path` cannot be opened, when the file does not parse as `format`, and when `skin` is negative or not finite.

#### `rgpot::MEAMConfig`

Inputs  
`library` (the LAMMPS meam library file, no default), `parameters` (the parameter file, empty for none), `elements` (the library entries to use, in the order the parameter file indexes them; an empty list loads every entry in file order and validates each one, including a later row that repeats a name), `atomic_numbers` (one per entry; empty reads each from the leading symbol of the entry name, and from the ielement column when the name has none; a zero entry uses that column), `periodic` (count every image within reach, default true), `stress` (legacy compatibility request, default false; new callers use `ForceInput::compute_stress`).

Units  
eV and Angstrom, as the files.

Outputs  
the parameters of `rgpot::MEAMPot`. See [Modified embedded-atom method](meam.md).

Errors  
the constructor throws `std::invalid_argument` for a file that cannot be opened or does not parse. It throws the same for a library that lacks a requested element, for `atomic_numbers` without one entry per element, and for a parameter set the model cannot build (`ibar` 2, or `nn2` on a C11 pair). `forceImpl` throws it for an atom whose number no element has and for a singular cell. The singular cell is rejected before the energy, the stress or the forces are written.

#### `rgpot::EMTConfig`

Inputs  
`rasmussen` (default false): true selects the Rasmussen parameter provider of Asap, false the Asap default provider.

Units  
none.

Outputs  
the parameters of `rgpot::EMTPot`.

Errors  
none.

#### `rgpot::WaterConfig`

Inputs  
`cutoff` (default 8.5), `switching_width` (default 1.0). The defaults are the values the eOn wrappers pass.

Units  
Angstrom.

Outputs  
the parameters of `rgpot::TIP4PPot`, `rgpot::SPCEPot` and `rgpot::TIP4PPtPot`. A width of zero cuts the interaction off without a switch.

Errors  
the constructors of the three classes throw `std::invalid_argument` unless the cutoff is finite and above zero and the width is between zero and the cutoff.

#### `rgpot::D3Config`

Inputs  
`damping` (`D3Damping::BJ`, the rational damping, or `D3Damping::Zero`; default `BJ`), `functional` (the s-dftd3 method key, default `"pbe"`), `atm` (the Axilrod-Teller-Muto three-body term, default true).

Units  
none.

Outputs  
the parameters of `rgpot::D3Pot`.

Errors  
the constructor throws `std::invalid_argument` for an empty `functional`, and `std::runtime_error` when s-dftd3 cannot load damping parameters for it.

#### `rgpot::D2Config`

Inputs  
`s6` (global scaling, default 1.2), `d` (steepness of the damping, default 20.0), `sr` (scale on the tabulated R0, default 1.1), `cutoff` (pair cutoff over all periodic images, default 150.0). The defaults are BLYP; `rgpot::d2_config_for` gives the set of another functional.

Units  
`cutoff` in Angstrom; the others are dimensionless.

Outputs  
the parameters of `rgpot::D2Pot`.

Errors  
the constructor throws `std::invalid_argument` unless `cutoff` is positive and finite, `sr` is positive and finite and `s6` and `d` are finite.

#### `rgpot::D2CpmdConfig`

Inputs  
`s6` (CPMD's `S6GRIMME`, default 1.2), `alpha` (the damping exponent, default 20.0), `vdweps` (default 0.01; a pair with $`\lvert\alpha(r/R_r-1)\rvert\ge\frac{1}{\mathrm{vdweps}}`$ is dropped). The defaults are CPMD's for BLYP; `rgpot::d2_cpmd_config_for` gives the `s6` of another functional. `symmetry` is the `SYMMETRY` code of the CPMD run, which picks the branch of `pbc3`: 1 and 8 fold per axis, 2 is face centred cubic, 4 and 14 with alpha and beta at 90 degrees take the shear branch, 12 the monoclinic branch, and 3, 5, 6 and 7 the nearest integer image. The default, `kCpmdInferSymmetry` (-1), reads the branch from the box, which has the shape of 14 for a cell of 12 and cannot name it.

Units  
none.

Outputs  
the parameters of `rgpot::D2CpmdPot`.

Errors  
the constructor throws `std::invalid_argument` unless `s6` and `alpha` are finite, `vdweps` is positive and finite and `symmetry` is -1, 1 to 8, 12 or 14 (9, 10, 11 and 13 are codes `latgen` does not build). A call throws `std::invalid_argument` when the box of a periodic system does not have the shape of the code (a cube for 1, orthogonal vectors for 8, `latgen`'s face centred vectors for 2, the hexagonal vectors for 4, a1 along x and a2 in the xy plane for 12).

#### `rgpot::D4Config`

Inputs  
`functional` (the dftd4 method key, default `"pbe"`, `"blyp"` for BLYP), `charge` (total charge, default 0.0), `atm` (the many-body term, default true), `periodic` (pass the box as a lattice periodic along all three vectors, default false).

Units  
`charge` in elementary charges.

Outputs  
the parameters of `rgpot::D4Pot`.

Errors  
the constructor throws `std::invalid_argument` for an empty `functional`, and `std::runtime_error` when dftd4 cannot load damping parameters for it. `charge` is not checked.

#### `rgpot::lr::CoulombConfig`

Inputs  
`method` (`CoulombMethod::Ewald`, `SPME` or `DSF`, default `Ewald`), `cutoff` (real-space or DSF cutoff, default 9.0), `alpha` (splitting parameter, default 0.30), `kmax` (Ewald reciprocal shell, default 8), `grid` (SPME mesh, default 32 32 32), `spline_order` (SPME B-spline order, default 6), `short_cutoff` (short list, default 4.0), `skin` (default 1.0), `periodic` (default true), `stress` (default true).

Units  
`cutoff`, `short_cutoff` and `skin` in Angstrom; `alpha` in 1/Angstrom; the others are counts or flags.

Outputs  
the parameters of `rgpot::lr::CoulombPot`. `stress` true selects the double-precision SPME mesh and the real-space pair strain, and a direct `evaluate_electrostatics` call then computes the strain. With `stress` false the mesh runs in single precision and that pair strain is skipped. `CoulombPot` writes the Cauchy stress only when `ForceInput::compute_stress` is set, and that request does not select the mesh.

Errors  
the constructor checks no field. The force call throws `std::invalid_argument` when `cutoff` or `alpha` is not positive, when `kmax` is below 1 with `Ewald`, and when `spline_order` is outside 3 to 16 with `SPME`. SPME raises a `grid` entry below 4 to 4. A cell with slanted vectors is summed in shorter vectors of the same lattice, and the `grid` counts go to them in the order of their lengths.

#### `rgpot::lr::DispersionConfig`

Inputs  
`kind` (`DispersionKind::D3BJ`, `D4`, `MBD` or `QDO`, default `QDO`), `functional` (D3 and D4 method key, default `"pbe"`), `atm` (three-body term, default true), `charge` (D4 total charge, default 0.0), `mbd_beta` (default 0.83), `mbd_a` (default 6.0), `mbd_k` (Monkhorst-Pack mesh for periodic MBD, default 4 4 4), `mbd_gamma` (one k-point at Gamma instead of the shifted mesh, default false), `qdo_scale` (default 1.0), `qdo_legacy` (legacy QDO tables, default false), `qdo_damped` (default true), `cutoff` (pair list cutoff, default 15.0), `lib_disp2`, `lib_disp3` and `lib_cn` (library real-space cutoffs, default 0.0, which keeps the library default), `switch_width` (default 0.0, a hard cutoff), `short_cutoff` (default 4.0), `skin` (default 1.0), `periodic` (default false).

Units  
`cutoff`, `switch_width`, `short_cutoff` and `skin` in Angstrom; `lib_disp2`, `lib_disp3` and `lib_cn` in bohr; `charge` in elementary charges; the others are dimensionless, counts or flags.

Outputs  
the parameters of `rgpot::lr::DispersionPot`.

Errors  
the constructor checks no field. Invalid values surface as the errors of the force call listed under `rgpot::lr::DispersionPot`.

#### `rgpot::lr::NlhConfig`

Inputs  
`cutoff` (default 2.0), `skin` (default 0.5), `switch_off` (distance by which the repulsion is switched off, default 1.5).

Units  
Angstrom.

Outputs  
the parameters of `rgpot::lr::NlhPot`.

Errors  
the constructor throws `std::invalid_argument` unless `cutoff` \> `switch_off` \> 0. `skin` is not checked.

### Shared members

These members have the same declaration and behaviour on every class listed. A sentence after the fields names a class whose behaviour differs in detail.

#### `.paramsKey`

``` cpp
[[nodiscard]] uint64_t paramsKey() const noexcept override;
```

Applies to  
rgpot::BornPot, rgpot::BuckinghamPot, rgpot::D2CpmdPot, rgpot::D2Pot, rgpot::EAMPot, rgpot::EAMTablePot, rgpot::EMTPot, rgpot::ExprPot, rgpot::LJClusterPot, rgpot::LJPot, rgpot::MEAMPot, rgpot::MiePot, rgpot::MorsePot, rgpot::QSCPot, rgpot::SPCEPot, rgpot::StillingerWeberPot, rgpot::StillingerWeberSi, rgpot::SuttonChenPot, rgpot::TIP4PPot, rgpot::TIP4PPtPot, rgpot::TersoffSiC, rgpot::ZBLPot, rgpot::fortranpots::CuH2Pot, rgpot::fortranpots::EAMAlPot, rgpot::fortranpots::EDIPPot, rgpot::fortranpots::FeHePot, rgpot::fortranpots::LenoskyPot, rgpot::fortranpots::SWPot, rgpot::fortranpots::TersoffPot, rgpot::fortranpots::WaterHPot, rgpot::lr::CoulombPot, rgpot::lr::DispersionPot, rgpot::lr::NlhPot

Inputs  
none.

Units  
none.

Outputs  
a 64-bit FNV-1a hash of the parameters and a kernel version, computed in the constructor. The result cache mixes it into its key.

Errors  
none.

The classes of `rgpot::fortranpots` have no parameters and return their kernel version. `rgpot::ExprPot` hashes the expression, each term name and each child's `paramsKey`. `rgpot::lr::CoulombPot` does not hash `stress` or `short_cutoff`. `rgpot::BornPot` hashes the cutoff, the shift flag, and either the five uniform coefficients or each unordered species pair. `rgpot::lr::DispersionPot` does not hash `functional`, `periodic`, `switch_width`, `lib_disp2`, `lib_disp3`, `lib_cn`, `mbd_gamma`, `qdo_damped`, `short_cutoff` or `skin`.

#### `.setNeighbourMode`

``` cpp
void setNeighbourMode(nlist::Mode mode) noexcept;
```

Applies to  
rgpot::EAMPot, rgpot::EAMTablePot, rgpot::LJClusterPot, rgpot::LJPot, rgpot::MorsePot, rgpot::QSCPot, rgpot::StillingerWeberPot, rgpot::StillingerWeberSi, rgpot::SuttonChenPot, rgpot::TersoffSiC, rgpot::ZBLPot

Inputs  
`mode`: `nlist::Mode::Stored` keeps a Verlet list of candidate pairs, `nlist::Mode::Stream` walks the cells and stores no pairs, `nlist::Mode::Auto` (the default) stores when the index fits in the memory the OS reports.

Units  
none.

Outputs  
sets the mode used by later force calls.

Errors  
none.

In `Auto`, `rgpot::MorsePot` stores from 20000 atoms up. `rgpot::ZBLPot`, `rgpot::BuckinghamPot`, `rgpot::BornPot` and `rgpot::MiePot` request a stored list below two million atoms and fall back to streaming when the pair-index bound or memory does not fit. On a cell narrower than twice the cutoff, `rgpot::LJPot`, `rgpot::MorsePot`, `rgpot::BuckinghamPot`, `rgpot::BornPot` and `rgpot::MiePot` stream in `Auto` from 4096 atoms up, because the image sum does not read the stored pairs.

#### `.forcePerAtom`

``` cpp
void forcePerAtom(const ForceInput &in, ForceOut *out, const PerAtomOut &atoms) const;
```

Applies to  
rgpot::BornPot, rgpot::BuckinghamPot, rgpot::EAMTablePot, rgpot::EMTPot, rgpot::LJClusterPot, rgpot::LJPot, rgpot::MiePot, rgpot::MorsePot, rgpot::QSCPot, rgpot::StillingerWeberPot, rgpot::SuttonChenPot, rgpot::ZBLPot

Inputs  
`in` and `out` as for `forceImpl`; `atoms.energy` (nAtoms doubles or null) and `atoms.virial` (6 \* nAtoms doubles or null).

Units  
per-atom energy and per-atom virial in eV.

Outputs  
fills `out` as `forceImpl` does, then writes the per-atom arrays. `rgpot::BornPot`, `rgpot::BuckinghamPot`, `rgpot::LJClusterPot`, `rgpot::LJPot`, `rgpot::MiePot`, `rgpot::MorsePot` and `rgpot::ZBLPot` give half of each pair term to each atom. `rgpot::SuttonChenPot` and `rgpot::EAMTablePot` do the same for each pair term, and an embedding term goes to its own atom. `rgpot::EMTPot` writes each atom's own `Ec + Eas - E0`. Its virial is that atom's share of the strain derivative, negated, in the Voigt order of `stress.hpp`. `EMTPot` copies the site energy from `EMT::GetPotentialEnergies`, which forms `Ec + Eas - E0` while `subtractE0` is true. It recovers the virial share by multiplying each component from `EMT::GetStresses` by 4.1887902048 times the cube of that element's `seq` and then negating the component. Per-atom energies sum to `out->energy`. The virial order per atom is xx, yy, zz, yz, xz, xy. A null array is skipped.

Errors  
the exceptions of the class's `forceImpl`.

`rgpot::LJClusterPot` always walks the cells here, so its energy can differ from `forceImpl` in the last bits. `rgpot::StillingerWeberPot` splits a pair term in half and an angle term in thirds.

#### `.locality`

``` cpp
[[nodiscard]] Locality locality() const noexcept;
```

Applies to  
rgpot::BornPot, rgpot::BuckinghamPot, rgpot::EAMTablePot, rgpot::LJPot, rgpot::MiePot, rgpot::MorsePot, rgpot::QSCPot, rgpot::StillingerWeberPot, rgpot::StillingerWeberSi, rgpot::SuttonChenPot, rgpot::TersoffSiC, rgpot::ZBLPot

Inputs  
none.

Units  
`cutoff` in the length unit of the potential: Angstrom for `rgpot::BornPot`, `rgpot::BuckinghamPot`, `rgpot::LJPot`, `rgpot::MiePot`, `rgpot::MorsePot`, `rgpot::StillingerWeberPot`, `rgpot::StillingerWeberSi` and `rgpot::TersoffSiC`, the unit of `a` for `rgpot::SuttonChenPot` and the unit of the table for `rgpot::EAMTablePot`.

Outputs  
a `rgpot::Locality` from `CppCore/rgpot/Locality.hpp`. `cutoff` is the range of each site energy, `pairwise` is true when every energy term is a function of one pair distance, and `densities` is the number of values per atom that `densityStage` sums and `forceStage` reads. `full` asks for the full neighbour list, and `reach` is how many cutoffs of copies the host holds. `ghostReach()` is `reach` times `cutoff`, or 0 when there is no finite range. `forceRange()` is `cutoff` for a pairwise potential and twice `cutoff` otherwise; the atoms within it of an atom set the force on that atom. A host that evaluates its own atoms with every atom within `forceRange()` of them, free of periodic images, gets the forces, site energies and per-atom virials those atoms have in the whole system. With `densityStage` and `forceStage` the copies reach `ghostReach()`. A pair potential and a density potential set `reach` to 1 and leave `full` unset: the exchange of `densities` values per atom carries the second shell, so the copies stop at one cutoff. A three-body kernel sets `full` and `reach` 2, so the copies reach twice the cutoff and each neighbour's list can be filled. A `cutoff` of 0 declares no finite range.

Errors  
none.

`rgpot::BornPot` returns its cutoff with `pairwise` set. `rgpot::BuckinghamPot` returns its cutoff with `pairwise` set. `rgpot::LJPot`, `rgpot::MorsePot` and `rgpot::ZBLPot` return their cutoff with `pairwise` set, and 0 when the cutoff is 0 or less. `rgpot::LJPot` also returns 0 when `tail_correction` is enabled. `rgpot::MiePot` returns its cutoff with `pairwise` set. `rgpot::SuttonChenPot`, `rgpot::QSCPot` and `rgpot::EAMTablePot` return their cutoff as a many-body range with `densities` 1. `rgpot::SuttonChenPot` returns 0 when its cutoff is 0 or less, since it then keeps every pair. `rgpot::StillingerWeberSi` returns `kCut * kSigma` with `full` set and `reach` 2. `rgpot::StillingerWeberPot` returns the largest pair cutoff. With the angle term it sets `full` and `reach` 2. Without that term it sets `pairwise`. `rgpot::TersoffSiC` returns the silicon outer cutoff, 3 Angstrom, with `full` set and `reach` 2. `rgpot::StillingerWeberSi` and `rgpot::TersoffSiC` have `densities` 0, and `ghostReach()` is twice the cutoff. `rgpot::StillingerWeberPot` has `densities` 0 in both modes. With the angle term, `reach` is 2 and `ghostReach()` is twice the cutoff. With `three_body` false, `pairwise` is set, `reach` stays 1 and `ghostReach()` equals the cutoff.

#### `.densityStage`

``` cpp
void densityStage(const HalfList &list, double *densities) const;
```

Applies to  
rgpot::EAMTablePot, rgpot::QSCPot, rgpot::SuttonChenPot

Inputs  
`list`, a `rgpot::HalfList` from `CppCore/rgpot/Staged.hpp`. It holds the positions and atomic numbers of the host's `nOwned` atoms followed by their copies, `nAtoms` in all, and a half neighbour list over the owned atoms in the layout of a LAMMPS `NeighList`. `densities` holds `locality().densities` values per atom for all `nAtoms` atoms, zeroed by the caller.

Units  
positions in the length unit of the potential. The densities are those of the table for `rgpot::EAMTablePot`, sums of $`(a_{ab}/r)^{m_{ab}}`$ for `rgpot::QSCPot` and sums of $`(a/r)^m`$ for `rgpot::SuttonChenPot`.

Outputs  
adds the density of each listed pair to its row atom, and to the other atom when that one is owned or `list.newton` is set. Pairs beyond the cutoff are skipped, so a list built with a skin works. The host completes the sums before `forceStage`: with `newton` it adds the values of each copy into its owner, and it copies the values of each owner to its copies.

Errors  
`rgpot::EAMTablePot` throws `std::invalid_argument` when a pair within the cutoff has an atomic number in no element line. `rgpot::QSCPot` throws `std::invalid_argument` when `list.atmnrs` is null and `list.nAtoms > 0`, or when a pair within the cutoff has an atomic number not in the element table. `rgpot::SuttonChenPot` throws nothing.

`rgpot::LJPot`, `rgpot::MorsePot` and `rgpot::ZBLPot` have no densities; their `densityStage` is listed with each class.

#### `.forceStage`

``` cpp
void forceStage(const HalfList &list, const double *densities, double *forces,
                StageTally *tally) const;
```

Applies to  
rgpot::EAMTablePot, rgpot::LJPot, rgpot::MorsePot, rgpot::QSCPot, rgpot::SuttonChenPot, rgpot::ZBLPot

Inputs  
`list` as for `.densityStage`, and `densities` after the host completed them; the pair potentials do not read `densities`. `forces` holds 3 \* nAtoms doubles, and `tally` is a `rgpot::StageTally` or null.

Units  
the units of `forceImpl`.

Outputs  
adds the force of each listed pair to its row atom, and the opposite force to the other atom when that one is owned or `list.newton` is set. The many-body potentials take the embedding derivative of both atoms of a pair from their densities, so a copy needs the densities of its owner. With a tally it adds the host's share of the energy and of the virial W = -V sigma, in the order xx, yy, zz, yz, xz, xy. That share is all of a pair that only this host lists, half of a pair that both hosts list, and the embedding energy of each owned atom. `tally->atoms` takes the per-atom split of `.forcePerAtom`; the entries of a copy are written only with `newton`, for the host to add to its owner.

Errors  
`rgpot::EAMTablePot` throws `std::invalid_argument` when a pair within the cutoff, or with a tally an owned atom, has an atomic number in no element line. Every class with a staged evaluation throws `std::domain_error` for two listed atoms on one point, the many-body potentials from `densityStage`. `rgpot::QSCPot` throws `std::invalid_argument` when `list.atmnrs` is null and `list.nAtoms > 0`, or when a pair within the cutoff or with a tally an owned atom has an atomic number not in the element table. `rgpot::LJPot` throws `std::invalid_argument` when `tail_correction` is enabled. The other classes throw nothing.

#### `.listReused`

``` cpp
[[nodiscard]] bool listReused() const noexcept;
```

Applies to  
rgpot::EAMPot, rgpot::EAMTablePot, rgpot::LJClusterPot, rgpot::LJPot, rgpot::MorsePot, rgpot::QSCPot, rgpot::SuttonChenPot, rgpot::TersoffSiC, rgpot::ZBLPot

Inputs  
none.

Units  
none.

Outputs  
true when the last force call kept the Verlet list, because no atom had moved by more than half the skin. A cell that `rgpot::EAMPot`, `rgpot::SuttonChenPot` or `rgpot::TersoffSiC` sums over its images has no list, and the result is false.

Errors  
none.

#### `.retainedPairs`

``` cpp
[[nodiscard]] std::size_t retainedPairs() const noexcept;
```

Applies to  
rgpot::LJClusterPot, rgpot::LJPot, rgpot::MorsePot, rgpot::ZBLPot

Inputs  
none.

Units  
none.

Outputs  
the number of pair indices the last force call kept. It is 0 after a streaming call.

Errors  
none.

`rgpot::LJClusterPot` also reports 0 after a call that took the direct all-pairs kernel.

#### `.neighbourSkin`

``` cpp
[[nodiscard]] static double neighbourSkin(double cutoff) noexcept;
```

Applies to  
rgpot::MorsePot, rgpot::ZBLPot

Inputs  
`cutoff`.

Units  
`cutoff` and the result in Angstrom.

Outputs  
the skin added to the cutoff for a stored list, `cutoff / 5`. A streaming call uses no skin.

Errors  
none.

#### `.setHeldSkin`

``` cpp
void setHeldSkin(double skin);
```

Applies to  
rgpot::TersoffSiC, rgpot::fortranpots::TersoffPot

Inputs  
`skin`, the extra search distance of a Verlet list kept across force calls.

Units  
Angstrom.

Outputs  
a positive skin keeps one list until an atom has moved by more than skin/2, or the cell or the atom count changes. 0, the default, rebuilds the pairs on every call. Each call drops the list held before, and so does a force call on a cell that is summed over its images.

Errors  
throws `std::invalid_argument` when `skin` is negative or not finite.

`rgpot::fortranpots::TersoffPot` passes the skin to its `rgpot::TersoffSiC`, so it applies only to calls that reach the 1989 kernel.

#### `.setNeighbours`

``` cpp
void setNeighbours(std::shared_ptr<DualList> lists);
```

Applies to  
rgpot::lr::CoulombPot, rgpot::lr::DispersionPot, rgpot::lr::NlhPot

Inputs  
`lists`, a pair list with a short and a long cutoff.

Units  
none.

Outputs  
replaces the list the instance built in its constructor. Later force calls update and read `lists`, so several summands can share one list. The cutoffs of `lists` then decide which pairs the summand sees.

Errors  
none; a null pointer is stored and the next force call dereferences it.

`rgpot::lr::NlhPot` reads the short pairs and updates the list without periodicity.

#### `.energyAndGradient`

``` cpp
void energyAndGradient(const double *positions, const int *atomic_numbers,
                       const double *box, std::size_t n_atoms, double *energy,
                       double *gradient,
                       nlist::NeighborList *neighbors = nullptr) const;
```

Applies to  
rgpot::StillingerWeberSi, rgpot::TersoffSiC

Inputs  
`positions` (3 \* n<sub>atoms</sub> doubles, row-major), `atomic_numbers` (n<sub>atoms</sub> entries), `box` (nine doubles, periodic in every direction), `n_atoms`, and an optional Verlet list `neighbors`.

Units  
positions and box in Angstrom; energy in eV; gradient in eV/Angstrom.

Outputs  
`*energy` and `gradient` (3 \* n<sub>atoms</sub> doubles), the derivative dE/dx. The force is the negative of the gradient. The instance holds the pairs and reuses them while each atom has moved by at most half the skin. Any change of the cell rebuilds them, unlike the variable-cell rule of `nlist::Builder`. The skin is `neighbors->skin` when that is positive. Otherwise it is one fifth of the cutoff, or 0 under `setNeighbourMode(nlist::Mode::Stream)`. A cell with a face spacing of at most twice the cutoff is summed over every image in range, and `neighbors` is cleared.

Errors  
throws `std::invalid_argument` for a null `energy`, or for a null `positions`, `box` or `gradient` when `n_atoms` \> 0.

`rgpot::StillingerWeberSi` also throws `std::invalid_argument` for a non-finite position and for an atomic number other than 14. A null `atomic_numbers` names no element, and the atoms count as silicon. `rgpot::TersoffSiC` also throws `std::invalid_argument` for a null `atomic_numbers` and for an atomic number other than 14 or 6.

#### `.energyAndGradientBatch`

``` cpp
void energyAndGradientBatch(std::size_t n_config, const double *positions,
                            const int *atomic_numbers, const double *box,
                            std::size_t n_atoms, double *energies,
                            double *gradients) const;
```

Applies to  
rgpot::StillingerWeberSi, rgpot::TersoffSiC

Inputs  
`n_config` configurations of `n_atoms` atoms each, `positions` as `n_config` blocks of 3 \* n<sub>atoms</sub> doubles, one `atomic_numbers` array and one `box` shared by every configuration.

Units  
positions and box in Angstrom; energies in eV; gradients in eV/Angstrom.

Outputs  
`energies` (n<sub>config</sub> doubles) and `gradients` (n<sub>config</sub> \* n<sub>atoms</sub> \* 3 doubles, dE/dx per configuration). `n_config` of 0 returns without writing. When `teamSize` would leave every configuration on one thread, more than one thread is requested through `OMP_NUM_THREADS`, and the call is not already inside a team, the configurations are spread across that many threads. The counts are `kTeamMinAtoms` and `kTeamFrom` of the potential. Each configuration is evaluated whole, on its own neighbour list, and the bits match the one-thread loop and a fresh `energyAndGradient` of that configuration. A configuration that would open a team, or a batch that contains one, stays on the calling thread.

Errors  
throws `std::invalid_argument` for a null `energies`, or for a null `positions`, `box` or `gradients` when `n_atoms` \> 0, and the errors of `energyAndGradient` for each configuration. When several slices run, the exception from the lowest numbered slice is the one rethrown, after the team joins.

#### `.config`

``` cpp
[[nodiscard]] const WaterConfig &config() const noexcept;
```

Applies to  
rgpot::TIP4PPot, rgpot::SPCEPot, rgpot::TIP4PPtPot

Inputs  
none.

Units  
Angstrom, as in `rgpot::WaterConfig`.

Outputs  
the `rgpot::WaterConfig` the instance was built with.

Errors  
none.

### Pair potentials

Each class here has a `config()` member that returns its configuration struct; the return type differs, so each has its own entry.

#### `rgpot::LJPot`

``` cpp
LJPot();
explicit LJPot(const LJConfig &c);
```

Inputs  
a `rgpot::LJConfig`; the default constructor uses `LJConfig{}`.

Units  
energy in eV, forces in eV/Angstrom, stress in eV/Angstrom<sup>3</sup>.

Outputs  
a shifted 12-6 Lennard-Jones potential. With `switch_width` 0 each pair energy is shifted to zero at `cutoff` and the force jumps there. A non-zero `switch_width` drops the shift and multiplies each pair term by a C<sup>2</sup> quintic switch over \[cutoff - switch<sub>width</sub>, cutoff\]. While twice the cutoff is at most every face spacing, each partner contributes its minimum image. A narrower face sums every periodic image inside the cutoff, including an atom's own lattice translations. The call needs a cell. Atomic numbers are not read. A cutoff of 0 or less gives zero energy and forces. A call writes the stress when `ForceInput::compute_stress` is true.

Errors  
the errors of `rgpot::LJConfig`. The force call does not check its pointers.

Parameter source: Lennard-Jones, Proc. R. Soc. A 106, 463 (1924), <doi:10.1098/rspa.1924.0082>. The defaults `u0` 1 and `psi` 1 are reduced units, not a fitted material. Reference value: the unshifted pair at `r = 2^(1/6) psi` is `-u0`. With the default cutoff of 15 the shifted dimer is -0.999999648834 eV. `rgpot_cluster_lj` checks the unshifted minimum to 1e-12.

#### `rgpot::LJPot::config`

``` cpp
[[nodiscard]] const LJConfig &config() const noexcept;
```

Inputs  
none.

Units  
as in `rgpot::LJConfig`.

Outputs  
the `rgpot::LJConfig` the instance was built with.

Errors  
none.

#### `rgpot::LJPot::densityStage`

``` cpp
void densityStage(const HalfList &list, double *densities) const;
```

Inputs  
a `rgpot::HalfList` and a density array, as for `.densityStage`.

Units  
none.

Outputs  
none. A pair potential has no densities: `locality().densities` is 0, and the call writes nothing.

Errors  
throws `std::invalid_argument` when `tail_correction` is enabled.

#### `rgpot::LJClusterPot`

``` cpp
LJClusterPot();
explicit LJClusterPot(const LJClusterConfig &c);
```

Inputs  
a `rgpot::LJClusterConfig`.

Units  
energy in eV, forces in eV/Angstrom, stress in eV/Angstrom<sup>3</sup>.

Outputs  
the pair kernel of `rgpot::LJPot` with free boundaries. The cell is never used to fold pair vectors, and `caps().periodic` is false. `caps().stress` is true. When `compute_stress` is set and the cell volume is positive, the call writes the Cauchy stress of the unwrapped pairs, using the same force scale as the energy, including a quintic switch. A missing or singular cell leaves `has_stress` at 0 and the tensor zero. A force-only call does not change the energy or the forces. A cutoff of 0 or less keeps every pair in the kernel, and a cutoff of 0 makes the energy shift infinite. Atomic numbers are not read.

Errors  
the errors of `rgpot::LJClusterConfig`. The force call throws `std::invalid_argument` when a position is not finite. The direct all-pairs kernel throws `std::bad_alloc` when its scratch allocation fails.

#### `rgpot::LJClusterPot::config`

``` cpp
[[nodiscard]] const LJClusterConfig &config() const noexcept;
```

Inputs  
none.

Units  
as in `rgpot::LJClusterConfig`.

Outputs  
the `rgpot::LJClusterConfig` the instance was built with.

Errors  
none.

#### `rgpot::MorsePot`

``` cpp
MorsePot();
explicit MorsePot(const MorseConfig &c);
```

Inputs  
a `rgpot::MorseConfig`.

Units  
energy in eV, forces in eV/Angstrom, stress in eV/Angstrom<sup>3</sup>.

Outputs  
the pair energy De \[1 - exp(-a (r - re))\]<sup>2</sup> - De, shifted to zero at `cutoff`. A non-zero `switch_width` replaces the shift by the quintic switch, as in `rgpot::LJPot`. While twice the cutoff is at most every face spacing, each partner contributes its minimum image on an orthogonal or sheared cell. A diagonal cell wraps each axis whose diagonal entry (`box[0]`, `box[4]`, `box[8]`) is not zero and leaves the others free. A negative entry wraps like its positive length. Any non-zero off-diagonal entry uses `nlist::MinimumImage` across the 3x3 cell. A narrower face sums every periodic image inside the cutoff, including an atom's own lattice translations. A cutoff of 0 or less gives zero energy and forces. Atomic numbers are not read. A call writes the stress when `ForceInput::compute_stress` is true.

Errors  
the errors of `rgpot::MorseConfig`. On a sheared cell `nlist::MinimumImage` throws `std::invalid_argument` when the cell is singular or not finite and `std::overflow_error` when its inverse is not finite or the periodic image search bound overflows. The force call does not check its pointers.

Parameter source: the form is Morse, Phys. Rev. 34, 57 (1929), <doi:10.1103/PhysRev.34.57>. The defaults and the 9.5 Angstrom cutoff are the platinum set of Sheppard, Terrell and Henkelman, J. Chem. Phys. 128, 134106 (2008), <doi:10.1063/1.2841941>: `De` 0.7102 eV, `a` 1.6047 per Angstrom, `re` 2.8970 Angstrom. Reference value: the unshifted well is -0.7102 eV. The shifted kernel at `re` is -0.710164462003 eV.

#### `rgpot::MorsePot::config`

``` cpp
[[nodiscard]] const MorseConfig &config() const noexcept;
```

Inputs  
none.

Units  
as in `rgpot::MorseConfig`.

Outputs  
the `rgpot::MorseConfig` the instance was built with.

Errors  
none.

#### `rgpot::MorsePot::energyShift`

``` cpp
[[nodiscard]] double energyShift() const noexcept;
```

Inputs  
none.

Units  
eV.

Outputs  
the unshifted pair energy at the cutoff, which is subtracted from every pair term. It is 0 when `switch_width` is non-zero.

Errors  
none.

#### `rgpot::MorsePot::densityStage`

``` cpp
void densityStage(const HalfList &, double *) const;
```

Inputs  
a `rgpot::HalfList` and a density array, as for `.densityStage`.

Units  
none.

Outputs  
none. A pair potential has no densities: `locality().densities` is 0, and the call writes nothing.

Errors  
none.

#### `rgpot::ZBLPot`

``` cpp
ZBLPot();
explicit ZBLPot(const ZBLConfig &c);
```

Inputs  
a `rgpot::ZBLConfig`.

Units  
energy in eV, forces in eV/Angstrom, stress in eV/Angstrom<sup>3</sup>.

Outputs  
the universal screened nuclear repulsion. A polynomial between `cut_inner` and `cut_global` takes energy and force to zero at `cut_global`. Coefficients come from the atomic numbers of the call, so any positive atomic number is accepted. Pairs use the minimum image through the shared neighbour layer on an orthogonal or sheared cell when a non-zero cell is given, and free boundaries when the cell is null or all zero. A call writes the stress when `ForceInput::compute_stress` is true and the cell volume is positive.

Errors  
the errors of `rgpot::ZBLConfig`. The force call throws `std::invalid_argument` when an atomic number is below 1.

Parameter source: Ziegler, Biersack and Littmark, The Stopping and Range of Ions in Matter, Pergamon (1985). `ZBLPot.cc` uses the LAMMPS metal transcription of the screening weights, 0.02817, 0.28022, 0.50986 and 0.18175. Reference value: those four weights sum to 1, the universal function at zero argument. The cutoffs are eOn's defaults, 2.0 and 2.5 Angstrom.

#### `rgpot::BuckinghamPot`

``` cpp
BuckinghamPot();
explicit BuckinghamPot(const BuckinghamConfig &c);
```

Inputs  
a `rgpot::BuckinghamConfig`. The default constructor uses the header defaults.

Units  
energy in eV, forces in eV/Angstrom, stress in eV/Angstrom<sup>3</sup>.

Outputs  
the exp-6 pair energy inside the cutoff. With `shift`, the value at the cutoff is subtracted from the energy. The force is the derivative of the unshifted energy. A call writes the stress when `ForceInput::compute_stress` is true and the cell volume is positive. `caps().stress` is true and `caps().periodic` is true. While twice the cutoff is at most every face spacing, each partner contributes its minimum image. A narrower face sums every periodic image inside the cutoff, including an atom's own lattice translations.

Errors  
the errors of `rgpot::BuckinghamConfig`. `forceImpl` throws `std::invalid_argument` when a species list is set and an atom, or a pair inside the cutoff, has no coefficients. Coincident atoms throw `std::domain_error`. A pair whose energy or force is not finite throws the same error, which is the collapse of the attraction as `r` goes to 0. `forcePerAtom` also throws `std::invalid_argument` when the cell is missing.

The pair form is the one LAMMPS computes for `pair_style buck`. A non-empty species list does not mix coefficients: each unordered pair is given explicitly. Below two million atoms `Auto` is relabelled to `Stored`. At two million atoms and above `Auto` is passed through. On a cell narrower than twice the cutoff, `Auto` is relabelled to `Stream` from 4096 atoms up. The skin is one fifth of the cutoff. A pair index is stored only when it fits a signed 32-bit bound and the reported available memory. When available memory is not reported the layer still stores the index that fits that bound.

#### `rgpot::BuckinghamPot::config`

``` cpp
[[nodiscard]] const BuckinghamConfig &config() const noexcept;
```

Inputs  
none.

Units  
the units of `rgpot::BuckinghamConfig`.

Outputs  
the `rgpot::BuckinghamConfig` the instance was built with.

Errors  
none.

#### `rgpot::ZBLPot::config`

``` cpp
[[nodiscard]] const ZBLConfig &config() const noexcept;
```

Inputs  
none.

Units  
Angstrom.

Outputs  
the `rgpot::ZBLConfig` the instance was built with.

Errors  
none.

#### `rgpot::ZBLPot::densityStage`

``` cpp
void densityStage(const HalfList &, double *) const;
```

Inputs  
a `rgpot::HalfList` and a density array, as for `.densityStage`.

Units  
none.

Outputs  
none. A pair potential has no densities: `locality().densities` is 0, and the call writes nothing.

Errors  
none.

#### `rgpot::BornPot`

``` cpp
BornPot();
explicit BornPot(const BornConfig &c);
```

Inputs  
a `rgpot::BornConfig`, or nothing for the default coefficients.

Units  
energy in eV, forces in eV/Angstrom, stress in eV/Angstrom<sup>3</sup>.

Outputs  
the Born-Mayer-Huggins pair `A exp((sigma - r) / rho) - C / r^6 + D / r^8` inside `cutoff`. With `shift` set, the energy subtracts the pair energy at the cutoff. The force is the derivative of the unshifted pair. An empty species list uses the uniform coefficients and does not read atomic numbers. A non-empty list selects one coefficient set for each unordered species pair. While twice the cutoff is at most every face spacing, each partner contributes its minimum image in every direction. A narrower face sums every periodic image inside the cutoff, including an atom's own lattice translations. With fewer than two million atoms the neighbour list is stored, and its skin is one fifth of the cutoff. A call writes the stress when `ForceInput::compute_stress` is true and the cell volume is positive. Coulomb is not included.

Errors  
the errors of `rgpot::BornConfig`. The force call throws `std::invalid_argument` when a species list is set and an atomic number is absent from that list. A pair with no coefficients throws only when that pair lies inside the cutoff. A pair outside the cutoff contributes nothing. It throws `std::domain_error` for coincident atoms, and when the energy, the force or the stress is not finite.

#### `rgpot::BornPot::config`

``` cpp
[[nodiscard]] const BornConfig &config() const noexcept;
```

Inputs  
none.

Units  
as in `rgpot::BornConfig`.

Outputs  
the `rgpot::BornConfig` the instance was built with.

Errors  
none.

#### `rgpot::MiePot`

``` cpp
MiePot();
explicit MiePot(const MieConfig &c);
```

Inputs  
a `rgpot::MieConfig`, or none for the defaults of that struct.

Units  
energy in eV, forces in eV/Angstrom, stress in eV/Angstrom<sup>3</sup>.

Outputs  
the Mie pair inside the cutoff. An empty `pairs` list uses one coefficient set for every pair. A filled list selects the row of each unordered species pair. With `shift` set, the energy subtracts the unshifted pair energy at the cutoff, and the force is the derivative of the unshifted pair. `caps().periodic` is true and `caps().stress` is true. While twice the cutoff is at most every face spacing, each partner contributes its minimum image. A narrower face sums every periodic image inside the cutoff, including an atom's own lattice translations. The call writes the stress when `ForceInput::compute_stress` is true and the cell volume is positive. A return from that request carries the tensor. Below 2000000 atoms the kernel requests a stored list and falls back to streaming when the pair-index bound or memory does not fit. On a face narrower than twice the cutoff it streams from 4096 atoms up. A stored list keeps a skin of one fifth of the cutoff.

Errors  
the errors of `rgpot::MieConfig`. `forceImpl`, `operator()` and `forcePerAtom` share one publish path. A guard throw is `std::invalid_argument`. A null output, a null force pointer, a null cell or a missing species row leaves the caller energy, variance, forces, per-atom arrays, `has_stress` and the stress tensor as they were. `operator()` takes the cell by reference. Coincident atoms throw `std::domain_error`. A result that is not finite throws the same error, which happens when a power of sigma/r or the force overflows as `r` goes to 0. The same error is thrown when a per-atom virial or the stress overflows and the energy and the force stay finite. That throw publishes nothing. The caller energy, variance, forces, per-atom arrays, `has_stress` and the stress tensor stay as they were.

#### `rgpot::MiePot::config`

``` cpp
[[nodiscard]] const MieConfig &config() const noexcept;
```

Inputs  
none.

Units  
as in `rgpot::MieConfig`.

Outputs  
the `rgpot::MieConfig` the instance was built with.

Errors  
none.

### Embedded-atom and many-body metals

#### `rgpot::EAMPot`

``` cpp
EAMPot();
explicit EAMPot(const EAMCellConfig &);
```

Inputs  
an empty `rgpot::EAMCellConfig`, or nothing.

Units  
energy in eV, forces in eV/Angstrom.

Outputs  
the cell-list EAM kernel from eOn for aluminium (13), palladium (46) and gold (79). The element cutoffs are 5.555, 5.412 and 5.5155 Angstrom. The cell is periodic in every direction and can have any shape and size. A cell at right angles with every edge beyond 11.11 Angstrom, twice the widest cutoff, uses the neighbour list. Any other cell sums every image within the cutoff on one thread and keeps no list. A stored list adds a skin of one fifth of the widest cutoff. A stress request is answered for every cell: the stress is the strain derivative of the energy, and `has_stress` is 1.

Errors  
the force call throws `std::invalid_argument` for a cell without a volume and for an atomic number outside the table. A cell that keeps no list throws `std::domain_error` when two atoms are at one position.

Parameter source: the embedded-atom form is Daw and Baskes, Phys. Rev. B 29, 6443 (1984), <doi:10.1103/PhysRevB.29.6443>. The aluminium, palladium and gold rows are the eOn table in `CppCore/rgpot/EAM/Parameters.h`, not that paper's fits. Reference value: the aluminium row uses `Dm` 3.63262 eV and a cutoff of 5.555 Angstrom.

#### `rgpot::EAMPot::listBuilds`

``` cpp
[[nodiscard]] std::uint64_t listBuilds() const noexcept;
```

Inputs  
none.

Units  
none.

Outputs  
the number of neighbour-list builds so far. A call on a geometry inside the Verlet skin does not increment it.

Errors  
none.

#### `rgpot::EAMPot::neighborSlots`

``` cpp
[[nodiscard]] std::size_t neighborSlots() const noexcept;
```

Inputs  
none.

Units  
none.

Outputs  
the number of stored neighbour indices after the last build.

Errors  
none.

#### `rgpot::EAMPot::streamPartners`

``` cpp
[[nodiscard]] std::size_t streamPartners() const noexcept;
```

Inputs  
none.

Units  
none.

Outputs  
the partner indices kept between the passes of a streaming call. The density-only stream keeps none.

Errors  
none.

#### `rgpot::EAMPot::threadsUsed`

``` cpp
[[nodiscard]] int threadsUsed() const noexcept;
```

Inputs  
none.

Units  
none.

Outputs  
the number of threads the last force call used.

Errors  
none.

#### `rgpot::EAMTablePot`

``` cpp
explicit EAMTablePot(const EAMTableConfig &c);
EAMTablePot(const EAMTable &table, bool periodic, bool stress,
            double skin = 1.0);
```

Inputs  
a `rgpot::EAMTableConfig`, or a parsed `EAMTable` with the `periodic` and `stress` flags and the `skin` of the pair list.

Units  
the units of the table; eV and Angstrom for the LAMMPS metal files. Stress in energy per length cubed of the table.

Outputs  
the tabulated EAM or Finnis-Sinclair energy and forces. Each atom picks its element by its atomic number, matched against the first field of each element line. A pair counts when r is below the cutoff on the grid line of the table. A call writes the stress when `ForceInput::compute_stress` is true or the legacy `stress` flag is set. The force calls keep a list of the pairs within the cutoff plus `skin` while every atom stays within half of it, so `caps().reentrancy` is `Reentrancy::PerInstance`. See [Tabulated EAM and Finnis-Sinclair potentials](eam_table.md).

Errors  
`std::invalid_argument` with a message starting `EAM table:`. The constructors throw it in the cases of `rgpot::EAMTableConfig`, when an array count or length does not match, when `skin` is negative or not finite, and for a negative atomic number in an element line. The force call throws it for an atomic number in no element line, for a periodic call without a cell, when the image extent on one axis would pass 1024, when one pair would visit more than 262144 lattice shifts, when a fractional separation is not finite, and when the nearest integer to that separation plus the image extent does not fit in an `int` lattice index.

This class is built with `-Dwith_eam_table=true`.

#### `rgpot::EAMTablePot::cutoff`

``` cpp
[[nodiscard]] double cutoff() const noexcept;
```

Inputs  
none.

Units  
the length unit of the table, Angstrom for the tables of LAMMPS.

Outputs  
the radial cutoff read from the table, which is `locality().cutoff`. Python reads it as `rgpot.EAMTablePot.cutoff`, and `RgpotCalculator` uses it to size the open box and the supercell.

Errors  
none.

#### `rgpot::EAMTablePot::listBuilds`

``` cpp
[[nodiscard]] std::uint64_t listBuilds() const noexcept;
```

Inputs  
none.

Units  
none.

Outputs  
the number of pair lists `forceImpl` and `forcePerAtom` have built so far. A call that keeps the list does not count, and the two stages, which run on the host's list, build none.

Errors  
none.

#### `rgpot::MEAMPot`

``` cpp
explicit MEAMPot(const MEAMConfig &config);
MEAMPot(MEAMModel model, bool periodic, bool stress,
        std::vector<int> atomic_numbers = {});
```

Inputs  
a `rgpot::MEAMConfig`, or a built `rgpot::MEAMModel` with the `periodic` and `stress` flags and one atomic number per element of the model. An empty `atomic_numbers` reads each from the leading symbol of the library name, and from the ielement column when the name has none.

Units  
eV and Angstrom. Stress in eV/Angstrom<sup>3</sup>.

Outputs  
the MEAM or 2NN MEAM energy and its exact analytic forces. Each atom picks its element by its atomic number. With `ForceInput::compute_stress` true or the legacy `stress` flag set and a cell of positive volume the force call writes the Cauchy stress. The instance keeps nothing between calls, so one instance serves concurrent callers. See [Modified embedded-atom method](meam.md).

Errors  
`std::invalid_argument` with a message starting `MEAM:` or `MEAMPot:`. The constructors throw it in the cases of `rgpot::MEAMConfig`, and for a negative atomic number. The force call throws it for an atomic number that no element has, for a null input buffer, for a position that is not finite, for a periodic cell that is singular, and for a cell so thin that the image count of the reach is too large.

#### `rgpot::MEAMPot::cutoff`

``` cpp
[[nodiscard]] double cutoff() const noexcept;
```

Inputs  
none.

Units  
Angstrom.

Outputs  
the radial cutoff rc of the model. Screening atoms reach further, to rc times the root of the largest ellipse bound.

Errors  
none.

#### `rgpot::MEAMPot::config`

``` cpp
[[nodiscard]] const MEAMConfig &config() const noexcept;
```

Inputs  
none.

Units  
as in `rgpot::MEAMConfig`.

Outputs  
the `rgpot::MEAMConfig` the file constructor received. The model constructor leaves `library`, `parameters` and `elements` empty and records `periodic`, `stress` and `atomic_numbers`.

Errors  
none.

#### `rgpot::MEAMPot::model`

``` cpp
[[nodiscard]] const MEAMModel &model() const noexcept;
```

Inputs  
none.

Units  
as in `rgpot::MEAMConfig`.

Outputs  
the `rgpot::MEAMModel` the instance was built with: the mixed parameters, the reference densities and the pair tables.

Errors  
none.

#### `rgpot::SuttonChenPot`

``` cpp
SuttonChenPot();
explicit SuttonChenPot(const SuttonChenConfig &c);
```

Inputs  
a `rgpot::SuttonChenConfig`.

Units  
energy in the unit of `epsilon`, lengths in the unit of `a`. With `epsilon` in eV and `a` in Angstrom, forces are eV/Angstrom.

Outputs  
the Sutton-Chen energy and analytic forces, with no energy shift at the cutoff. Atomic numbers are not read. With `periodic` false the cell is not used to fold pairs. A call writes the stress when `ForceInput::compute_stress` is true or the legacy `stress` flag is set. See [Sutton-Chen](sutton_chen.md).

Errors  
the errors of `rgpot::SuttonChenConfig`. The force call throws `std::invalid_argument` when `periodic` is set and the cell is null or has a diagonal entry that is not positive.

#### `rgpot::SuttonChenPot::config`

``` cpp
[[nodiscard]] const SuttonChenConfig &config() const noexcept;
```

Inputs  
none.

Units  
as in `rgpot::SuttonChenConfig`.

Outputs  
the `rgpot::SuttonChenConfig` the instance was built with.

Errors  
none.

#### `rgpot::SuttonChenPot::setPairTermLimit`

``` cpp
void setPairTermLimit(std::size_t pairs) noexcept;
```

Inputs  
`pairs`, the pair-count limit: the maximum candidate upper pairs (`total_up <` pairs=) for the three-phase stored OpenMP path, and the maximum pairs, summed over the threads of a call, whose density-pass terms the two-pass force pass reads back.

Units  
none (a pair count, not a byte count).

Outputs  
none. On the three-phase stored path, the candidate upper-pair count must satisfy `total_up <` pairs= and `pairScratchFits(total_up, atoms, scratch_avail)`, or that path is skipped before building the half-pair index when `est_half_pairs > pairs` and otherwise falls back to the threaded two-pass row walk. `pairScratchFits` checks that the per-slot vectors fit within half of `nlist::availableBytes()` (or allows the path when `availableBytes()` returns 0): 69 bytes per candidate upper pair (`active` 1 byte + `pair_phi` 8 + `pair_force` 48 + `up_j` 4 + `lo_refs` 8), or 77 bytes with per-atom energies (`forcePerAtom` with `atoms.energy` non-null, where `pair_he` adds 8). Per-atom vectors (`up_off`, `lo_off`, `rho`, `weight`, `row_e`, `row_emb`, and `row_s` with stress) are `O(nAtoms)`, already bounded by `Neighbours::buildCells` and present as `rho_` and `weight_` on the two-pass path, so they are not counted against the pair-slot budget; the per-call scratch vectors are released when the three-phase call returns. On the two-pass path, a force call keeps `epsilon n (a/r)^n`, `m (a/r)^m` and `1/r^2` in `PairTerms<3>` for each accepted pair up to `pairs / lanes` per lane (24 bytes per pair), and the force pass computes the terms of any pairs past the kept room from the coordinates, with the same bits. The room for a two-pass call follows the pairs the previous call saw, so a walk whose pair count is not known in advance keeps its terms from the second call on. The default is `PairTerms<3>::kDefaultLimit` (1398101 pairs, which is 32 MiB of two-pass `PairTerms<3>` storage at 24 bytes per pair), and 0 skips the three-phase path and keeps no two-pass terms.

Errors  
none.

#### `rgpot::QSCPot`

``` cpp
QSCPot();
explicit QSCPot(const QSCConfig &c);
```

Inputs  
a `rgpot::QSCConfig`.

Units  
energy in eV, lengths in Angstrom, forces in eV/Angstrom, stress in eV/Angstrom<sup>3</sup>.

Outputs  
the multi-element Quantum Sutton-Chen energy, analytic forces, optional Cauchy stress and exact analytic Hessian-vector product, with no energy shift at the cutoff. The default element table covers Ni (28), Cu (29), Rh (45), Pd (46), Ag (47), Ir (77), Pt (78) and Au (79). A periodic call sums every image inside the cutoff, including self-images; it is not limited to one minimum image when the cutoff exceeds half the cell. With `periodic` false the cell is not used to fold pairs. With `stress` set the force call writes the stress when the cell volume is positive. Mixtures follow the published equations and do not reproduce eOn; pure elements do. See [Quantum Sutton-Chen potential](qsc.md).

Errors  
the errors of `rgpot::QSCConfig`. The force call throws `std::invalid_argument` for a null `ForceOut`, for a null position, atomic-number or force buffer when `nAtoms > 0`, for a non-finite coordinate, for an atomic number not in the element table, and when `periodic` is set and the cell has no positive volume. Coincident atoms within the cutoff throw `std::domain_error`.

Parameter source: Qi, Cagin, Kimura and Goddard, Phys. Rev. B 59, 3527 (1999), <doi:10.1103/PhysRevB.59.3527>, and the fcc alloy mixing rules of Rafii-Tabar and Sutton, Philos. Mag. Lett. 63, 217 (1991), <doi:10.1080/09500839108205994>. Reference value: a copper dimer at `r = 3.6030` Angstrom is -0.9770461806 eV, and the copper fcc crystal at the `2 a` cutoff is -3.519583146896 eV/atom.

#### `rgpot::QSCPot::config`

``` cpp
[[nodiscard]] const QSCConfig &config() const noexcept;
```

Inputs  
none.

Units  
as in `rgpot::QSCConfig`.

Outputs  
the `rgpot::QSCConfig` the instance was built with.

Errors  
none.

#### `rgpot::QSCPot::setElementParameter`

``` cpp
void setElementParameter(int z, double n, double m, double epsilon, double c,
                         double a);
```

Inputs  
`z` (atomic number), `n` (repulsive exponent), `m` (density exponent), `epsilon` (energy scale), `c` (embedding coefficient) and `a` (lattice length scale).

Units  
`epsilon` in eV, `a` in Angstrom; `z`, `n`, `m` and `c` are dimensionless.

Outputs  
adds or replaces the element row of `z` and updates `paramsKey()`.

Errors  
throws `std::invalid_argument` when `z < 1`, when `n < 1` or `m < 1`, when `epsilon`, `c` or `a` is not positive, or when any parameter is not finite. The change reaches this instance and the replicas made by `sharedReplica`, and no copy made by the copy constructor or copy assignment.

#### `rgpot::QSCPot` copy and move

``` cpp
QSCPot(const QSCPot &other);
QSCPot &operator=(const QSCPot &other);
QSCPot(QSCPot &&other) = default;
QSCPot &operator=(QSCPot &&other) = default;
```

Inputs  
the potential to copy or move from.

Units  
none.

Outputs  
a copy has its own parameter table, holding the elements of the original at the time of the copy, so `setElementParameter` on either one does not change the other. A move takes the table along, and the moved-from object can be destroyed, assigned to, or copied.

Errors  
none.

#### `rgpot::QSCPot::sharedReplica`

``` cpp
[[nodiscard]] QSCPot sharedReplica();
```

Inputs  
none.

Units  
none.

Outputs  
a potential backed by the same parameter table, for a host that keeps one instance per thread: `setElementParameter` on any of them reaches all of them, and `paramsKey()` agrees. Each replica has its own neighbour list and counters.

Errors  
none.

#### `rgpot::EMTPot`

``` cpp
EMTPot();
explicit EMTPot(const EMTConfig &config);
```

Inputs  
a `rgpot::EMTConfig`.

Units  
energy in eV, forces in eV/Angstrom.

Outputs  
the effective-medium theory energy and forces of the vendored Asap kernel. The default provider covers H (1), Mg (12), Al (13), Ni (28), Cu (29), Pd (46), Ag (47), Pt (78) and Au (79). The Rasmussen provider covers Al (13), Cu (29), Ag (47) and Au (79). The cell is periodic in every direction. The kernel keeps its neighbour list for one cell and one list of atomic numbers, and is rebuilt when either changes. Below `rgpot::kTeamMinAtoms` the force path runs on one thread. From `rgpot::kTeamMinAtoms` up it uses OpenMP with per-atom row ownership and a second incoming-partner reduction pass, so energies and forces match the one-thread bits at 1, 2, 4 and 8 threads. `caps().stress` is true, and a request writes the Cauchy stress from the cached `EMT` calculator. A call without `ForceInput::compute_stress` leaves `has_stress` clear. `forcePerAtom` writes each atom's `Ec + Eas - E0` and, when the virial pointer is set, that atom's share of the strain derivative with the sign in `PerAtom.hpp`. The energies sum to the total energy and the virials sum to minus the cell volume times the Cauchy stress. A null pointer skips that array. The energy, forces and stress match `forceImpl`.

Errors  
an element the provider does not cover, and a cell too thin for the kernel, throw `std::invalid_argument` with a message that starts `EMTPot:` and drop the cached kernel. The Asap `Exception` class does not derive from `std::exception` and never escapes; that `std::invalid_argument` is how it is reported. A singular or non-finite cell, and positions that are not finite, throw `std::invalid_argument` with a message that starts `EMTPot:` before the kernel runs, and keep a kernel cached by an earlier successful call. Zero atoms throw `std::invalid_argument` (`invalid parameter: nAtoms must be positive`) and keep that kernel too. Two atoms on one point, and an energy, a force, a stress, a per-atom energy or a per-atom virial that is not finite, throw `std::domain_error` and keep the cached kernel. Any other exception from the kernel drops the cached kernel and propagates. A stress request follows the same rules as a force-only call. `forcePerAtom` calls `guardForceCall` before the evaluation. A call that `guardForceCall` rejects, including zero atoms and a null force buffer, throws `std::invalid_argument` and leaves every output untouched. A call that enters the evaluation clears `has_stress` and the stress tensor when `ForceOut` is not null, and sets `variance` to 0, before the kernel runs. A throw after that leaves those fields as cleared and writes no energy, no forces and no per-atom array.

Parameter source: Jacobsen, Stoltze and Norskov, Surf. Sci. 366, 394 (1996), <doi:10.1016/0039-6028(96)00816-3>. The numbers are the Asap tables vendored from eOn. Reference value: the four-atom copper cluster in `EMTPotTest` is 5.129167 eV within 5e-4, the pin from eOn `EMTCuTest`.

#### `rgpot::EMTPot::config`

``` cpp
[[nodiscard]] const EMTConfig &config() const noexcept;
```

Inputs  
none.

Units  
none.

Outputs  
the `rgpot::EMTConfig` the instance was built with.

Errors  
none.

### Covalent potentials

#### `rgpot::StillingerWeberSi`

``` cpp
StillingerWeberSi();
```

Inputs  
none; the parameters are the static members `kEpsilon`, `kSigma`, `kA`, `kB`, `kP`, `kCut`, `kLambda` and `kGamma`.

Units  
`kEpsilon` in eV (2.16723920), `kSigma` in Angstrom (2.0951); the others are dimensionless. Energy in eV, forces in eV/Angstrom, stress in eV/Angstrom<sup>3</sup>.

Outputs  
Stillinger-Weber silicon with the 1985 published parameters. The cutoff is `kCut * kSigma`. A null species pointer names no element, and the atoms count as silicon. The cell is periodic in every direction and can have any shape and size. A call writes the stress when `ForceInput::compute_stress` is true. `locality`, `densityStage` and `forceStage` evaluate one host's owned atoms on a full neighbour list; see those entries. This is not the kernel behind `PotType::SWSi`; see `rgpot::fortranpots::SWPot` and [Stillinger-Weber silicon (1985)](sw_si.md).

Errors  
the force call throws `std::invalid_argument` for a null `ForceOut`, for a null position, cell or force buffer when `nAtoms` \> 0, for an atomic number other than 14, and for a non-finite position.

#### `rgpot::StillingerWeberSi::densityStage`

``` cpp
void densityStage(const HalfList &list, double *densities) const;
```

Inputs  
`list` and `densities`, as for `.densityStage`.

Units  
none.

Outputs  
none. A three-body kernel has no densities: `locality().densities` is 0, and the call writes nothing.

Errors  
none.

#### `rgpot::StillingerWeberSi::forceStage`

``` cpp
void forceStage(const HalfList &list, const double *densities, double *forces,
                StageTally *tally) const;
```

Inputs  
`list` with `full` and `newton` set, `densities` (not read), `forces` of length 3 \* nAtoms, and `tally` or null. The rows are the owned centres. A copy's row, when the host fills it, is that neighbour's full list and is not a centre.

Units  
the units of `forceImpl`.

Outputs  
adds the forces of each owned centre. A two-body term on the full list is counted from the atom whose partner sits strictly above it in z, then y, then x, the tie break `pair_sw` uses when two tags match, so exactly one host counts the pair. A three-body term is counted at each owned centre. Pairs at or beyond `kCut * kSigma` are skipped, so a list built out to `ghostReach()` works. With a tally the host's energy is added, and the virial W = -dE/dε is added in the order xx, yy, zz, yz, xz, xy. Forces written on copies are for the host to add back to their owners. `Staged3BodyTest` splits a periodic silicon cell into 2, 4 and 8 slabs, and repeats the check on a triclinic cell and on a slab thinner than two cutoffs. The owned energies, the forces after that reverse sum, and the virial match `forceImpl` to a relative tolerance of 1e-10.

Errors  
throws `std::invalid_argument` when the list is not full, when `newton` is off, when a buffer or a neighbour row is null and the host has atoms, when a position is not finite, and when a centre or an atom in its range has an atomic number other than 14. An empty host returns without reading the buffers.

#### `rgpot::TersoffSiC`

``` cpp
TersoffSiC();
```

Inputs  
none; the parameters are the 1989 silicon and carbon sets with the 1990 erratum.

Units  
energy in eV, forces in eV/Angstrom, stress in eV/Angstrom<sup>3</sup>.

Outputs  
the Tersoff energy for silicon (14), carbon (6) and silicon carbide. The taper runs from 2.7 to 3.0 Angstrom for silicon and from 1.8 to 2.1 Angstrom for carbon; a mixed pair takes the geometric mean of each. The cell is periodic in every direction and can have any shape and size. A call writes the stress when `ForceInput::compute_stress` is true. `locality`, `densityStage` and `forceStage` evaluate one host's owned atoms on a full neighbour list; see those entries. See [Tersoff Si-C](tersoff_sic.md).

Errors  
the force call throws `std::invalid_argument` for a null `ForceOut`, for a null position, atomic number, cell or force buffer when `nAtoms` \> 0, and for an atomic number other than 14 or 6.

#### `rgpot::TersoffSiC::heldList`

``` cpp
[[nodiscard]] const nlist::NeighborList &heldList() const noexcept;
```

Inputs  
none.

Units  
the list's cutoff and skin are in Angstrom.

Outputs  
the record of the Verlet list `forceImpl` keeps after `setHeldSkin` with a positive skin: its positions, cell and atom count. `built` is false until such a call, and after a call on a cell that is summed over its images.

Errors  
none.

#### `rgpot::TersoffSiC::densityStage`

``` cpp
void densityStage(const HalfList &list, double *densities) const;
```

Inputs  
`list` and `densities`, as for `.densityStage`.

Units  
none.

Outputs  
none. A three-body kernel has no densities: `locality().densities` is 0, and the call writes nothing.

Errors  
none.

#### `rgpot::TersoffSiC::forceStage`

``` cpp
void forceStage(const HalfList &list, const double *densities, double *forces,
                StageTally *tally) const;
```

Inputs  
`list` with `full` and `newton` set, `densities` (not read), `forces` of length 3 \* nAtoms, and `tally` or null. The rows are the owned centres. A copy's row, when the host fills it, is that neighbour's full list and is not a centre. Atomic numbers are read for every atom, copies included.

Units  
the units of `forceImpl`.

Outputs  
adds the forces of each owned centre. Every directed bond is kept: the 1989 sum already carries the one half, and the partner's owner counts the bond that leaves the partner. Pairs at or beyond the silicon outer cutoff, and pairs beyond a pair's own outer cutoff, are skipped, so a list built out to `ghostReach()` works. With a tally the host's energy is added, and the virial W = -dE/dε is added in the order xx, yy, zz, yz, xz, xy. Forces written on copies are for the host to add back to their owners. `Staged3BodyTest` splits a periodic silicon carbide cell into 2, 4 and 8 slabs, and repeats the check on a triclinic cell and on a slab thinner than two cutoffs. The owned energies, the forces after that reverse sum, and the virial match `forceImpl` to a relative tolerance of 1e-10.

Errors  
throws `std::invalid_argument` when the list is not full, when `newton` is off, when a buffer or a neighbour row is null and the host has atoms, and when an atomic number is other than 14 or 6. An empty host returns without reading the buffers.

### Water

Parameter source: TIP4P is Jorgensen et al., J. Chem. Phys. 79, 926 (1983), <doi:10.1063/1.445869>. SPC/E is Berendsen, Grigera and Straatsma, J. Phys. Chem. 91, 6269 (1987), <doi:10.1021/j100308a038>, made flexible by Amira, Spangberg and Hermansson, Chem. Phys. 303, 327 (2004), <doi:10.1016/j.chemphys.2004.04.024>. The platinum-water terms are Zhu and Philpott, J. Chem. Phys. 100, 6961 (1994), <doi:10.1063/1.467012>; the water is the flexible SPC/E model with the CCL intramolecular terms. The cutoff 8.5 Angstrom and the switching width 1.0 Angstrom are what the eOn wrappers pass. Reference value: `WaterPotTest` pins one distorted TIP4P molecule at 0.141344038570 eV. `WaterMultiImageTest` compares the energy and the forces of each class in cubic, primitive, sheared and hexagonal cells with a sum over a list of lattice vectors.

The three water classes take a `rgpot::WaterConfig`. Each sums every periodic image within the cutoff, in a cell of any shape. A cell vector of length zero is an open direction. Energy is eV and forces are eV/Angstrom; no class writes a stress.

#### `rgpot::TIP4PPot`

``` cpp
TIP4PPot();
explicit TIP4PPot(const WaterConfig &config);
```

Inputs  
a `rgpot::WaterConfig`.

Units  
energy in eV, forces in eV/Angstrom.

Outputs  
flexible TIP4P water. For N molecules the first 2N atoms are the hydrogens, two per molecule in molecule order, and the last N atoms are the oxygens. A null species pointer names no element, and only the count is checked. Zero atoms give zero energy.

Errors  
the force call throws `std::invalid_argument` when the atom count is not a multiple of 3, when an atomic number does not follow that order, for a singular cell, for a coordinate that is not finite and when the cutoff reaches past 1024 images along an axis or 262144 in all. It throws `std::domain_error` when two atoms coincide.

#### `rgpot::SPCEPot`

``` cpp
SPCEPot();
explicit SPCEPot(const WaterConfig &config);
```

Inputs  
a `rgpot::WaterConfig`.

Units  
energy in eV, forces in eV/Angstrom.

Outputs  
flexible SPC/E water with the CCL intramolecular term, in the atom order of `rgpot::TIP4PPot`.

Errors  
those of `rgpot::TIP4PPot`.

#### `rgpot::TIP4PPtPot`

``` cpp
TIP4PPtPot();
explicit TIP4PPtPot(const WaterConfig &config);
```

Inputs  
a `rgpot::WaterConfig`.

Units  
energy in eV, forces in eV/Angstrom.

Outputs  
flexible SPC/E water on platinum (Zhu-Philpott). The hydrogens come first in pairs, then one oxygen per pair, then the platinum atoms. The leading run of atomic number 1, two atoms per molecule, sets the number of molecules. The metal is a mirror in the plane `z = 0`.

Errors  
the force call throws `std::invalid_argument` for null atomic numbers, for an odd number of leading hydrogens, when the atom count is smaller than the water atoms, when an atomic number does not follow the order, and for a cell that the mirror does not map onto itself. It throws `std::domain_error` when an oxygen lies in the mirror plane or on the mirror image of another oxygen. The errors of the cell, the coordinates and coinciding atoms are those of `rgpot::TIP4PPot`.

### Grimme D2

`rgpot::D2Pot` is Grimme's DFT-D2 (J. Comput. Chem. 27, 1787 (2006), <doi:10.1002/jcc.20495>) written in rgpot, with no library to link:

``` math
E = -s_6 \sum_{i<j} \sum_{\mathbf T} \frac{C_6^{ij}}{r_{ij,\mathbf T}^6}
\frac{1}{1 + e^{-d (r_{ij,\mathbf T} / (s_R R_0^{ij}) - 1)}},
\quad C_6^{ij} = \sqrt{C_6^i C_6^j},\ R_0^{ij} = R_0^i + R_0^j .
```

The C6 and R0 tables, the unit conversions and the per-functional s6 and d are those of the reference dftd3 program (V3.1, `loadoldpar` and `setfuncpar`), which reproduces the paper for H to Xe and extends it to Rn. In a cell, $`\mathbf T`$ runs over every lattice vector that brings a pair within `cutoff`, including the images of an atom with itself at weight one half, so the sum is the periodic energy of any cell, sheared or not. An all-zero box sums the pairs of the molecule. When `ForceInput::compute_stress` is true the force call writes the stress, $`\sigma = V^{-1}\,\partial E/\partial \varepsilon`$ in eV/Angstrom<sup>3</sup>.

The pair energy falls as $`r^{-6}`$, so the lattice sum beyond $`r_c`$ falls as $`r_c^{-3}`$. The default cutoff of 150 Angstrom is where doubling it moves the energy of liquid water (the 24-atom cubic and sheared boxes of `D2PotTest`) by less than $`\sqrt{\epsilon}`$ Hartree per atom, the gradient threshold of the s-dftd3 and dftd4 tests:

The images come from the neighbour walk (`nlist::Walk`), which streams every image within the cutoff, so no image list is held. A cutoff that reaches more than `d2::detail::kMaxImagesPerAxis` (256) lattice images along a cell vector throws `std::invalid_argument`: that many images along each of three vectors is already of the order of 10<sup>8</sup> per atom pair, and a count past the range of an `int` would otherwise wrap.

| cutoff (Angstrom) | $`\lvert\Delta E\rvert`$ per atom (Ha) | max $`\lvert\Delta F\rvert`$ (Ha/bohr) |
|----|----|----|
| 37.5 | 5.1e-7 | 2.7e-10 |
| 75 | 6.3e-8 | 2.0e-12 |
| 150 | 7.0e-9 | 4.3e-14 |

The differences are against a 300 Angstrom sum. The forces converge far sooner than the energy, so a relaxation or dynamics that only needs forces can pass a smaller `cutoff`. dftd3's own `-pbc` default ($`\sqrt{9000}`$ bohr, about 50 Angstrom) leaves an energy error near 2e-7 Ha per atom.

#### `rgpot::D2Pot`

``` cpp
explicit D2Pot(D2Config cfg = {});
```

Inputs  
a `rgpot::D2Config`.

Units  
energy in eV, forces in eV/Angstrom, stress in eV/Angstrom<sup>3</sup>.

Outputs  
the D2 energy, forces and stress, periodic or molecular.

Errors  
the errors of `rgpot::D2Config`. The force call throws `std::invalid_argument` when the atomic numbers are missing or one is outside 1 to 86, and when a non-zero cell is singular.

#### `rgpot::D2Pot::config`

``` cpp
[[nodiscard]] const D2Config &config() const noexcept { return cfg_; }
```

Inputs  
none.

Units  
as in `rgpot::D2Config`.

Outputs  
the `rgpot::D2Config` the instance was built with.

Errors  
none.

Two free functions in `rgpot/D2Pot/D2Pot.hpp` expose the parameters. `rgpot::d2_config_for(functional)` returns a `rgpot::D2Config` with the `s6` and `d` dftd3 uses for a `-func` name (`b-lyp`, `b-p`, `b97-d`, `revpbe`, `pbe`, `tpss`, `b3-lyp`, `pbe0`, `pw6b95`, `tpss0`, `b2-plyp`, `b2gp-plyp`, `dsd-blyp`, or the aliases `blyp`, `bp86` and `b3lyp`, in any case) and the default `sr` and `cutoff`; any other name throws `std::invalid_argument`. `rgpot::d2_c6(z)` and `rgpot::d2_r0(z)` return the tabulated C6 (J nm<sup>6</sup> mol<sup>-1</sup>) and R0 (Angstrom) of atomic number `z` and throw `std::invalid_argument` outside 1 to 86.

### CPMD's empirical D2

`rgpot::D2CpmdPot` is the D2 term OpenCPMD adds with `VDW CORRECTION ON` and `EMPIRICAL CORRECTION` / `ALL DFT-D2`, reproduced from the source cpmdc builds against (OpenCPMD 062582b, `vdw` in `src/vdw_utils.mod.F90`, the tables of `empvdwin` in `src/vdwin_utils.mod.F90` and `pbc3` in `src/pbc_utils.mod.F90`). It exists to subtract that term from a CPMD BLYP-D2 run, for example to put `rgpot::D2Pot` or `rgpot::D4Pot` in its place, so it keeps every CPMD detail:

- CPMD's own C6 and R0 tables (Grimme 2006, Table 1, as CPMD types them, boron's C6 of 3.31 included), `convfac` 17.33979 for the C6 and CPMD's bohr, 0.529177210859, for R0, positions and cell, as cpmdc converts them.
- $`R_r = R_0^i + R_0^j`$ with the paper's radii, the damping $`1/(1 + e^{-\alpha (r/R_r - 1)})`$ with $`\alpha = 20`$, and the `S6GRIMME` of CPMD's `set_s6` (BLYP 1.2, B3LYP 1.05, BP86 1.05, TPSS 1.0, PBE 0.75, REVPBE 1.25, PBE0 0.6).
- One image per pair, the one `pbc3` picks: per axis in an orthorhombic cell (off-diagonal box entries exactly zero), the nearest integer fractional shift otherwise, none for an all-zero box. A cell vector of length zero is an open direction, with no image across it. This is CPMD's default single cell (`VAN DER WAALS SUM IN REAL SPACE OVER 1* 1* 1 CELLS`).
- A pair is dropped when $`\lvert\alpha(r/R_r-1)\rvert\ge\frac{1}{\mathrm{vdweps}}`$, so at $`r \ge 6 R_r`$ by default, and below 0.01 bohr; elements 87 to 99 give nothing.

The results go back to eV with rgpot's units, as cpmdc and `rgpot::CPMDPot` convert CPMD's, so the term cancels a CPMD run's to the last bits; `D2CpmdPotTest` matches OpenCPMD's own D2 energy and forces to 100 eps Ha and sqrt(eps) Ha/bohr on water and methane in cubic, orthorhombic and triclinic cells.

The minimum image has a cusp. When a pair crosses half a cell the image on the other side takes over: the energy is continuous, but the force on the pair changes sign, and the 6 $`R_r`$ truncation adds a step in the energy wherever a pair crosses it. A geometry optimisation or dynamics in a cell under twice the truncation radius sees both. `rgpot::D2Pot` sums every image within its cutoff and has neither, so for anything but undoing CPMD's term use it instead.

#### `rgpot::D2CpmdPot`

``` cpp
explicit D2CpmdPot(D2CpmdConfig cfg = {});
```

Inputs  
a `rgpot::D2CpmdConfig`.

Units  
energy in eV, forces in eV/Angstrom, stress in eV/Angstrom<sup>3</sup>.

Outputs  
CPMD's empirical D2 energy, forces and stress.

Errors  
the errors of `rgpot::D2CpmdConfig`. The force call throws `std::invalid_argument` when the atomic numbers are missing or one is outside 1 to 99, when a position is not finite, and when a non-zero cell is singular.

#### `rgpot::D2CpmdPot::config`

``` cpp
[[nodiscard]] const D2CpmdConfig &config() const noexcept { return cfg_; }
```

Inputs  
none.

Units  
none.

Outputs  
the `rgpot::D2CpmdConfig` the instance was built with.

Errors  
none.

`rgpot::d2_cpmd_config_for(functional)` returns a `rgpot::D2CpmdConfig` with the `s6` CPMD's `set_s6` gives one of the seven names above, in any case, and throws `std::invalid_argument` for any other.

### Dispersion libraries

`rgpot::D3Pot` needs `-Dwith_dftd3=true` and `rgpot::D4Pot` needs `-Dwith_dftd4=true`. Both convert positions to bohr for the library and convert the result back to eV and eV/Angstrom. `D3Pot` needs a non-null cell and evaluates the molecule without periodicity. It publishes the Cauchy stress when `ForceInput::compute_stress` is set and the cell volume is positive. `D4Pot` reads the box only when `D4Config::periodic` is set, so a molecule may come with a null box and dftd4 then receives no lattice. A periodic config passes that box to dftd4 as a 3D lattice. A null box, or a box whose volume is not positive, throws `std::invalid_argument`. A cell vector of length zero is refused too, because the charges come from an Ewald sum, which has no open direction. `D4Pot` publishes the Cauchy stress from the dftd4 virial only when `periodic` is set and `ForceInput::compute_stress` is set, and divides that virial by the cell volume. dftd4 cuts the pair, three-body and coordination sums off at 60, 40 and 30 bohr without smoothing, so a periodic energy steps when a strain carries an image pair across one of them. The structure is built on the first call and rebuilt when the atom count or any atomic number changes; other calls only update the positions and the cell.

#### `rgpot::D3Pot`

``` cpp
D3Pot();
explicit D3Pot(const D3Config &config);
```

Inputs  
a `rgpot::D3Config`.

Units  
energy in eV, forces in eV/Angstrom.

Outputs  
Grimme DFT-D3 dispersion through the s-dftd3 C API. Parameter source: Grimme, Antony, Ehrlich and Krieg, J. Chem. Phys. 132, 154104 (2010), <doi:10.1063/1.3382344>. The default is rational damping, the `pbe` parameters and the three-body term. `D3PotTest` checks the energy against the s-dftd3 C API.

Errors  
the errors of `rgpot::D3Config`. The force call throws `std::runtime_error` with the s-dftd3 message when building the structure or model, updating it, or computing the dispersion fails.

#### `rgpot::D3Pot::config`

``` cpp
[[nodiscard]] const D3Config &config() const noexcept;
```

Inputs  
none.

Units  
none.

Outputs  
the `rgpot::D3Config` the instance was built with.

Errors  
none.

#### `rgpot::D3Pot::paramsKey`

``` cpp
[[nodiscard]] uint64_t paramsKey() const noexcept override;
```

Inputs  
none.

Units  
none.

Outputs  
a 64-bit FNV-1a hash of the damping, the functional and the three-body flag. Instances that differ in one of these values get different result-cache keys.

Errors  
none.

#### `rgpot::D4Pot`

``` cpp
D4Pot();
explicit D4Pot(const D4Config &config);
```

Inputs  
a `rgpot::D4Config`; the damping is always rational, with the parameters dftd4 tabulates for the functional.

Units  
energy in eV, forces in eV/Angstrom, stress in eV/Angstrom<sup>3</sup>.

Outputs  
Grimme DFT-D4 dispersion through the dftd4 C API. `caps()` reports `periodic` and `stress` when `periodic` is set. The call publishes the stress only when `periodic` is set and `ForceInput::compute_stress` is set. Parameter source: Caldeweyher et al., J. Chem. Phys. 150, 154122 (2019), <doi:10.1063/1.5090222>. The default is rational damping, the `pbe` parameters, charge 0, the many-body term and a molecule without periodicity. `D4PotTest` checks a fresh call against a reused structure.

Errors  
the errors of `rgpot::D4Config`. A periodic force call throws `std::invalid_argument` for a null box or a box of zero volume. The force call throws `std::runtime_error` with the dftd4 message when building the structure or model, updating it, or computing the dispersion fails.

Tests  
`CppCore/tests/D4BlypTest.cc` compares BLYP against the dftd4 program (4.2.0, `dftd4 coord --func blyp --grad`) on a water dimer, benzene and an eight-water box in a cubic and a sheared cell: energies within 100 eps Ha, gradients within sqrt(eps) Ha/bohr and virials within sqrt(eps) Ha/bohr times the cube root of the cell volume. `scripts/regen_d4_references.py` writes the references.

#### `rgpot::D4Pot::config`

``` cpp
[[nodiscard]] const D4Config &config() const noexcept;
```

Inputs  
none.

Units  
`charge` in elementary charges.

Outputs  
the `rgpot::D4Config` the instance was built with.

Errors  
none.

#### `rgpot::D4Pot::paramsKey`

``` cpp
[[nodiscard]] uint64_t paramsKey() const noexcept override;
```

Inputs  
none.

Units  
none.

Outputs  
an FNV-1a digest over the D4 functional key, charge, ATM switch and periodic switch. The result separates cache entries for distinct D4 parameter sets.

Errors  
none.

### Expression of potentials

#### `rgpot::ExprPot`

``` cpp
ExprPot(std::string expression, std::vector<Term> terms);
```

Inputs  
`expression`, a Lepton expression over the term names; `terms`, pairs of a name and a `std::unique_ptr<PotentialBase>` child.

Units  
each name stands for its child's energy in eV. The energy is the value of the expression, and the forces are the sum of each child's forces times the derivative of the expression with respect to that child's energy.

Outputs  
a potential whose energy is f(E<sub>0</sub>, E<sub>1</sub>, …) over the children. The expression and each derivative are compiled once in the constructor. The variance is the sum of each child's variance times the square of its derivative, or 0 when any child variance is not finite. `caps()` is the least reentrant of the children, periodic only when every child is. The force call stores `has_stress` 0 and a zero tensor.

Errors  
the constructor throws `std::invalid_argument` for an empty expression, zero terms, a name that is not a Lepton identifier, a duplicate name, a null child, a parse, compile or differentiation failure, a term name the expression does not use, and an identifier in the expression that is not a term name.

This class is built with `-Dwith_expr=true`.

#### `rgpot::ExprPot::expression`

``` cpp
[[nodiscard]] const std::string &expression() const noexcept;
```

Inputs  
none.

Units  
none.

Outputs  
the expression string given to the constructor.

Errors  
none.

#### `rgpot::ExprPot::size`

``` cpp
[[nodiscard]] std::size_t size() const noexcept;
```

Inputs  
none.

Units  
none.

Outputs  
the number of named child potentials.

Errors  
none.

#### `rgpot::ExprPot::child`

``` cpp
[[nodiscard]] const PotentialBase *child(std::size_t i) const noexcept;
```

Inputs  
`index`, a child index.

Units  
none.

Outputs  
the child potential owned by the expression, or null when `index` is out of range.

Errors  
none.

#### `rgpot::ExprPot::dEnergyDTerm`

``` cpp
[[nodiscard]] double dEnergyDTerm(const std::string &name) const;
```

Inputs  
`name`, a term name.

Units  
none; the derivative of eV by eV.

Outputs  
the derivative of the expression with respect to that term, evaluated at the child energies of the last force call. Before any force call the child energies are 0.

Errors  
throws `std::invalid_argument` when `name` is not a term.

#### Term names and constructor failures

How to compose terms is in [Compose potentials with ExprPot](../howto/exprpot.md).

A term name must be a Lepton identifier: an ASCII letter or underscore first, then ASCII letters, digits, or underscores. `lj`, `morse`, and `d3` are valid. `1lj`, `lj-x`, and `lj.x` are not.

The constructor throws `std::invalid_argument` before any force call when:

- the expression is empty or blank
- there are zero terms
- a name is not a Lepton identifier
- a name is duplicated
- a child pointer is null
- Lepton cannot parse or compile the expression
- a supplied name is missing from the expression
- an identifier in the expression has no child
- `ParsedExpression::differentiate(name)` fails

Python raises `ValueError` with the same message.

### Weighted sums

#### `rgpot::SumPot`

``` cpp
SumPot();
```

Inputs  
none; terms are added with `add`. Each term is a `rgpot::SumTerm`: `name` (the label in the record and the log), `weight` (any finite value, the sign allowed, default 1) and `enabled` (default true).

Units  
the sum keeps the units of its terms: eV, eV/Angstrom and eV/Angstrom<sup>3</sup>.

Outputs  
E = sum of weight times energy over the enabled terms, and the same weights on the forces and the stress; the variance takes the square of each weight. A disabled term is not evaluated. The stress is the weighted sum when every evaluated term reports one, and `has_stress` is 0 otherwise or when no term ran. A term that publishes because its own config stress flag is set counts, including when the sum's call left `compute_stress` false. An empty sum, or one whose terms are all disabled, gives zero energy and forces. `caps()` intersects the enabled terms: periodic only when every one has it, stress only when at least one term is enabled and every one has it, per-image instances and group collectives when any one needs them, never batched, and a reentrancy that is the weakest of the terms and `PerInstance`, because the component record belongs to the instance. Setting `RGPOT_SUM_LOG` to anything but empty or `0` writes one line per term and call, and a total, to standard error.

Errors  
a term that throws stops the call; the exception reaches the caller unchanged after a line naming the term is logged, so a failing child's status (a NumericalError, a refused geometry) is the sum's status.

#### `rgpot::SumPot::add`

``` cpp
void add(std::unique_ptr<PotentialBase> term);
void add(SumTerm spec, std::unique_ptr<PotentialBase> term);
```

Inputs  
`term`, a potential the sum takes ownership of; `spec`, its name, weight and switch. The first form names the term `term<i>` with weight 1, enabled.

Units  
`weight` has no unit.

Outputs  
appends the term. A disabled `spec` may come with a null `term`: the term is recorded, shows in the component record, and is never built, so switching off a DFT engine term does not load the engine.

Errors  
throws `std::invalid_argument` for a null `term` on an enabled term and for a weight that is not finite.

#### `rgpot::SumPot::setEnabled`

``` cpp
void setEnabled(std::size_t index, bool enabled);
```

Inputs  
`index`, a term index; `enabled`, its new switch.

Units  
none.

Outputs  
switches the term on or off for the following calls.

Errors  
throws `std::out_of_range` for an index past the last term and `std::logic_error` when enabling a term that was added without a potential.

#### `rgpot::SumPot::setWeight`

``` cpp
void setWeight(std::size_t index, double weight);
```

Inputs  
`index`, a term index; `weight`, its new weight.

Units  
none.

Outputs  
the weight of the following calls.

Errors  
throws `std::out_of_range` for an index past the last term and `std::invalid_argument` for a weight that is not finite.

#### `rgpot::SumPot::size`

``` cpp
[[nodiscard]] std::size_t size() const noexcept;
```

Inputs  
none.

Units  
none.

Outputs  
the number of terms, enabled or not.

Errors  
none.

#### `rgpot::SumPot::term`

``` cpp
[[nodiscard]] const SumTerm &term(std::size_t index) const;
```

Inputs  
`index`, a term index.

Units  
none.

Outputs  
the name, weight and switch of that term.

Errors  
throws `std::out_of_range` for an index past the last term.

#### `rgpot::SumPot::child`

``` cpp
[[nodiscard]] PotentialBase *child(std::size_t index) const;
```

Inputs  
`index`, a term index.

Units  
none.

Outputs  
the potential of that term, owned by the sum, or null for a term added disabled without one.

Errors  
throws `std::out_of_range` for an index past the last term.

#### `rgpot::SumPot::lastComponents`

``` cpp
[[nodiscard]] const std::vector<SumComponent> &lastComponents() const noexcept;
```

Inputs  
none.

Units  
`energy` in eV, `forces` in eV/Angstrom (3 per atom), `stress` in eV/Angstrom<sup>3</sup> row-major, each the term's own value before its weight.

Outputs  
one `rgpot::SumComponent` per term in the order they were added, from the last force call on this instance: `name`, `weight`, `enabled`, `evaluated` (false for a disabled term and before the first call), `energy`, `forces` (empty when not evaluated), `variance`, `has_stress` and `stress`. A call that throws keeps the record of the last successful call.

Errors  
none.

#### `rgpot::SumPot::setLogSink`

``` cpp
void setLogSink(LogSink sink);
```

Inputs  
`sink`, a `std::function<void(std::string_view)>`.

Units  
the lines give energies in eV and the largest force component in eV/Angstrom.

Outputs  
the per-term lines go to `sink` instead of standard error, whether or not `RGPOT_SUM_LOG` is set: `rgpot sum: NAME weight=W energy=E eV fmax=F eV/A stress=0|1`, `rgpot sum: NAME disabled`, `rgpot sum: NAME failed: WHAT` and `rgpot sum: total energy=E eV`. An empty sink restores the default.

Errors  
none.

#### `rgpot::SumPot::paramsKey`

``` cpp
[[nodiscard]] uint64_t paramsKey() const noexcept override;
```

Inputs  
none.

Units  
none.

Outputs  
a hash of every term's name, weight, switch, and its potential's type and `paramsKey`, so a cache entry is not reused across a change of any of them.

Errors  
none.

### Long-range summands

These classes are in namespace `rgpot::lr` and are built with `-Dwith_long_range=true`. Each one owns a `DualList`, a pair list with a short and a long cutoff, until `setNeighbours` replaces it. Periodic lists include every image inside the cutoff, including one canonical half of an atom's interactions with its own images. The cutoff may exceed the shortest lattice vector, including for a triclinic cell.

#### `rgpot::lr::CoulombPot`

``` cpp
CoulombPot(CoulombConfig cfg, std::shared_ptr<ChargeSource> charges,
           std::shared_ptr<ChargeResponse> response = nullptr);
```

Inputs  
a `rgpot::lr::CoulombConfig`; `charges` gives the per-atom charges and the net charge each call; `response`, when not null, adds the chain rule for charges that depend on positions.

Units  
charges in elementary charges; energy in eV, forces in eV/Angstrom, stress in eV/Angstrom<sup>3</sup>.

Outputs  
electrostatics: Ewald with a conducting boundary, smooth particle-mesh Ewald, or the damped shifted force in the gas phase. `DSF` sums the pairs inside the cutoff without periodic images. A call writes the stress when `ForceInput::compute_stress` is true and the cell volume is positive. The legacy `stress` flag selects the mesh and the real-space strain path. It does not publish the tensor by itself.

Errors  
the constructor throws `std::invalid_argument` for a null `charges`. The force call throws `std::invalid_argument` in the cases of `rgpot::lr::CoulombConfig`, when a charge, the net charge or a position is not finite, and when the charges do not sum to the net charge within 1e-6 (1 + `|net charge|`). `FixedCharges` throws `std::invalid_argument` when its length does not match the atom count.

#### `rgpot::lr::CoulombPot::neighbours`

``` cpp
[[nodiscard]] const DualList &neighbours() const;
```

Inputs  
none.

Units  
none.

Outputs  
the pair list the instance uses.

Errors  
none; after `setNeighbours(nullptr)` the call dereferences a null pointer.

#### `rgpot::lr::DispersionPot`

``` cpp
explicit DispersionPot(DispersionConfig cfg, std::shared_ptr<RatioSource> ratios = nullptr,
                       std::shared_ptr<RatioResponse> response = nullptr);
```

Inputs  
a `rgpot::lr::DispersionConfig`; `ratios` gives the Hirshfeld volume ratio and the C6 ratio per atom, and null uses ratio 1 for every atom; `response`, when not null, adds the chain rule for ratios that depend on positions, by central differences of the energy.

Units  
energy in eV, forces in eV/Angstrom, stress in eV/Angstrom<sup>3</sup>.

Outputs  
one dispersion model as an additive potential. `D3BJ` and `D4` need s-dftd3 and dftd4 linked into the build. `MBD` accepts atomic numbers 1 to 102. `QDO` accepts 1 to 86, or 1 to 102 with `qdo_legacy`. A call writes the stress when `ForceInput::compute_stress` is true, the model reports one and the cell volume is positive.

Errors  
the force call throws `std::invalid_argument` for null atomic numbers, for an atomic number outside the model's table, and for MBD parameters that are not positive. It throws `std::runtime_error` when the D3 or D4 library was not linked, when the library reports an error, when the MBD screening matrix is singular and when an MBD eigenvalue is negative. `FixedRatios` throws `std::invalid_argument` when a ratio vector does not match the atom count.

#### `rgpot::lr::NlhPot`

``` cpp
explicit NlhPot(NlhConfig cfg = {});
```

Inputs  
a `rgpot::lr::NlhConfig`.

Units  
energy in eV, forces in eV/Angstrom, stress in eV/Angstrom<sup>3</sup>.

Outputs  
the short-range repulsion of SO3LR, a sum of exponentials times a screened Coulomb term, switched off by `switch_off`. It accepts atomic numbers 1 (H) to 92 (U). The list is always built without periodicity. Fewer than two atoms give zero energy.

Errors  
the errors of `rgpot::lr::NlhConfig`. The force call throws `std::invalid_argument` for null atomic numbers and for an atomic number outside 1 to 92.

#### `rgpot::lr::SumPot`

Inputs  
none to construct. `shareNeighbours` takes one `DualList` shared across long-range terms.

Units  
those of `rgpot::SumPot` (eV, eV/Angstrom, eV<sup>2</sup>).

Outputs  
the weighted sum `rgpot::SumPot` with long-range convenience: `shareNeighbours` calls `setNeighbours(lists)` on every current `CoulombPot`, `DispersionPot` and `NlhPot` term so they reuse one pair list. Non-long-range terms and terms added later keep their own lists unless set.

Errors  
the same as `rgpot::SumPot` and each child term.

### Fortran kernels

These classes are in namespace `rgpot::fortranpots` and are built with `-Dwith_fortran_pots=enabled`. Each has only a default constructor. Each instance owns a Fortran workspace with its own neighbour table, kept between calls. A kernel failure throws `std::runtime_error` with the label of the kernel, the status and the kernel's message. A workspace that cannot be allocated throws `std::bad_alloc` from the constructor. Zero atoms give zero energy and forces. Energy is eV and forces are eV/Angstrom. The porting rules are on [Fortran potentials: porting rules](fortran_potentials.md).

#### `rgpot::fortranpots::CuH2Pot`

Inputs  
none.

Units  
energy in eV, forces in eV/Angstrom.

Outputs  
the EAM potential for copper (29) and hydrogen (1) from eOn, with a cutoff of 6.1 Angstrom. When `ForceInput::compute_stress` is set, the call publishes the Cauchy stress, `sigma = (1/V) dE/dε` in eV/Angstrom<sup>3</sup>. A force-only call stores `has_stress` 0 and a zero tensor.

Errors  
`std::runtime_error` for an atomic number other than 29 or 1, and when two atoms occupy the same position.

The form is the embedded-atom method of Daw and Baskes, Physical Review B 29, 6443 (1984), <doi:10.1103/PhysRevB.29.6443>. The parameters are the eOn set; this tree has no separate paper for that fit. CuH2PotTest requires -2.7114096242662238 eV within 1e-6 for its four-atom cell.

#### `rgpot::fortranpots::EAMAlPot`

Inputs  
none.

Units  
energy in eV, forces in eV/Angstrom, stress in eV/Angstrom<sup>3</sup>.

Outputs  
the double-exponential EAM for aluminium from eOn, with a cutoff of 7.1 Angstrom stored as a single-precision literal. A null species pointer names no element, and the atoms count as aluminium. `forceImpl` writes the Cauchy stress when `ForceInput::compute_stress` is set. A force-only call leaves `has_stress` at 0.

Errors  
`std::invalid_argument` for an atomic number other than 13, and `std::runtime_error` when the kernel or the neighbour table reports a failure.

The form is Daw and Baskes, Physical Review B 29, 6443 (1984), <doi:10.1103/PhysRevB.29.6443>. The parameters are the eOn set. The four-atom `al_fcc` cluster in a 20 Angstrom cube is pinned to the EON r2549 energy -5.217864006173226 eV within 1e-12.

#### `rgpot::fortranpots::EDIPPot`

Inputs  
none.

Units  
energy in eV, forces in eV/Angstrom, stress in eV/Angstrom<sup>3</sup>.

Outputs  
the environment-dependent interatomic potential for silicon, with a cutoff of 3.1213820 Angstrom. A null species pointer names no element, and the atoms count as silicon. `forceImpl` writes the Cauchy stress when `ForceInput::compute_stress` is set. A force-only call leaves `has_stress` at 0.

Errors  
`std::invalid_argument` for an atomic number other than 14, and `std::runtime_error` when the neighbour table reports a failure.

The potential is Bazant, Kaxiras and Justo, Physical Review B 56, 8542-8552 (1997), <doi:10.1103/PhysRevB.56.8542>, with the parameters from Table I of Justo, Bazant, Kaxiras, Bulatov and Yip, Physical Review B 58, 2539-2550 (1998), <doi:10.1103/PhysRevB.58.2539>. Eight silicon atoms in a 20 Angstrom cube give -18.838135390353 eV. The sum in `scripts/validation/image_sums.py`, written from the published form, gives the same value.

#### `rgpot::fortranpots::FeHePot`

Inputs  
none.

Units  
energy in eV, forces in eV/Angstrom, stress in eV/Angstrom<sup>3</sup>.

Outputs  
the iron (26) and helium (2) potential from eOn, with Fe-Fe, Fe-He and He-He pair terms. The neighbour table uses the largest of its cutoffs, 5.4 Angstrom for the He-He pair. `forceImpl` writes the Cauchy stress when `ForceInput::compute_stress` is set. A force-only call leaves `has_stress` at 0.

Errors  
`std::runtime_error` for an atomic number other than 26 or 2.

The iron part is Ackland and coauthors, Journal of Physics: Condensed Matter 16, S2629-S2642 (2004), <doi:10.1088/0953-8984/16/27/003>. A pure helium configuration reduces to an HFD-B dimer: the form is Aziz, McCourt and Wong, Molecular Physics 61, 1487-1511 (1987), <doi:10.1080/00268978700101941>, and the constants are those of Aziz, Janzen and Moldover, Physical Review Letters 74, 1586-1589 (1995), <doi:10.1103/PhysRevLett.74.1586>. Sixteen iron atoms in a 20 Angstrom cube give -43.959747952943 eV. The sum in `scripts/validation/image_sums.py`, written from the published form, gives the same value.

#### `rgpot::fortranpots::LenoskyPot`

Inputs  
none.

Units  
energy in eV, forces in eV/Angstrom, stress in eV/Angstrom<sup>3</sup>.

Outputs  
the Lenosky silicon potential from eOn, with a cutoff of 4.5 Angstrom. A null species pointer names no element, and the atoms count as silicon. `forceImpl` and `forceBatch` write the Cauchy stress when `ForceInput::compute_stress` is set. A force-only call leaves `has_stress` at 0.

Errors  
`std::invalid_argument` for an atomic number other than 14, and `std::runtime_error` when the neighbour table reports a failure.

The potential is Lenosky and coauthors, Modelling and Simulation in Materials Science and Engineering 8, 825-841 (2000), <doi:10.1088/0965-0393/8/6/305>. Eight silicon atoms in a 20 Angstrom cube give -17.284557780254 eV. The sum in `scripts/validation/image_sums.py`, written from the published form, gives the same value.

#### `rgpot::fortranpots::SWPot`

Inputs  
none.

Units  
energy in eV, forces in eV/Angstrom, stress in eV/Angstrom<sup>3</sup>.

Outputs  
Stillinger-Weber silicon with eOn's epsilon, 2.16826 \* 1.06767385 eV, and sigma 2.0951 Angstrom; the cutoff is 1.8 sigma. This is `PotType::SWSi`; `rgpot::StillingerWeberSi` carries the published epsilon. A null species pointer names no element, and the atoms count as silicon. `forceImpl` and the batch call write the stress when `ForceInput::compute_stress` is set.

Errors  
`std::invalid_argument` for an atomic number other than 14, and `std::runtime_error` when the kernel or the neighbour table reports a failure.

The published potential is Stillinger and Weber, Physical Review B 31, 5262 (1985), <doi:10.1103/PhysRevB.31.5262>. This class uses eOn's rescaled epsilon. Eight silicon atoms in a 20 Angstrom cube give -16.204954992709 eV. The sum in `scripts/validation/image_sums.py`, written from the published form, gives the same value.

#### `rgpot::fortranpots::TersoffPot`

Inputs  
none.

Units  
energy in eV, forces in eV/Angstrom.

Outputs  
Tersoff silicon (`PotType::TersoffSi`). A call where every atomic number is 14, or the atomic numbers are null, uses the Fortran gather with a cutoff of 3.0 Angstrom. Any other atomic number sends the call to `rgpot::TersoffSiC`. A call writes the Cauchy stress only when `ForceInput::compute_stress` is set and the cell volume is positive. A zero-atom call with a null box succeeds without stress. `has_stress` stays 0 and the nine entries are zero. A call with no atoms does the same for any box.

Errors  
An all-silicon call with atoms and a null box throws `std::runtime_error` `Tersoff potential failed (status 2): rgpot_neighbors: a required neighbour pointer is null`. An all-silicon call with atoms and a non-finite box or a box of zeros throws `std::runtime_error` `Tersoff potential failed (status 4): rgpot_neighbors: box must be finite, and a periodic box must have positive volume and vectors that are not slanted beyond the precision of a double`. A mixed-species call with atoms and a null box throws `std::invalid_argument` `TersoffSiC: null cell`. A call with atoms and a cell vector of length zero leaves `has_stress` at 0 and the nine entries at zero. A mixed-species call with atoms and a singular skewed cell throws `std::invalid_argument` `periodic cell must be nonsingular`. A mixed-species call with a non-finite cell throws `std::invalid_argument` `periodic cell must be finite`. Other Fortran failures throw `std::runtime_error`, and the remaining `std::invalid_argument` cases of `rgpot::TersoffSiC` apply on that path.

The potential is Tersoff, Physical Review B 39, 5566 (1989), <doi:10.1103/PhysRevB.39.5566>. Eight silicon atoms in a 20 Angstrom cube give -17.440282094239 eV. The sum in `scripts/validation/image_sums.py`, written from the published form, gives the same value.

#### `rgpot::fortranpots::WaterHPot`

Inputs  
none.

Units  
energy in eV, forces in eV/Angstrom.

Outputs  
one hydrogen atom in the field of water molecules, Andersson's potH-H2O surface. Atoms are hydrogen (1) and oxygen (8): whole water molecules followed by the lone H as the last atom. Every site interacts with the lone H at its nearest periodic image; there is no cutoff. The force call stores `has_stress` 0 and a zero tensor.

Errors  
`std::runtime_error` for fewer than 4 atoms, for an atomic number other than 1 or 8, when the last atom is not hydrogen, for no oxygen, when the hydrogens are not two per oxygen plus one, and when an atom coincides with the lone H.

The surface is Andersson, Al-Halabi, Kroes and van Dishoeck, Journal of Chemical Physics 124, 064715 (2006), <doi:10.1063/1.2162901>. No test in this tree pins an absolute energy for this class.
