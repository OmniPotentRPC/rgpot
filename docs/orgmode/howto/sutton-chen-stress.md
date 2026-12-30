# Read the stress of a periodic Sutton-Chen cell

## Read the stress of a periodic Sutton-Chen cell

`SuttonChenPot` writes the Cauchy stress when the call sets `ForceInput::compute_stress`, and also when `SuttonChenConfig::stress` is set. The kernel passes that flag as the third argument of `StressAccumulator`, so a force-only call still publishes when the flag is true. This guide asks for the stress on a platinum crystal and reads the pressure. The convention and the checks are in the [Sutton-Chen reference](../reference/sutton_chen.md).

### Set up the potential

Start from a parameter row and make it periodic. Periodic evaluation sums every image within the cutoff, so the cutoff may exceed the cell. While it stays under half the smallest face spacing of the cell, one image of each partner is that sum, and the call uses the stored neighbour list. A periodic configuration with a cutoff that is not positive makes the constructor throw `std::invalid_argument`.

``` cpp
#include "rgpot/SuttonChen/SuttonChenPot.hpp"
#include "rgpot/SuttonChen/SuttonChenScales.hpp"

rgpot::SuttonChenConfig cfg = rgpot::sutton_chen_platinum();
cfg.periodic = true;
cfg.cutoff = 7.5;
const rgpot::SuttonChenPot pot(cfg);
```

### Build a cell

The box is row-major, one lattice vector per row. This cell has four conventional face-centered cubic (fcc) cells along each edge, built at 0.99 of the lattice parameter, so 256 atoms in a compressed crystal.

``` cpp
const double lattice = 0.99 * cfg.a;
const double basis[4][3] = {
    {0.0, 0.0, 0.0}, {0.5, 0.5, 0.0}, {0.5, 0.0, 0.5}, {0.0, 0.5, 0.5}};
std::vector<double> pos;
for (int i = 0; i < 4; ++i)
  for (int j = 0; j < 4; ++j)
    for (int k = 0; k < 4; ++k)
      for (const auto &b : basis) {
        pos.push_back((i + b[0]) * lattice);
        pos.push_back((j + b[1]) * lattice);
        pos.push_back((k + b[2]) * lattice);
      }
const double L = 4 * lattice;
const double box[9] = {L, 0.0, 0.0, 0.0, L, 0.0, 0.0, 0.0, L};
```

The cell edge is 15.52 Angstrom, more than twice the cutoff.

### Call forceImpl and read the tensor

A potential's call operator returns energy, forces and variance only. Call `forceImpl` with a `ForceOut` and a `ForceInput` that requests the stress. A periodic call without a box, or with box vectors in one plane, throws `std::invalid_argument`. One or two rows of zeros leave those axes open.

``` cpp
std::vector<double> forces(pos.size());
rgpot::ForceOut out{};
out.F = forces.data();
rgpot::ForceInput in{pos.size() / 3, pos.data(), nullptr, box};
in.compute_stress = true;
pot.forceImpl(in, &out);

const double gpa = 160.2176634; // eV/Angstrom^3 to GPa
std::printf("energy %.6f eV, has_stress %d\n", out.energy, out.has_stress);
std::printf("sigma_xx %.4f GPa\n", out.stress[0] * gpa);
std::printf("pressure %.4f GPa\n",
            -(out.stress[0] + out.stress[4] + out.stress[8]) / 3.0 * gpa);
```

After the call, `out.has_stress` is 1 when the stress tensor was written. With a request and a cell of zero volume (or a null box on a non-periodic call), the call sets it to 0 and zeroes the tensor. The request is `ForceInput::compute_stress` or `SuttonChenConfig::stress`. With both false, the call sets `has_stress` to 0 and zeroes the tensor.

### What to expect

The three blocks print these lines when they sit in one `main` that also includes `<cstdio>` and `<vector>`.

``` example
energy -1495.168516 eV, has_stress 1
sigma_xx -9.3308 GPa
pressure 9.3308 GPa
```

The crystal is compressed, so the diagonal entries are negative and the pressure is positive. The pressure at the lattice parameter itself falls toward about 0.0015 GPa as the cutoff grows, not toward zero. Sutton and Chen's `c = 34.408` is the zero-pressure value rounded to three decimals, and the reference gives the lattice sum and the table.
