# Minimum-image wrap C ABI

## Minimum-image wrap C ABI

`CppCore/rgpot/nlist/rgpot_minimage.h` declares two functions, which `librgpot` exports: a wrap and a nearest image. Both call the minimage library, which `librgpot` loads at run time the way it loads linkcell and installs it the same way ([Neighbour list design](../explanation/neighbour-lists.md)): the build needs the header alone, `third_party/minimage/minimage.h`, minimage's own header at the commit `third_party/minimage/PIN` names. The calls go through the operations table of that header. The loader uses no `std::string`, so the Fortran kernels, which reach it through these functions, link it into a static program on MinGW, where the C++20 members of `std::string` would otherwise be defined twice. The loader tries, in order, the path given to `rgpot::nlist::setMinimageLibrary`, the path in `RGPOT_MINIMAGE_LIBRARY`, `libminimage` in the directory that holds `librgpot`, and `libminimage` in the library directory of the prefix rgpot was built for. The first candidate that loads, serves the ABI of those headers (the same major and layout revision), and has lattices, open axes, the wrap and the nearest image serves the rest of the process. `rgpot::nlist::minimageStatus()` returns `abi library=minimage header=M.m.r loaded=M.m.r version=V path=P status=verified`, or throws `std::runtime_error` naming each candidate and why it was not used. Setting `RGPOT_MINIMAGE_REPORT` prints that line to standard error when the library is loaded. The declarations are in `rgpot/nlist/Minimage.hpp`.

The functions do not convert units. Cells and difference vectors share the caller's length unit. `cell9` is nine doubles, the lattice vectors as rows: `ax ay az bx by bz cx cy cz`.

### Callers

The Fortran water-H kernel, `CppCore/rgpot/fortran/rgpot_water_h.f90`, takes its legs from `rgpot_minimage_wrap` in an orthorhombic cell and from `rgpot_minimage_nearest` in a sheared one, or when the wrap returns nonzero. The GROMACS library, `engines/gromacs/rgpot_gromacs.cpp`, keeps the atoms of a `CELL NONE` region whole with `rgpot_minimage_nearest`. Neither needs a minimage library to run. `CppCore/tests/MinimageLoaderTest.cc` checks the loader and both functions.

### Functions

#### `rgpot_minimage_wrap`

``` c
int32_t rgpot_minimage_wrap(const double *cell9, const int32_t *periodic,
                            const double *diffs, size_t n, double *out);
```

Inputs  
`cell9`, the lattice; `periodic`, three ints, nonzero for an axis that folds; and `diffs`, `n` difference vectors as `3 * n` doubles. `out` holds `3 * n` doubles and may be `diffs`.

Units  
`cell9`, `diffs` and `out` share the caller's length unit.

Outputs  
`out` receives each vector with its periodic components folded and its open components unchanged, and the call returns 0. On a diagonal cell, and on a sheared cell periodic on every axis, the fold is minimage's wrap: it rounds the fractional coordinates `H^-1 d` to the nearest image and returns `H` times the remainder. On a diagonal cell that is the minimum image; a negative edge is its length. On a sheared cell a result shorter than half the smallest face width is the minimum image; a longer one may not be. A sheared cell with an open axis has no wrap, and the call takes minimage's nearest image instead.

Errors  
`out` is not written. A positive `MINIMAGE_STATUS_*` code for a cell minimage refuses, `MINIMAGE_STATUS_BAD_CELL` (2) for a singular one; -1 when no minimage library can be loaded; another negative code for a null `cell9` or `periodic`, or a null `diffs` or `out` with `n > 0`.

#### `rgpot_minimage_nearest`

``` c
int32_t rgpot_minimage_nearest(const double *cell9, const int32_t *periodic,
                               const double *diffs, size_t n, double *out);
```

Inputs  
those of `rgpot_minimage_wrap`.

Units  
`cell9`, `diffs` and `out` share the caller's length unit.

Outputs  
`out` receives, for each vector, the shortest one that differs from it by whole lattice vectors of the periodic axes, and the call returns 0. The length does not depend on which vectors span the lattice. A cell and the same lattice with 1000 a added to b give the same lengths up to rounding. Two images of equal length are a tie, and either may be returned. When no minimage library can be loaded the search is `rgpot::nlist::MinimumImage`, which is part of `librgpot`.

Errors  
`out` is not written. A positive `MINIMAGE_STATUS_*` code for a cell without a volume or a vector that is not finite; a negative code for a null `cell9` or `periodic`, or a null `diffs` or `out` with `n > 0`.

### Wrapping a difference vector

``` c
#include <stdio.h>
#include "rgpot/nlist/rgpot_minimage.h"

int main(void) {
  const double cell9[9] = {10.0, 0.0, 0.0, 0.0, 10.0, 0.0, 0.0, 0.0, 10.0};
  const int32_t periodic[3] = {1, 1, 1};
  const double diffs[3] = {26.0, -4.0, 7.0};
  double wrapped[3];
  const int32_t status = rgpot_minimage_wrap(cell9, periodic, diffs, 1, wrapped);
  if (status != 0) {
    fprintf(stderr, "rgpot_minimage_wrap returned %d\n", (int)status);
    return 1;
  }
  printf("%g %g %g\n", wrapped[0], wrapped[1], wrapped[2]);
  return 0;
}
```
