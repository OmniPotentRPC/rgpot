# Stillinger-Weber parameter table

## Stillinger-Weber parameter table

`StillingerWeberPot` (`PotType::StillingerWeber`) evaluates the two-body and three-body potential of Stillinger and Weber, Phys. Rev. B 31, 5262 (1985), <doi:10.1103/PhysRevB.31.5262>, with one row per ordered triplet of atomic numbers. `StillingerWeberSi` remains the fixed 1985 silicon kernel and is not changed by this class. Lengths are Angstrom, energies are eV, forces are eV/Angstrom and the stress is eV/Angstrom<sup>3</sup>. The per-atom virial is in eV.

A row is `center j k epsilon sigma a lambda gamma cos(theta0) A B p q tol`. `center`, `j` and `k` are atomic numbers. The pair between species `i` and `j` uses the row whose second and third atomic numbers are both `j` and whose centre is `i`. Its energy, for a distance `r` inside `a * sigma`, is

`epsilon * A * (B * (sigma/r)^p - (sigma/r)^q) * exp(sigma / (r - a*sigma))`.

The angle at a centre, for one unordered pair of neighbours, is

`lambda * epsilon * g_ij * g_ik * (cos(theta) - cos(theta0))^2`,

where `g_ij = exp(gamma_ij * sigma_ij / (r_ij - a_ij * sigma_ij))` and the screening coefficients are those of the pair row of that bond. `lambda` and `epsilon` and `cos(theta0)` are those of the triplet row. A pair whose reduced gap is not below zero, or is inside the reduced-gap guard of `StillingerWeberSi`, is omitted, as that kernel omits it. A positive `tol` is stored and is not applied, so the pair ends at `a * sigma` rather than at a shorter neighbour cutoff. The neighbour cutoff of the potential is the largest of those pair cutoffs.

Every ordered triplet of the atomic numbers that appear is required. The two pair rows of one species pair must carry the same `epsilon`, `sigma`, `a`, `gamma`, `A`, `B`, `p` and `q`, so the energy does not depend on which atom is stored first. The two triplet rows that differ only by the order of the neighbours must carry the same `lambda`, `epsilon` and `cos(theta0)`. At most 32 atomic numbers may appear. A pair is added while visiting the atom with the lower index. The cell is periodic in each direction and can have any shape and size. A cell with a face spacing of at most twice the neighbour cutoff is summed over every image in range, an atom's own images included. A cell vector of length zero is an open direction. Two atoms on one point throw `std::domain_error` with both atoms. A call with one atomic number in the table may pass a null species pointer. Any other call must pass atomic numbers, and an atomic number with no row throws.

With `three_body` the angle term is evaluated, `locality().full` is set and `locality().reach` is 2. With `three_body` false the angle coefficients are treated as zero, the stored rows are left as given, and `locality().pairwise` is set. The table kernel offers no staged evaluation, so a staged host keeps using `StillingerWeberSi` for silicon. A multi-rank `pair_style rgpot` gathers the cell. A call writes the Cauchy stress when `ForceInput::compute_stress` is true and the cell volume is positive. `sigma = (1/V) dE/dstrain`. `forcePerAtom` splits each pair energy in half and each angle energy in thirds. The per-atom virials sum to `-V sigma`. The neighbour list is cached on the instance, so `caps().reentrancy` is `PerInstance` and `caps().stress` is true.

The host name is `StillingerWeber`. It takes `file`, the path of a table in the column order above, and `threebody`, which is `0` or `1`. `1` is the default. Blank lines and lines whose first non-space character is `#` are dropped. An element token is a symbol in the printed case, or a positive integer. There is no Python class and no `potserv` type name.

On the eight-atom diamond cell of silicon at 5.431 Angstrom, a table built from the `StillingerWeberSi` constants returns the same energy per atom as that kernel, -4.3344783868922141 eV. The test requires the energy, the forces and the stress of the two kernels to agree within 1e-9, including the cell with atom 0 moved by 0.1 Angstrom. The untouched silicon kernel returns the same energy it returned before this class existed.

#### `rgpot::StillingerWeberConfig`

Inputs  
`triplets` (one `Triplet` per ordered triplet of atomic numbers) and `three_body` (evaluate the angle term, default true). A `Triplet` names `center`, `j` and `k`, then `epsilon`, `sigma`, `a`, `lambda`, `gamma`, `cos_theta0`, `A`, `B`, `p`, `q` and `tol`. `fromFile` reads those columns from a text file and sets `three_body` from its argument, which defaults to true.

Units  
`epsilon` in eV, `sigma` in Angstrom, `a`, `lambda`, `gamma`, `A`, `B`, `p`, `q` and `tol` dimensionless, `cos_theta0` a cosine.

Outputs  
the parameters of `rgpot::StillingerWeberPot`.

Errors  
`fromFile` throws `std::invalid_argument` when the file cannot be read, a line is not a triplet, or the file has no rows. A file that cannot be opened or read throws "StillingerWeber: cannot read " followed by the path. The end of the file is not a read failure. A failure before that end throws the same message, so a short read does not return a partial table. `fromStream` reads the same columns from a stream. A stream that cannot be read throws "StillingerWeber: cannot read the table". The constructor throws `std::invalid_argument` for the errors of `rgpot::StillingerWeberPot`.

#### `rgpot::StillingerWeberPot`

``` cpp
explicit StillingerWeberPot(const StillingerWeberConfig &c);
```

Inputs  
a `rgpot::StillingerWeberConfig`.

Units  
energy in eV, forces in eV/Angstrom, stress in eV/Angstrom<sup>3</sup>, per-atom energy and per-atom virial in eV.

Outputs  
the Stillinger-Weber pair and angle energy. A call writes the stress when `ForceInput::compute_stress` is true and the cell volume is positive. `caps().stress` is true and `caps().periodic` is true. `caps().reentrancy` is `PerInstance`.

Errors  
the constructor throws `std::invalid_argument` when the table is empty, a coefficient is not finite, a coefficient that must be non-negative is negative, a cosine is outside \[-1, 1\], a pair row has a sigma or an a that is not positive, an atomic number is not positive, a triplet is repeated, an ordered triplet is missing, the two pair rows of one species pair differ, the two angle rows of one neighbour pair differ, or more than 32 atomic numbers appear. `forceImpl` and `forcePerAtom` throw in this order, and `compute` is the function that checks. A null `ForceOut` throws `std::invalid_argument` "StillingerWeber: null ForceOut". With one or more atoms, a null cell throws "StillingerWeber: null cell". With one or more atoms, a null position pointer or a null force buffer throws "StillingerWeber: null force buffer". More atoms than an `int` can count throws "StillingerWeber: too many atoms". A null species pointer, when the table names more than one atomic number, throws "StillingerWeber: species are required". That species check runs before the position check. An atomic number with no row throws "StillingerWeber: no parameters for atomic number " followed by the number. A non-finite coordinate throws "StillingerWeber: non-finite position". A non-finite image displacement during the neighbour walk throws the same message, after the walk and before the energy check. A non-finite position is refused before any caller buffer is written. A non-finite energy, force, per-atom value or stress component throws `std::domain_error` "StillingerWeber: non-finite energy or force". That throw also leaves every caller buffer as it was passed in.

#### `rgpot::StillingerWeberPot::config`

``` cpp
[[nodiscard]] const StillingerWeberConfig &config() const noexcept;
```

Inputs  
none.

Units  
the units of `rgpot::StillingerWeberConfig`.

Outputs  
the `rgpot::StillingerWeberConfig` the instance was built with, including the `three_body` flag and the rows as supplied.

Errors  
none.
