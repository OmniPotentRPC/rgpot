# LAMMPS pair style equivalents

## LAMMPS pair style equivalents

These are the rgpot potentials that evaluate the same function as a native LAMMPS pair style, and the conventions that remain. Tag stable<sub>30Sep2026update1</sub> reports package version 2026.9.30.1 from get<sub>lammpsversion</sub> in the LAMMPS CMake utilities. Lengths are Angstrom and energies are eV. The stress rgpot returns is the derivative of the energy with respect to strain, divided by the volume, stored row major. LAMMPS reports the pressure of the virial. The Cauchy stress is that pressure, negated, divided by `nktv2p`. `scripts/lammps_parity_params.py` reprints that version and the parameter relatives in the Stillinger-Weber, EDIP and Tersoff sections. It reads the Fortran defaults, the Si entry, the silicon-carbon file and the version header stored beside the frozen cell, and the columns of `TersoffSiC.cc`.

### Lennard-Jones

`LJPot` (`PotType::LJ`) matches `pair_style lj/cut` with `pair_modify shift yes`. `u0` is epsilon and `psi` is sigma. A switch width of zero is that shifted truncation. A positive switch width applies a quintic switch. `lj/cut` keeps the hard cutoff. The default LAMMPS shift is off, so a file that omits `pair_modify shift yes` is a different function. `LJClusterPot` (`PotType::LJCluster`) is the same shifted form on free boundaries. Pair vectors are not folded. A requested stress is the Cartesian pair virial over a positive cell volume. On a free cluster the virial implied by the forces is the quantity compared with the LAMMPS virial. The potential has one parameter set, so there is no cross term. `CppCore/tests/data/lammps_parity/lj_bulk.ref` stores one cell with the LAMMPS commands beside the energy, the forces and the stress. `LammpsParityTest` replays that file and does not link LAMMPS. The `natoms` line has to equal the number of atoms in the cell.

### Morse

`MorsePot` (`PotType::Morse`) matches `pair_style morse` with `pair_modify shift yes`. `De`, `a` and `re` are `D0`, `alpha` and `r0`. The potential has one parameter set.

### ZBL

`ZBLPot` (`PotType::ZBL`) matches `pair_style zbl`. The inner and outer cutoffs are `cut_inner` and `cut_global`. The prefactor is `kQQR2E`, the LAMMPS metal constant. The kernel uses free boundaries: it evaluates the coordinates it is given. A periodic cell whose images fall inside the cutoff is a different sum. `pair_coeff` carries the nuclear charge of each type in the pair.

### Tabulated EAM

`EAMTablePot` (`PotType::EAMTable`) reads the three LAMMPS file formats. A funcfl file matches `pair_style eam`. A setfl file matches `pair_style eam/alloy`. A Finnis-Sinclair file matches `pair_style eam/fs`. The stress is written when the configuration asks for it. The species follow atomic number. The setfl and Finnis-Sinclair coefficient lines name the elements in type order.

### Sutton-Chen

`SuttonChenPot` (`PotType::SuttonChen`) has no native pair style. It matches `pair_style eam/fs` fed a generated table. The embedding function is minus epsilon times c times the square root of rho, the density is (a/r) to the m, and r times phi is r times epsilon times (a/r) to the n. LAMMPS fits a cubic spline to that table. The analytic kernel is unchanged. The stress is written when the configuration asks for it.

### Stillinger-Weber

`StillingerWeberSi` (`PotType::SWSi1985`) matches `pair_style sw` with the published constants. Its epsilon is `kEpsilon` in `SWSi.hpp`. `SWPot` (`PotType::SWSi`) stores epsilon as the product of 2.16826 and 1.06767385. The seven-decimal print 2.3149945 is smaller than that product. The relative difference, the print minus the product, divided by the product, is -8.6436490379152340e-10. A file that uses the print is a smaller energy scale than a file that uses the product. The silicon file shipped with LAMMPS uses its own epsilon, and energy, forces and stress scale by the ratio of the two epsilons. The Fortran source stores the product on the epsilon line.

### Tersoff

`TersoffSiC` (`PotType::TersoffSi`) matches `pair_style tersoff`, the analytic style. `tersoff/table` is a separate style. Lambda is an arithmetic mean, A is a geometric mean, B is chi times a geometric mean, and the inner and outer cutoffs are geometric means. The angular parameters come from the first species of the triplet. The two-body parameters come from the bonded pair. The cutoff of the third atom comes from the pair of the first and third species, which is the LAMMPS column layout. The unlike two-body rows of the shipped `SiC.tersoff`, copied beside the frozen cell from `potentials/SiC.tersoff` at that tag, print lambda1 and lambda2 equal to the arithmetic means of the kernel columns. They print A 1597.3111, equal to the geometric mean of the kernel A columns rounded to the decimals that print uses. The relative of that print to the unrounded mean, the print minus the mean, divided by the mean, is -2.5440276929390227e-8. They print B 395.126. That print is not the kernel mix, chi times the square root of the kernel silicon and carbon B, rounded to the decimals it uses. The relative of the print to that mix is -4.8309977270599116e-5. The carbon row of the same file prints B 346.7. The mixed print is not chi times the square root of the kernel silicon B and that carbon B, rounded to the same decimals. The relative of the mixed print to that mix is 9.3723330668331952e-6. Those rows print R 2.36 and D 0.15. The kernel takes geometric means of the inner cutoffs and of the outer cutoffs separately. R and D are that pair written as a midpoint and a half-width, and the printed values are those means rounded to the decimals the file uses, a coarser print. The relative of the printed R to the unrounded midpoint is 1.1621863747008321e-3. The relative of the printed D to the unrounded half-width is -1.7808156644356889e-2. `TersoffPot` on all silicon uses the same pure silicon kernel, and it writes the stress. The silicon row of that file prints lambda2 1.73222. The kernel stores 1.7322. The carbon row prints B 346.7. The kernel stores the erratum value 346.74.

### EDIP

`EDIPPot` (`PotType::EDIP`) matches `pair_style edip` for one element. The Fortran pair term is cap<sub>a</sub> times the exponential times (cap<sub>b</sub> over r) to the rh, so the power-law prefactor is cap<sub>a</sub> times cap<sub>b</sub> to the rh. The shipped Si entry stores A, B and rho, and the LAMMPS pair term is A times the exponential times (B over r) to the rho, so its prefactor is A times B to the rho. A and B are not cap<sub>a</sub> and cap<sub>b</sub>. Shipped A compared with cap<sub>a</sub> times palp, as A minus that product, divided by that product, differs by -6.2247710856064576e-9. The two power-law prefactors, shipped minus Fortran, divided by the Fortran value, differ by -3.6865524010676105e-8. The shipped eta and the Fortran delta divided by qo differ by 5.5009094516306779e-8 on that same definition. The other written fields of that Si entry match the Fortran defaults, including the coordination cutoff against Fortran b. A dimer at 2.35 Angstrom sits inside the inner coordination cutoff, so the coordination is one. The shipped two-body energy minus the Fortran two-body energy, divided by the Fortran energy, is 3.7678296682748463e-8. The magnitude of that relative is smaller than the eta relative and larger than the power-law prefactor relative. The kernel writes the Cauchy stress when the call asks for it. The comparison above is the two-body energy of a dimer. The style accepts one element. LAMMPS tabulates the radial pair functions and interpolates them.

### MEAM

`MEAMPot` (`PotType::MEAM`) matches `pair_style meam`. The stress is written when the configuration asks for it. The `Cmax` reach is the one in :doc:\`meam\`.

### Gupta

`rgpot_gupta` matches `pair_style smatb` when the polynomial switch is inactive, so the inner and outer cutoffs lie beyond every pair. There is no mixing rule. Each species pair has its own coefficients, and `newton pair` is on. The kernel reads no cell and applies no cutoff. A periodic crystal, where LAMMPS adds images inside the cutoff, is a different sum. `rgpot_gupta` is not a `PotType`. The arrays and the call are in :doc:\`gupta\`.

### Damped shifted force

The DSF real space of the Coulomb potential (`PotType::LrCoulomb`) matches `pair_style coul/dsf` on an open cell. The kernel publishes stress only on request and for a positive cell volume. The rgpot self term is the one in :doc:\`../howto/potentials-composite\`. LAMMPS tallies a self energy that uses half of `e_shift`. `pair_coul_dsf.cpp` at that tag sets `f_shift` to the derivative, at the cutoff, of erfc(alpha times the separation) over the separation. `e_shift` is erfc(alpha times the cutoff) over the cutoff minus `f_shift` times the cutoff. `Electro.cc` sets `e_shift` to erfc(alpha times the cutoff) over the cutoff. The missing piece is minus `f_shift` times the cutoff. It depends on alpha and the cutoff. The offset scales with the squared charges and the Coulomb prefactor, and it does not change the forces. Forces still differ where LAMMPS uses its rational approximation to the complementary error function, and where the prefactors differ. The Coulomb prefactor `kKe` is a Hartree times a Bohr radius. LAMMPS metal units use `qqrd2e`. A periodic cell is a different sum, because the kernel omits images.

### Ewald

The Ewald sum matches `pair_style coul/long` with `kspace_style ewald` at the same screening parameter. The smooth particle mesh sum is a different method from `kspace_style pppm`.

### Buckingham

`BuckinghamPot` (`PotType::Buckingham`) matches `pair_style buck`. The pair energy is `A exp(-r/rho) - C/r^6` inside the cutoff. With the shift set, the pair energy subtracts its value at the cutoff, and the force stays the derivative of the unshifted pair. The kernel writes the stress when the call asks for it and the cell volume is positive.

### Born

`BornPot` (`PotType::Born`) matches `pair_style born`. The pair energy is `A exp((sigma - r) / rho) - C/r^6 + D/r^8` inside the cutoff. Coulomb is a separate potential. With the shift set, the pair energy subtracts its value at the cutoff, and the force stays the derivative of the unshifted pair. The kernel writes the stress when the call asks for it and the cell volume is positive.

### Styles without a counterpart

Every other `PotType` in `CppCore/rgpot/pot_types.hpp` is named in this section or in a section above. `UNKNOWN` is not a potential. `EMTPot` (`PotType::EMT`), `EAMPot` (`PotType::EAMCell`, the cell-list embedded-atom potential), `EAMAlPot` (`PotType::EAMAl`), `LenoskyPot` (`PotType::LenoskySi`), `FeHePot` (`PotType::FeHe`) and `CuH2Pot` (`PotType::CuH2`) have no LAMMPS pair style. `LammpsPot` (`PotType::Lammps`), `GromacsPot` (`PotType::Gromacs`) and `OpenMMPot` (`PotType::OpenMM`) are the in-process shifted Lennard-Jones potentials of those engines. They are not native pair styles. `GromacsPot` and `OpenMMPot` store nanometres and kilojoules per mole. `WaterHPot` (`PotType::WaterH`) is Andersson's potH-H2O surface for one extra hydrogen. Its kernel sums independent radial legs and has no intramolecular term, so it is not a flexible water model. `TIP4PPot` (`PotType::TIP4P`), `SPCEPot` (`PotType::SPCE`) and `TIP4PPtPot` (`PotType::TIP4PPt`) are the flexible water models. Their intramolecular term is the CCL potential. `D2Pot` (`PotType::D2`), `D2CpmdPot` (`PotType::D2Cpmd`), `D3Pot` (`PotType::D3`), `D4Pot` (`PotType::D4`) and `DispersionPot` (`PotType::LrDispersion`) are dispersion models. They call their own libraries rather than `pair_style dispersion/d3`. `NlhPot` (`PotType::LrNlh`), `SumPot` (`PotType::LrSum`), `ExprPot` (`PotType::Expr`), `CBEPot` (`PotType::CBE`), `IPIPot` (`PotType::IPI`) and `EnginePot` (`PotType::Engine`) are composition, socket or engine interfaces. `EckartPot` (`PotType::Eckart`), `MullerBrownPot` (`PotType::MullerBrown`), `ModifiedMullerBrownPot` (`PotType::ModifiedMullerBrown`), `LepsPot` (`PotType::LepsHH2`, `PotType::LepsHCl2`, `PotType::LepsFH2` and `PotType::LepsCollinear`), `DoubleWellPot` (`PotType::DoubleWell`) and `CoupledProtonWellPot` (`PotType::CoupledProtonWell`) are model potentials with no LAMMPS pair style. `XTBPot` (`PotType::XTB`), `TBLitePot` (`PotType::TBLite`), `MetatomicPot` (`PotType::Metatomic`), `UmaPot` (`PotType::Uma`), `SkalaPot` (`PotType::Skala`), `NWChemPot` (`PotType::NWChem`), `CPMDPot` (`PotType::CPMD`), `CP2KPot` (`PotType::CP2K`), `MOPACPot` (`PotType::MOPAC`), `ORCAPot` (`PotType::ORCA`), `ORCACPot` (`PotType::ORCAC`), `QMCPot` (`PotType::QMC`) and `GPRPot` (`PotType::GPR`) are quantum or machine-learning backends.
