Two atoms on one point are an error in every potential, and the error names both atoms.
Morse, Stillinger-Weber, Tersoff, Sutton-Chen, tabulated EAM, MEAM, ZBL, D2, the Fortran kernels, SPC/E water and the long-range potentials left such a pair out and returned the energy of the others.
The EAM potential returned an arbitrary energy in a cell wider than its cutoff, and TIP4P and the cluster Lennard-Jones returned NaN or infinity.
They now throw `std::domain_error`, `rgpot.NumericalError` in Python, as Lennard-Jones, Buckingham, Born, Mie and EMT did already.
An atom that sits on a lattice image of another is refused as well: its separation was the rounding error of the coordinates, and the energy was arbitrary, such as 7107 eV with Morse.
