`TIP4PPot`, `SPCEPot` and `TIP4PPtPot` (`tip4p`, `spce` and `tip4p_pt` of the classical engine) sum every periodic image within the cutoff, in a cell of any shape.
They took one image of each molecule and read the diagonal of the cell only, so energies and forces were wrong without a message in a cell with an edge of at most twice the cutoff and in tilted cells: eight molecules in a cube of 6.35 Angstrom gave -11.430 eV for -2.647 eV with `TIP4PPot` and -8.504 eV for -1.713 eV with `SPCEPot`.
The Lennard-Jones term counts for each two oxygens within the cutoff, also where the centres of the molecules are farther apart.
`TIP4PPtPot` throws `std::invalid_argument` for a cell that its mirror plane does not map onto itself.
