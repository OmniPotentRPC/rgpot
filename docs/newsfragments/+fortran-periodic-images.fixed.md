The Fortran potentials `SWPot`, `EDIPPot`, `LenoskyPot`, `TersoffPot` for silicon, `EAMAlPot`, `CuH2Pot` and `FeHePot` sum every periodic image inside the cutoff.
In a cell with an edge shorter than the cutoff they left out the images of an atom itself, so energy, forces and stress were wrong without a message: four copper atoms in a cubic 3.615 Angstrom cell gave -13.129 eV for -14.112 eV.
In a cell below twice the cutoff the forces of `SWPot` and `LenoskyPot`, and the energy and forces of `EDIPPot`, missed the triplets that end on two images of one atom.
`EDIPPot` accepts cells thinner than its cutoff.
The Python calculator avoided these errors by tiling such cells, unless `tile_short_cells` was false.
