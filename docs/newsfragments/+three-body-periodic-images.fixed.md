`StillingerWeberSi`, `StillingerWeberPot` and `TersoffSiC` (`SWSi1985`, `StillingerWeber` and `TersoffSi` in LAMMPS, PLUMED and `rgpot-eval`) sum every periodic image within the cutoff.
In a cell with a face spacing of at most twice the cutoff they took the nearest image of each partner and left out the images of an atom itself, so energy, forces and stress were wrong without a message: two atoms near the sites of the primitive silicon cell gave -2.150 eV for -8.637 eV with `StillingerWeberSi`, and those of silicon carbide -3.910 eV for -12.271 eV with `TersoffSiC`.
`TersoffPot` uses `TersoffSiC` for every cell with carbon.
The Python calculator avoided these errors by tiling such cells, unless `tile_short_cells` was false.
