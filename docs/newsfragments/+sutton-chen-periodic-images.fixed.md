`SuttonChenPot` with `periodic` set, and `rgpot_sutton_chen_energy_forces`, sum every periodic image within the cutoff.
In a cell with a face spacing of at most twice the cutoff they took the nearest image of each partner and left out the images of an atom itself, so energy, forces and stress were wrong without a message: four gold atoms in a cubic 4.08 Angstrom cell with a cutoff of 8 Angstrom gave -0.757 eV for -1.451 eV.
A primitive cell with a zero on its diagonal is a cell as well: one atom in it had no energy, and more atoms were refused.
