`SuttonChenPot` with `periodic` set, and `rgpot_sutton_chen_energy_forces`, sum every periodic image within the cutoff.
In a cell with a face spacing of at most twice the cutoff they took the nearest image of each partner and left out the images of an atom itself, so energy, forces and stress were wrong without a message: four gold atoms near the fcc sites of a cubic 4.08 Angstrom cell gave -10.186 eV for -15.073 eV with a cutoff of 8 Angstrom.
A primitive cell with a zero on its diagonal is a cell as well: one atom in it had no energy, and more atoms were refused.
