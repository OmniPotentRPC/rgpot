The GROMACS drop-in keeps an isolated QM region (`CELL NONE`) whole in every frame of `mdrun -rerun`.
It placed each atom at the image nearest its position in the frame before, so a region that had moved or turned far between two frames came apart, and its energy and forces were wrong without an error.
