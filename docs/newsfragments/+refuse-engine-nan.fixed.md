The LAMMPS, GROMACS and OpenMM potentials refuse an engine's energy or force that is not finite.
OpenMM returns a NaN and no error for two atoms on one point, and rgpot passed it on as a result.
