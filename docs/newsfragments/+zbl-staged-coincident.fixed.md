The force stage of `ZBLPot`, which evaluates the neighbour list of a host such as LAMMPS, refuses two atoms on one point and names both.
It left the pair out and returned the energy and forces of the others without an error.
