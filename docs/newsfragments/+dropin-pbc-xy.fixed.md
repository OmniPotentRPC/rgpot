The GROMACS drop-in takes `CELL XY` for runs with `pbc = xy` and two walls: the potential is periodic along x and y only.
With the default cell a slab in such a run interacted with its own images along z, without an error, because GROMACS does not tell the library which `pbc` it uses.
