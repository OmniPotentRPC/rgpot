The GROMACS drop-in keeps a QM region longer than half the box whole with `CELL NONE`.
Before, the first step put each atom at the image nearest the first atom, so the far end of a chain ended up on the wrong side and its forces were wrong.
