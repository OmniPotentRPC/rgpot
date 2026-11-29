GROMACS and OpenMM reject a skew cell whose entries are finite and
whose row sum overflows. The message is periodic cell must be
nonsingular, in process and when a native engine is loaded. The gate
accepts scales 1e103, 1e106, 1e120 and 1e200. In process those scales
raise linkcell: singular or non-positive cell and the call does not
return an energy. A loaded native engine raises
rgpot_md_native_force failed. The cell with rows (1e-200, 0, 0),
(0, 0, 1e200) and (0, 1e200, 0) passes the gate. The MinimumImage
constructor rejects it with periodic cell must be nonsingular.
With cutoff 8 and skin 1, atoms at 0 and 2.7, a scale such as 1e20
returns the ordinary-cell energy through the all-pairs walk.
linkcell returns linked-cell mesh is too fine. The unit triangle
still bins at 470 and the mesh is too fine at 471, through 1e20.
The row-shear cell still bins at 2313 and the mesh is too fine at
2314, through 1e20.
An orthorhombic cell of edge 1e8 returns that energy the same way.
