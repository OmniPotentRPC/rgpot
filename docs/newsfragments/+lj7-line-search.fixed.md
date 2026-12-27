The LJ7 ground-state tutorial and `tests/ase_vs_anneal.py` relax the
disordered start with ASE's `LBFGSLineSearch`.
Plain `LBFGS` has no line search, and from this start the rounding of the
machine decided where it ended.
The minimum at -12.3029 that the tutorial named had lost an atom.
`LBFGSLineSearch` ends at -15.5331 on every OpenBLAS kernel tried.
The tests check energies, forces and that the cluster is whole, and no
longer the number of steps.
