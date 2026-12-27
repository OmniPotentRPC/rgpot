`QSCPot` refuses two atoms on one point in a cell of at most twice the cutoff, for the energy, the forces and the Hessian-vector product.
It dropped that pair and returned a number without an error, and `densityStage` did the same with the list of a host.
The error now names both atoms, in every cell.
The kernel version moves from 2 to 3, so cached results of the earlier kernel no longer match.
