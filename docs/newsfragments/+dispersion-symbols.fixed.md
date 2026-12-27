`librgpot` and the composite engine keep the Fortran symbols of a bundled s-dftd3 or dftd4 to themselves on Linux.
Before, a process with a second copy of either library, such as the one in tblite, could bind to the wrong one.
