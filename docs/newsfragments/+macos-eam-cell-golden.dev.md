EAMCellPotTest is compiled with contraction off, the same way
as the EAM library. The recorded triclinic energy and force
hash stay in the comparison, and a stress request must match
the force-only result. On Apple clang the general triclinic
cell was 9 ulps and one force hash away, and the positions
are a product in the test.
