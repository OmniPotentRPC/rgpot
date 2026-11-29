<!-- Copyright 2023--present rgpot developers -->
# QMCPACK reference series

`heg_SJ_dmc.s001.scalar.dat` is a diffusion Monte Carlo series written by
QMCPACK for the 14 electron homogeneous electron gas with a Slater-Jastrow
trial function.

| | |
| --- | --- |
| Source repository | https://github.com/QMCPACK/qmcpack |
| Path | `tests/heg/heg_14_gamma/qmc-ref/heg_SJ_dmc.s001.scalar.dat` |
| Commit | `1946e2c7f87ef68c007fe9c5a226edfb48406604` (branch `develop`) |
| SHA-256 of the source file | `2f5c91da97090ab6710d4571e1b878bd38579f0868a980a4c6ea00aa018f7202` |
| Trimming | the header line and the first 32 of 80 data rows, byte for byte |

The energies are in hartree. QMCPACK is distributed under the University of
Illinois/NCSA Open Source License, Copyright (c) 2003 University of Illinois
Board of Trustees; the file is redistributed under that license.

The tests read it twice: `QMCFilesTest.cc` checks the parser and the blocking
estimate against numbers computed independently from the same rows, and
`tests/qmcpack_stub.py` copies it into a run directory in place of a QMCPACK
run.

Reference values, from the 32 rows:

| Quantity | Value |
| --- | --- |
| Equilibration blocks chosen | 1 |
| Weighted mean of `LocalEnergy`, 31 blocks | -1.1103968078553303 |
| Standard error, 31 blocks (level 0) | 2.3140567996479366e-4 |
| Weighted mean, all 32 blocks | -1.110236123186675 |
| Level 0 standard error, all 32 blocks | 2.7573479477129416e-4 |
| Level 2 standard error, all 32 blocks (8 blocks) | 3.590063115613686e-4 |
