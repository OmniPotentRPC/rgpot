# GROMACS QM/MM through the CP2K interface

## GROMACS QM/MM through the CP2K interface

The steps are in [GROMACS QM/MM drop-in](../howto/engine-gromacs-qmmm.md), and the input keys and limits are in [GROMACS QM/MM drop-in reference](../reference/gromacs_dropin.md).

GROMACS 2024 to 2026 has three in-process hooks for an external potential.

- QM/MM through libcp2k (`-DGMX_CP2K=ON`) calls a fixed C API, in double precision, every step, and passes the topology elements through a PDB file. Its energy is a GROMACS energy term. It carries no virial: `QMMMForceProvider` adds its forces without a virial contribution.
- NNPot (2025 and later) loads only TorchScript `.pt` models, converts positions to single precision, and also carries no virial.
- PLUMED applies a bias. It carries the virial but keeps the energy out of the GROMACS energy terms.

MiMiC serves CPMD only, and GROMACS has no i-PI client. The libcp2k API is the one that takes any potential without a model format and reports the energy as GROMACS' own, so the drop-in implements it.

GROMACS main logs the reported version on its CP2K support line. `RGPOT_HOST_RELEASE` set to `1` makes that line read `enabled (CP2K version 2026.1)`. A lib-MPI build of that main, compiled with `GMX_LIB_MPI`, checks the line before it creates the force environment, including a run of one rank. `disabled` and `enabled (CP2K version 2026.1)` do not require `MPI_THREAD_MULTIPLE`. Unrecognized text requires `MPI_THREAD_MULTIPLE`, and so does `2026.1-dev`. `2026.2 (Development Version)` requires `MPI_THREAD_MULTIPLE`. The same development marker with a patch component also requires it, so `2026.2.1 (Development Version)` requires `MPI_THREAD_MULTIPLE`. A major of 2027 or later requires `MPI_THREAD_MULTIPLE`, and so does 2026 with a minor above 2. The energy in Hartree and the forces in Hartree/Bohr stay the default values. The released sources checked, GROMACS 2024.6, 2025.5 and 2026.4, do not apply the check.
