Setting RGPOT_HOST_RELEASE to 1 makes librgpot_gromacs report
CP2K version 2026.1 from cp2k_get_version.
GROMACS main then logs enabled (CP2K version 2026.1) on its
CP2K support line.
The default text stays rgpot followed by the project version.
A lib-MPI build of that main does not require MPI_THREAD_MULTIPLE
for disabled or for enabled (CP2K version 2026.1).
It requires MPI_THREAD_MULTIPLE for unrecognized text, for
2026.2 (Development Version), for 2026.2.1 (Development Version),
for 2026.1-dev, for a major of 2027 or later, and for 2026 with a
minor above 2.
The check includes a run of one rank.
Energies in Hartree and forces in Hartree/Bohr stay the same.
The released sources checked, GROMACS 2024.6, 2025.5 and 2026.4,
do not apply that check.
The library still refuses an MPI communicator.
