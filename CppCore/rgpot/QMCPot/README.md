<!-- Copyright 2023--present rgpot developers -->
# QMCPot: QMCPACK through a child process

`QMCPot` writes a QMCPACK deck from the caller's template with the geometry
substituted, runs the configured command in a run directory of its own and
reads the `scalar.dat` of the last series. It returns the weighted mean of
`LocalEnergy`, its standard error from Flyvbjerg-Petersen blocking and the
effective sample count. QMCPACK is neither linked nor loaded, and no install
path is built in: the command is `QMCConfig::command`, an argument vector
whose first entry is a path or a bare name on `PATH`.

No forces are returned: every entry of `ForceOut::F` is a NaN, and over RPC
the reply has `forcesValid = false`. The caller owns the mapping from a
geometry to its orbital file and names it with an orbital key.

The run directory is emptied before each call. The standard streams of the
process go to files there, and an error message carries their tails. The wait
has no time limit. A run that fails, writes no `scalar.dat`, or writes a
series too short for the blocking estimate to reach a plateau throws
`QMCError`.

| File | Role |
| --- | --- |
| `QMCPot.hpp`, `QMCPot.cc` | the `Potential`, the child process and the run directory |
| `QMCFiles.hpp`, `QMCFiles.cc` | deck text, `scalar.dat` parsing, equilibration and blocking, no processes |

Units: the deck receives positions and cell vectors in bohr. QMCPACK reports
hartree; the frontend returns eV using `units.hpp`.

See `docs/orgmode/howto/qmcpack.org` and the QMCPACK section of
`docs/orgmode/reference/cpp_backends.org`.
