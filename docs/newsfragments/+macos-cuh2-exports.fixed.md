On macOS, `librgpot_cuh2` of a static CMake build exports only the entry points of the CuH2 potential.
It also exported its private copy of the neighbour lists, which the loader could mix with the one of the host program.
