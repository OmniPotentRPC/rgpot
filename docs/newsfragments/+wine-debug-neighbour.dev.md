An unoptimized NeighbourLayerTest checks the complete rows of
every 31st atom of its 8192 atom oracle. The stored list, the
OpenMP gather and the team walks still run on every atom.
Folding every pair exceeded 360 seconds under wine at -O0. An
optimized build still folds every pair.
