The MSYS2 MINGW64 and mingw-w64 wine CI jobs build in release mode.
A HessianTest timeout at -O0 is the suspected reason.
NeighbourLayerTest is in that same suspected group. The jobs lose
their -O0 coverage.
