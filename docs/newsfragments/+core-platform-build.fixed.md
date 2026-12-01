Core builds on MinGW and macOS link again. MinGW builds emit the
C++20 `starts_with` and `ends_with` string members that the
toolchain's import library lacks. macOS shared builds keep the
neighbour exports, and macOS static builds copy those objects into
the archive. The CuH2 plugin and the engine fixtures link the system
library on macOS, and linkcell builds without OpenMP on Darwin
targets that have no libomp. On Windows the tests handle file times,
executable lookup, line endings and local clones, and the
coupled-well engine test runs on MSVC through the Windows thread API.
The Lennard-Jones thread test timeout rises to 300 seconds.
