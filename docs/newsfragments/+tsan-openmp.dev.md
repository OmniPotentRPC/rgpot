The `rgpot-tsan` CI job builds rgpot with OpenMP and loads Archer, so ThreadSanitizer sees the parallel regions.
It also runs six C++ test programs whose systems are large enough to put those regions on several threads.
