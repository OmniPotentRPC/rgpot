The large skewed-cell neighbour reference walks its pairs on four threads when
the compiler is MSVC and OpenMP is on.
That build folds each pair with the software fused multiply-add, and one thread
was spending minutes on the walk.
A public windows-2022 runner has four vCPUs, which is the team size.
GCC and Clang builds keep the serial walk.
The pairs and the comparison are unchanged.
Library, CLI and crate behaviour are unchanged.
