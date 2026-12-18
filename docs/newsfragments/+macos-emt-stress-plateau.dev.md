EMTPotTest is compiled with contraction off, the same way as the EMT library.
The triclinic stress plateau factor stays 2.
On Apple clang the 1e-5 step was 1.31e-9 relative, 2.12 times the best other
step, while that test was still fused.
