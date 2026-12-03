The cell-list EAM kernel evaluates its pair exponentials with the Arm
optimized-routines table (`N=128`, order 5, no `TOINT_INTRINSICS`) and
`simd::exact_fma` for the final scale step, so force hashes match the
Linux goldens under MinGW and Wine.
