clang-cl builds compile with floating-point contraction off.
`/fp:precise` on clang-cl leaves fused multiply-adds enabled, and
passing `-ffp-contract=off` as well does not turn them off, so energies
and forces could differ in the last bits.
The installed CMake package passes a Fortran contraction flag only when
the Fortran compiler accepts `-ffp-contract=off`.
