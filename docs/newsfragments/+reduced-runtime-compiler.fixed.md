The reduced Python build keeps linkcell on its own compiler.
An inherited `CC` made `clang -fopenmp` fail to find `omp.h`.
The runtime build drops `CC`, `CXX` and `CPP`.
It also drops the `TARGET_`, `HOST_` and `_<target>` forms of those three.
`HOST_CFLAGS` and `TARGET_CFLAGS` still pass through.
`CFLAGS_<target>` and `CARGO_ENCODED_RUSTFLAGS` still pass through.
`RGPOT_RUNTIME_CC` and `RGPOT_RUNTIME_CXX` choose a compiler.
They do so when the value is non-empty.
A set but empty value is treated as unset.
`LINKCELL_OPENMP` is still passed through when the caller sets it.
