With `with_dftd3` or `with_dftd4`, rgpot no longer adds a bare `-lgfortran` of
its own to every C and C++ link.
Apple `ld` could not find that name on a link forced to C++, so the macOS wheel
build stopped at `engines/capi_threads`.
The new `gfortran_runtime` option sets how such a link names the gfortran
runtime.
The default `auto` uses the file gfortran prints when that path is absolute, and
the linker name otherwise.
`compiler-file` stops at configure time when gfortran prints no absolute path.
`linker-name` passes `-lgfortran` for a driver that already searches the
compiler library directory.
