A C or C++ link uses the gfortran file only when the path is absolute.
Otherwise auto falls back to the linker name. compiler-file errors when that
path is missing. linker-name keeps a bare -lgfortran.
