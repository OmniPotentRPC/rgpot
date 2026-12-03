Windows MSVC builds use the redistributable LLVM OpenMP runtime
(conda-forge `libomp.dll`) when that import library is already on the
toolchain prefix, so batch tests can set the active parallel level.
Builds without that runtime keep the Visual C++ OpenMP runtime.
