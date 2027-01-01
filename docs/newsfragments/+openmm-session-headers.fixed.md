Build the OpenMM session library and the nblib engine with Meson again.
In 4.2.0, 4.3.0 and 4.3.1 a build from source that found OpenMM or the GROMACS nblib libraries stopped at the missing header `rgsafemath_exp.h`, also when neither engine was asked for.
With these versions, pass `-Dwith_openmm=disabled -Dwith_nblib=disabled` to Meson.
`pip install` from the source package hides OpenMM from the build and works, except with `--no-build-isolation` or when the first `python3` on `PATH` belongs to another environment that has OpenMM.
There, use `pip install rgpot --no-binary rgpot --config-settings=setup-args=-Dwith_openmm=disabled`.
The wheels, the CMake build and the crates are not affected.
