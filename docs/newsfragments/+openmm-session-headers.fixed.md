Build the OpenMM session library and the nblib engine with Meson again.
In 4.2.0, 4.3.0 and 4.3.1 a build from source that found OpenMM or the GROMACS nblib libraries stopped at the missing header `rgsafemath_exp.h`, also when neither engine was asked for.
With these versions, pass `-Dwith_openmm=disabled -Dwith_nblib=disabled` to build without the two engines.
The wheels, the CMake build and the crates are not affected.
