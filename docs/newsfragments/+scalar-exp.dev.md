The EAM kernel uses the scalar exponential in rgsafemath. Both build systems
install the header with the EAM interface. CMake accepts a local copy through
`RGPOT_RGSAFEMATH_INCLUDE_DIR` and checks its SHA-256 against the Meson pin.
