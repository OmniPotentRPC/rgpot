The EAM kernel uses the scalar exponential in rgsafemath. Both build systems
install the header with the EAM interface. CMake accepts a local copy through
`FETCHCONTENT_SOURCE_DIR_RGPOT_SCALAR` and checks its SHA-256 against the Meson pin.
