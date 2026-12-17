The CMake halfshell test archive appends the contraction-off flag
beside any other per-source compile option. It skips a source only
when that flag is already present.
Library, CLI and crate behaviour are unchanged.
