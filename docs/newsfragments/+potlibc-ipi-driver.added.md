`rgpot-ipi-driver` can serve a potlibc catalog id.
`--pot "potlibc id h3lsth"` loads `libpotlibc_engine.so` from
`RGPOT_POTLIBC_ENGINE`, or from `POTLIBC_PLUGIN_DIR` when that path is
unset, and evaluates that surface.
A missing plugin or an unknown id is an error.
