`rgpot-ipi-driver` can serve a potlibc catalog id.
`--pot "potlibc id h3lsth"` evaluates that surface through
`libpotlibc_engine.so`.
`RGPOT_POTLIBC_ENGINE` names the engine file.
A name with no slash or backslash, including `C:name.dll`, is refused before the
file is opened, and `POTLIBC_PLUGIN_DIR` is not used instead.
On Windows the host opens `potlibc_engine.dll` and then `libpotlibc_engine.dll`,
and a file that does not load does not hide the next.
A `POTLIBC_PLUGIN_DIR` of `C:` stays drive-relative.
A directory that starts with `\\?\` is joined with a backslash.
A Windows path of that form still opens when it is longer than 260 characters.
`POTLIBC_PLUGIN_DIR` is where potlibc finds `libpotlibc-<id>.so`.
When that variable is set, potlibc ignores its install directory.
A missing plugin or an unknown id is an error.
A positive `--cutoff` with potlibc is an error.
That potential publishes cutoff 0 and is not periodic, so the cutoff would tile
the cell and change the energy.
