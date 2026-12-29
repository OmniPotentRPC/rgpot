On macOS, `potctl` gives every Meson program the run path of the pixi libraries.
`MinImageIsaVariants` and `nlist_rust` no longer fail on a Mac with System Integrity Protection, which drops `DYLD_*` when a test starts through `/bin/sh`.
