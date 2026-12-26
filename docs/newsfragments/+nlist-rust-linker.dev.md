The `nlist_rust` test uses the linker beside `cl.exe` on Windows. With Git bash's own `/usr/bin` first on `PATH` it called the coreutils `link.exe` and failed.
