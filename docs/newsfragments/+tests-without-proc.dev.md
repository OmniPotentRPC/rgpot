The Meson test `RpcClientBatchTest` runs on macOS.
It looked for `potserv` through `/proc/self/exe`, which only Linux has.
The tests of ORCA and of the dxtb engine no longer need `/proc` either.
