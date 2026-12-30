# RPC Generalized Potential Library

## Overview

`rgpot` provides a unified Cap'n Proto schema for potential energy calculations. It also provides a remote procedure call (RPC) server for that schema. Clients send `ForceInput` messages containing geometry and units, receive `PotentialResult` messages containing energy and forces, and use `PotentialConfig` only for backend setup.

The C++ server hosts built-in potentials such as Lennard-Jones and CuH2, optional xTB / tblite / metatomic backends, and runtime-loaded quantum engines. `NWChemPot` loads `libnwchemc` from the split `nwchemc` project. `CPMDPot` loads `libcpmdc` from the split `cpmdc` project. Its documentation is at [cpmdc.rgoswami.me](https://cpmdc.rgoswami.me). Both quantum frontends keep geometry on `ForceInput`. They carry method options in the matching `PotentialConfig` arm.

The pip package (`pip install rgpot`) ships nanobind bindings, one abi3 wheel for CPython 3.12 and newer, and a Metatomic engine for **torch 2.7+**. See:

``` bash
git clone https://github.com/OmniPotentRPC/rgpot.git
cd rgpot && pixi shell -e rpctest
meson setup bbdir -Dwith_tests=true -Dwith_rpc=true --buildtype=debug
meson compile -C bbdir && meson test -C bbdir
```

## License

`rgpot` is under the Massachusetts Institute of Technology (MIT) License. Some potentials are adapted from eOn, which is under a BSD 3-Clause License.
