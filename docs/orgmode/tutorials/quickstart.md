# Quickstart

## Quickstart

This tutorial builds rgpot from source, runs the local tests, and exercises the Cap'n Proto RPC server with the repository integration script. The same `ForceInput` / `PotentialResult` wire protocol is used by external clients.

### What you will need

- [pixi](https://pixi.sh) (manages the full toolchain)

### Clone and build

``` bash
git clone https://github.com/OmniPotentRPC/rgpot.git
cd rgpot
pixi shell -e rpctest
meson setup bbdir -Dwith_tests=true -Dwith_rpc=true --buildtype=debug
meson compile -C bbdir
```

The RPC build produces the `potserv` executable:

``` example
bbdir/CppCore/potserv
```

### Run the tests

``` bash
meson test -C bbdir --print-errorlogs
```

### Run the RPC smoke

`tests/rpc_integ.py` starts `potserv` with the `CuH2` potential and connects through pycapnp. It sends one `ForceInput` for a Cu atom and an H atom 1.5 Angstrom apart and checks the energy and forces in the returned `PotentialResult`. It then starts a second `potserv` with `Morse` and checks that `configure` changes the energy.

``` bash
python tests/rpc_integ.py --server-bin ./bbdir/CppCore/potserv
```

The script prints `Integration test passed.` and `Morse configure passed.` when both checks pass.

Run configure smokes for the runtime-loaded quantum frontends:

``` bash
python tests/rpc_integ.py \
  --server-bin ./bbdir/CppCore/potserv \
  --nwchem-smoke \
  --cpmd-smoke
```

These smokes send `configure` requests to an `NWChem` and a `CPMD` server. They do not need an engine: without one, `configure` of the engine arm returns `ok=False` and the smoke still passes.

### What just happened

1.  `potserv` loaded a built-in potential (`CuH2`, then `Morse`) and exposed it over Cap'n Proto RPC.
2.  The Python client sent atomic positions in `ForceInput`.
3.  The server returned energy and forces in `PotentialResult`.
4.  The same wire protocol works from any language with a Cap'n Proto

implementation.

### Start a manual server

Launch a Lennard-Jones server on port 12345:

``` bash
./bbdir/CppCore/potserv 12345 LJ
```

For runtime-loaded quantum engines, pass the matching selector and engine path. Each command starts a server on port 12345, so run one at a time:

``` bash
RGPOT_CPMD_ENGINE="$PWD/bbdir/CppCore/libcpmdc_fake_engine.so" \
  ./bbdir/CppCore/potserv 12345 CPMD
NWCHEMC_LIBRARY=/path/to/libnwchemc.so ./bbdir/CppCore/potserv 12345 NWChem
```

### Evaluate water with CPMD

The configure smoke does not calculate. This command reads the water geometry in `tests/data/cpmd/water.xyz`. The cell is a cube with side 20 angstrom. The stand-in engine comes from the tests build above.

``` bash
export RGPOT_CPMD_ENGINE="$PWD/bbdir/CppCore/libcpmdc_fake_engine.so"
python tests/cpmd_water.py \
  --server-bin ./bbdir/CppCore/potserv \
  --expect 0.77
```

The command prints:

``` example
water geometry: water
water energy: 0.77
```

The stand-in engine does not compute an energy from the geometry. Its energy is 0.75 plus 0.001 times the last entry of the cell (the z length), so the 20 angstrom cell gives 0.77 eV. The same command with `RGPOT_CPMD_ENGINE` pointed at a CPMD-archive `libcpmdc.so` evaluates that file with CPMD.

### Next steps
