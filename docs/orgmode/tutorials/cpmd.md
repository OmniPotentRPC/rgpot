# Evaluate a water geometry with CPMD

## Evaluate a water geometry with CPMD

This tutorial builds rgpot, loads a CPMD engine, and evaluates one water geometry. The geometry file is `tests/data/cpmd/water.xyz`. Its title is `water`. The atoms are oxygen and two hydrogens, in angstrom, in that order. The cell is a cube with side 20 angstrom.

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

A tests build produces the stand-in engine and the server:

``` example
bbdir/CppCore/libcpmdc_fake_engine.so
bbdir/CppCore/libcpmd_engine.so
bbdir/CppCore/potserv
```

### Evaluate water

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

The script asks for the energy in eV. The stand-in engine does not compute an energy from the geometry. Its energy is 0.75 plus 0.001 times the last entry of the cell (the z length), so the 20 angstrom cell gives 0.77 eV. `--expect` makes the script exit with status 1 when the energy differs from the given value by more than 1e-12. Point `RGPOT_CPMD_ENGINE` at a `libcpmdc.so` built from the CPMD archive to evaluate the same file with CPMD, and leave out `--expect`. Read the energy the command prints.

### Keep orbitals separate for images and beads

CPMD sessions can retain a converged wavefunction under a signed 64-bit `orbital key`. Use one stable key for each NEB image, instanton image, or ring-polymer bead. Before evaluating through the engine C ABI, select the key:

``` cpp
rgpot_engine_select_orbitals(engine, image_index);
rgpot_engine_force(engine, natoms, positions, atomic_numbers,
                   forces, &energy, NULL, box, NULL, NULL);
```

Selecting a new key starts from the wavefunction currently in hand. Leaving a key parks its converged orbitals, and selecting that key again restores them. The key is session state, so call `rgpot_engine_select_orbitals` on the same engine handle before each image or bead evaluation.

RPC carries the key on each `ForceInput` as `hasOrbitalKey` and `orbitalKey`. Those fields require RPC protocol minor 2. The C, Rust and Python clients check the server's advertised minor before sending a keyed request and report a version error for a minor-1 server. The Python client raises `ProtocolMinorMismatchError` in that case. Its `required_minor`, `server_minor` and `client_minor` attributes and its message carry the minor the request needs, the one the server advertised and the one the client implements. An unkeyed request keeps the minor-1 wire contract. The Python RPC calculator sets those fields from either `orbital_key` or `atoms.info["rgpot_orbital_key"]`:

``` python
calculator = RgpotRpcCalculator(port=12345, orbital_key=0)
image.info["rgpot_orbital_key"] = image_index
image.calc = calculator
energy = image.get_potential_energy()
```

Call `calculator.select_orbitals(bead_index)` when one calculator is reused serially and the key does not live on the `Atoms` object.

### Next steps
