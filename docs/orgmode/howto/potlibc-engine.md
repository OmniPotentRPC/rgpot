# Use POTLIB surfaces through the potlibc engine

## Use POTLIB surfaces through the potlibc engine

`libpotlibc_engine.so` is an optional engine plugin. It keeps potlibc behind the generic engine C ABI: applications load one shared library and pass one versioned create message. There is no potlibc potential type or potlibc feature in `librgpot` or `rgpot-core`.

### Install potlibc

Build and install potlibc first, at the release the tests run against, 0.3.0. The reference values of the tests can change between potlibc versions, so do not build the branch tip. `EngineTableTest` of a `-Dwith_cbe=enabled` build needs 0.3.0: the `ch52008` forces of older versions are smaller by a factor of 1 + 2.06e-6. Its [surface catalog](https://potlibc.rgoswami.me/surfaces.html) lists the canonical surface ids and says which surfaces need an atom count. potlibc needs a Fortran compiler and a `lapack` pkg-config module.

``` bash
git clone https://github.com/OmniPotentRPC/potlibc.git
git -C potlibc checkout v0.3.0
meson setup potlibc/build potlibc --prefix="$HOME/.local" --libdir=lib
meson compile -C potlibc/build
meson install -C potlibc/build
```

`--libdir=lib` puts `potlibc.pc` in `$HOME/.local/lib/pkgconfig` on every host. Without it, Debian and Ubuntu install into a multiarch directory such as `lib/x86_64-linux-gnu`, and the search path below would miss the file. Make the prefix visible to `pkg-config` when it is not on the system search path.

``` bash
export PKG_CONFIG_PATH="$HOME/.local/lib/pkgconfig:$PKG_CONFIG_PATH"
```

### Build the plugin

`with_potlibc` is a Meson `feature` option and defaults to `disabled`. `enabled` requires the `potlibc` pkg-config dependency and builds `libpotlibc_engine.so`.

``` bash
meson setup bbdir -Dwith_potlibc=enabled
meson compile -C bbdir libpotlibc_engine.so
meson test -C bbdir --print-errorlogs potlibc_engine engine_abi_stamps potlibc_engine_rust_loader
```

`potlibc_engine` drives the C entry points and the lock-failure build. `engine_abi_stamps` compares the plugin's ABI stamp with the header. `potlibc_engine_rust_loader` loads the plugin with `EnginePotential::load`, checks the `brh2leps` energy and forces, and drives the lock-failure build to confirm that `EngineError::Lock` latches the handle.

The plugin is separate from `librgpot`. No potlibc symbols or headers enter the core library.

### Create a surface

`include/rgpot/potlibc_engine.h` declares `RgpotPotlibcConfigV2`, the message new callers write, and `RgpotPotlibcConfigV1`, the 144-byte message a client built against the original layout still sends. Set the version-2 magic, size and version, copy one canonical catalog id into `surface_id`, and set `atom_count` to zero for a fixed-size surface or to the exact count for a variable-size surface. `reserved` must be zero. Version 1 has no size field: `magic` is at offset 0, `version` at offset 4, `atom_count` at offset 8 and `surface_id` at offset 16. Because `RGPOT_POTLIBC_CONFIG_VERSION` now names version 2, a version-1 source recompiled against the current header must use `RGPOT_POTLIBC_CONFIG_VERSION_V1` (and `RGPOT_POTLIBC_CONFIG_V1_SIZE`); setting `RgpotPotlibcConfigV1.version` to `RGPOT_POTLIBC_CONFIG_VERSION` is refused. The plugin calls `potlibc_create` in the first case and `potlibc_create_sized` in the second; it does not retry with another constructor.

### Serve a surface from rgpot-ipi-driver

`engines/pot_spec.cpp` accepts the name `potlibc`. `rgpot-ipi-driver` and `rgpot-eval` build through that name. `pair_style rgpot` refuses it, because `caps().periodic` is false. The PLUMED `RGPOT` action errors unless the action has `NOPBC`. `librgpot` still has no potlibc type: the name dlopens this plugin.

``` bash
export RGPOT_POTLIBC_ENGINE="$HOME/bbdir/engines/libpotlibc_engine.so"
rgpot-ipi-driver --pot "potlibc id h3lsth" --species H,H,H -u -a h3
```

`id` is any catalog id. `atoms` is the atom count of a variable-size surface. It defaults to 0, which selects the fixed-size constructor. The same options work as `-m potlibc -o id=h3lsth`.

`RGPOT_POTLIBC_ENGINE` names the engine file. A path with no slash or backslash is a bare library name. That includes a bare soname and `C:potlibc_engine.dll`. It is refused before the file is opened, and `POTLIBC_PLUGIN_DIR` is not tried. potlibc uses `POTLIBC_PLUGIN_DIR` to find `libpotlibc-<id>.so` and ignores the install directory when that variable is set. The host uses that directory for the engine file only when `RGPOT_POTLIBC_ENGINE` is unset, and only when the directory also contains the engine. On Windows the host opens `potlibc_engine.dll` and then `libpotlibc_engine.dll`, and keeps the first that loads. A directory that is only a drive letter, such as `C:`, stays drive-relative. The joined name is `C:potlibc_engine.dll`. A directory that starts with `\\?\` has every slash rewritten to a backslash. Trailing separators are removed, and exactly one backslash is placed before the file name. That prefix does not treat a slash as a separator. A doubled backslash does not load. A directory that already ends in a slash or a backslash keeps that separator, unless the directory starts with `\\?\`. An ordinary UNC directory is joined with a slash. On macOS the file is `libpotlibc_engine.dylib`. A set engine path that does not open is an error, and the directory is not tried. A missing plugin, or a catalog id the plugin refuses, is reported and no other surface is substituted.

The engine ABI takes positions in Angstrom and returns energy in eV and forces in eV/Angstrom. The plugin converts those to Bohr and Hartree, and converts the answer back. The host does not convert a second time. The call must pass a cell pointer. The plugin does not use the cell vectors and does not fold coordinates, so `potlibc` does not advertise periodic boundaries. It publishes cutoff 0 and no stress. The published cutoff is 0, so a default run does not tile. A positive `--cutoff` is an error: it would tile the cell. The driver still pads a singular open cell, which translates the positions into a finite cube, unless `--preserve-open-cell` is set. The virial is zero unless `--stress-step` asks for a finite difference. Species still come from `--species` or `--species-from`, and a catalog atomic number other than 0 must match.

``` c
#include <string.h>

#include "rgpot/engine_c_abi.h"
#include "rgpot/potlibc_engine.h"

int main(void) {
RgpotPotlibcConfigV2 cfg = {
    .magic = RGPOT_POTLIBC_CONFIG_MAGIC,
    .size = sizeof(RgpotPotlibcConfigV2),
    .version = RGPOT_POTLIBC_CONFIG_VERSION,
    .reserved = 0,
    .atom_count = 0,
};
strcpy(cfg.surface_id, "brh2leps");

char error[512];
RgpotEnginePot *pot =
    rgpot_engine_create(&cfg, sizeof cfg, error, sizeof error);

rgpot_engine_destroy(pot);
return pot == NULL;
}
```

A version-2 message with `size < RGPOT_POTLIBC_CONFIG_MIN_SIZE` is refused as a typed size error. A larger version-2 message is accepted only when every unknown trailing byte up to `size` is zero. A version other than `RGPOT_POTLIBC_CONFIG_VERSION_V1` or `RGPOT_POTLIBC_CONFIG_VERSION` is refused with the plain error string `potlibc config version is unknown`. The 144-byte version-1 message is accepted unchanged.

The engine ABI takes Angstrom and returns eV and eV/Angstrom. The plugin performs the conversion to potlibc's Bohr and Hartree units. When potlibc metadata gives atomic number 0 for an atom, that position is unspecified and the plugin accepts the caller's species. A nonzero catalog atomic number must match exactly.

### Load it from Rust

Enable the generic loader, not a potlibc-specific feature.

``` toml
[dependencies]
rgpot-core = { version = "4.1.1", features = ["engine"] }
```

`rgpot_core::engine::PotlibcConfig` is the typed create message. It is `#[non_exhaustive]`: start from `PotlibcConfig::default()` or call `PotlibcConfig::new(surface_id, atom_count)`, which refuses an empty, over-long or NUL-containing surface id. `as_bytes` is the message to pass to `EnginePotential::load` with the path to `libpotlibc_engine.so`.

``` rust
let config = PotlibcConfig::default()
    .with_surface_id("vbo-beta1")?
    .with_atom_count(4);
let mut engine =
    unsafe { EnginePotential::load(path, config.as_bytes()) }?;
```

`EnginePotential::force` evaluates energy and forces. `EnginePotential::force_batch` evaluates systems of the surface's atom count in one `potlibc_evaluate` call; a failed batch writes nothing. `EnginePotential::hvp` uses `rgpot_engine_hvp` only when the surface advertises an analytic product, and `into_potential` exposes that same handle to in-process and RPC callers.

The complete symbol contracts and units are in the [engine ABI reference](../reference/engine_abi.md).
