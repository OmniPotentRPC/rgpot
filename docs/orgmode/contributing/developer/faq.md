# Developer FAQ

## Developer FAQ

### Why is cbindgen behind a feature flag?

`cargo publish` forbids build scripts that modify the source directory. Since `cbindgen` writes `rgpot-core/include/rgpot.h` into the crate tree, it must be opt-in. The committed header is the canonical copy; regenerate it with `pixi r gen-header` when the public Rust API changes.

### Why is the Cap'n Proto schema bundled?

The schema at `rgpot-core/schema/Potentials.capnp` is included in the crate so that the `schema` feature (and the `rpc` and `profile` features that enable it) works when installed from `crates.io`, where the monorepo's `CppCore/` directory is not available. The `build.rs` tries the bundled copy first, then falls back to `CppCore/rgpot/rpc/Potentials.capnp` in the monorepo. When neither exists, it writes an empty stub module instead.

### How do I repin the schema?

The schema is rgconf's `crates/rgconf-core/schema/potential.capnp`. Both vendored copies (`CppCore/rgpot/rpc/Potentials.capnp` and `rgpot-core/schema/Potentials.capnp`) are that file at the commit `CppCore/rgpot/rpc/schema.pin` names, byte for byte, each with rgconf's `common.capnp` beside it, because `potential.capnp` imports it. Change `revision` in `schema.pin` and copy both rgconf files over both copies. Then append the new ordinals to `CppCore/rgpot/rpc/Potentials.ordinals`:

``` bash
python3 CppCore/rgpot/rpc/schema_ledger.py append --fetch
python3 CppCore/rgpot/rpc/schema_ledger.py check --fetch --base origin/develop
```

The ledger is append only. `check` fails when a line changes, moves or disappears relative to `--base`, when the pinned schema renumbers, retypes or drops a recorded ordinal, when a vendored file is not the pinned file, when the two copies differ, and when a copy disagrees with the ledger. A new line must follow every line of `--base`. Only a `local` line may stand among them, if an `upstream` line after all of them retires it. Without `--fetch` (or `--upstream` naming a local `potential.capnp`) it skips the comparison with the pin and checks the rest. The `schema_ledger` job of `CI (orchestrator)` runs this check with `--fetch` and, when the base commit is available, `--base` set to the pull request base. The meson `schema` suite runs it without the network.

### How do I add a schema field?

Add it to rgconf's `potential.capnp` first, then repin. rgpot carries no local schema members any more: the fields it used to add through a local diff series are in rgconf at the ordinals rgpot gave them, and the ledger records each of them as `local` followed by the line that retired it, now `upstream`.

### Why is the crate README in org-mode?

The source of truth is `rgpot-core/README.org`. It is exported to `rgpot-core/README.md` via `pixi r -e docs gen-readme` (which uses Emacs `ox-md`). The rendered markdown is committed and referenced by `Cargo.toml` for display on crates.io. Edit the `.org` file, then regenerate. Both files carry the version in cogapp markers, so run `pixi r -e version release-cog` after a version change.

### How do I add a new pixi environment?

Edit `pixi.toml`: add a feature section with its dependencies, then register it in `[environments]`. See the existing `rpc`, `itests` and `docs` features, and the `rpctest` environment that combines `rpc` and `itests`, as examples. Give a new environment that builds the project its own CI job, as the [Developer Guide](index.md) explains.

### Where does the Rust API documentation come from?

The Sphinx extension `sphinxcontrib-rust` parses the Rust source directly (`rgpot-core/src/`) and generates RST during `sphinx-build`. The output goes to `docs/source/crates/rgpot_core/` and is included in the main documentation site alongside the C++ API reference.

### How do I run a single Rust test?

``` bash
cargo nextest run --manifest-path rgpot-core/Cargo.toml -E 'test(test_name)'
```

Or with standard `cargo test`:

``` bash
cargo test --manifest-path rgpot-core/Cargo.toml -- test_name
```
