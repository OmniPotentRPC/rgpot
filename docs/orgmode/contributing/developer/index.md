# Developer Guide

## Developer Guide

This section covers the day-to-day development workflow for `rgpot`.

### Environment Setup

All development is managed through [pixi](https://pixi.sh). Install it first, then:

``` bash
pixi install          # default environment (build + test)
pixi shell            # activate the environment
```

Environments declared in `pixi.toml`:

| Environment | Purpose |
|----|----|
| *(default)* | Compilers, Meson, CMake, Rust and cargo-nextest, clang-format, cppcheck, cpplint, ccache |
| `rpctest` | RPC integration tests and tutorial scripts: Cap'n Proto, pycapnp, nanobind, numpy, ASE, SciPy, anneal, readcon, pytest |
| `devbld` | Cap'n Proto and RocksDB (`rpc` and `cache` features) |
| `mpibld` | `devbld` plus Open MPI |
| `docs` | Documentation build (Sphinx, Doxygen, doxyrest, Emacs, pandoc) |
| `cigen` | CI workflow generation (Nickel) |
| `version` | cogapp for the version copies; no default feature |
| `xtbbld`, `tblitebld`, `tbbld` | xtb, tblite, or both |
| `tblite06bld` | tblite 0.6, to compile `TBLitePot` against that API |
| `metatomicbld` | torch, metatomic-torch, metatensor-torch and vesin from PyPI |
| `umaenginebld` | `rpc`, `metatomic` and `xtb` features together |
| `umaexport` | fairchem-core and torch for `scripts/export_uma_aoti.py`; no default feature |
| `xckernel`, `xckerneltest` | libxc and pylibxc; `xckerneltest` adds PySCF |
| `dftd3`, `dftd4`, `dftd` | s-dftd3, dftd4, or both |
| `engines` | LAMMPS, GROMACS, OpenMM, PLUMED and nanobind |
| `eonviz` | eOn and plotting packages; no default feature |

### Common Tasks

Tasks run with `pixi r <task>`. A task that belongs to a feature needs that environment, as in `pixi r -e docs docbld`. `prek`, `lychee` and `snapper` are not pixi dependencies; install them before running the tasks that call them.

| Task | Environment | Description |
|----|----|----|
| `rust-test` | default | Run Rust unit tests with nextest |
| `rust-test-all` | default | Run Rust tests with all features enabled (also rewrites the C header) |
| `gen-header` | default | Regenerate `rgpot-core/include/rgpot.h` from Rust source via cbindgen |
| `check-header-drift` | default | Fail when `rgpot-core/include/rgpot.h` differs from the cbindgen output |
| `gen-gha` | `cigen` | Export the Nickel workflows (`release.yml`, `release-prepare.yml`, `ci_docs.yml`, `cosmo-potctl.yml`, `ci_doc_commenter.yml`); `ci-orchestrator.yml` is hand-maintained |
| `gha-drift` | `cigen` | Fail when `.github/workflows` differs from a fresh `gen-gha` |
| `towncrier-draft` | default | Preview release notes (dry run) |
| `news-fragments-check` | default | Fail when a news fragment carries a copyright line, a comment block or a leading list marker (`--fix` rewrites) |
| `towncrier-build` | default | Write release notes into `CHANGELOG.md` |
| `release-potctl` | default | Project CLI (`cargo run -q -p potctl --`); for example `pixi r release-potctl -- release assert` |
| `release-sync-versions` | default | Write the version in `Cargo.toml` (`potctl release sync`; `pixi r release-sync-versions -- 1.2.3`), then run `release-cog` |
| `release-cog` / `version-drift` | `version` | Regenerate or check every version copy with cogapp |
| `release-assert-lockstep` | default | Assert every version copy matches `Cargo.toml` (`potctl release assert`) |
| `release-extract-changelog` | default | One `CHANGELOG.md` section (`potctl release notes`; optional `-o`) |
| `release-towncrier-check` | default | `towncrier check` vs base (CI: orchestrator `towncrier` job on PRs) |
| `ci-preflight` / `potctl-test` | default | `potctl ci preflight` / the `potctl` unit tests |
| Cut release | none | On `main`: `cog bump --auto` (cog 7+) then `git push --follow-tags`; see [release.org](release.md) |
| Potentials CI | none | `ci-orchestrator.yml` jobs `potentials_metatomic` (`potctl ci metatomic-test`) / `potentials_uma_engine` (`potctl ci metatomic-test --rpc`) / `potentials_tight_binding` (`potctl ci xtb-tblite-test`) / `potentials_tblite_06` / `potentials_plugins` (`potctl ci plugin-test`) / `xckernel_goldens` (`potctl ci xckernel-test`); see <span class="spurious-link" target="*One job and one ccache key per pixi environment">*below*</span> |
| `docbld` | `docs` | Build full documentation (org export + Doxygen + Sphinx) |
| `docdel` | `docs` | Clean all generated documentation artifacts |
| `gen-readme` | `docs` | Export `rgpot-core/README.org` to `rgpot-core/README.md` |
| `snapper-check` / `snapper-fix` | default | Semantic line breaks in `docs/orgmode` (TurtleTech snapper; GHA orchestrator `docs_snapper`) |
| `lychee-check` | default | Link audit with lychee (`.lychee.toml`; GHA orchestrator `docs_lychee`) |
| `prek` / `prek-install` / `prek-validate` | default | Run / install / validate `prek.toml` hooks (GHA orchestrator `prek` job) |

### One job and one ccache key per pixi environment

Each pixi environment that builds the project runs in its own CI job with its own compiler-cache key (`ccache-pot-mta-`, `ccache-pot-engine-`, …). Two environments in one job share the step environment and the cache directory. `potctl ci ensure-torch-metatomic` exports the torch and cmake paths of its environment through `GITHUB_ENV`, so a later step in another environment inherits them, and a cache entry written against one environment's headers can satisfy a build against another's. A `metatomicbld` build followed by an `umaenginebld` build in one job linked objects compiled against Catch2 3.13 headers with the Catch2 3.16 library of the second environment, and failed at the link of `plugin_test`. Add a new environment leg as a new job, not as another step of an existing one.

### Regenerating the C Header

The C header `rgpot-core/include/rgpot.h` is auto-generated by `cbindgen` from the Rust source. It is committed to the repository so C/C++ consumers always have a working copy. After changing the public Rust API:

``` bash
pixi r gen-header
git diff rgpot-core/include/rgpot.h  # review changes
```

`gen-header` is an optional Cargo feature of `rgpot-core` and is not in its default features, so neither a normal build nor `cargo publish` rewrites the header.

cbindgen copies doc comments into the header, so editing the doc comment of an `extern "C"` function changes it too. The `rust_tests` CI job runs `tools/check_header_drift.sh`, which rebuilds the header and fails when git sees a difference. Commit the header with the change that caused it.

### Building Documentation

Documentation is built with Sphinx and served at [rgpot.rgoswami.me](https://rgpot.rgoswami.me). It combines:

- **Org-mode pages** (this guide, architecture, changelog) exported to RST
- **C++ API reference** generated by Doxygen + doxyrest
- **Rust API reference** generated by `sphinxcontrib-rust`

`pixi r -e docs doccheck` fails when a pinned citation is dropped, or when an org page under `docs/orgmode` is not reachable from `docs/orgmode/index.org`. The design notes copied into the manual are the markdown files under `docs/` named from that index.

To build locally (`docbld` runs `cargo install sphinx-rustdocgen` on the way):

``` bash
pixi r -e docs docbld
# Open docs/build/index.html
```

To clean generated artifacts:

``` bash
pixi r -e docs docdel
```

### Git hooks (`prek`)

Hooks are configured in `prek.toml` and run with [prek](https://prek.j178.dev) (Rust drop-in for pre-commit). Prefer `prek` over `pre-commit` / `uvx pre-commit`.

``` bash
# one-time: install shims into .git/hooks
pixi r prek-install   # or: prek install

# run all hooks on the whole tree (CI parity)
pixi r prek           # or: prek run -a --config prek.toml

# validate config only
pixi r prek-validate
```

The `prek` job of `CI (orchestrator)` runs `prek run -a --config prek.toml` on pushes and pull requests (not on the weekly schedule). Org docs also go through `snapper` (semantic line breaks) in the `docs_snapper` job. Links are audited separately by the orchestrator `docs_lychee` job, which also runs on the weekly schedule.
