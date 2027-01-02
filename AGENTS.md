<!-- Copyright 2023--present rgpot developers -->

# Contributor guide

Instructions for anyone who changes `rgpot`. Long-form manuals live under `docs/orgmode/`; extended repository layout, documentation checks, and ABI/soversion rules live in `docs/maintainer/agent-reference.md`.

## What rgpot is

A C++ potential energy library with a Cap'n Proto RPC server (`potserv`), a C ABI (Rust crate `rgpot-core`), Python bindings, and adapters for LAMMPS, GROMACS, OpenMM, PLUMED, and i-PI. Units are eV (energy), Angstrom (length), and eV/Angstrom (force) unless stated otherwise.

Do not edit generated files by hand: `.github/workflows/*.yml` except `ci-orchestrator.yml` (edit `ci/gha/*.ncl`, run `pixi r -e cigen gen-gha`), `rgpot-core/include/rgpot.h` (`pixi r gen-header`), `docs/orgmode/reference/capnp_schema.org` (`python docs/gen_capnp_reference.py`), `llms.txt` and `llms-full.txt` (`python scripts/gen_llms.py`), and version copies in `ci/version/files.txt`.

## Environment, build, and test

Everything runs through `pixi` (`pixi install`, `pixi shell`; specialized envs in `pixi.toml`: `docs`, `rpctest`, `cigen`, `metatomicbld`, etc.). Meson is primary (`docs/orgmode/reference/build_options.org` lists options); CMake shares `CppCore/tests/registry.txt`.

```bash
meson setup bbdir -Dwith_tests=true -Dwith_rpc=true --buildtype=debug
meson compile -C bbdir
meson test -C bbdir --print-errorlogs

cmake -B build-cmake -DRGPOT_BUILD_TESTS=ON -DRGPOT_WITH_RPC=ON -DRGPOT_WITH_CACHE=OFF
cmake --build build-cmake && ctest --test-dir build-cmake --output-on-failure

pixi r rust-test
pixi r potctl-test
python -m unittest discover -s tests/docs -p 'test_docs_*.py'
```

`potctl ci meson-test --rpc true --cache false` runs the CI Meson leg (`potctl ci --help` lists others).

## Documentation

Org pages live under `docs/orgmode/` using semantic line breaks (`<= 80` cols, `pixi r snapper-fix`), with no em/en-dashes as punctuation, no exclamation marks, and no git hashes, PR numbers, or ticket IDs. Every code block requires `#+attr_rgpot: <kind>` (`run`, `compile`, `syntax`, `fragment`, `signature`, `output`, `skip`; `output`/`skip` need a reason).

```bash
pixi r -e docs doccheck
pixi r -e docs doccheck --build-dir bbdir
pixi r -e docs docbld     # mkrst, doxybuild, sphinx-build -W --keep-going
```

## Versions and commits

- Single release version in `[workspace.package]` of root `Cargo.toml`. Use `potctl release sync VERSION`, `pixi r -e version release-cog`, and `potctl release assert`; never edit version strings in `meson.build`, `CMakeLists.txt`, `pyproject.toml`, `towncrier.toml`, or `pixi.toml` by hand.
- Conventional Commits (`cog.toml` types: `feat`, `fix`, `perf`, `bench`, `refactor`, `docs`, `test`, `build`, `ci`, `chore`, `style`, `revert`; verified by `potctl ci cog-check`), imperative subject `<= 72` chars with no trailing period, body wrapped at 72 cols explaining why, code identifiers in backticks.
- No dashes as punctuation, no `!`, no breaking-change framing, no PR numbers/hashes/ticket IDs, and no trailers (`Co-authored-by`, `Signed-off-by`, tool credits).
- One logical change per commit. User-visible changes require a towncrier fragment in `docs/newsfragments/` (`<slug>.<type>.md`).

## Source headers

Every source file opens with the license header (below `#pragma once` or any shebang line), using `//` (C++/Rust), `!` (Fortran), or `#` (Python/shell):

```cpp
// MIT License
// Copyright 2023--present rgpot developers
```

See `docs/maintainer/agent-reference.md` for repository layout, `doccheck` inventory/DOI checks, and C++/C/Cap'n Proto ABI and soversion rules.
