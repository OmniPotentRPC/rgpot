# Release Process

## Release Process

rgpot has one release version, written by hand in one place: the `[workspace.package] version` key of the root `Cargo.toml`. `rgpot-core` and `rgpot-pair` inherit it with `version.workspace = true`, and cargo writes it into `Cargo.lock`. Every other copy sits between cogapp markers in a file listed in `ci/version/files.txt`: `meson.build`, `CMakeLists.txt`, `pyproject.toml`, `pixi.toml` (the workspace key only), `towncrier.toml`, `docs/source/conf.py` (Sphinx `version` and `release`), the `RGPOT_VERSION` macros of `rgpot-core/include/rgpot.h` and the dependency snippets of `rgpot-core/README.md`, `rgpot-core/README.org`, `docs/orgmode/howto/coupled-well-engine.org` and `docs/orgmode/howto/potlibc-engine.org`. `ci/version/rgpot_version.py` reads the version from `Cargo.toml` for those snippets. `CITATION.cff` keeps `version` and `date-released` between cogapp markers too. The date is the one in the `CHANGELOG.md` heading of the version. JSON has no comments, so `codemeta.json` and `.zenodo.json` carry no markers. `rgpot_version.py json` writes their version and date. `version-drift` checks both files. Regenerate the copies, or check them, with the cogapp tasks of the `version` pixi environment, which pins cogapp 3.6.0:

``` bash
pixi r -e version release-cog
pixi r -e version version-drift
```

The tasks call `python -m cogapp`. cogapp also installs a `cog` script, which is not cocogitto, so cogapp lives in its own environment and nothing calls it as `cog`. The `version-drift` prek hook runs the check on every pull request, and `potctl release assert` compares each copy, the numeric `RGPOT_VERSION` macros and the lock entries with `Cargo.toml`. `RGPOT_VERSION` keeps a pre-release whole, as in `3.6.0-rc.1`, and `RGPOT_VERSION_PATCH` is its numeric patch, `0`. `rgpot-core/build.rs` (through `rgpot-core/version_macros.rs`) and `ci/version/rgpot_version.py` both write that block, and a `potctl` test fails when they disagree. Git tags are `vX.Y.Z` (see `cog.toml` `tag_prefix`). Pre-release tags such as `v1.2.0-rc.1` are allowed; `release.yml` marks the GitHub Release as prerelease and **skips** its own `cargo publish` step. `publish.yml` also runs on every `v*` tag and publishes `rgpot-core` without that check (see \[\[\*Pre-release / RC tags\]\[Pre-release / RC tags\]\]).

Requires [cocogitto](https://docs.cocogitto.io) **7+** locally and in CI (`setup-ci-tools` installs cocogitto 7.0.0 for `release-prepare.yml`), plus a normal Rust toolchain so `potctl` (`potctl/` workspace crate; `cargo run -p potctl -- …`) can run lockstep commands. In `release.yml` and `release-prepare.yml`, the `setup-ci-tools` action builds a portable `potctl` (an `x86_64-unknown-linux-musl` binary on Linux, a universal binary on macOS). Do **not** hand-edit a `## [X.Y.Z]` section above the towncrier marker; fragments under `docs/newsfragments/` are the only input for the next release notes block.

**Canonical changelog**: repository-root `CHANGELOG.md` (towncrier). `docs/orgmode/changelog.org` links to that file for Sphinx; do not maintain a second prose changelog.

Tooling:

| Tool | Role |
|----|----|
| [cocogitto](https://docs.cocogitto.io) (`cog`) 7+ | Conventional-commit aware bump, version commit, annotated tag |
| [towncrier](https://towncrier.readthedocs.io) | Curated `CHANGELOG.md` from `docs/newsfragments/` |
| `potctl` (`potctl/`, `publish = false`) | Project CLI: `release sync` / `release assert` / `release notes` |
| `.github/actions/setup-ci-tools` | Build `potctl` (+ optional `cog`) once with `Swatinem/rust-cache`; optional artifact upload |
| `.github/actions/restore-ci-tools` | Later jobs/runners: download `ci-tools` artifact, put `bin/` on `PATH` (no second cargo build) |
| `.github/workflows/release.yml` | Staged on `v*`: `tools` → `gate` → (`cpp-smoke` ∥ `rust-test`) → `publish` (stable) or `publish-skip-rc` (pre-release) → `gh-release` |
| `.github/workflows/publish.yml` | On `v*` tags: `cargo publish --locked --no-verify -p rgpot-core` with a crates.io trusted-publishing token |
| `.github/workflows/wheels.yml` | On `v*` tags: builds and tests the Python wheels and uploads them to PyPI, first the Linux wheels, then the macOS wheels with the source package |
| `.github/workflows/release-prepare.yml` | Pull requests that touch release files, and `workflow_dispatch`: `tools` (`potctl=+=cog` artifact) → `prepare` (lockstep, towncrier draft, `cargo check`, cog dry-run, cog check) |
| `.github/workflows/stack-scripts.yml` | Once a week and by `workflow_dispatch`: the tutorial commands `ase-anneal-compare`, `pes-double-well` and `eon-min-landscape` from the locked pixi environments |
| `CI (orchestrator)` / `towncrier` | `towncrier check` on PRs (orchestrator job) |
| `CI (orchestrator)` / potentials | Feature-gated C++ backends (xtb+tblite, tblite 0.6, metatomic/vesin, engine plugins, plugins) on PRs |
| `SECURITY.md` | Supported versions + private report path |
| `.github/CODEOWNERS` | Release-surface review hints (enable on branch protection) |

**Secrets / protection (maintainer, once per repo)**:

- Repository secret `CARGO_REGISTRY_TOKEN` for the `release.yml` `cargo publish` step.
- `publish.yml` gets its token from `rust-lang/crates-io-auth-action` (crates.io trusted publishing, `id-token: write`); configure the trusted publisher on crates.io.
- Neither workflow names a GitHub Environment. To require reviewers, add an `environment:` key to the publishing jobs and create that environment under Settings \> Environments.
- Prefer **signed tags** when cutting locally: `git tag -s vX.Y.Z` (or ensure `cog` produces signed tags if configured). GHA does not replace maintainer GPG.

**C++ distribution note**: the tag/source is the C++ contract; `release.yml` runs a minimal `meson install` smoke (tests, examples, RPC and cache off, `pure_lib=true`). Optional backends (xtb/tblite/metatomic) are validated on PRs via orchestrator potentials jobs, not re-run on every tag. conda-forge / Spack / system packages are **out of band** (separate feedstock/PR track), not part of `release.yml`.

### Changelog fragments

Add a fragment under `docs/newsfragments/` for each user-visible change (see `docs/newsfragments/README.md`):

``` bash
uvx towncrier create --content "Short user-facing note." 42.added.md
# or interactive:
uvx towncrier create
```

Types (see `towncrier.toml`): `breaking` (section Breaking, listed first), `security`, `removed`, `deprecated`, `added`, `dev`, `changed`, `fixed`, `misc`. `towncrier check` fails on a fragment of any other type, such as `style`. `scripts/check_news_fragments.py` does not check the type. Preview with `uvx towncrier build --draft` or `pixi r towncrier-draft`.

A fragment holds only the text of the entry. The template `ci/release-notes.md` writes the bullet and the heading, so:

- Do not start a fragment with a list marker. Continuation lines need no indent.
- Do not put a copyright or SPDX line in a fragment.
- Do not put a comment block (`<!-- ... -->`) in a fragment.

The checker is `python scripts/check_news_fragments.py` (or `pixi r news-fragments-check`). It fails when a fragment starts with a dash or an asterisk and a space. Leading whitespace before that marker does not change this. It fails on a line starting with `copyright` or `(c)` and a space. It fails on a line starting with `©`, `spdx-`, `[//]:` or `<!--`. These prefixes match without regard to case. It fails on a fragment with no text. Add `--fix` to strip these from the files. The template strips the same lines and a leading marker from the notes.

The `pull_request` trigger in `.github/workflows/ci-orchestrator.yml` reads:

``` yaml
pull_request:
  branches: [main, develop]
  paths-ignore:
    - docs/**
    - '**/*.md'
    - newsfragments/**
    - LICENSE
```

The workflow skips a pull request whose files all match these patterns. Such a pull request runs neither the `towncrier` job nor the `prek` job. The `prek` job runs the fragment checker. Any other pull request runs the `towncrier` job, so it needs a fragment. This covers code, build files and CI files such as the workflows. The job runs `potctl ci towncrier-check --compare-with <base sha>`. That command runs `towncrier check`, which fails without a new fragment. `towncrier check` passes without one when the pull request changes `CHANGELOG.md`. Use the `dev` type when library, CLI and crate behaviour stay the same.

### Commit check

`release-prepare.yml` runs `potctl ci cog-check` from a fixed baseline.

``` bash
cog check --ignore-merge-commits <baseline>..HEAD
```

The baseline is a merge on `develop` that has every landed subject without a type separator behind it. The workflow names that revision. The history has two copies of the older commits, and the merge has both. A baseline inside one copy leaves the other copy in the walk. When a later merge brings in such subjects again, move the baseline to it. A latest-tag range does not work while the tag has only one copy. There is no `cog check --from`. `--from-latest-tag` is a boolean, and it shares a group with a positional range, so a range does not also apply the tag setting. `cog.toml` sets `ignore_merge_commits = true`, which skips a commit with more than one parent. The landed subjects have one parent, so that skip does not drop them. The walk leaves out the baseline and all that is behind it. Commits after the baseline stay in the walk. A new subject with no type separator still fails. A develop sync whose subject is `merge:` has one parent, so the checker still reports `` Commit type `merge` not allowed ``. The prepare check ignores that subject as well.

### Preparing a release (maintainer)

1.  Ensure `main` is green (orchestrator `CI gate`, potentials if relevant).

2.  Confirm fragments exist for everything since the last tag (`uvx towncrier build --draft`).

3.  Local sanity:

    ``` bash
    cargo run -q -p potctl -- release assert
    cargo publish --manifest-path rgpot-core/Cargo.toml --locked --dry-run
    ```

4.  Dry-run bump (optional; also GHA `workflow_dispatch` on `release-prepare.yml`):

    ``` bash
    cog bump --auto --dry-run
    # or: --patch / --minor / --major / --version 1.2.0
    ```

5.  Cut the release **locally** (needs push rights; does **not** publish to crates.io by itself; the tag workflows do). `cog bump` runs the `pre_bump_hooks` of `cog.toml` in this order:

    - `cargo run -q -p potctl --bin potctl -- release sync {{version}}` writes `[workspace.package] version` in `Cargo.toml` and nothing else
    - `uvx towncrier build --yes --version {{version}}` updates `CHANGELOG.md` and clears the fragments
    - `pixi r -e version release-cog` regenerates the copies, and takes the `date-released` of the citation files from the new `CHANGELOG.md` heading
    - `cargo update --workspace --offline` rewrites the `Cargo.lock` entries
    - `cargo run -q -p potctl --bin potctl -- release assert --require-changelog {{version}}` is the gate

    ``` bash
    # Stable example:
    cog bump --version 1.2.0
    # or let cog compute from conventional commits since last tag:
    # cog bump --auto
    git push origin HEAD --follow-tags
    ```

6.  The tag push triggers `release.yml` (staged, not one fat job) and `publish.yml`:

    - `tools` job: `setup-ci-tools` builds `potctl` (rust-cache `shared-key` `potctl-ci-tools-<OS>`) and uploads artifact `ci-tools-<sha>-Linux`
    - `gate` job: `restore-ci-tools` only; `potctl release assert --require-changelog` and `potctl release notes` write artifact `release-notes-<sha>` (fail fast before the build jobs)
    - `cpp-smoke` ∥ `rust-test` (parallel; only need a green `gate`)
    - `publish` (stable tags only; skipped when the version is already on crates.io) or `publish-skip-rc` (pre-release tags), then `gh-release` (body from the gate artifact; `prerelease` for RC tags)
    - `publish.yml` runs `cargo publish --locked --no-verify -p rgpot-core` on the same tag

Within a single job, steps share the runner FS (no reinstall per step). Across jobs, binaries travel via artifacts. `rust-test` and `publish` share the `Swatinem/rust-cache` key `rgpot-core-release`, so the next tag cut is cheap when sources are unchanged.

Do **not** run `cargo publish` by hand unless CI is unavailable; the workflows are the source of truth. Do **not** use `cargo publish` without `--locked` (lockfile drift must fail the release).

### Pre-release / RC tags

``` bash
cog bump --version 1.2.0-rc.1
git push origin HEAD --follow-tags
```

- Creates `v1.2.0-rc.1` and builds a towncrier section for `1.2.0-rc.1` if fragments exist.
- `release.yml` creates a **prerelease** GitHub Release and skips its own `cargo publish` step.
- `publish.yml` has no pre-release check, so it publishes `rgpot-core` `1.2.0-rc.1` to crates.io.
- Promote by a normal stable bump to `1.2.0` with a full fragment set if needed.

### Version policy

- **One source**: C++ (meson + CMake), the Rust crates (`rgpot-core`, `rgpot-pair`), the Python package, the towncrier stamp and the pixi workspace share the semver in `Cargo.toml` (optionally with a `-[a-z0-9.]+` suffix for RCs). `potctl` keeps its own version, because it does not publish.
- **One global tag**: `vX.Y.Z` or `vX.Y.Z-rc.N` (not `rgpot-core-v…`).
- **Crate publish** ships `rgpot-core` only; `release.yml` publishes it on stable tags and `publish.yml` on every `v*` tag. C++ consumers track the git tag / source tarball, not crates.io.

### Emergency / hotfixes

``` bash
cog bump --patch
git push origin HEAD --follow-tags
```

For a named version:

``` bash
cog bump --version 1.1.1
```

### Local checks before bump

``` bash
pixi r rust-test-all
pixi r prek
uvx towncrier build --draft
cargo run -q -p potctl -- release assert
cargo run -q -p potctl -- release sync 9.9.9   # ok semver; use real target in dry tests
pixi r -e version version-drift   # must fail now
# refuse garbage:
cargo run -q -p potctl -- release sync not-a-version   # must error
# restore if you ran a fake version: git checkout -- Cargo.toml
cargo publish --manifest-path rgpot-core/Cargo.toml --locked --dry-run
pixi r lychee-check   # optional link hygiene
```

### After the tag

1.  Confirm the `Release` workflow: lockstep gate, smoke install, rust tests, crates.io, GH Release body.
2.  Confirm the `publish` workflow uploaded `rgpot-core`.
3.  Confirm that the `Wheels` workflow uploaded `rgpot` to PyPI. The Linux wheels do not wait for a Mac. The macOS wheels and the source package come together, later. If GitHub gives the macOS job no machine, use *Re-run failed jobs* on the run of the tag, for up to 30 days; the upload then follows by itself.
4.  Optional: announce; open conda-forge/Spack bumps out of band if applicable.
