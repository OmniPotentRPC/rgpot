#!/usr/bin/env python3
# MIT License
# Copyright 2023--present rgpot developers
"""Build the linkcell or minimage library that a build installs.

Meson and CMake call this script when no environment variable names the
library. ``prepare`` runs while the build is configured. It downloads the
commit that ``third_party/NAME/PIN`` names and the crates it needs, and
exits 1 with one line on standard output when this machine cannot build the
library. ``build`` runs ``ci/gha/build-NAME.sh``, the recipe of the CI jobs
and the wheels, and copies the library to OUTPUT.

Usage:
  neighbour_libs.py prepare NAME WORKDIR [RUST_TARGET]
  neighbour_libs.py build NAME WORKDIR OUTPUT [RUST_TARGET]
"""

from __future__ import annotations

import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

from host_library_path import host_library_path

ROOT = Path(__file__).resolve().parent.parent
NAMES = ("linkcell", "minimage")


class Unavailable(Exception):
    """This machine cannot build the library. The message says why."""


def read_pin(name: str, root: Path = ROOT) -> tuple[str, str]:
    """The commit and the repository URL that the PIN file names."""
    fields: dict[str, str] = {}
    pin = root / "third_party" / name / "PIN"
    for line in pin.read_text(encoding="utf-8").splitlines():
        key, _, value = line.partition(" ")
        fields.setdefault(key, value.strip())
    return fields[name], fields["url"]


def find_bash() -> str | None:
    """bash, and on Windows the one of Git, not the WSL launcher."""
    if os.name == "nt":
        git = shutil.which("git")
        if git is None:
            return None
        for parent in Path(git).resolve().parents:
            candidate = parent / "bin" / "bash.exe"
            if candidate.is_file():
                return str(candidate)
        return None
    return shutil.which("bash")


def version_tuple(text: str) -> tuple[int, ...]:
    return tuple(int(part) for part in re.findall(r"\d+", text)[:3])


def required_rust(manifest: str) -> str | None:
    """The ``rust-version`` of a Cargo.toml."""
    found = re.search(r'^rust-version\s*=\s*"([^"]+)"', manifest, re.MULTILINE)
    return found.group(1) if found else None


def capture(command: list[str], **kwargs: object) -> str:
    """Standard output of a command, or Unavailable with its last line."""
    proc = subprocess.run(  # type: ignore[call-overload]
        command,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        stdin=subprocess.DEVNULL,
        text=True,
        check=False,
        **kwargs,
    )
    if proc.returncode != 0:
        lines = (proc.stderr or proc.stdout).strip().splitlines()
        why = lines[-1].strip() if lines else f"exit {proc.returncode}"
        raise Unavailable(f"{' '.join(command[:2])} failed: {why}")
    return str(proc.stdout)


def prepare(name: str, workdir: Path, target: str = "") -> None:
    bash = find_bash()
    missing = [
        tool
        for tool, path in (
            ("git", shutil.which("git")),
            ("bash", bash),
            ("cargo", shutil.which("cargo")),
            ("rustc", shutil.which("rustc")),
        )
        if path is None
    ]
    if missing or bash is None:
        raise Unavailable("not found: " + ", ".join(missing))
    rev, url = read_pin(name)
    source = workdir / f"{name}-{rev}"
    if not (source / "Cargo.toml").is_file():
        env = {
            **os.environ,
            "FETCH_PINNED_ATTEMPTS": "1",
            "GIT_TERMINAL_PROMPT": "0",
        }
        fetch = ROOT / "ci" / "gha" / "fetch-pinned.sh"
        workdir.mkdir(parents=True, exist_ok=True)
        capture(
            [bash, fetch.as_posix(), source.as_posix(), url, rev], env=env
        )
    manifest = source / "Cargo.toml"
    needs = required_rust(manifest.read_text(encoding="utf-8"))
    have = capture(["rustc", "--version"]).split()[1]
    if needs is not None and version_tuple(have) < version_tuple(needs):
        raise Unavailable(f"needs rustc {needs}, and this is {have}")
    if target:
        libdir = capture(["rustc", "--print", "target-libdir", "--target", target])
        if not Path(libdir.strip()).is_dir():
            raise Unavailable(f"rustc has no standard library for {target}")
    capture(["cargo", "fetch", "--locked", "--manifest-path", str(manifest)])


def build(name: str, workdir: Path, output: Path, target: str = "") -> None:
    bash = find_bash()
    if bash is None:
        raise Unavailable("not found: bash")
    named = workdir / f"{name}.env"
    named.write_text("", encoding="utf-8")
    env = {
        **os.environ,
        "RUNNER_TEMP": workdir.as_posix(),
        "GITHUB_ENV": named.as_posix(),
    }
    # The recipe reads the library from the target directory of the checkout.
    env.pop("CARGO_TARGET_DIR", None)
    env.pop("CARGO_BUILD_TARGET", None)
    # OpenMP serves linkcell's k-nearest search, which rgpot does not call.
    # Without it the library needs no OpenMP runtime and no C compiler.
    env.setdefault("LINKCELL_OPENMP", "0")
    recipe = ROOT / "ci" / "gha" / f"build-{name}.sh"
    command = [bash, recipe.as_posix()] + ([target] if target else [])
    subprocess.run(command, env=env, check=True)
    _, _, library = named.read_text(encoding="utf-8").strip().partition("=")
    shutil.copyfile(host_library_path(library), output)


def main(argv: list[str]) -> int:
    if len(argv) >= 4 and argv[2] in NAMES:
        verb, name, workdir, *rest = argv[1:]
        if verb == "prepare" and len(rest) <= 1:
            try:
                prepare(name, Path(workdir), *rest)
            except Unavailable as why:
                print(why)
                return 1
            return 0
        if verb == "build" and 1 <= len(rest) <= 2:
            build(name, Path(workdir), Path(rest[0]), *rest[1:])
            return 0
    print(__doc__, file=sys.stderr)
    return 2


if __name__ == "__main__":
    sys.exit(main(sys.argv))
