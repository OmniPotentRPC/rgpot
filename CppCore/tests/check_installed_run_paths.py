#!/usr/bin/env python3
# MIT License
# Copyright 2023--present rgpot developers
"""Installed programs and libraries find librgpot by their own run path.

The build tree has its own run paths, and Meson removes those at install.
This stages an install in a directory of its own and asks the dynamic
loader, through ldd and with no LD_LIBRARY_PATH, where each staged file
takes librgpot from. It fails when the answer is not the staged library.

Usage: check_installed_run_paths.py BINDIR LIBDIR BUILDDIR MESON [MESON_ARGS...]
"""

from __future__ import annotations

import os
import re
import subprocess
import sys
import tempfile
from pathlib import Path


def _is_elf(path: Path) -> bool:
    if not path.is_file():
        return False
    with path.open("rb") as stream:
        return stream.read(4) == b"\x7fELF"


def librgpot_of(path: Path, env: dict[str, str]) -> str | None:
    """Where the loader takes librgpot from; None if path does not link it."""
    out = subprocess.run(
        ["ldd", str(path)], env=env, capture_output=True, text=True, check=False
    ).stdout
    found = re.search(r"^\s*librgpot\.so\S* => (.*?)(?: \(0x|$)", out, re.MULTILINE)
    return found.group(1) if found else None


def main() -> int:
    if len(sys.argv) < 5:
        print(__doc__.strip().splitlines()[-1], file=sys.stderr)
        return 2
    installed = [Path(arg) for arg in sys.argv[1:3]]
    build, meson = sys.argv[3], sys.argv[4:]
    if len(meson) == 1 and Path(meson[0]).name.lower().startswith("python"):
        meson += ["-m", "mesonbuild.mesonmain"]
    env = {k: v for k, v in os.environ.items() if k != "LD_LIBRARY_PATH"}
    with tempfile.TemporaryDirectory(prefix="rgpot-run-paths-") as work:
        dest = Path(work).resolve()
        staged = subprocess.run(
            [*meson, "install", "-C", build, "--destdir", str(dest), "--no-rebuild"],
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
            check=False,
        )
        if staged.returncode != 0:
            print(staged.stdout, file=sys.stderr)
            return 1
        linked, lost = 0, []
        for directory in installed:
            root = dest / directory.relative_to(directory.anchor)
            for path in sorted(root.glob("*")):
                if path.is_symlink() or not _is_elf(path):
                    continue
                source = librgpot_of(path, env)
                if source is None:
                    continue
                linked += 1
                if not Path(source).resolve().is_relative_to(dest):
                    lost.append(f"{path.relative_to(dest)}: {source}")
    for line in lost:
        print(f"librgpot is not the installed one for {line}", file=sys.stderr)
    print(f"{linked - len(lost)} of {linked} installed files find librgpot")
    return 1 if lost else 0


if __name__ == "__main__":
    sys.exit(main())
