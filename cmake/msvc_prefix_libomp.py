#!/usr/bin/env python3
# Copyright 2023--present rgpot developers
"""Find a redistributable LLVM OpenMP import library on the toolchain prefix.

Print the path of the import library when both files exist and the
import library names ``libomp.dll``. Visual Studio's ``libomp140`` DLL is
not redistributable, so an import library that names it is rejected. The
search is the active conda prefix and the directory beside ``flang``. It
does not walk a Visual Studio installation.
"""

from __future__ import annotations

import os
import shutil
import sys
from pathlib import Path


def candidate_pairs(env: dict[str, str]) -> list[tuple[Path, Path]]:
    pairs: list[tuple[Path, Path]] = []
    lib = env.get("LIBRARY_LIB")
    bindir = env.get("LIBRARY_BIN")
    if lib and bindir:
        pairs.append((Path(lib) / "libomp.lib", Path(bindir) / "libomp.dll"))
    for key in ("CONDA_PREFIX", "PREFIX"):
        root = env.get(key)
        if not root:
            continue
        base = Path(root) / "Library"
        pairs.append((base / "lib" / "libomp.lib", base / "bin" / "libomp.dll"))
    path = env.get("PATH", "")
    flang = shutil.which("flang", path=path) or shutil.which("flang.exe", path=path)
    if flang:
        flang_bin = Path(flang).resolve().parent
        pairs.append((flang_bin.parent / "lib" / "libomp.lib", flang_bin / "libomp.dll"))
    return pairs


def redistributable(lib: Path) -> bool:
    if not lib.is_file():
        return False
    data = lib.read_bytes().lower()
    # libomp140*.dll is the Visual Studio LLVM runtime under debug_nonredist.
    if b"libomp140" in data:
        return False
    return b"libomp.dll" in data


def find_prefix_libomp(env: dict[str, str]) -> tuple[Path, Path] | None:
    seen: set[tuple[str, str]] = set()
    for lib, dll in candidate_pairs(env):
        key = (os.path.normcase(str(lib)), os.path.normcase(str(dll)))
        if key in seen:
            continue
        seen.add(key)
        if lib.is_file() and dll.is_file() and redistributable(lib):
            return lib, dll
    return None


if __name__ == "__main__":
    found = find_prefix_libomp(dict(os.environ))
    if found is None:
        sys.exit(1)
    print(found[0].as_posix())
