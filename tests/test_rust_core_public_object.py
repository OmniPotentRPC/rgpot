# MIT License
# Copyright 2023--present rgpot developers
"""The object made from the Rust archive keeps no COMDAT group.

The archive holds C++ code too. An inline function that both sides use is
in a COMDAT group of the same name, and the linker keeps one of them.
"""

from __future__ import annotations

import shutil
import subprocess
import sys
from pathlib import Path

import pytest

SCRIPT = Path(__file__).resolve().parents[1] / "scripts" / "rust_core_public_object.py"

_SHARED = """
template <class T> [[gnu::noinline]] T twice(T x) { return x + x; }
inline int &counter() { static int calls = 0; return ++calls, calls; }
"""

pytestmark = pytest.mark.skipif(
    not sys.platform.startswith("linux") or not all(map(shutil.which, ("c++", "ar", "objcopy", "readelf"))),
    reason="needs a C++ compiler and binutils on Linux",
)


def _run(cwd: Path, *command: str) -> subprocess.CompletedProcess[str]:
    return subprocess.run(command, cwd=cwd, capture_output=True, text=True, check=False)


def test_a_shared_inline_function_stays_callable(tmp_path: Path) -> None:
    (tmp_path / "core.cpp").write_text(
        _SHARED + 'extern "C" int core_entry(int x) { return twice(x) + counter(); }\n', encoding="utf-8"
    )
    (tmp_path / "main.cpp").write_text(
        _SHARED
        + 'extern "C" int core_entry(int);\n'
        + "int main() { return core_entry(2) == 5 && twice(3) + counter() == 7 ? 0 : 1; }\n",
        encoding="utf-8",
    )
    (tmp_path / "names.txt").write_text("core_entry\n", encoding="utf-8")
    steps = (
        ("c++", "-O1", "-fPIC", "-c", "core.cpp"),
        ("c++", "-O1", "-fPIC", "-c", "main.cpp"),
        ("ar", "rcs", "libcore.a", "core.o"),
        (sys.executable, str(SCRIPT), "--objcopy", "objcopy", "--cc", "c++", "--")
        + ("libcore.a", "public.o", "names.txt"),
        ("c++", "public.o", "main.o", "-o", "main"),
        ("./main",),
    )
    for step in steps:
        done = _run(tmp_path, *step)
        assert done.returncode == 0, f"{step}: {done.stderr}"
