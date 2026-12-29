# MIT License
# Copyright 2023--present rgpot developers
"""A neighbour search from the installed package.

The loader keeps the first linkcell library it opened for the life of
the process. Clearing RGPOT_LINKCELL_LIBRARY in that process does not
drop a library an earlier test already opened. The check starts a new
interpreter with both runtime variables absent. The neighbour search
opens linkcell. The same process then wraps one vector through the
loaded librgpot, which opens minimage from that library's directory.
It passes when both files are beside the librgpot the new interpreter
loaded. It skips only when RGPOT_LINKCELL_LIBRARY is unset in the
parent, every path the loader names is absent, this install has a
RECORD, and that RECORD does not list the linkcell library. A
dangling symlink counts as present, so it is not absent. That skip
is a wheel that shipped no beside copy. When the parent was given
the variable, the install was told where the library is, and a
missing beside copy fails the test. A build tree or an install with
no RECORD is expected to carry the copy, so a missing copy there
fails too. The failure message is the loader error. A named
candidate that is on disk and does not load fails the test as well.
A minimage wrap that does not succeed fails the test as well.
"""

from __future__ import annotations

import math
import os
import pathlib
import subprocess
import sys

import numpy as np
import pytest

import rgpot

_CHILD = """
import ctypes
import math
import os
import pathlib
import sys

import numpy as np
import rgpot

assert "RGPOT_LINKCELL_LIBRARY" not in os.environ
assert "RGPOT_MINIMAGE_LIBRARY" not in os.environ
positions = np.array([[0.0, 0.0, 0.0], [1.5, 0.0, 0.0]], dtype=np.float64)
types = np.array([0, 0], dtype=np.int32)
box = np.eye(3, dtype=np.float64) * 20.0
energy, forces, variance = rgpot.LJPot()(positions, types, box)
assert math.isfinite(float(energy))
assert forces.shape == (2, 3)
assert np.all(np.isfinite(forces))
assert math.isfinite(float(variance))
assert np.allclose(forces[0] + forces[1], 0.0, atol=1e-9)
print("BESIDE_OK", float(energy))


def loaded_librgpot() -> str:
    if sys.platform.startswith("linux"):
        with open("/proc/self/maps", encoding="utf-8", errors="replace") as handle:
            for line in handle:
                if "librgpot.so" not in line:
                    continue
                path = line.rsplit(" ", 1)[-1].strip()
                if path and pathlib.Path(path).is_file():
                    return path
        raise RuntimeError("the loaded librgpot was not found")
    if sys.platform == "darwin":
        dyld = ctypes.CDLL("/usr/lib/libSystem.B.dylib")
        dyld._dyld_image_count.restype = ctypes.c_uint32
        dyld._dyld_get_image_name.argtypes = (ctypes.c_uint32,)
        dyld._dyld_get_image_name.restype = ctypes.c_char_p
        for index in range(dyld._dyld_image_count()):
            raw = dyld._dyld_get_image_name(index)
            if not raw:
                continue
            text = os.fsdecode(raw)
            name = pathlib.Path(text).name
            if not name.startswith("librgpot") or ".dylib" not in name:
                continue
            if pathlib.Path(text).is_file():
                return text
        raise RuntimeError("the loaded librgpot was not found")
    if sys.platform == "win32":
        kernel = ctypes.WinDLL("kernel32", use_last_error=True)
        kernel.GetModuleHandleW.argtypes = (ctypes.c_wchar_p,)
        kernel.GetModuleHandleW.restype = ctypes.c_void_p
        kernel.GetModuleFileNameW.argtypes = (
            ctypes.c_void_p,
            ctypes.c_wchar_p,
            ctypes.c_uint32,
        )
        kernel.GetModuleFileNameW.restype = ctypes.c_uint32
        for stem in ("rgpot.dll", "librgpot.dll"):
            handle = kernel.GetModuleHandleW(stem)
            if not handle:
                continue
            buf = ctypes.create_unicode_buffer(32768)
            got = kernel.GetModuleFileNameW(handle, buf, len(buf))
            if got and pathlib.Path(buf.value).is_file():
                return buf.value
        raise RuntimeError("the loaded librgpot was not found")
    root = (
        pathlib.Path(rgpot.__file__).resolve().parent.parent
        / ".rgpot.mesonpy.libs"
    )
    for path in sorted(p for p in root.glob("librgpot.so*") if p.is_file()):
        return str(path)
    raise RuntimeError("the loaded librgpot was not found")

lib = ctypes.CDLL(loaded_librgpot())
lib.rgpot_minimage_wrap.argtypes = [
    ctypes.POINTER(ctypes.c_double),
    ctypes.POINTER(ctypes.c_int32),
    ctypes.POINTER(ctypes.c_double),
    ctypes.c_size_t,
    ctypes.POINTER(ctypes.c_double),
]
lib.rgpot_minimage_wrap.restype = ctypes.c_int32
cell = (ctypes.c_double * 9)(10.0, 0.0, 0.0, 0.0, 10.0, 0.0, 0.0, 0.0, 10.0)
periodic = (ctypes.c_int32 * 3)(1, 1, 1)
diffs = (ctypes.c_double * 3)(25.0, 0.0, 0.0)
wrapped = (ctypes.c_double * 3)()
status = lib.rgpot_minimage_wrap(cell, periodic, diffs, 1, wrapped)
if status != 0:
    raise RuntimeError(f"minimage wrap status {status}")
if abs(abs(wrapped[0]) - 5.0) > 1e-9 or wrapped[1] != 0.0 or wrapped[2] != 0.0:
    raise RuntimeError(
        f"minimage wrap wrote {wrapped[0]} {wrapped[1]} {wrapped[2]}"
    )
print("MINIMAGE_OK", float(wrapped[0]))
"""

# The loader names each place it looked as "source: path: reason".
_SOURCES = (
    "setLinkcellLibrary",
    "RGPOT_LINKCELL_LIBRARY",
    "beside librgpot",
    "installed with rgpot",
)


def _candidate_paths(stderr: str) -> list[str] | None:
    """Paths from a failed linkcell search.

    None when stderr is not that search. An empty list when the loader
    reported that it had no candidate.
    """
    if "needs the linkcell library" not in stderr:
        return None
    marker = "Searched, in order:"
    at = stderr.find(marker)
    if at < 0:
        return None
    body = stderr[at + len(marker) :]
    if "no candidate:" in body:
        return []
    paths: list[str] = []
    for line in body.splitlines():
        if not line.startswith("  "):
            continue
        text = line[2:]
        source = next(
            (name for name in _SOURCES if text.startswith(name + ": ")),
            None,
        )
        if source is None:
            return None
        rest = text[len(source) + 2 :]
        path, sep, _why = rest.partition(": ")
        if not sep or not path:
            return None
        paths.append(path)
    if not paths:
        return None
    return paths


_LINKCELL_NAMES = frozenset(
    {
        "liblinkcell.so",
        "liblinkcell.dylib",
        "linkcell.dll",
    }
)


def _wheel_omits_linkcell() -> bool:
    """True when a RECORD is present and does not list linkcell.

    No RECORD is a build tree or a plain install. That layout is
    expected to carry the beside copy, so a missing file is a failure.
    """
    root = pathlib.Path(rgpot.__file__).resolve().parent.parent
    records = sorted(root.glob("rgpot-*.dist-info/RECORD"))
    if not records:
        return False
    for record in records:
        text = record.read_text(encoding="utf-8", errors="replace")
        for line in text.splitlines():
            rel = line.split(",", 1)[0]
            if pathlib.PurePosixPath(rel).name in _LINKCELL_NAMES:
                return False
    return True


def _missing_paths(stderr: str) -> bool:
    paths = _candidate_paths(stderr)
    if not paths:
        return False
    # lexists is true for a dangling symlink. That name is present, so
    # the test fails when the loader cannot open it.
    return all(not os.path.lexists(path) for path in paths)


def _skip_absent_wheel(stderr: str) -> bool:
    """The only skip. Same conditions as the skip message.

    RGPOT_LINKCELL_LIBRARY is unset in the parent, every path the
    loader names is absent to lexists, a RECORD exists, and no
    RECORD line names liblinkcell.so, liblinkcell.dylib, or
    linkcell.dll. A set parent variable, no RECORD, an empty
    candidate list, a dangling symlink, or a path that is present
    and does not load is not this case.
    """
    if os.environ.get("RGPOT_LINKCELL_LIBRARY"):
        return False
    if not _missing_paths(stderr):
        return False
    return _wheel_omits_linkcell()


def _fail(proc: subprocess.CompletedProcess[str]) -> None:
    if proc.stderr:
        raise AssertionError(proc.stderr)
    raise AssertionError(f"child exit {proc.returncode}")


def _search() -> None:
    positions = np.array([[0.0, 0.0, 0.0], [1.5, 0.0, 0.0]], dtype=np.float64)
    types = np.array([0, 0], dtype=np.int32)
    box = np.eye(3, dtype=np.float64) * 20.0
    energy, forces, variance = rgpot.LJPot()(positions, types, box)
    assert math.isfinite(float(energy))
    assert forces.shape == (2, 3)
    assert np.all(np.isfinite(forces))
    assert math.isfinite(float(variance))


def test_installed_package_runs_a_neighbour_search() -> None:
    # An earlier test, or this call, may already have opened the library
    # named by the variable. The process keeps that load.
    if os.environ.get("RGPOT_LINKCELL_LIBRARY"):
        _search()
    env = os.environ.copy()
    env.pop("RGPOT_LINKCELL_LIBRARY", None)
    env.pop("RGPOT_MINIMAGE_LIBRARY", None)
    proc = subprocess.run(
        [sys.executable, "-c", _CHILD],
        env=env,
        capture_output=True,
        text=True,
        check=False,
    )
    if proc.returncode != 0:
        if _skip_absent_wheel(proc.stderr):
            pytest.skip(
                "RGPOT_LINKCELL_LIBRARY is unset, every named linkcell "
                "path is absent, and this install's RECORD does not "
                "list the linkcell library."
            )
        _fail(proc)
    assert "BESIDE_OK" in proc.stdout
    assert "MINIMAGE_OK" in proc.stdout
