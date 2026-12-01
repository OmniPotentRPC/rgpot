# Copyright 2023--present rgpot developers
"""cp2k_get_version can report a host release token.

The default text stays "rgpot" plus the project version. RGPOT_HOST_RELEASE
set to exactly 1 writes "CP2K version 2026.1". GROMACS wraps that text as
"enabled (" + text + ")" and, on the sources that define
qmmmRequiresMpiThreadMultiple, requires MPI_THREAD_MULTIPLE unless the
wrapped text is a release it recognizes. The token above is such a release.
The energy in Hartree and the forces in Hartree/Bohr do not change.
"""

from __future__ import annotations

import ctypes
import json
import os
import subprocess
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))
import dropin_case as dc  # noqa: E402

LIB = os.environ.get("RGPOT_GROMACS_DROPIN", "")
need_lib = pytest.mark.skipif(not LIB, reason="needs RGPOT_GROMACS_DROPIN")

# Default-path energy (Hartree) and forces (Hartree/Bohr) of the two-atom
# frame below, from the library built without this opt-in. The comparison
# allows an absolute difference of 1e-9.
BASE_ENERGY = 0.001179642039993894
BASE_FORCES = (
    -0.004646536472074936,
    0.0,
    0.0,
    0.004646536472074936,
    0.0,
    0.0,
)

PREFIX = "enabled (CP2K version "


def from_chars_u(text: str):
    """The unsigned from_chars used by the host version grammar."""
    if not text or not text[0].isdigit():
        return None, text
    n = 0
    i = 0
    while i < len(text) and text[i].isdigit():
        n = n * 10 + int(text[i])
        if n > 0xFFFFFFFF:
            return None, text
        i += 1
    return n, text[i:]


def requires_thread_multiple(description: str) -> bool:
    """Whether the host version grammar demands the stricter runtime.

    This follows qmmmRequiresMpiThreadMultiple: disabled is false, a missing
    or unrecognized version is true, and a recognized release is true only
    for 2027 and later, 2026 with a minor above 2, or a 2026.2 development
    version. A patch component does not change that, so
    2026.2.1 (Development Version) is true as well.
    """
    if description == "disabled":
        return False
    if not description.startswith(PREFIX) or not description.endswith(")"):
        return True
    body = description[len(PREFIX):-1]
    if body == "":
        return True
    major, rest = from_chars_u(body)
    if major is None or rest == "" or rest[0] != ".":
        return True
    minor, rest = from_chars_u(rest[1:])
    if minor is None:
        return True
    if rest.startswith("."):
        patch, rest = from_chars_u(rest[1:])
        if patch is None:
            return True
    is_dev = rest == " (Development Version)"
    if rest != "" and not is_dev:
        return True
    return (
        major >= 2027
        or (major == 2026 and minor == 2 and is_dev)
        or (major == 2026 and minor > 2)
    )


@need_lib
def test_host_grammar(monkeypatch):
    """Feed the library's own version text through the grammar copy."""
    lib = ctypes.CDLL(LIB)
    _host_release(monkeypatch, None)
    native = _version(lib, 100).decode()
    assert native.startswith("rgpot ")
    assert requires_thread_multiple(f"enabled ({native})") is True
    _host_release(monkeypatch, "1")
    token = _version(lib, 100).decode()
    assert token == "CP2K version 2026.1"
    assert requires_thread_multiple(f"enabled ({token})") is False


def _bind(lib):
    lib.cp2k_get_version.argtypes = [ctypes.c_char_p, ctypes.c_int]
    lib.cp2k_get_version.restype = None


def _version(lib, n: int) -> bytes:
    _bind(lib)
    buf = ctypes.create_string_buffer(n)
    lib.cp2k_get_version(buf, n)
    return buf.value


def _host_release(monkeypatch, value: str | None) -> None:
    """Set or clear RGPOT_HOST_RELEASE. Tests do not inherit the variable."""
    if value is None:
        monkeypatch.delenv("RGPOT_HOST_RELEASE", raising=False)
    else:
        monkeypatch.setenv("RGPOT_HOST_RELEASE", value)


@need_lib
def test_host_token_truncation(monkeypatch):
    _host_release(monkeypatch, "1")
    lib = ctypes.CDLL(LIB)
    assert _version(lib, 100) == b"CP2K version 2026.1"
    assert _version(lib, 8) == b"CP2K ve"
    held = ctypes.create_string_buffer(b"xxxxxxxx")
    lib.cp2k_get_version(held, 0)
    assert held.raw[:8] == b"xxxxxxxx"
    lib.cp2k_get_version(None, 8)
    _host_release(monkeypatch, None)
    assert _version(lib, 100).decode().startswith("rgpot ")
    _host_release(monkeypatch, "0")
    assert _version(lib, 100).decode().startswith("rgpot ")
    _host_release(monkeypatch, "")
    assert _version(lib, 100).decode().startswith("rgpot ")


def _frame(work: Path) -> None:
    symbols = ["Ar", "Ar"]
    x_ang = [[0.0, 0.0, 0.0], [3.4, 0.0, 0.0]]
    lines = []
    for i, (symbol, row) in enumerate(zip(symbols, x_ang)):
        xyz = " ".join(f"{v:7.3f}" for v in row)
        lines.append(
            f"ATOM  {i:5d}  {symbol:<3s}  QM     1     {xyz}  1.00  0.00"
            f"          {symbol:<3s} 0.000000"
        )
    pdb = work / "rgpot.pdb"
    pdb.write_text("\n".join(lines) + "\n")
    (work / "rgpot.inp").write_text(dc.qmi(
        "    POTENTIAL LJ\n    OPTIONS u0 0.0104 psi 3.4 cutoff 8.0\n    CELL NONE",
        pdb=str(pdb),
    ))


def _child() -> None:
    lib = ctypes.CDLL(os.environ["RGPOT_GROMACS_DROPIN"])
    d = ctypes.POINTER(ctypes.c_double)
    lib.cp2k_set_positions.argtypes = [ctypes.c_int, d, ctypes.c_int]
    lib.cp2k_get_forces.argtypes = [ctypes.c_int, d, ctypes.c_int]
    lib.cp2k_get_potential_energy.argtypes = [ctypes.c_int, d]
    work = Path(os.environ["RGPOT_HOST_WORK"])
    buf = ctypes.create_string_buffer(100)
    lib.cp2k_get_version(buf, 100)
    env = ctypes.c_int(0)
    lib.cp2k_init()
    lib.cp2k_create_force_env(ctypes.byref(env), str(work / "rgpot.inp").encode(),
                              str(work / "out.log").encode())
    pos = (ctypes.c_double * 6)(0.0, 0.0, 0.0, 6.0, 0.0, 0.0)
    lib.cp2k_set_positions(env, pos, 6)
    lib.cp2k_calc_energy_force(env)
    energy = ctypes.c_double(0.0)
    lib.cp2k_get_potential_energy(env, ctypes.byref(energy))
    forces = (ctypes.c_double * 6)()
    lib.cp2k_get_forces(env, forces, 6)
    lib.cp2k_destroy_force_env(env)
    lib.cp2k_finalize()
    json.dump({
        "version": buf.value.decode(),
        "energy": energy.value,
        "forces": list(forces),
    }, sys.stdout)


def evaluate(tmp_path: Path, host: str | None) -> dict:
    env = os.environ.copy()
    env.pop("RGPOT_HOST_RELEASE", None)
    if host is not None:
        env["RGPOT_HOST_RELEASE"] = host
    env["RGPOT_HOST_WORK"] = str(tmp_path)
    env["RGPOT_GROMACS_DROPIN"] = LIB
    done = subprocess.run(
        [sys.executable, __file__],
        cwd=tmp_path,
        env=env,
        check=False,
        capture_output=True,
        text=True,
    )
    assert done.returncode == 0, done.stderr
    return json.loads(done.stdout)


@need_lib
def test_token_matches_grammar_and_keeps_energy(tmp_path):
    _frame(tmp_path)
    native = evaluate(tmp_path, None)
    host = evaluate(tmp_path, "1")
    other = evaluate(tmp_path, "true")
    assert native["version"].startswith("rgpot ")
    assert host["version"] == "CP2K version 2026.1"
    assert other["version"].startswith("rgpot ")
    assert requires_thread_multiple(f"enabled ({host['version']})") is False
    assert requires_thread_multiple(f"enabled ({native['version']})") is True
    assert abs(host["energy"] - native["energy"]) <= 1e-9
    assert abs(other["energy"] - native["energy"]) <= 1e-9
    for left, right in zip(host["forces"], native["forces"]):
        assert abs(left - right) <= 1e-9
    for left, right in zip(other["forces"], native["forces"]):
        assert abs(left - right) <= 1e-9


@need_lib
def test_default_matches_parent_to_1e_9(tmp_path):
    assert BASE_ENERGY is not None and BASE_FORCES is not None
    _frame(tmp_path)
    native = evaluate(tmp_path, None)
    assert abs(native["energy"] - BASE_ENERGY) <= 1e-9
    assert len(native["forces"]) == len(BASE_FORCES)
    for left, right in zip(native["forces"], BASE_FORCES):
        assert abs(left - right) <= 1e-9


if __name__ == "__main__":
    _child()
