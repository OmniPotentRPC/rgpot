# Copyright 2023--present rgpot developers
"""Toolchain and archiver choice of scripts/build_rust_core.py.

A fake rustc reports the minimum version declared by the workspace.
No other toolchain is installed. The build must use the supplied cargo.
"""

from __future__ import annotations

import json
import os
import stat
import sys
from pathlib import Path

import pytest

try:
    import tomllib
except ModuleNotFoundError:
    import tomli as tomllib

SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"
sys.path.insert(0, str(SCRIPTS))
import build_rust_core

FAKE_CARGO = """\
import json, os, sys
argv = sys.argv[1:]
target = argv[argv.index("--target-dir") + 1]
out = os.path.join(target, "debug", "librgpot_core.a")
os.makedirs(os.path.dirname(out), exist_ok=True)
with open(out, "wb") as handle:
    handle.write(b"!<arch>\\n")
with open(os.environ["FAKE_CARGO_LOG"], "w") as handle:
    json.dump({"argv": argv, "ar": os.environ.get("AR")}, handle)
"""


def _exe(path: Path, body: str) -> None:
    path.write_text(body)
    path.chmod(path.stat().st_mode | stat.S_IXUSR)


@pytest.fixture
def workspace_rust(tmp_path, monkeypatch):
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    manifest = tomllib.loads((SCRIPTS.parent / "Cargo.toml").read_text(encoding="utf-8"))
    version = manifest["workspace"]["package"]["rust-version"]
    if version.count(".") == 1:
        version += ".0"
    _exe(bin_dir / "rustc", f"#!/bin/sh\necho 'release: {version}'\n")
    _exe(bin_dir / "rustup", "#!/bin/sh\nexit 1\n")
    cargo = bin_dir / "cargo"
    _exe(cargo, f"#!{sys.executable}\n{FAKE_CARGO}")
    monkeypatch.setenv("PATH", f"{bin_dir}{os.pathsep}{os.environ['PATH']}")
    monkeypatch.setenv("FAKE_CARGO_LOG", str(tmp_path / "cargo.json"))
    monkeypatch.setenv("AR", "arm64-apple-darwin20.0.0-ar")
    return tmp_path, cargo


def _run(tmp_path: Path, cargo: Path, *extra: str, monkeypatch) -> dict:
    monkeypatch.setattr(
        sys,
        "argv",
        [
            "build_rust_core.py",
            "--cargo",
            str(cargo),
            "--manifest",
            "rgpot-core/Cargo.toml",
            "--target-dir",
            str(tmp_path / "target"),
            "--profile",
            "debug",
            "--artifact",
            "librgpot_core.a",
            *extra,
            str(tmp_path / "librgpot_core.a"),
            str(tmp_path / "rgpot_rust_built.h"),
        ],
    )
    build_rust_core.main()
    return json.loads((tmp_path / "cargo.json").read_text())


def test_core_builds_with_the_declared_minimum(workspace_rust, monkeypatch):
    tmp_path, cargo = workspace_rust
    log = _run(tmp_path, cargo, monkeypatch=monkeypatch)
    assert (tmp_path / "librgpot_core.a").read_bytes() == b"!<arch>\n"
    assert (tmp_path / "rgpot_rust_built.h").is_file()
    assert "--locked" in log["argv"]


@pytest.mark.skipif(
    not (os.access("/usr/bin/ar", os.X_OK) and os.access("/usr/bin/ranlib", os.X_OK)),
    reason="needs /usr/bin/ar and /usr/bin/ranlib",
)
def test_core_only_uses_system_ar_on_darwin(workspace_rust, monkeypatch):
    tmp_path, cargo = workspace_rust
    monkeypatch.setattr(sys, "platform", "darwin")
    log = _run(tmp_path, cargo, monkeypatch=monkeypatch)
    assert log["ar"] == "/usr/bin/ar"
    assert log["argv"][0] == "build"
