# Copyright 2023--present rgpot developers
"""The version-drift check accepts the tree as it is."""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]


def test_version_drift_accepts_the_tree():
    pytest.importorskip("cogapp")
    proc = subprocess.run(
        [sys.executable, str(ROOT / "ci" / "version" / "check_drift.py")],
        cwd=ROOT,
        capture_output=True,
        text=True,
        check=False,
    )
    assert proc.returncode == 0, proc.stderr
