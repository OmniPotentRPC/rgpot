#!/usr/bin/env python3
"""Fail when a version copy drifts.

cogapp ``--check`` compares the text between ``[[[cog`` and ``[[[end`` with
what the generator would write. The JSON entries of files.txt have no
markers, so their version and release date are compared here.
"""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]


def main() -> None:
    listing = ROOT / "ci" / "version" / "files.txt"
    proc = subprocess.run(
        [
            sys.executable,
            "-m",
            "cogapp",
            "-I",
            str(ROOT / "ci" / "version"),
            "--check",
            f"@{listing}",
        ],
        cwd=ROOT,
        check=False,
    )
    if proc.returncode != 0:
        sys.exit(proc.returncode)
    require_json_in_step()


def require_json_in_step() -> None:
    """The JSON entries of files.txt carry the Cargo.toml version and date."""
    sys.path.insert(0, str(ROOT / "ci" / "version"))
    import rgpot_version

    stale = rgpot_version.stale_json()
    if stale:
        raise SystemExit(
            "version or release date drifted in "
            + ", ".join(stale)
            + "; run pixi r -e version release-cog"
        )


if __name__ == "__main__":
    main()
