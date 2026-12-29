#!/usr/bin/env python3
# MIT License
# Copyright 2023--present rgpot developers
"""fetch-pinned.sh asks again when a fetch fails, and gives up after five."""

from __future__ import annotations

import os
import subprocess
import sys
import tempfile
from pathlib import Path

SCRIPT = Path(__file__).resolve().parent / "fetch-pinned.sh"
INIT = "init --quiet"
FETCH = "fetch --quiet --depth 1 https://example.invalid/r c0ffee"
CHECKOUT = "checkout --quiet FETCH_HEAD"

# Both stand-ins write their call to LOG. A fetch fails REFUSALS times.
GIT = """#!/bin/bash
shift 2
echo "$*" >> "$LOG"
[ "$1" != fetch ] || [ "$(grep -c '^fetch' "$LOG")" -gt "$REFUSALS" ]
"""
SLEEP = """#!/bin/bash
echo "sleep $1" >> "$LOG"
"""


def run(refusals: int) -> tuple[int, list[str]]:
    with tempfile.TemporaryDirectory(prefix="rgpot-fetch-") as name:
        work = Path(name)
        for tool, body in (("git", GIT), ("sleep", SLEEP)):
            path = work / tool
            path.write_text(body)
            path.chmod(0o755)
        log = work / "log"
        got = subprocess.run(
            ["bash", str(SCRIPT), str(work / "tree"), "https://example.invalid/r", "c0ffee"],
            env={
                **os.environ,
                "PATH": f"{work}:{os.environ['PATH']}",
                "LOG": str(log),
                "REFUSALS": str(refusals),
            },
            capture_output=True,
            timeout=20,
            check=False,
        )
        return got.returncode, log.read_text().splitlines()


def main() -> int:
    cases = {
        0: (0, [INIT, FETCH, CHECKOUT]),
        2: (0, [INIT, FETCH, "sleep 8", FETCH, "sleep 16", FETCH, CHECKOUT]),
        5: (
            1,
            [INIT, FETCH, "sleep 8", FETCH, "sleep 16", FETCH, "sleep 24", FETCH, "sleep 32", FETCH],
        ),
    }
    for refusals, want in cases.items():
        got = run(refusals)
        if got != want:
            print(f"{refusals} refusals: got {got}, wanted {want}", file=sys.stderr)
            return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
