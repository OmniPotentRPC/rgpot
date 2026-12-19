#!/usr/bin/env python3
# MIT License
# Copyright 2023--present rgpot developers
"""Run the linkcell sanitizer build-flag shell test."""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path


def main() -> int:
    script = Path(__file__).resolve().parent / "test_linkcell_sanitize.sh"
    got = subprocess.run(["bash", str(script)], check=False)
    return got.returncode


if __name__ == "__main__":
    sys.exit(main())
