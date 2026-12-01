#!/usr/bin/env python3
# Copyright 2023--present rgpot developers
"""meam_stress_bench returns 2 for a missing reference, a non-integer
repeat count, and a repeat count below 1.

The working directory is the source root. The only argument is the bench binary.
"""

from __future__ import annotations

import subprocess
import sys


def run(bench: str, args: list[str]) -> subprocess.CompletedProcess[str]:
    return subprocess.run([bench, *args], capture_output=True, text=True, check=False)


def main() -> int:
    if len(sys.argv) != 2:
        print("usage: check_meam_stress_bench.py BENCH", file=sys.stderr)
        return 1
    bench = sys.argv[1]
    library = "CppCore/tests/data/meam/library.meam"
    parameters = "CppCore/tests/data/meam/Ni.meam"
    reference = "CppCore/tests/data/meam/ni_cubic.ref"
    missing = run(
        bench,
        [library, parameters, "Ni", "CppCore/tests/data/meam/no-such.ref", "2"],
    )
    if missing.returncode != 2 or "cannot open" not in missing.stderr:
        print(
            f"missing reference: code {missing.returncode} stderr {missing.stderr!r}",
            file=sys.stderr,
        )
        return 1
    for repeats in ("2.5", "abc"):
        got = run(bench, [library, parameters, "Ni", reference, repeats])
        if got.returncode != 2 or got.stderr.strip() != "repeats is not an integer":
            print(
                f"repeats {repeats}: code {got.returncode} stderr {got.stderr!r}",
                file=sys.stderr,
            )
            return 1
    for repeats in ("0", "-1"):
        got = run(bench, [library, parameters, "Ni", reference, repeats])
        if got.returncode != 2 or got.stderr.strip() != "repeats must be at least 1":
            print(
                f"repeats {repeats}: code {got.returncode} stderr {got.stderr!r}",
                file=sys.stderr,
            )
            return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
