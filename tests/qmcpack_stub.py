#!/usr/bin/env python3
# Copyright 2023--present rgpot developers
"""Stand-in for a QMCPACK executable in the QMCPot tests.

Usage: qmcpack_stub.py DECK [MODE]

Reads DECK, refuses one that still holds an ``@RGPOT_`` token or has no
position rows between the ``<!-- positions -->`` markers, and writes two
series into the working directory: ``stub.s000.scalar.dat``, the reference
series with every energy raised by one hartree (the role of a VMC section),
and ``stub.s001.scalar.dat``, the reference series itself. The deck is
copied to ``deck.seen`` so a test can read what the run was given.

MODE is ``ok`` (the default), ``fail`` (write to stderr and exit 3),
``silent`` (exit 0 without a scalar.dat), ``short`` (eight rows only) or
``twists`` (two files for the last series).
"""

from __future__ import annotations

import sys
from pathlib import Path

FIXTURE = (
    Path(__file__).resolve().parent.parent
    / "CppCore/tests/data/qmcpack/heg_SJ_dmc.s001.scalar.dat"
)


def shifted(lines: list[str], offset: float) -> list[str]:
    names = lines[0].lstrip("#").split()
    column = names.index("LocalEnergy")
    out = [lines[0]]
    for line in lines[1:]:
        fields = line.split()
        fields[column] = f"{float(fields[column]) + offset:.10e}"
        out.append("  ".join(fields) + "\n")
    return out


def main() -> int:
    deck = Path(sys.argv[1]).read_text(encoding="utf-8")
    mode = sys.argv[2] if len(sys.argv) > 2 else "ok"
    Path("deck.seen").write_text(deck, encoding="utf-8")
    if "@RGPOT_" in deck:
        print("qmcpack stub: the deck holds an unreplaced token", file=sys.stderr)
        return 4
    start = deck.find("<!-- positions -->")
    end = deck.find("<!-- /positions -->")
    rows = deck[start:end].splitlines()[1:] if 0 <= start < end else []
    if not rows or any(len(row.split()) != 3 for row in rows if row.strip()):
        print("qmcpack stub: no position rows in the deck", file=sys.stderr)
        return 5
    if mode == "fail":
        print("QMCPACK-STUB-STDERR-MARKER walker population collapsed", file=sys.stderr)
        return 3
    if mode == "silent":
        return 0
    lines = FIXTURE.read_text(encoding="utf-8").splitlines(keepends=True)
    if mode == "short":
        lines = lines[:9]
    Path("stub.s000.scalar.dat").write_text("".join(shifted(lines, 1.0)), encoding="utf-8")
    if mode == "twists":
        Path("stub.g000.s001.scalar.dat").write_text("".join(lines), encoding="utf-8")
        Path("stub.g001.s001.scalar.dat").write_text("".join(lines), encoding="utf-8")
    else:
        Path("stub.s001.scalar.dat").write_text("".join(lines), encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
