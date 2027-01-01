#!/usr/bin/env python3
# MIT License
# Copyright 2023--present rgpot developers
"""stop-closed-pr.yml stops every workflow that runs once per pull request.

Its list has to name each workflow whose concurrency group holds the pull
request number, and no other workflow may start on `closed`.
"""

from __future__ import annotations

import re
import sys
from pathlib import Path

WORKFLOWS = Path(__file__).resolve().parents[2] / ".github" / "workflows"
STOP = "stop-closed-pr.yml"
GROUP = (
    "  group: ${{ github.workflow }}"
    "-${{ github.event.pull_request.number || github.ref }}\n"
)
STOP_GROUP = (
    "      group: ${{ matrix.workflow }}-${{ github.event.pull_request.number }}\n"
)


def trigger(text: str) -> str:
    """The `pull_request` block of `on`, or an empty string."""
    found = re.search(r"^  pull_request:.*\n(?:    .*\n| *\n)*", text, re.M)
    return found.group(0) if found else ""


def main() -> int:
    errors = []
    grouped = set()
    for path in sorted(WORKFLOWS.glob("*.y*ml")):
        text = path.read_text(encoding="utf-8")
        block = trigger(text)
        if not block or path.name == STOP:
            continue
        if re.search(r"\bclosed\b", block):
            errors.append(f"{path.name} starts on closed")
        if f"\n{GROUP}" in text:
            grouped.add(re.search(r"^name: (.+)$", text, re.M).group(1))

    stop = (WORKFLOWS / STOP).read_text(encoding="utf-8")
    listed = re.findall(r"^          - (.+)$", stop, re.M)
    if "types: [closed]" not in trigger(stop):
        errors.append(f"{STOP} does not start on closed only")
    if STOP_GROUP not in stop:
        errors.append(f"{STOP} does not join the group of the listed workflow")
    if not grouped:
        errors.append("no workflow has a group per pull request")
    for name in sorted(grouped - set(listed)):
        errors.append(f"{STOP} does not list {name!r}")
    for name in sorted(set(listed) - grouped):
        errors.append(f"{STOP} lists {name!r}, which has no such group")

    for error in errors:
        print(error, file=sys.stderr)
    return 1 if errors else 0


if __name__ == "__main__":
    sys.exit(main())
