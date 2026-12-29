# Copyright 2023--present rgpot developers
"""What the tests of the vendored C headers share."""

from __future__ import annotations

import difflib
import hashlib
import re
import sys
from pathlib import Path


def require(condition: bool, message: str) -> None:
    if not condition:
        raise AssertionError(message)


def read_pin(pin: Path) -> dict[str, str]:
    """The fields of a pin file, one ``key value`` or ``key: value`` a line."""
    fields = {}
    for line in pin.read_text(encoding="utf-8").splitlines():
        if not line or line.startswith("#"):
            continue
        key, value = re.split(r":?\s+", line, maxsplit=1)
        fields[key] = value.strip()
    return fields


def require_digest(name: str, body: str, pin: dict[str, str]) -> None:
    digest = hashlib.sha256(body.encode("utf-8")).hexdigest()
    require(
        digest == pin.get("sha256"),
        f"{name} changed without its pin: sha256 {digest}, pin {pin.get('sha256')}",
    )


def require_upstream(name: str, body: str, upstream: Path) -> None:
    """``body`` is the file ``upstream``; prints how they differ otherwise."""
    text = upstream.read_text(encoding="utf-8")
    if text != body:
        sys.stdout.writelines(
            difflib.unified_diff(
                text.splitlines(keepends=True),
                body.splitlines(keepends=True),
                fromfile=str(upstream),
                tofile=name,
            )
        )
        raise AssertionError(f"vendored {name} differs from {upstream}")
    print(f"ok: vendored {name} equals {upstream}")
