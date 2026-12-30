#!/usr/bin/env python3
# Copyright 2023--present rgpot developers
"""The vendored rgsafemath headers match third_party/rgsafemath/PIN.

The C and C++ kernels include these headers and rgpot-pair links the crate
rgsafemath-core. Both have to be of one version, or the same Morse pair can
have other last bits in Rust than in C.

Set RGSAFEMATH_SOURCE_DIR to an rgsafemath checkout at the pinned commit to
compare the copies with its files as well.
"""

from __future__ import annotations

import os
import re
import sys
from pathlib import Path

from header_pin import read_pin, require, require_digest, require_upstream


def first(pattern: str, path: Path) -> str:
    found = re.search(pattern, path.read_text(encoding="utf-8"), re.MULTILINE)
    require(found is not None, f"{path} names no version of rgsafemath-core")
    return found.group(1)


def locked_for_pair(lock: Path) -> str:
    """The rgsafemath-core that rgpot-pair links; eindir-core may lock another."""
    pair = first(r'^name = "rgpot-pair"\n((?:.+\n)+)', lock)
    # Cargo.lock adds the version to a dependency only when it has several.
    named = re.search(r'^ "rgsafemath-core ([^" ]+)', pair, re.MULTILINE)
    if named:
        return named.group(1)
    return first(r'^name = "rgsafemath-core"\nversion = "([^"]+)"$', lock)


def main() -> int:
    root = Path(sys.argv[1]) if len(sys.argv) > 1 else Path.cwd()
    vendored = root / "third_party" / "rgsafemath"
    pin = read_pin(vendored / "PIN")
    digests = dict(
        line.split()[1:]
        for line in (vendored / "PIN").read_text(encoding="utf-8").splitlines()
        if line.startswith("sha256 ")
    )
    headers = {path.name for path in vendored.glob("*.h*")}
    require(
        headers == {Path(name).name for name in digests},
        f"the pin names {sorted(digests)}, the directory has {sorted(headers)}",
    )

    source = os.environ.get("RGSAFEMATH_SOURCE_DIR")
    for path, digest in digests.items():
        name = Path(path).name
        body = (vendored / name).read_text(encoding="utf-8")
        require_digest(name, body, {"sha256": digest})
        if source:
            require_upstream(name, body, Path(source) / path)

    version = pin["version"]
    asked = first(
        r'^rgsafemath-core = "([^"]+)"$', root / "rgpot-pair" / "Cargo.toml"
    )
    locked = locked_for_pair(root / "Cargo.lock")
    require(
        asked == version and locked == version,
        f"the headers are rgsafemath {version}, rgpot-pair asks for {asked} "
        f"and Cargo.lock has {locked} for it",
    )
    print(f"ok: the rgsafemath headers match their pin and the crate ({version})")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
