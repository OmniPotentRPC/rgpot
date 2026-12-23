#!/usr/bin/env python3
# Copyright 2023--present rgpot developers
"""The vendored orcac.h matches its pin, and orcac's own header when given.

The pin names the orcac commit the header was copied from, and
subprojects/orcac.wrap must fetch that same commit. Set ORCAC_SOURCE_DIR to
an orcac checkout to diff the vendored copy against its include/orcac.h;
without it the wrap's directory under subprojects is used when the wrap has
been fetched, and otherwise only the pin is checked.
"""

from __future__ import annotations

import configparser
import os
import re
import sys
from pathlib import Path

from header_pin import read_pin, require, require_digest, require_upstream

MARKER = "/* ---- orcac include/orcac.h ---- */\n"


def vendored_body(header: Path) -> str:
    text = header.read_text(encoding="utf-8")
    require(text.count(MARKER) == 1, f"{header} must hold the marker line once")
    return text.split(MARKER, 1)[1]


def main() -> int:
    root = Path(sys.argv[1]) if len(sys.argv) > 1 else Path.cwd()
    orcac_dir = root / "CppCore" / "rgpot" / "ORCACPot"
    body = vendored_body(orcac_dir / "orcac.h")
    pin = read_pin(orcac_dir / "orcac.h.pin")

    require_digest("orcac.h", body, pin)
    abi = re.search(r"^#define ORCAC_ABI_VERSION (\d+)\b", body, re.MULTILINE)
    require(abi is not None, "orcac.h defines no ORCAC_ABI_VERSION")
    require(
        abi.group(1) == pin.get("abi"),
        f"ORCAC_ABI_VERSION {abi.group(1)} but the pin says {pin.get('abi')}",
    )
    require(
        pin.get("state") == "frozen",
        f"orcac.h pin state is {pin.get('state')!r}; rgpot builds on a frozen ABI",
    )

    wrap = configparser.ConfigParser()
    wrap.read(root / "subprojects" / "orcac.wrap", encoding="utf-8")
    revision = wrap.get("wrap-git", "revision", fallback=None)
    require(
        revision == pin.get("commit"),
        f"subprojects/orcac.wrap fetches {revision}, the pin names {pin.get('commit')}",
    )

    source = os.environ.get("ORCAC_SOURCE_DIR")
    tree = root / "subprojects" / wrap.get("wrap-git", "directory", fallback="orcac")
    if not source and (tree / "include" / "orcac.h").is_file():
        source = str(tree)
    if source:
        require_upstream("orcac.h", body, Path(source) / "include" / "orcac.h")
    print(f"ok: orcac.h matches its pin ({pin.get('state')}, abi {pin.get('abi')})")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
