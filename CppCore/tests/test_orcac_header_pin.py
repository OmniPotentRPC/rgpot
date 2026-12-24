#!/usr/bin/env python3
# Copyright 2023--present rgpot developers
"""The vendored orcac.h matches its pin and the v0.1.1 release archive.

The pin names the orcac commit and tree the header was copied from.
subprojects/orcac.wrap fetches that release as a wrap-file. Set
ORCAC_SOURCE_DIR to an orcac checkout to diff the vendored copy against
its include/orcac.h; without it the wrap's directory under subprojects
is used when the wrap has been fetched, and otherwise only the pin is
checked.
"""

from __future__ import annotations

import configparser
import os
import re
import sys
from pathlib import Path

from header_pin import read_pin, require, require_digest, require_upstream

MARKER = "/* ---- orcac include/orcac.h ---- */\n"

# orcac tag v0.1.1: commit, tree, and the release archive.
EXPECTED_COMMIT = "1d8b9cd72f3dbe0f45856ae5c438c308ed52a645"
EXPECTED_TREE = "3dad1e4d656c118f9713297d9f3f3fa7cbeed803"
EXPECTED_URL = "https://github.com/OmniPotentRPC/orcac/archive/refs/tags/v0.1.1.tar.gz"
EXPECTED_SOURCE_HASH = "7c8fe275fd3584f824ead301fc3b306139ed1276b0294e4cd37fcf6dd03a92dd"
EXPECTED_DIRECTORY = "orcac-0.1.1"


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
    require(
        pin.get("commit") == EXPECTED_COMMIT,
        f"orcac.h.pin names commit {pin.get('commit')}, v0.1.1 is {EXPECTED_COMMIT}",
    )
    require(
        pin.get("tree") == EXPECTED_TREE,
        f"orcac.h.pin names tree {pin.get('tree')}, v0.1.1 is {EXPECTED_TREE}",
    )

    wrap = configparser.ConfigParser()
    wrap.read(root / "subprojects" / "orcac.wrap", encoding="utf-8")
    require("wrap-file" in wrap, "subprojects/orcac.wrap is not a wrap-file")
    require("wrap-git" not in wrap, "subprojects/orcac.wrap still has a wrap-git section")
    source_url = wrap.get("wrap-file", "source_url", fallback=None)
    source_hash = wrap.get("wrap-file", "source_hash", fallback=None)
    directory = wrap.get("wrap-file", "directory", fallback=None)
    require(
        source_url == EXPECTED_URL,
        f"subprojects/orcac.wrap fetches {source_url}, v0.1.1 is {EXPECTED_URL}",
    )
    require(
        source_hash == EXPECTED_SOURCE_HASH,
        f"subprojects/orcac.wrap source_hash is {source_hash}, v0.1.1 is {EXPECTED_SOURCE_HASH}",
    )
    require(
        directory == EXPECTED_DIRECTORY,
        f"subprojects/orcac.wrap directory is {directory}, v0.1.1 is {EXPECTED_DIRECTORY}",
    )

    source = os.environ.get("ORCAC_SOURCE_DIR")
    tree = root / "subprojects" / (directory or "orcac")
    if not source and (tree / "include" / "orcac.h").is_file():
        source = str(tree)
    if source:
        require_upstream("orcac.h", body, Path(source) / "include" / "orcac.h")
    print(f"ok: orcac.h matches its pin ({pin.get('state')}, abi {pin.get('abi')})")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
