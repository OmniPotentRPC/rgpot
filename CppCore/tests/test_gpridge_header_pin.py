#!/usr/bin/env python3
# Copyright 2023--present rgpot developers
"""The vendored gpridge_c.h matches third_party/gpridge/PIN.

Set GPRIDGE_SOURCE_DIR to a gpridge checkout at the pinned commit to compare
the copy with its gpr/capi/gpridge_c.h as well.
"""

from __future__ import annotations

import os
import re
import sys
from pathlib import Path

from header_pin import read_pin, require, require_digest, require_upstream

NAME = "gpridge_c.h"


def main() -> int:
    root = Path(sys.argv[1]) if len(sys.argv) > 1 else Path.cwd()
    vendored = root / "third_party" / "gpridge"
    body = (vendored / NAME).read_text(encoding="utf-8")
    pin = read_pin(vendored / "PIN")

    require_digest(NAME, body, pin)
    abi = ".".join(
        re.search(rf"^#define GPR_C_ABI_{part} (\d+)\b", body, re.MULTILINE).group(1)
        for part in ("MAJOR", "MINOR")
    )
    require(abi == pin.get("abi"), f"{NAME} declares ABI {abi}, the pin {pin.get('abi')}")

    source = os.environ.get("GPRIDGE_SOURCE_DIR")
    if source:
        require_upstream(NAME, body, Path(source) / pin["path"])
    print(f"ok: {NAME} matches its pin ({pin['tag']}, C ABI {abi})")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
