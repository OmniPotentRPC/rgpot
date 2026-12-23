#!/usr/bin/env python3
# Copyright 2023--present rgpot developers
"""Compare the vendored engine generation macros with the engine headers.

The headers are not on the include path of every build, so the numbers
are mirrored into the vendored C ABI headers. When a checkout of the
engine is found, the mirror is compared with that header and the pin
must name the same number. Otherwise the pin is what stands in for the
header.
"""

from __future__ import annotations

import os
import sys
from pathlib import Path

# Pins are the macro values in the engine headers this mirror copies.
CPMDC_ABI_PIN = 0
CPMDC_PRE_SYMBOL_PIN = 0
NWCHEMC_ABI_PIN = 1
NWCHEMC_PRE_SYMBOL_PIN = 1


def macro_value(text: str, name: str) -> int:
    prefix = f"#define {name} "
    found = None
    for line in text.splitlines():
        stripped = line.strip()
        if not stripped.startswith(prefix):
            continue
        token = stripped[len(prefix) :].split()[0]
        found = int(token, 10)
    if found is None:
        raise AssertionError(f"{name} is not defined")
    return found


def engine_header(
    root: Path,
    filename: str,
    sibling: str,
    file_env: str,
    dir_env: str,
) -> tuple[Path | None, str]:
    candidates: list[tuple[Path, str]] = []
    named = os.environ.get(file_env)
    if named:
        candidates.append((Path(named), file_env))
    directory = os.environ.get(dir_env)
    if directory:
        candidates.append((Path(directory) / "include" / filename, dir_env))
    candidates.append((root.parent / sibling / "include" / filename, "sibling"))
    candidates.append(
        (root.parent.parent / sibling / "include" / filename, "sibling")
    )
    for path, origin in candidates:
        if path.is_file():
            return path, origin
    return None, ""


def check_engine(
    root: Path,
    vendored_rel: str,
    abi_name: str,
    pre_name: str,
    abi_pin: int,
    pre_pin: int,
    filename: str,
    sibling: str,
    file_env: str,
    dir_env: str,
) -> None:
    vendored = (root / vendored_rel).read_text(encoding="utf-8")
    abi = macro_value(vendored, abi_name)
    pre = macro_value(vendored, pre_name)
    header, origin = engine_header(root, filename, sibling, file_env, dir_env)
    if header is None:
        if abi != abi_pin:
            raise AssertionError(f"{abi_name} is {abi}, the pin is {abi_pin}")
        if pre != pre_pin:
            raise AssertionError(f"{pre_name} is {pre}, the pin is {pre_pin}")
        print(f"{abi_name} matches its pin; engine header not found")
        return
    live = macro_value(header.read_text(encoding="utf-8"), abi_name)
    if abi != live:
        raise AssertionError(f"{abi_name} is {abi}, the engine header has {live}")
    if live != abi_pin:
        raise AssertionError(f"{abi_name} pin is {abi_pin}, the header has {live}")
    if pre != pre_pin:
        raise AssertionError(f"{pre_name} is {pre}, the pin is {pre_pin}")
    print(f"compared {abi_name} with {header.name} via {origin}")


def main() -> int:
    root = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parents[2]
    check_engine(
        root,
        "CppCore/rgpot/CPMDPot/cpmd_c_abi.h",
        "CPMDC_ABI_VERSION",
        "CPMDC_PRE_SYMBOL_GENERATION",
        CPMDC_ABI_PIN,
        CPMDC_PRE_SYMBOL_PIN,
        "cpmdc.h",
        "cpmdc",
        "RGPOT_CPMDC_HEADER",
        "RGPOT_CPMDC_DIR",
    )
    check_engine(
        root,
        "CppCore/rgpot/NWChemPot/nwchem_c_abi.h",
        "NWCHEMC_ABI_VERSION",
        "NWCHEMC_PRE_SYMBOL_GENERATION",
        NWCHEMC_ABI_PIN,
        NWCHEMC_PRE_SYMBOL_PIN,
        "nwchemc.h",
        "nwchemc",
        "RGPOT_NWCHEMC_HEADER",
        "RGPOT_NWCHEMC_DIR",
    )
    return 0


if __name__ == "__main__":
    main()
