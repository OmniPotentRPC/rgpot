#!/usr/bin/env python3
# MIT License
# Copyright 2023--present rgpot developers
"""Turn bogus HIGHLOW relocations of TLS displacements into padding.

rustc links a windows-gnu cdylib with GNU ld. A TLS read is

    movzx eax, byte ptr [rax+offset]

where offset is the byte offset of a thread local inside the TLS
template. ld records that 32-bit immediate as an
IMAGE_REL_BASED_HIGHLOW relocation. The value is an offset, not an
address. When the loader rebases the DLL it adds the delta, and the
instruction reads a non-canonical address.

Wine always rebases these DLLs away from the preferred base
0x180000000, so the first call into the ABI stamp faults. A load at
the preferred base adds a delta of zero and hides the bug. The second
of linkcell.dll and minimage.dll is rebased on Windows as well: both
are linked at the same preferred base.

A real HIGHLOW target in an image based at 0x180000000 has a low half
at or above 0x80000000. Every HIGHLOW in these DLLs points at a
displacement smaller than the TLS template. This script turns those
entries into IMAGE_REL_BASED_ABSOLUTE padding, which the loader skips,
and leaves every other relocation in place.
"""

from __future__ import annotations

import struct
import sys
from pathlib import Path

PE32_PLUS = 0x20B
IMAGE_REL_BASED_ABSOLUTE = 0
IMAGE_REL_BASED_HIGHLOW = 3
BASE_RELOC_INDEX = 5
# Larger than the TLS templates of linkcell and minimage (under 0x1500)
# and smaller than the low half of any VA in an image based at
# 0x180000000.
MAX_DISPLACEMENT = 0x10000


class PeError(Exception):
    """The file is not a PE32+ image this script can edit."""


def _sections(data: bytes, e_lfanew: int) -> list[tuple[int, int, int]]:
    nsec = struct.unpack_from("<H", data, e_lfanew + 6)[0]
    opt = struct.unpack_from("<H", data, e_lfanew + 20)[0]
    start = e_lfanew + 24 + opt
    sections: list[tuple[int, int, int]] = []
    for i in range(nsec):
        off = start + i * 40
        _vsz, va, raw_size, raw = struct.unpack_from("<IIII", data, off + 8)
        sections.append((va, raw, raw_size))
    return sections


def _file_offset(sections: list[tuple[int, int, int]], rva: int) -> int:
    for va, raw, raw_size in sections:
        if va <= rva < va + raw_size:
            return raw + (rva - va)
    raise PeError(f"relocation rva {rva:#x} is outside every section")


def neutralize(data: bytearray) -> int:
    """Return how many HIGHLOW entries became padding."""
    if data[:2] != b"MZ":
        raise PeError("not a PE file")
    e_lfanew = struct.unpack_from("<I", data, 0x3C)[0]
    if data[e_lfanew : e_lfanew + 4] != b"PE\0\0":
        raise PeError("not a PE file")
    opt = e_lfanew + 24
    magic = struct.unpack_from("<H", data, opt)[0]
    if magic != PE32_PLUS:
        raise PeError(f"expected a PE32+ image, found magic {magic:#x}")
    sections = _sections(data, e_lfanew)
    num_dd = struct.unpack_from("<I", data, opt + 108)[0]
    if num_dd <= BASE_RELOC_INDEX:
        return 0
    reloc_rva, reloc_size = struct.unpack_from("<II", data, opt + 112 + BASE_RELOC_INDEX * 8)
    if reloc_rva == 0 or reloc_size == 0:
        return 0
    off = _file_offset(sections, reloc_rva)
    end = off + reloc_size
    if end > len(data):
        raise PeError("relocation directory runs past the end of the file")
    changed = 0
    while off + 8 <= end:
        _page, size = struct.unpack_from("<II", data, off)
        if size < 8 or off + size > end:
            raise PeError("broken base relocation block")
        page = _page
        count = (size - 8) // 2
        for i in range(count):
            at = off + 8 + i * 2
            ent = struct.unpack_from("<H", data, at)[0]
            typ, disp = ent >> 12, ent & 0xFFF
            if typ != IMAGE_REL_BASED_HIGHLOW:
                continue
            target = _file_offset(sections, page + disp)
            if target + 4 > len(data):
                raise PeError(f"relocation target {page + disp:#x} is short")
            value = struct.unpack_from("<I", data, target)[0]
            if value < MAX_DISPLACEMENT:
                struct.pack_into("<H", data, at, IMAGE_REL_BASED_ABSOLUTE | disp)
                changed += 1
        off += size
    return changed


def main(argv: list[str] | None = None) -> int:
    args = list(sys.argv[1:] if argv is None else argv)
    if len(args) != 1:
        print("usage: neutralize_pe_tls_disp.py DLL", file=sys.stderr)
        return 2
    path = Path(args[0])
    blob = bytearray(path.read_bytes())
    try:
        count = neutralize(blob)
    except PeError as exc:
        print(f"{path}: {exc}", file=sys.stderr)
        return 1
    if count:
        path.write_bytes(blob)
    print(f"{path.name}: neutralized {count} TLS displacement relocations")
    return 0


if __name__ == "__main__":
    sys.exit(main())
