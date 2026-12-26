#!/usr/bin/env python3
# MIT License
# Copyright 2023--present rgpot developers
"""neutralize_pe_tls_disp.py drops HIGHLOW entries that name a TLS offset."""

from __future__ import annotations

import importlib.util
import struct
import subprocess
import sys
import tempfile
from pathlib import Path

SCRIPT = Path(__file__).resolve().parent / "neutralize_pe_tls_disp.py"


def load():
    spec = importlib.util.spec_from_file_location("neutralize_pe_tls_disp", SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def image() -> bytearray:
    """A PE32+ image with one section holding a relocation block."""
    data = bytearray(0x400)
    data[0:2] = b"MZ"
    struct.pack_into("<I", data, 0x3C, 0x80)
    data[0x80:0x84] = b"PE\0\0"
    struct.pack_into("<H", data, 0x80 + 6, 1)
    opt_size = 240
    struct.pack_into("<H", data, 0x80 + 20, opt_size)
    opt = 0x80 + 24
    struct.pack_into("<H", data, opt, 0x20B)
    struct.pack_into("<I", data, opt + 108, 16)
    section_rva = 0x1000
    section_raw = 0x200
    # Base relocation directory is data directory 5.
    struct.pack_into("<II", data, opt + 112 + 5 * 8, section_rva, 16)
    sec = opt + opt_size
    struct.pack_into("<IIII", data, sec + 8, 0x200, section_rva, 0x200, section_raw)
    # One block: page 0x1000, then four entries.
    # HIGHLOW at 0x40 holds a TLS offset 0x48.
    # HIGHLOW at 0x48 holds a real low address 0x80001000.
    # DIR64 at 0x50 stays.
    # ABSOLUTE padding stays.
    struct.pack_into("<II", data, section_raw, section_rva, 16)
    entries = [
        (3 << 12) | 0x40,
        (3 << 12) | 0x48,
        (10 << 12) | 0x50,
        0x60,
    ]
    for i, ent in enumerate(entries):
        struct.pack_into("<H", data, section_raw + 8 + i * 2, ent)
    struct.pack_into("<I", data, section_raw + 0x40, 0x48)
    struct.pack_into("<I", data, section_raw + 0x48, 0x80001000)
    struct.pack_into("<Q", data, section_raw + 0x50, 0x180001000)
    return data


def entries_of(data: bytes) -> list[int]:
    return [struct.unpack_from("<H", data, 0x200 + 8 + i * 2)[0] for i in range(4)]


def main() -> int:
    module = load()
    blob = image()
    changed = module.neutralize(blob)
    assert changed == 1, changed
    assert entries_of(blob) == [
        0x40,
        (3 << 12) | 0x48,
        (10 << 12) | 0x50,
        0x60,
    ], entries_of(blob)
    assert struct.unpack_from("<I", blob, 0x200 + 0x40)[0] == 0x48
    assert module.neutralize(blob) == 0

    with tempfile.TemporaryDirectory() as tmp:
        dll = Path(tmp) / "sample.dll"
        dll.write_bytes(image())
        first = subprocess.run(
            [sys.executable, str(SCRIPT), str(dll)],
            check=True,
            capture_output=True,
            text=True,
        )
        assert "neutralized 1" in first.stdout, first.stdout
        second = subprocess.run(
            [sys.executable, str(SCRIPT), str(dll)],
            check=True,
            capture_output=True,
            text=True,
        )
        assert "neutralized 0" in second.stdout, second.stdout
        assert entries_of(dll.read_bytes())[0] == 0x40
    print("ok")
    return 0


if __name__ == "__main__":
    sys.exit(main())
