"""Load AOTInductor packages without requesting an executable stack.

The shared objects in some exported models request an executable stack
even though the generated kernels do not use one. Only the execute bit
of the stack segment changes. The model data and all code stay intact.
"""

from __future__ import annotations

import argparse
import shutil
import struct
import tempfile
import zipfile
from collections.abc import Iterator
from contextlib import contextmanager
from copy import copy
from pathlib import Path

PT_GNU_STACK = 0x6474E551
PF_X = 1


def _executable_stacks(blob: bytes) -> Iterator[int]:
    """Yield offsets of stack flags in a complete little-endian ELF64 table."""
    if len(blob) < 64 or blob[:6] != b"\x7fELF\x02\x01":
        return
    offset = struct.unpack_from("<Q", blob, 32)[0]
    stride, count = struct.unpack_from("<HH", blob, 54)
    if offset < 64 or stride < 56 or offset + stride * count > len(blob):
        return
    for i in range(count):
        start = offset + i * stride
        kind, flags = struct.unpack_from("<II", blob, start)
        if kind == PT_GNU_STACK and flags & PF_X:
            yield start + 4


def elf_needs_gnu_stack_clear(blob: bytes) -> bool:
    """Return whether a shared object requests an executable stack."""
    return next(_executable_stacks(blob), None) is not None


def clear_elf_gnu_stack(blob: bytes) -> bytes:
    """Return a copy with the execute bit removed from each stack segment."""
    changed = None
    for offset in _executable_stacks(blob):
        if changed is None:
            changed = bytearray(blob)
        changed[offset] &= ~PF_X
    return blob if changed is None else bytes(changed)


def _write_copy(source: Path, target: Path) -> bool:
    with zipfile.ZipFile(source) as archive:
        changed = {}
        for entry in archive.infolist():
            if entry.filename.endswith(".so"):
                blob = archive.read(entry)
                clean = clear_elf_gnu_stack(blob)
                if clean is not blob:
                    changed[entry] = clean
        if not changed:
            return False
        # Stream the weights. Only the corrected wrappers need to stay in memory.
        with zipfile.ZipFile(target, "x") as out:
            out.comment = archive.comment
            for entry in archive.infolist():
                if entry in changed:
                    out.writestr(copy(entry), changed[entry])
                else:
                    with archive.open(entry) as src, out.open(copy(entry), "w") as dst:
                        shutil.copyfileobj(src, dst)
    return True


@contextmanager
def prepared_pt2(path: Path, *, directory: Path | None = None) -> Iterator[Path]:
    """Yield a path for loading a package, preserving the original archive.

    Load the model inside the context. A corrected copy, when necessary,
    keeps the original file name and exists only until the context exits.
    """
    source = Path(path)
    with tempfile.TemporaryDirectory(prefix="rgpot-pt2-", dir=directory) as temp:
        target = Path(temp) / source.name
        yield target if _write_copy(source, target) else source


def load_aoti(path: Path, *, directory: Path | None = None):
    """Load a trusted compiled package with the caller's installed PyTorch."""
    from torch._inductor import aoti_load_package

    with prepared_pt2(path, directory=directory) as ready:
        return aoti_load_package(str(ready))


def clear_pt2_execstack(path: Path) -> bool:
    """Replace a package atomically if a shared object requests an executable stack."""
    path = Path(path)
    with prepared_pt2(path, directory=path.parent) as ready:
        if ready == path:
            return False
        shutil.copymode(path, ready)
        ready.replace(path)
    return True


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "pt2", nargs="+", type=Path, help="AOTI .pt2 packages to update in place"
    )
    args = parser.parse_args(argv)
    for path in args.pt2:
        state = "cleared" if clear_pt2_execstack(path) else "clean"
        print(f"{state} {path}")
    return 0
