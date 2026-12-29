#!/usr/bin/env python3
# MIT License
# Copyright 2023--present rgpot developers
"""Turn the rgpot-core staticlib into one object that exports its C ABI only.

A shared librgpot carries rgpot-core's public C ABI, the names in
scripts/abi_core_baseline.txt (and scripts/abi_core_rpc_baseline.txt when
the rpc feature is on). A normal link keeps no member of the archive,
because the umbrella references none of those names, and a whole-archive
link exports every global of the archive: the Rust standard library, its
dependencies and eindir's C ABI along with rgpot's.

This script partial-links every member of the archive into one
relocatable object and then makes every default-visibility global of that
object local except the listed names. A hidden global, which no shared
object exports, stays global, so nothing the archive still provides to
the link (the personality routine, compiler builtins) has to be pulled
from it a second time. librgpot links the object, so it defines and
exports the listed names and nothing else from the archive.

The archive also holds C++ (the EAM bridge), whose inline functions sit in
COMDAT groups. The linker keeps one group of each name. If it kept the one
of this object, whose symbols are local by then, it would discard the copy
that librgpot refers to: the link fails, or a call goes to address 0. The
partial link therefore dissolves the groups. A static variable of such a
function is a GNU unique symbol, which objcopy makes local only once it is
weak.

On Mach-O (``--macho``) ld64 does both steps: ``-r`` with
``-exported_symbols_list`` makes every global not in the list a private
external, which the object still resolves and a dylib does not export.

Usage: rust_core_public_object.py (--objcopy OBJCOPY | --macho) --cc CC
       [ARG...] -- ARCHIVE OUT BASELINE [BASELINE...]
"""

from __future__ import annotations

import os
import subprocess
import sys


def names(paths: list[str]) -> list[str]:
    out: list[str] = []
    for path in paths:
        with open(path, encoding="utf-8") as handle:
            for line in handle:
                line = line.strip()
                if line and not line.startswith("#"):
                    out.append(line)
    return sorted(set(out))


def defined_globals(obj: str) -> dict[str, tuple[str, str]]:
    """Defined symbols of `obj` that are not local: binding and visibility."""
    proc = subprocess.run(["readelf", "-sW", obj], capture_output=True, text=True, check=False)
    if proc.returncode != 0:
        sys.stderr.write(proc.stderr)
        sys.exit(f"readelf failed on {obj}")
    out: dict[str, tuple[str, str]] = {}
    for line in proc.stdout.splitlines():
        parts = line.split()
        # Num: Value Size Type Bind Vis Ndx Name
        if len(parts) < 8 or not parts[0].endswith(":"):
            continue
        bind, vis, ndx, name = parts[4], parts[5], parts[6], parts[7]
        if bind in ("GLOBAL", "WEAK", "UNIQUE") and ndx != "UND":
            out[name] = bind, vis
    return out


def section_groups(obj: str) -> int:
    """Number of section groups of `obj`."""
    proc = subprocess.run(["readelf", "-SW", obj], capture_output=True, text=True, check=False)
    if proc.returncode != 0:
        sys.stderr.write(proc.stderr)
        sys.exit(f"readelf failed on {obj}")
    return sum(" GROUP " in line for line in proc.stdout.splitlines())


def macho_external(obj: str) -> set[str]:
    """Defined external (not private external) symbols of a Mach-O
    object, without the leading underscore."""
    proc = subprocess.run(["nm", "-m", "-U", obj], capture_output=True, text=True, check=False)
    if proc.returncode != 0:
        sys.stderr.write(proc.stderr)
        sys.exit(f"nm failed on {obj}")
    out: set[str] = set()
    for line in proc.stdout.splitlines():
        if " external " not in line or "private external" in line or "non-external" in line:
            continue
        name = line.split()[-1]
        out.add(name[1:] if name.startswith("_") else name)
    return out


def macho(cc: list[str], archive: str, out: str, keep: list[str]) -> None:
    keep_file = out + ".keep"
    with open(keep_file, "w", encoding="utf-8") as handle:
        handle.write("\n".join("_" + name for name in keep) + "\n")
    subprocess.run(
        cc
        + [
            "-r",
            "-nostdlib",
            "-Wl,-force_load," + os.path.abspath(archive),
            "-Wl,-exported_symbols_list," + keep_file,
            "-o",
            out + ".new",
        ],
        check=True,
    )
    left = macho_external(out + ".new")
    if left != set(keep):
        missing = ", ".join(sorted(set(keep) - left)[:10]) or "-"
        extra = ", ".join(sorted(left - set(keep))[:10]) or "-"
        sys.exit(f"the object's external symbols are not the list (missing: {missing}; extra: {extra})")
    os.replace(out + ".new", out)


def main() -> None:
    argv = sys.argv[1:]
    if "--cc" not in argv or "--" not in argv or ("--objcopy" not in argv and "--macho" not in argv):
        sys.exit("usage: " + " ".join(__doc__.split("Usage:")[1].split()))
    cc = argv[argv.index("--cc") + 1 : argv.index("--")]
    rest = argv[argv.index("--") + 1 :]
    if len(rest) < 3:
        sys.exit("need ARCHIVE OUT BASELINE...")
    archive, out, baselines = rest[0], rest[1], rest[2:]
    keep = names(baselines)
    if "--macho" in argv[: argv.index("--cc")]:
        macho(cc, archive, out, keep)
        return
    objcopy = argv[argv.index("--objcopy") + 1]
    partial = out + ".partial.o"
    subprocess.run(
        cc
        + [
            "-r",
            "-nostdlib",
            "-Wl,--force-group-allocation",
            "-Wl,--whole-archive",
            os.path.abspath(archive),
            "-Wl,--no-whole-archive",
            "-o",
            partial,
        ],
        check=True,
    )
    found = defined_globals(partial)
    missing = sorted(set(keep) - set(found))
    if missing:
        sys.exit("the rust archive does not define: " + ", ".join(missing))
    hidden = sorted(name for name, (_, vis) in found.items() if vis != "DEFAULT")
    unique = sorted(name for name, (bind, _) in found.items() if bind == "UNIQUE")
    keep_file = out + ".keep"
    with open(keep_file, "w", encoding="utf-8") as handle:
        handle.write("\n".join(keep + hidden) + "\n")
    if unique:
        # A call of its own: objcopy makes symbols local before it weakens.
        subprocess.run([objcopy, *("--weaken-symbol=" + name for name in unique), partial], check=True)
    subprocess.run(
        [objcopy, "--keep-global-symbols=" + keep_file, partial, out + ".new"],
        check=True,
    )
    left = {name for name, (_, vis) in defined_globals(out + ".new").items() if vis == "DEFAULT"}
    if left != set(keep):
        extra = ", ".join(sorted(left - set(keep))[:10])
        sys.exit(f"objcopy left other default-visibility globals: {extra}")
    groups = section_groups(out + ".new")
    if groups:
        sys.exit(f"the linker left {groups} section groups in the object")
    os.replace(out + ".new", out)
    os.remove(partial)


if __name__ == "__main__":
    main()
