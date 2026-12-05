#!/usr/bin/env python3
# MIT License
# Copyright 2023--present rgpot developers
"""Partial-link the Fortran kernel archives with no exported globals.

gfortran leaves bind(c) procedures at default visibility, so
``-fvisibility=hidden`` does not take them out of a dynamic table.
On ELF the umbrella passes ``--exclude-libs`` for these archives. ld64
does not implement that option. ``ld -r`` with ``-unexported_symbols_list``
hides every defined global. Without ``-keep_private_externs`` that turns
private external symbols into non-external (static) ones, and the bind(c)
entries called from another object fail to resolve. With the flag they
stay private external: C++ in librgpot still resolves them, and a dylib
does not export them.

``nm -m`` must report each unexported name as private external.
check_rgpot_exports.py does not count that class.

Usage: darwin_fortran_private_object.py --arch ARCH --cc CC [ARG...] --
       OUT ARCHIVE...
"""

from __future__ import annotations

import os
import subprocess
import sys


def unexported_symbols(nm_text: str) -> list[str]:
    """Defined names from ``nm -g`` text, as printed.

    Mach-O names keep the leading underscore: that is the spelling
    ``-unexported_symbols_list`` matches. Undefined lines are skipped.
    """
    names: list[str] = []
    for line in nm_text.splitlines():
        parts = line.split()
        if len(parts) < 3:
            continue
        kind, name = parts[-2], parts[-1]
        if kind in ("U", "u"):
            continue
        names.append(name)
    return sorted(set(names))


def link_command(
    cc: list[str], archives: list[str], out: str, names_file: str, arch: str
) -> list[str]:
    """Relocatable link that unexports every name in ``names_file``.

    ``-keep_private_externs`` is required. ld64's ``-r`` otherwise rewrites
    private external symbols as non-external, and the bind(c) names stop
    resolving from FortranPots.cc.
    """
    if not arch or arch.startswith("-"):
        sys.exit("the partial link needs an -arch value")
    cmd = [*cc, "-arch", arch, "-r", "-nostdlib", "-Wl,-keep_private_externs"]
    for archive in archives:
        cmd.append("-Wl,-force_load," + os.path.abspath(archive))
    cmd.append("-Wl,-unexported_symbols_list," + os.path.abspath(names_file))
    cmd.extend(["-o", out])
    return cmd


def _linkage(line: str) -> str | None:
    """nm -m class of one line, or None when the line names no symbol."""
    if "private external" in line:
        return "private external"
    if "non-external" in line:
        return "non-external"
    if "(undefined)" in line:
        return "undefined"
    if " external " in line:
        return "external"
    return None


def linkage_failures(nm_text: str, names: list[str]) -> list[str]:
    """Unexported names that nm -m does not show as private external.

    A missing name, an external name, and a non-external name all fail.
    The last is what ``ld -r`` produces without ``-keep_private_externs``.
    """
    found: dict[str, str] = {}
    for line in nm_text.splitlines():
        klass = _linkage(line)
        if klass is None:
            continue
        name = line.split()[-1]
        prev = found.get(name)
        if prev is None:
            found[name] = klass
        elif prev != klass:
            found[name] = "mixed"
    bad: list[str] = []
    for name in names:
        klass = found.get(name, "missing")
        if klass != "private external":
            bad.append(f"{name} ({klass})")
    return bad


def _nm(cmd: list[str], label: str) -> str:
    proc = subprocess.run(cmd, check=False, capture_output=True, text=True)
    if proc.returncode != 0:
        sys.stderr.write(proc.stderr)
        sys.exit(f"nm failed on {label}")
    return proc.stdout


def main() -> None:
    argv = sys.argv[1:]
    if "--cc" not in argv or "--" not in argv or "--arch" not in argv:
        sys.exit("usage: " + " ".join(__doc__.split("Usage:")[1].split()))
    arch_at = argv.index("--arch")
    if arch_at + 1 >= len(argv) or argv.index("--arch") > argv.index("--cc"):
        sys.exit("pass --arch ARCH before --cc")
    arch = argv[arch_at + 1]
    cc = argv[argv.index("--cc") + 1 : argv.index("--")]
    rest = argv[argv.index("--") + 1 :]
    if len(rest) < 2 or not cc:
        sys.exit("need CC, OUT and at least one ARCHIVE")
    out, archives = rest[0], rest[1:]
    listing = "\n".join(_nm(["nm", "-g", "-U", archive], archive) for archive in archives)
    symbols = unexported_symbols(listing)
    if not symbols:
        sys.exit("the Fortran archives define no globals to unexport")
    names_file = out + ".unexported"
    with open(names_file, "w", encoding="utf-8") as handle:
        handle.write("\n".join(symbols) + "\n")
    staged = out + ".new"
    subprocess.run(link_command(cc, archives, staged, names_file, arch), check=True)
    # -a keeps non-external symbols visible. Without it, ld -r's rewrite
    # of a private external into a local symbol would look like a missing name.
    bad = linkage_failures(_nm(["nm", "-m", "-a", staged], staged), symbols)
    if bad:
        shown = ", ".join(bad[:12])
        sys.exit(f"unexported symbols are not private external: {shown}")
    os.replace(staged, out)


if __name__ == "__main__":
    main()
