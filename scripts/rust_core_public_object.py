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

Usage: rust_core_public_object.py --objcopy OBJCOPY --cc CC [ARG...] --
       ARCHIVE OUT BASELINE [BASELINE...]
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


def defined_globals(obj: str) -> dict[str, str]:
    """Defined GLOBAL and WEAK symbols of `obj`, by name, with visibility."""
    proc = subprocess.run(["readelf", "-sW", obj], capture_output=True, text=True, check=False)
    if proc.returncode != 0:
        sys.stderr.write(proc.stderr)
        sys.exit(f"readelf failed on {obj}")
    out: dict[str, str] = {}
    for line in proc.stdout.splitlines():
        parts = line.split()
        # Num: Value Size Type Bind Vis Ndx Name
        if len(parts) < 8 or not parts[0].endswith(":"):
            continue
        bind, vis, ndx, name = parts[4], parts[5], parts[6], parts[7]
        if bind in ("GLOBAL", "WEAK") and ndx != "UND":
            out[name] = vis
    return out


def main() -> None:
    argv = sys.argv[1:]
    if "--objcopy" not in argv or "--cc" not in argv or "--" not in argv:
        sys.exit(__doc__.splitlines()[-2])
    objcopy = argv[argv.index("--objcopy") + 1]
    cc = argv[argv.index("--cc") + 1 : argv.index("--")]
    rest = argv[argv.index("--") + 1 :]
    if len(rest) < 3:
        sys.exit("need ARCHIVE OUT BASELINE...")
    archive, out, baselines = rest[0], rest[1], rest[2:]
    keep = names(baselines)
    partial = out + ".partial.o"
    subprocess.run(
        cc
        + [
            "-r",
            "-nostdlib",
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
    hidden = sorted(name for name, vis in found.items() if vis != "DEFAULT")
    keep_file = out + ".keep"
    with open(keep_file, "w", encoding="utf-8") as handle:
        handle.write("\n".join(keep + hidden) + "\n")
    subprocess.run(
        [objcopy, "--keep-global-symbols=" + keep_file, partial, out + ".new"],
        check=True,
    )
    left = {name for name, vis in defined_globals(out + ".new").items() if vis == "DEFAULT"}
    if left != set(keep):
        extra = ", ".join(sorted(left - set(keep))[:10])
        sys.exit(f"objcopy left other default-visibility globals: {extra}")
    os.replace(out + ".new", out)
    os.remove(partial)


if __name__ == "__main__":
    main()
