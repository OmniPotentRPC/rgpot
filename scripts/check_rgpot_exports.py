#!/usr/bin/env python3
"""Pin the dynamic symbols of librgpot built with rgpot-core.

On Linux the names are read with ``nm -D``. On macOS they are read with
``nm -m -U``: a private external symbol is not an export, and one leading
underscore is removed. The expected sets are the same. ``nm -g`` is the
wrong reader here. It counts private externals, so a static archive's
hidden pair-test symbols and the Fortran kernels (once they are private
external) inflate the ``rgpot_*`` count.

The C++ side of the umbrella exports 80 rgpot_* symbols: two
Muller-Brown entry points, three collinear LEPS entry points, 22 MD
session entry points, rgpot_lammpc_potential, rgpot_minimage_wrap,
rgpot_minimage_nearest and rgpot_meam_energy_forces among them.

With ``--public`` the umbrella also links rgpot-core's public object
(scripts/rust_core_public_object.py) and exports exactly the baseline
names of the archive: the 55 of scripts/abi_core_baseline.txt, and the 11
of scripts/abi_core_rpc_baseline.txt with rpc, so 135 or 146 rgpot_*
symbols in all. Without it the archive is linked normally and none of
its names is exported, so 80.

Either way no other name of the Rust archive leaks: no symbol in the
Rust mangling (a legacy ``_ZN...17h<hash>E`` or a v0 ``_R`` name), no
``__rustc`` section symbol, and no C ABI of the libraries rgpot-core
is built from (eindir_*, lc_*, minimage_*, rgpot_fast_*).

A static archive is not a dynamic export set. ``nm -gU`` on a Mach-O
archive lists every global, including names a dylib would hide, so the
count of 80 is not applied to a ``.a`` or ``.lib``. The leak checks
still run.
"""

from __future__ import annotations

import argparse
import re
import subprocess
import sys
from pathlib import Path

# Measured with `nm -D --defined-only` on the default umbrella.
CXX_EXPORTS = 80

_RUST_LEGACY = re.compile(r"^_ZN.*17h[0-9a-f]{16}E$")
_FOREIGN = ("eindir_", "lc_", "minimage_", "rgpot_fast_", "__rustc")


def rgpot_names(nm_text: str) -> set[str]:
    """Defined rgpot_* names from an `nm --defined-only` listing."""
    return {name for name in defined(nm_text) if name.startswith("rgpot_")}


def defined(nm_text: str) -> set[str]:
    """Every defined name of an `nm --defined-only` listing."""
    names: set[str] = set()
    for line in nm_text.splitlines():
        parts = line.split()
        if len(parts) < 3:
            continue
        kind, name = parts[-2], parts[-1]
        if kind == "U":
            continue
        names.add(name)
    return names


def read_baseline(path: Path) -> set[str]:
    names = set()
    for line in path.read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if line and not line.startswith("#"):
            names.add(line)
    return names


def macho_export_names(nm_text: str) -> set[str]:
    """Defined external symbols from ``nm -m`` text.

    Private external and non-external symbols are not dynamic exports.
    One leading underscore is removed, matching ``macho_external`` in
    scripts/rust_core_public_object.py, so the names compare with the
    ELF set. An emulated-TLS symbol (``___emutls_v.*``) and a C++
    typeinfo symbol (``__ZTS*`` / ``__ZTI*``) lose one underscore and
    do not start with ``rgpot_``.
    """
    names: set[str] = set()
    for line in nm_text.splitlines():
        if " external " not in line or "private external" in line or "non-external" in line:
            continue
        name = line.split()[-1]
        names.add(name[1:] if name.startswith("_") else name)
    return names


def nm_names(lib: Path, macho: bool | None = None, *, export_set: bool = False) -> set[str]:
    """Defined global names of an archive, or the exported names of a
    shared library. Mach-O names lose the leading underscore the platform
    adds, so the two formats compare alike.

    ``export_set`` is the umbrella. On Mach-O that is ``nm -m -U`` with
    private externals dropped. The Rust archive is read with ``nm -gU``
    so its baseline still sees every defined ``rgpot_*`` global.
    """
    macho = sys.platform == "darwin" if macho is None else macho
    if macho and export_set:
        cmd = ["nm", "-m", "-U", str(lib)]
    elif macho:
        cmd = ["nm", "-g", "-U", str(lib)]
    elif lib.name.endswith((".a", ".lib")):
        cmd = ["nm", "-g", "--defined-only", str(lib)]
    else:
        cmd = ["nm", "-D", "--defined-only", str(lib)]
    proc = subprocess.run(cmd, check=False, capture_output=True, text=True)
    if proc.returncode != 0:
        sys.stderr.write(proc.stderr)
        raise SystemExit(f"nm failed on {lib}")
    if macho and export_set:
        return macho_export_names(proc.stdout)
    names = defined(proc.stdout)
    if macho:
        names = {name[1:] if name.startswith("_") else name for name in names}
    return names


def leaked(exported: set[str]) -> list[str]:
    """Names of the Rust archive that a librgpot must not export."""
    return sorted(
        name
        for name in exported
        if name.startswith(_FOREIGN) or _RUST_LEGACY.match(name) or name.startswith("_R")
    )


def dynamic_export_count(lib: Path) -> bool:
    """False for a static archive, whose globals are not the dynamic set."""
    return lib.suffix not in {".a", ".lib"}


def evaluate(
    exported: set[str],
    archived: set[str],
    wanted: set[str],
    public: bool,
    enforce_count: bool = True,
) -> None:
    """`exported` is every dynamic symbol of librgpot, `archived` the
    rgpot_* globals of the Rust archive, `wanted` the baseline names.

    `enforce_count` is false for a static archive. The leak checks stay.
    """
    if archived != wanted:
        missing = ", ".join(sorted(wanted - archived)) or "-"
        extra = ", ".join(sorted(archived - wanted)) or "-"
        raise SystemExit(
            "rust archive rgpot_* symbols do not match the baseline "
            f"(missing: {missing}; extra: {extra})"
        )
    bad = leaked(exported)
    if bad:
        shown = ", ".join(bad[:8])
        raise SystemExit(f"librgpot exports {len(bad)} names of the Rust archive: {shown}")
    ours = {name for name in exported if name.startswith("rgpot_")}
    if public:
        dropped = sorted(wanted - ours)
        if dropped:
            raise SystemExit("librgpot does not export: " + ", ".join(dropped))
    else:
        extra = sorted(wanted & ours)
        if extra:
            raise SystemExit(
                "core-only link exported rust archive symbols: " + ", ".join(extra)
            )
    expected = CXX_EXPORTS + (len(wanted) if public else 0)
    if enforce_count and len(ours) != expected:
        raise SystemExit(f"librgpot exports {len(ours)} rgpot_* symbols, expected {expected}")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("shared", type=Path)
    parser.add_argument("archive", type=Path)
    parser.add_argument("--public", action="store_true")
    parser.add_argument("baselines", type=Path, nargs="+")
    args = parser.parse_args()
    wanted: set[str] = set()
    for path in args.baselines:
        wanted.update(read_baseline(path))
    archived = {name for name in nm_names(args.archive) if name.startswith("rgpot_")}
    evaluate(
        nm_names(args.shared, export_set=True),
        archived,
        wanted,
        args.public,
        enforce_count=dynamic_export_count(args.shared),
    )


if __name__ == "__main__":
    main()
