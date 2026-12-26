#!/usr/bin/env python3
"""List the files that are not headers, or fail if a staged install has one.

install_subdir compares exclude_files to literal paths relative to the
installed directory. A glob is not one of those paths, so it drops
nothing. --list prints each file of the source tree that is not a public
header (.h or .hpp) as that literal path.

The install check runs meson install --destdir and prints every staged
file. It fails when a staged file is an implementation source, or when
the installed include/rgpot holds a file that is neither a header nor a
Cap'n Proto schema. Installed libraries stay allowed.
A .py module stays allowed only inside the installed rgpot Python
package, the rgpot directory under the platlib that the install uses.
meson passes that directory as --python-dir. A .py file anywhere else
fails, and so does every .py file when no package directory is given.
Each --beside NAME is a library librgpot loads from its own directory. The
check fails when the staged tree does not hold NAME next to librgpot.

Usage:
  check_installed_sources.py --list DIR
  check_installed_sources.py [--python-dir DIR] [--beside NAME]... BUILDDIR MESON
"""

from __future__ import annotations

import os
import re
import subprocess
import sys
import tempfile
from pathlib import Path, PurePosixPath

# What the header tree installs. The CMake install takes the same two.
HEADER_SUFFIXES = {".h", ".hpp"}

# rpc/meson.build installs the schema next to the generated headers.
INCLUDE_SUFFIXES = HEADER_SUFFIXES | {".capnp"}

# The prefix is supposed to contain libraries. Only sources fail the
# staged tree. The Python package installs its own modules, and those
# are not implementation sources, so a .py file is allowed inside the
# package directory and nowhere else.
STAGED_SOURCE_SUFFIXES = {
    ".cc",
    ".cpp",
    ".cxx",
    ".c",
    ".f90",
    ".F",
    ".py",
}


def _staged_parts(path: str) -> tuple[str, ...]:
    """Split an installed path into parts relative to the staging root."""
    return PurePosixPath(path.replace("\\", "/")).parts


def package_prefix(python_dir: str | None) -> tuple[str, ...] | None:
    """Parts of the installed package directory, relative to the root.

    meson install --destdir places an absolute install path under the
    staging root, so the leading separator is dropped.
    """
    if not python_dir:
        return None
    parts = tuple(
        part
        for part in PurePosixPath(python_dir.replace("\\", "/")).parts
        if part not in ("/", "", ".")
    )
    return parts or None


def in_header_tree(path: str) -> bool:
    """Whether path is below an include/rgpot directory."""
    parts = _staged_parts(path)[:-1]
    return ("include", "rgpot") in zip(parts, parts[1:])


def is_leaked_source(
    path: str, python_prefix: tuple[str, ...] | None = None
) -> bool:
    suffix = PurePosixPath(path).suffix
    if in_header_tree(path) and suffix not in INCLUDE_SUFFIXES:
        return True
    if suffix not in STAGED_SOURCE_SUFFIXES:
        return False
    if suffix == ".py" and python_prefix is not None:
        parts = _staged_parts(path)
        inside = parts[: len(python_prefix)] == python_prefix
        return not (inside and len(parts) > len(python_prefix))
    return True


def not_beside_librgpot(files: list[str], names: list[str]) -> list[str]:
    """Names with no copy in a directory that also holds librgpot."""
    homes = {
        str(PurePosixPath(path).parent)
        for path in files
        if re.match(r"(lib)?rgpot(-\d+)?\.", PurePosixPath(path).name)
    }
    return [
        name
        for name in names
        if not any(str(PurePosixPath(home) / name) in files for home in homes)
    ]


def list_impl(root: Path) -> int:
    """Print every file below root that is not a header."""
    if not root.is_dir():
        print(f"not a directory: {root}", file=sys.stderr)
        return 1
    paths: list[str] = []
    for dirpath, _dirnames, filenames in os.walk(root):
        for name in filenames:
            if Path(name).suffix not in HEADER_SUFFIXES:
                rel = Path(dirpath, name).relative_to(root)
                paths.append(rel.as_posix())
    for path in sorted(paths):
        print(path)
    return 0


def check_install(
    build: Path,
    meson: list[str],
    python_dir: str | None = None,
    beside: list[str] | None = None,
) -> int:
    python_prefix = package_prefix(python_dir)
    with tempfile.TemporaryDirectory(prefix="rgpot-destdir-") as dest:
        try:
            proc = subprocess.run(
                [
                    *meson,
                    "install",
                    "-C",
                    str(build),
                    "--destdir",
                    dest,
                    "--no-rebuild",
                ],
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                text=True,
            )
        except OSError as exc:
            print(f"could not run meson install: {exc}", file=sys.stderr)
            return 1
        if proc.returncode != 0:
            sys.stderr.write(proc.stdout)
            print("meson install --destdir failed", file=sys.stderr)
            return 1
        root = Path(dest)
        files = sorted(
            path.relative_to(root).as_posix()
            for path in root.rglob("*")
            if path.is_file()
        )
        for path in files:
            print(path)
        bad = [path for path in files if is_leaked_source(path, python_prefix)]
        if bad:
            print("installed implementation sources:", file=sys.stderr)
            for path in bad:
                print(f"  {path}", file=sys.stderr)
            return 1
        absent = not_beside_librgpot(files, beside or [])
        if absent:
            print("not installed beside librgpot:", file=sys.stderr)
            for name in absent:
                print(f"  {name}", file=sys.stderr)
            return 1
    print(f"installed {len(files)} files and no implementation sources")
    return 0


def _meson_argv(argv: list[str]) -> list[str]:
    if len(argv) == 1 and Path(argv[0]).name.lower().startswith("python"):
        return [argv[0], "-m", "mesonbuild.mesonmain"]
    return argv


def main() -> int:
    if len(sys.argv) == 3 and sys.argv[1] == "--list":
        return list_impl(Path(sys.argv[2]))
    args = sys.argv[1:]
    python_dir = None
    if len(args) >= 2 and args[0] == "--python-dir":
        python_dir = args[1]
        args = args[2:]
    beside: list[str] = []
    while len(args) >= 2 and args[0] == "--beside":
        beside.append(args[1])
        args = args[2:]
    if len(args) >= 2 and args[0] != "--list" and not args[0].startswith("--"):
        return check_install(Path(args[0]), _meson_argv(args[1:]), python_dir, beside)
    print(
        "usage: check_installed_sources.py --list DIR\n"
        "       check_installed_sources.py [--python-dir DIR] [--beside NAME]..."
        " BUILDDIR MESON [MESON_ARGS...]",
        file=sys.stderr,
    )
    return 2


if __name__ == "__main__":
    sys.exit(main())
