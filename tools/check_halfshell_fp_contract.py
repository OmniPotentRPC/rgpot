#!/usr/bin/env python3
"""Halfshell sources must compile with contraction off, exactly once.

  check_halfshell_fp_contract.py COMPILE_COMMANDS.json

NeighbourList.cc, Neighbours.cc and HalfShell.cc are built into
rgpot_halfshell. So are HalfShellWalk.cc and the linkcell and
minimage clients. Each of those compilations must pass the
contraction-off flag exactly once. The flag is -ffp-contract=off,
/clang:-ffp-contract=off on clang-cl, or /fp:precise or /fp:strict
when the compiler is cl.exe. /fp:precise on clang-cl leaves
contraction on, so it does not count. Zero lets GCC at -O3
-march=x86-64-v3 emit vfmadd from sources that do not call fma.
Two means the flag was appended on top of one that was already
there. A missing database, invalid JSON, or an entry with no file
or no arguments exits 1 with one line.
"""
from __future__ import annotations

import argparse
import json
import shlex
import sys
from pathlib import Path

# The translation units of rgpot_halfshell. Slices.cc is a separate
# archive that already takes the flag on its own target.
HALFSHELL = (
    "CppCore/rgpot/nlist/HalfShell.cc",
    "CppCore/rgpot/nlist/HalfShellWalk.cc",
    "CppCore/rgpot/nlist/LinkcellClient.cc",
    "CppCore/rgpot/nlist/MinimageClient.cc",
    "CppCore/rgpot/nlist/MinimageWrap.cc",
    "CppCore/rgpot/nlist/NeighbourList.cc",
    "CppCore/rgpot/nlist/Neighbours.cc",
)
# Counted for every compiler. /fp:precise is not here: clang-cl maps it
# to contraction on, and GCC does not take it.
OFF_FLAGS = ("-ffp-contract=off", "/clang:-ffp-contract=off")
# Classic MSVC. cl.exe does not contract under either spelling.
MSVC_OFF_FLAGS = ("/fp:precise", "/fp:strict")


class DatabaseError(Exception):
    """The compile database cannot be checked."""


def load_commands(path: Path) -> list:
    try:
        text = path.read_text(encoding="utf-8")
    except OSError as exc:
        detail = exc.strerror or "cannot read compile database"
        raise DatabaseError(f"{path}: {detail}") from None
    except UnicodeError:
        raise DatabaseError(f"{path}: cannot read compile database") from None
    try:
        parsed = json.loads(text)
    except json.JSONDecodeError:
        raise DatabaseError(f"{path}: invalid JSON") from None
    if not isinstance(parsed, list):
        raise DatabaseError(f"{path}: compile_commands.json is not a list")
    return parsed


def entry_source(entry: object) -> str:
    if not isinstance(entry, dict):
        raise DatabaseError("compile_commands entry is not an object")
    source = entry.get("file")
    if not isinstance(source, str) or not source:
        raise DatabaseError("compile_commands entry has no file")
    return source.replace("\\", "/")


def command_argv(entry: dict) -> list[str]:
    arguments = entry.get("arguments")
    if arguments:
        if not isinstance(arguments, list) or any(
            not isinstance(arg, str) for arg in arguments
        ):
            raise DatabaseError(
                "compile_commands entry arguments are not a list of strings"
            )
        return list(arguments)
    command = entry.get("command")
    if not isinstance(command, str) or not command:
        raise DatabaseError(
            "compile_commands entry has neither arguments nor command"
        )
    return shlex.split(command)


def compiler_basename(argv: list[str]) -> str:
    if not argv or not isinstance(argv[0], str) or not argv[0]:
        return ""
    name = argv[0].replace("\\", "/").rsplit("/", 1)[-1].lower()
    if name.endswith(".exe"):
        name = name[:-4]
    return name


def off_flags(argv: list[str]) -> list[str]:
    cl_exe = compiler_basename(argv) == "cl"
    found = []
    for arg in argv:
        if arg in OFF_FLAGS or (cl_exe and arg in MSVC_OFF_FLAGS):
            found.append(arg)
    return found


def problems(commands: list) -> list[str]:
    """One message per halfshell compilation whose flag count is not 1."""
    if not isinstance(commands, list):
        raise DatabaseError("compile_commands.json is not a list")
    found: dict[str, list[list[str]]] = {src: [] for src in HALFSHELL}
    for entry in commands:
        source = entry_source(entry)
        for src in HALFSHELL:
            if source.endswith(src):
                found[src].append(off_flags(command_argv(entry)))
                break
    errors = []
    for src in HALFSHELL:
        compilations = found[src]
        if not compilations:
            errors.append(f"{src}: not in compile_commands.json")
            continue
        for index, flags in enumerate(compilations, start=1):
            if len(flags) == 1:
                continue
            where = src if len(compilations) == 1 else f"{src} (compile {index})"
            shown = " ".join(flags) if flags else "(none)"
            errors.append(
                f"{where}: contraction-off flag occurs {len(flags)} times: {shown}"
            )
    return errors


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("compile_commands", type=Path)
    args = parser.parse_args(argv)
    try:
        commands = load_commands(args.compile_commands)
        errors = problems(commands)
    except DatabaseError as exc:
        print(exc, file=sys.stderr)
        return 1
    if errors:
        for error in errors:
            print(error, file=sys.stderr)
        print(
            f"{len(errors)} halfshell compilation(s) are absent, or the "
            "contraction-off flag is missing or repeated",
            file=sys.stderr,
        )
        return 1
    compilations = 0
    for entry in commands:
        source = entry_source(entry)
        if any(source.endswith(src) for src in HALFSHELL):
            compilations += 1
    print(
        f"{len(HALFSHELL)} halfshell sources, {compilations} compilation(s), "
        "contraction-off flag exactly once"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
