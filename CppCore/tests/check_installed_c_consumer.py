#!/usr/bin/env python3
# MIT License
# Copyright 2023--present rgpot developers
"""A C program builds against an installed rgpot with the Rust core.

This stages an install in a directory of its own and gives a C compiler the
flags that pkg-config reads from the staged rgpot.pc, once plain and once
with --static. The linker drops a library that nothing before it uses
(--as-needed, the default of several distributions), so the order of the
line counts. rgpot.pc must not name the build tree, which a user of an
installed rgpot does not have.

A static build installs the shared librgpot as well, for the engine plugins,
and -lrgpot prefers it. The programs are linked a second time with only
librgpot.a in the staged directory.

Usage: check_installed_c_consumer.py SOURCE LIBDIR PREFIX BUILDDIR
       PKG_CONFIG CC... -- MESON...
"""

from __future__ import annotations

import os
import re
import shlex
import subprocess
import sys
import tempfile
from pathlib import Path


def _run(argv: list[str], **kw) -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        argv,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
        check=False,
        **kw,
    )


def _links_and_runs(
    source: str, cc: list[str], flags: list[str], libdir: Path, work: Path
) -> bool:
    env = dict(os.environ)
    env["LD_LIBRARY_PATH"] = os.pathsep.join(
        filter(None, [str(libdir), env.get("LD_LIBRARY_PATH")])
    )
    for define in ([], ["-DRUST_CORE_ONLY"]):
        program = work / "consumer"
        built = _run(
            [*cc, source, *define, "-Wl,--as-needed", *flags, "-o", str(program)]
        )
        if built.returncode != 0:
            print(built.stdout[-4000:], file=sys.stderr)
            return False
        ran = _run([str(program)], env=env)
        print(ran.stdout, end="")
        if ran.returncode != 0:
            return False
    return True


def main() -> int:
    if len(sys.argv) < 9 or "--" not in sys.argv:
        print(__doc__, file=sys.stderr)
        return 2
    source, libdir_arg, prefix_arg, build, pkg_config = sys.argv[1:6]
    split = sys.argv.index("--")
    cc, meson = sys.argv[6:split], sys.argv[split + 1 :]
    if len(meson) == 1 and Path(meson[0]).name.lower().startswith("python"):
        meson += ["-m", "mesonbuild.mesonmain"]
    failed = 0
    with tempfile.TemporaryDirectory(prefix="rgpot-c-consumer-") as tmp:
        work = Path(tmp).resolve()
        dest = work / "stage"
        staged = _run(
            [*meson, "install", "-C", build, "--destdir", str(dest), "--no-rebuild"]
        )
        if staged.returncode != 0:
            print(staged.stdout, file=sys.stderr)
            return 1
        prefix, libdir = (
            dest / Path(path).relative_to(Path(path).anchor)
            for path in (prefix_arg, libdir_arg)
        )
        described = libdir / "pkgconfig" / "rgpot.pc"
        # The prefix may start with the name of the build directory.
        tree = re.escape(str(Path(build).resolve())) + r"(?![\w.-])"
        if re.search(tree, described.read_text()):
            print("rgpot.pc names the build tree", file=sys.stderr)
            failed += 1
        env = dict(os.environ)
        env["PKG_CONFIG_PATH"] = os.pathsep.join(
            filter(None, [str(described.parent), env.get("PKG_CONFIG_PATH")])
        )
        query = [
            pkg_config,
            f"--define-variable=prefix={prefix}",
            "--cflags",
            "--libs",
        ]
        flags = {}
        for mode in ([], ["--static"]):
            answer = subprocess.run(
                [*query, *mode, "rgpot"],
                env=env,
                check=True,
                text=True,
                stdout=subprocess.PIPE,
            )
            flags[" ".join(mode) or "plain"] = shlex.split(answer.stdout)
        libraries = ["as installed"]
        if (libdir / "librgpot.a").is_file():
            libraries.append("librgpot.a only")
        for library in libraries:
            if library == "librgpot.a only":
                for shared in libdir.glob("librgpot.so*"):
                    shared.unlink()
            for mode, line in flags.items():
                good = _links_and_runs(source, cc, line, libdir, work)
                print(f"{library}, pkg-config {mode}: {'ok' if good else 'FAILED'}")
                failed += not good
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
