# MIT License
# Copyright 2023--present rgpot developers
"""Run capnp compile and rename .c++ output to .cpp for MSVC compatibility.

Usage: python capnp_compile.py <capnp> <outdir> <src_prefix> <input>...

MSVC cl.exe does not recognise the .c++ extension that capnp emits.
This wrapper renames the generated sources so that all compilers can
consume them without extra flags. Every schema is compiled in one run, so
an input that imports another (Potentials.capnp imports common.capnp)
generates both.
"""
import os
import shutil
import subprocess
import sys

capnp, outdir, src_prefix, *schemas = sys.argv[1:]
if not schemas:
    raise SystemExit("usage: capnp_compile.py <capnp> <outdir> <src_prefix> <input>...")
# A Python environment can put a different capnpc-c++ first on PATH.
# Prefer the generator beside the compiler Meson selected.
compiler = shutil.which(capnp) or capnp
bindir = os.path.dirname(os.path.abspath(compiler))
plugin = shutil.which("capnpc-c++", path=bindir) or "c++"
subprocess.check_call(
    [capnp, "compile", f"-o{plugin}:{outdir}", f"--src-prefix={src_prefix}", *schemas]
)

for schema in schemas:
    base = os.path.splitext(os.path.basename(schema))[0]  # e.g. "Potentials"
    old = os.path.join(outdir, f"{base}.capnp.c++")
    new = os.path.join(outdir, f"{base}.capnp.cpp")
    if os.path.exists(old):
        shutil.move(old, new)
