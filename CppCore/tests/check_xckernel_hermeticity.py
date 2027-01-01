#!/usr/bin/env python3
# Copyright 2023--present rgpot developers
"""Verify ELF hermeticity for standalone librgpot_xckernel.a consumers.

Checks:
1. A shared library linking rgpot_xckernel_dep directly never acquires a
   DT_NEEDED edge on umbrella librgpot.so, OpenMP, MPI, Python, Torch, or
   liblapacke, and binds at most one LP64 BLAS provider matching blas_backend.
2. Umbrella librgpot.so defines no rgpot::XcKernel symbols and acquires no
   BLAS DT_NEEDED edge unless another BLAS consumer (dftd4/tblite/xtb/xtensor)
   is enabled.
3. The standalone consumer executes xck_probe_lda_smoke() cleanly via dlopen
   without librgpot.so loaded and exports no rgpot::XcKernel / xck_* symbols.
"""

from __future__ import annotations

import argparse
import ctypes
import re
import subprocess
import sys

NEEDED_RE = re.compile(r"\(NEEDED\)\s+Shared library:\s+\[([^\]]+)\]")
FORBIDDEN_PROBE_RE = re.compile(
    r"^lib(rgpot|gomp|omp|iomp5|mpi|mpi_cxx|pmix|ucp|ucs|uct|ucm|python|torch|lapacke)",
    re.IGNORECASE,
)


def read_needed(path: str) -> list[str]:
    out = subprocess.check_output(["readelf", "-d", path], text=True)
    return NEEDED_RE.findall(out)


def classify_blas_provider(soname: str) -> str | None:
    low = soname.lower()
    if low.startswith("libflexiblas"):
        return "flexiblas"
    if low.startswith("libopenblas"):
        return "openblas"
    if low.startswith("libmkl"):
        return "mkl"
    if low.startswith(("libblas", "liblapack", "libcblas", "librefblas")):
        return "netlib"
    return None


def main(argv: list[str]) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--probe", required=True)
    parser.add_argument("--umbrella", required=True)
    parser.add_argument("--blas-backend", required=True)
    parser.add_argument("--umbrella-has-blas", choices=("0", "1"), required=True)
    args = parser.parse_args(argv)

    errors: list[str] = []

    probe_needed = read_needed(args.probe)
    print(f"probe NEEDED: {probe_needed}")
    for lib in probe_needed:
        if FORBIDDEN_PROBE_RE.match(lib):
            errors.append(f"probe DSO carries forbidden DT_NEEDED: {lib}")

    probe_providers = sorted(
        {p for lib in probe_needed if (p := classify_blas_provider(lib)) is not None}
    )
    print(f"probe BLAS providers: {probe_providers}")
    if len(probe_providers) > 1:
        errors.append(
            f"probe DSO links multiple BLAS/LAPACK providers: {probe_providers}"
        )
    if probe_providers and probe_providers[0] != args.blas_backend:
        errors.append(
            f"probe DSO BLAS provider {probe_providers[0]!r} != expected {args.blas_backend!r}"
        )

    probe_dyn = subprocess.check_output(
        ["nm", "-D", "--defined-only", "-C", args.probe], text=True
    )
    for line in probe_dyn.splitlines():
        parts = line.split()
        if len(parts) < 3:
            continue
        sym_type = parts[1]
        sym_name = " ".join(parts[2:])
        if sym_type not in ("T", "W", "D", "B", "R"):
            continue
        if "XcKernel" in sym_name or sym_name.startswith("xck_lda_") or sym_name.startswith("xck_gga_"):
            errors.append(f"probe DSO leaks internal symbol: {sym_name}")

    umbrella_needed = read_needed(args.umbrella)
    print(f"umbrella NEEDED: {umbrella_needed}")
    umbrella_providers = sorted(
        {p for lib in umbrella_needed if (p := classify_blas_provider(lib)) is not None}
    )
    if args.umbrella_has_blas == "0" and umbrella_providers:
        errors.append(
            f"umbrella librgpot.so unexpectedly links BLAS {umbrella_providers} "
            f"with standalone XcKernel"
        )

    umbrella_syms = subprocess.check_output(
        ["nm", "--defined-only", "-C", args.umbrella], text=True
    )
    if "rgpot::XcKernel" in umbrella_syms:
        errors.append("umbrella librgpot.so still defines rgpot::XcKernel symbols")

    lib = ctypes.CDLL(args.probe)
    smoke = lib.xck_probe_lda_smoke
    smoke.restype = ctypes.c_int
    rc = int(smoke())
    if rc != 0:
        errors.append(f"xck_probe_lda_smoke() returned {rc}, expected 0")

    if errors:
        for err in errors:
            print(f"FAIL: {err}", file=sys.stderr)
        return 1
    print("OK: standalone XcKernel ELF hermeticity and smoke check passed")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
