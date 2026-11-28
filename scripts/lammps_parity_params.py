#!/usr/bin/env python3
# MIT License
# Copyright 2023--present rgpot developers
"""Figures stated on the LAMMPS parity page.

Reads the Stillinger-Weber and EDIP Fortran defaults, the Si entry
copied from the LAMMPS potential file, and the version header of tag
stable_30Sep2026_update1. Prints the package version the same way
get_lammps_version does, and the parameter relatives the page quotes.
"""

from __future__ import annotations

import re
import sys
from decimal import Decimal
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
MONTHS = [
    "x",
    "Jan",
    "Feb",
    "Mar",
    "Apr",
    "May",
    "Jun",
    "Jul",
    "Aug",
    "Sep",
    "Oct",
    "Nov",
    "Dec",
]

# LAMMPS field name -> Fortran default name. A, B and eta are a
# different split and are compared separately.
SHARED = {
    "cutoffA": "a",
    "cutoffC": "c",
    "alpha": "alp",
    "beta": "bet",
    "gamma": "gam",
    "lambda": "lam",
    "mu": "mu",
    "rho": "rh",
    "sigma": "sig",
    "Q0": "qo",
    "u1": "u1",
    "u2": "u2",
    "u3": "u3",
    "u4": "u4",
}


def sci(value: Decimal) -> str:
    return format(value, ".16e")


def fort_literal(text: str, name: str) -> Decimal:
    match = re.search(
        rf"(?<![A-Za-z0-9_]){name} = (-?[0-9]+\.[0-9]+)_wp",
        text,
    )
    if match is None:
        raise SystemExit(f"missing Fortran literal {name}")
    return Decimal(match.group(1))


def load_params(path: Path) -> dict[str, Decimal]:
    params: dict[str, Decimal] = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        if not line or line.startswith("#"):
            continue
        key, value = line.split()
        params[key] = Decimal(value)
    return params


def lammps_version(path: Path) -> str:
    """Same mapping as get_lammps_version in LAMMPSUtils.cmake."""
    text = path.read_text(encoding="utf-8")
    version = re.search(
        r'#define LAMMPS_VERSION "([0-9]+) ([A-Za-z]+) ([0-9]+)"',
        text,
    )
    if version is None:
        raise SystemExit(f"no LAMMPS_VERSION in {path}")
    day, month, year = version.group(1), version.group(2), version.group(3)
    if month not in MONTHS:
        raise SystemExit(f"unknown month {month}")
    update = re.search(r'#define LAMMPS_UPDATE "Update ([0-9]+)"', text)
    if re.search(r'#define LAMMPS_UPDATE "(Maintenance|Development)"', text):
        tweak = "99"
    elif update is not None:
        tweak = update.group(1)
    else:
        tweak = "0"
    return f"{year}.{MONTHS.index(month)}.{int(day)}.{tweak}"


def main() -> int:
    sw = (ROOT / "CppCore/rgpot/fortran/rgpot_sw.f90").read_text(encoding="utf-8")
    factors = re.search(
        r"epsilon = ([0-9]+\.[0-9]+)_wp\*([0-9]+\.[0-9]+)_wp",
        sw,
    )
    if factors is None:
        raise SystemExit("missing SW epsilon product")
    factor_a = Decimal(factors.group(1))
    factor_b = Decimal(factors.group(2))
    prints = re.findall(r"2\.3149945", sw)
    if not prints:
        raise SystemExit("missing seven-decimal SW print")
    printed = Decimal(prints[0])
    product = factor_a * factor_b
    sw_relative = (printed - product) / product

    edip = (ROOT / "CppCore/rgpot/fortran/rgpot_edip.f90").read_text(encoding="utf-8")
    cap_a = fort_literal(edip, "cap_a")
    cap_b = fort_literal(edip, "cap_b")
    rh = fort_literal(edip, "rh")
    delta = fort_literal(edip, "delta")
    qo = fort_literal(edip, "qo")
    palp = fort_literal(edip, "palp")
    coord_outer = fort_literal(edip, "b")

    params = load_params(ROOT / "CppCore/tests/data/lammps_parity/si_edip_si.txt")
    missing = [name for name in ("A", "B", "rho", "eta", *SHARED) if name not in params]
    if missing:
        raise SystemExit("Si entry is missing " + " ".join(missing))

    fortran_prefactor = cap_a * (cap_b ** rh)
    shipped_prefactor = params["A"] * (params["B"] ** params["rho"])
    prefactor_relative = (shipped_prefactor - fortran_prefactor) / fortran_prefactor
    fortran_eta = delta / qo
    eta_relative = (params["eta"] - fortran_eta) / fortran_eta
    bond_scale = cap_a * palp
    bond_relative = (params["A"] - bond_scale) / bond_scale

    shared_mismatch = []
    for shipped_name, fortran_name in SHARED.items():
        fortran_value = fort_literal(edip, fortran_name)
        if params[shipped_name] != fortran_value:
            shared_mismatch.append(shipped_name)
    if params["cutoffA"] != coord_outer:
        shared_mismatch.append("cutoffA_vs_b")

    version = lammps_version(ROOT / "CppCore/tests/data/lammps_parity/lammps_version.txt")

    print(f"page_lammps_version {version}")
    print(f"page_sw_factor_a {factor_a}")
    print(f"page_sw_factor_b {factor_b}")
    print(f"page_sw_print {printed}")
    print(f"page_sw_product {product}")
    print(f"page_sw_relative {sci(sw_relative)}")
    print(f"page_sw_print_smaller {str(printed < product).lower()}")
    print(f"page_edip_prefactor_relative {sci(prefactor_relative)}")
    print(f"page_edip_eta_relative {sci(eta_relative)}")
    print(f"page_edip_A_relative {sci(bond_relative)}")
    print(f"page_edip_shared_fields {'match' if not shared_mismatch else 'mismatch'}")
    if shared_mismatch:
        print("edip_shared_mismatch " + " ".join(shared_mismatch))
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
