#!/usr/bin/env python3
# MIT License
# Copyright 2023--present rgpot developers
"""Figures stated on the LAMMPS parity page.

Reads the Stillinger-Weber and EDIP Fortran defaults, the Si entry
copied from the LAMMPS potential file, the silicon-carbon file, the
version header of tag stable_30Sep2026_update1, and the Tersoff kernel
columns. Prints the package version the same way get_lammps_version
does, and the parameter relatives the page quotes. A quoted relative
that no longer matches is a failure, and the failure prints both
values. The silicon lambda2 pair and the carbon B pair have to match
the file and the kernel, and the page has to state them.
"""

from __future__ import annotations

import re
import sys
from decimal import Decimal, getcontext
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
PAGE = ROOT / "docs/orgmode/reference/lammps_parity.org"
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

# Homo column order in TersoffSiC.cc.
HOMO_FIELDS = (
    "big_a",
    "big_b",
    "lambda1",
    "lambda2",
    "beta",
    "n",
    "c",
    "d",
    "h",
    "rin",
    "rout",
    "gamma",
)

# One SiC.tersoff entry, after the three element names.
# m gamma lambda3 c d costheta0 n beta lambda2 B R D lambda1 A
TERSOFF_NUMBERS = (
    "m",
    "gamma",
    "lambda3",
    "c",
    "d",
    "h",
    "n",
    "beta",
    "lambda2",
    "B",
    "R",
    "D",
    "lambda1",
    "A",
)

QUOTED = {
    "page_sw_relative": "-8.6436490379152340e-10",
    "page_edip_prefactor_relative": "-3.6865524010676105e-8",
    "page_edip_eta_relative": "5.5009094516306779e-8",
    "page_edip_A_relative": "-6.2247710856064576e-9",
    "page_edip_dimer_relative": "3.7678296682748463e-8",
    "page_tersoff_A_relative": "-2.5440276929390227e-8",
    "page_tersoff_B_kernel_relative": "-4.8309977270599116e-5",
    "page_tersoff_B_file_relative": "9.3723330668331952e-6",
    "page_tersoff_R_relative": "1.1621863747008321e-3",
    "page_tersoff_D_relative": "-1.7808156644356889e-2",
}

FILE_TOKENS = {
    "page_tersoff_A": "1597.3111",
    "page_tersoff_B": "395.126",
    "page_tersoff_carbon_B": "346.7",
    "page_tersoff_R": "2.36",
    "page_tersoff_D": "0.15",
}

DIMER_R = Decimal("2.35")


def sci(value: Decimal) -> str:
    return format(value, ".16e")


def plain(value: Decimal) -> str:
    text = format(value, "f")
    if "." in text:
        text = text.rstrip("0").rstrip(".")
    return text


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


def homo_columns(text: str, name: str) -> dict[str, Decimal]:
    match = re.search(rf"constexpr Homo {name} = \{{([^}}]+)\}}", text)
    if match is None:
        raise SystemExit(f"missing {name} columns")
    values = [Decimal(part.strip()) for part in match.group(1).split(",")]
    if len(values) != len(HOMO_FIELDS):
        raise SystemExit(f"{name} has {len(values)} columns")
    return dict(zip(HOMO_FIELDS, values))


def chi_value(text: str) -> Decimal:
    match = re.search(r"kChiSiC = ([0-9]+\.[0-9]+)", text)
    if match is None:
        raise SystemExit("missing kChiSiC")
    return Decimal(match.group(1))


def tersoff_entries(path: Path) -> list[dict[str, str]]:
    tokens: list[str] = []
    for line in path.read_text(encoding="utf-8").splitlines():
        line = line.split("#", 1)[0]
        tokens.extend(line.split())
    width = 3 + len(TERSOFF_NUMBERS)
    if not tokens or len(tokens) % width != 0:
        raise SystemExit(f"{path} does not parse as Tersoff entries")
    entries = []
    for start in range(0, len(tokens), width):
        chunk = tokens[start : start + width]
        entry = {"e1": chunk[0], "e2": chunk[1], "e3": chunk[2]}
        entry.update(zip(TERSOFF_NUMBERS, chunk[3:]))
        entries.append(entry)
    return entries


def decimal_places(token: str) -> int:
    if "." not in token or "e" in token.lower():
        raise SystemExit(f"no decimal places in {token}")
    return len(token.split(".", 1)[1])


def rounded(value: Decimal, token: str) -> Decimal:
    return value.quantize(Decimal(10) ** -decimal_places(token))


def relative(got: Decimal, reference: Decimal) -> Decimal:
    return (got - reference) / reference


def page_has_number(page: str, token: str) -> bool:
    return re.search(rf"(?<![0-9]){re.escape(token)}(?![0-9])", page) is not None


def record(failures: list[str], name: str, **fields: object) -> None:
    lines = [f"mismatch {name}"]
    for key, value in fields.items():
        lines.append(f"{key} {value}")
    failures.append("\n".join(lines))


def check_relative(
    failures: list[str],
    page: str,
    name: str,
    computed: Decimal,
    left: object,
    right: object,
) -> None:
    got = sci(computed)
    quoted = QUOTED[name]
    print(f"{name} {got}")
    if got != quoted:
        record(
            failures,
            name,
            quoted=quoted,
            computed=got,
            left=left,
            right=right,
        )
    if quoted not in page:
        record(failures, f"{name}_page", quoted=quoted, computed="absent")


def two_body(
    amplitude: Decimal,
    length: Decimal,
    power: Decimal,
    bond: Decimal,
    beta: Decimal,
    decay: Decimal,
    cutoff: Decimal,
    distance: Decimal,
    coordination: Decimal,
) -> Decimal:
    """Pair term at one separation.

    Fortran is cap_a * exp(sig / (r - a)) * ((cap_b / r) ** rh - palp *
    exp(-bet * Z * Z)). The LAMMPS pair term is A * exp(sigma / (r -
    cutoffA)) * ((B / r) ** rho - exp(-beta * Z * Z)), so bond is one
    there and palp on the Fortran side.
    """
    envelope = amplitude * (decay / (distance - cutoff)).exp()
    repulsive = (length / distance) ** power
    attraction = bond * (-(beta * coordination * coordination)).exp()
    return envelope * (repulsive - attraction)


def main() -> int:
    getcontext().prec = 50
    failures: list[str] = []
    page = PAGE.read_text(encoding="utf-8")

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
    sw_relative = relative(printed, product)

    edip = (ROOT / "CppCore/rgpot/fortran/rgpot_edip.f90").read_text(encoding="utf-8")
    cap_a = fort_literal(edip, "cap_a")
    cap_b = fort_literal(edip, "cap_b")
    rh = fort_literal(edip, "rh")
    delta = fort_literal(edip, "delta")
    qo = fort_literal(edip, "qo")
    palp = fort_literal(edip, "palp")
    coord_inner = fort_literal(edip, "c")
    coord_outer = fort_literal(edip, "b")
    fort_beta = fort_literal(edip, "bet")
    fort_sigma = fort_literal(edip, "sig")
    fort_cutoff = fort_literal(edip, "a")

    params = load_params(ROOT / "CppCore/tests/data/lammps_parity/si_edip_si.txt")
    missing = [name for name in ("A", "B", "rho", "eta", *SHARED) if name not in params]
    if missing:
        raise SystemExit("Si entry is missing " + " ".join(missing))

    fortran_prefactor = cap_a * (cap_b ** rh)
    shipped_prefactor = params["A"] * (params["B"] ** params["rho"])
    prefactor_relative = relative(shipped_prefactor, fortran_prefactor)
    fortran_eta = delta / qo
    eta_relative = relative(params["eta"], fortran_eta)
    bond_scale = cap_a * palp
    bond_relative = relative(params["A"], bond_scale)

    for shipped_name, fortran_name in SHARED.items():
        fortran_value = fort_literal(edip, fortran_name)
        if params[shipped_name] != fortran_value:
            record(
                failures,
                f"edip_shared_{shipped_name}",
                left=plain(params[shipped_name]),
                right=plain(fortran_value),
            )
    if params["cutoffA"] != coord_outer:
        record(
            failures,
            "edip_shared_cutoffA_vs_b",
            left=plain(params["cutoffA"]),
            right=plain(coord_outer),
        )

    if not (DIMER_R < coord_inner and DIMER_R < params["cutoffC"]):
        record(
            failures,
            "edip_dimer_coordination",
            left=plain(DIMER_R),
            right=plain(min(coord_inner, params["cutoffC"])),
        )
    coordination = Decimal(1)
    fortran_dimer = two_body(
        cap_a,
        cap_b,
        rh,
        palp,
        fort_beta,
        fort_sigma,
        fort_cutoff,
        DIMER_R,
        coordination,
    )
    shipped_dimer = two_body(
        params["A"],
        params["B"],
        params["rho"],
        Decimal(1),
        params["beta"],
        params["sigma"],
        params["cutoffA"],
        DIMER_R,
        coordination,
    )
    dimer_relative = relative(shipped_dimer, fortran_dimer)

    kernel_cc = (ROOT / "CppCore/rgpot/Tersoff/TersoffSiC.cc").read_text(encoding="utf-8")
    kernel_h = (ROOT / "CppCore/rgpot/Tersoff/TersoffSiC.hpp").read_text(encoding="utf-8")
    silicon = homo_columns(kernel_cc, "kSi")
    carbon = homo_columns(kernel_cc, "kC")
    chi = chi_value(kernel_h)
    entries = tersoff_entries(ROOT / "CppCore/tests/data/lammps_parity/SiC.tersoff")
    mixed = [
        entry
        for entry in entries
        if entry["e1"] != entry["e2"] and Decimal(entry["B"]) != 0
    ]
    homo_carbon = [
        entry
        for entry in entries
        if entry["e1"] == entry["e2"] == entry["e3"] == "C"
    ]
    homo_silicon = [
        entry
        for entry in entries
        if entry["e1"] == entry["e2"] == entry["e3"] == "Si"
    ]
    if len(mixed) != 2 or len(homo_carbon) != 1 or len(homo_silicon) != 1:
        raise SystemExit("SiC.tersoff does not have the silicon, carbon and mixed rows")
    for field in ("lambda1", "lambda2", "A", "B", "R", "D"):
        if mixed[0][field] != mixed[1][field]:
            record(
                failures,
                f"tersoff_mixed_{field}",
                left=mixed[0][field],
                right=mixed[1][field],
            )
    mixed_row = mixed[0]
    for name, field in (
        ("page_tersoff_A", "A"),
        ("page_tersoff_B", "B"),
        ("page_tersoff_R", "R"),
        ("page_tersoff_D", "D"),
    ):
        if mixed_row[field] != FILE_TOKENS[name]:
            record(
                failures,
                name,
                left=mixed_row[field],
                right=FILE_TOKENS[name],
            )
        elif FILE_TOKENS[name] not in page:
            record(failures, f"{name}_page", quoted=FILE_TOKENS[name], computed="absent")
    carbon_b = homo_carbon[0]["B"]
    if carbon_b != FILE_TOKENS["page_tersoff_carbon_B"]:
        record(
            failures,
            "page_tersoff_carbon_B",
            left=carbon_b,
            right=FILE_TOKENS["page_tersoff_carbon_B"],
        )
    elif not page_has_number(page, FILE_TOKENS["page_tersoff_carbon_B"]):
        record(
            failures,
            "page_tersoff_carbon_B_page",
            quoted=FILE_TOKENS["page_tersoff_carbon_B"],
            computed="absent",
        )
    silicon_lambda2 = homo_silicon[0]["lambda2"]
    if silicon_lambda2 != "1.73222":
        record(
            failures,
            "tersoff_si_lambda2_file",
            left=silicon_lambda2,
            right="1.73222",
        )
    if silicon["lambda2"] != Decimal("1.7322"):
        record(
            failures,
            "tersoff_si_lambda2_kernel",
            left=plain(silicon["lambda2"]),
            right="1.7322",
        )
    if carbon["big_b"] != Decimal("346.74"):
        record(
            failures,
            "tersoff_carbon_B_kernel",
            left=plain(carbon["big_b"]),
            right="346.74",
        )
    if "erratum" not in kernel_h or "346.74" not in kernel_h:
        record(failures, "tersoff_erratum_header", quoted="346.74", computed="absent")
    for name, token in (
        ("page_tersoff_si_lambda2_file", "1.73222"),
        ("page_tersoff_si_lambda2_kernel", "1.7322"),
        ("page_tersoff_carbon_B_kernel", "346.74"),
    ):
        if not page_has_number(page, token):
            record(failures, f"{name}_page", quoted=token, computed="absent")
    if "erratum" not in page:
        record(failures, "page_tersoff_erratum", quoted="erratum", computed="absent")

    lambda1 = (silicon["lambda1"] + carbon["lambda1"]) / 2
    lambda2 = (silicon["lambda2"] + carbon["lambda2"]) / 2
    if Decimal(mixed_row["lambda1"]) != lambda1:
        record(
            failures,
            "tersoff_lambda1",
            left=mixed_row["lambda1"],
            right=plain(lambda1),
        )
    if Decimal(mixed_row["lambda2"]) != lambda2:
        record(
            failures,
            "tersoff_lambda2",
            left=mixed_row["lambda2"],
            right=plain(lambda2),
        )

    kernel_a = (silicon["big_a"] * carbon["big_a"]).sqrt()
    kernel_b = chi * (silicon["big_b"] * carbon["big_b"]).sqrt()
    file_carbon_b = Decimal(carbon_b)
    file_mix_b = chi * (silicon["big_b"] * file_carbon_b).sqrt()
    rin = (silicon["rin"] * carbon["rin"]).sqrt()
    rout = (silicon["rout"] * carbon["rout"]).sqrt()
    midpoint = (rin + rout) / 2
    half_width = (rout - rin) / 2
    file_a = Decimal(mixed_row["A"])
    file_b = Decimal(mixed_row["B"])
    file_r = Decimal(mixed_row["R"])
    file_d = Decimal(mixed_row["D"])

    rounded_a = rounded(kernel_a, mixed_row["A"])
    rounded_b = rounded(kernel_b, mixed_row["B"])
    rounded_file_b = rounded(file_mix_b, mixed_row["B"])
    rounded_r = rounded(midpoint, mixed_row["R"])
    rounded_d = rounded(half_width, mixed_row["D"])
    if rounded_a != file_a:
        record(failures, "tersoff_A_rounded", left=mixed_row["A"], right=plain(rounded_a))
    if rounded_b == file_b:
        record(failures, "tersoff_B_rounded_kernel", left=mixed_row["B"], right=plain(rounded_b))
    if rounded_file_b == file_b:
        record(
            failures,
            "tersoff_B_rounded_file_carbon",
            left=mixed_row["B"],
            right=plain(rounded_file_b),
        )
    if rounded_r != file_r:
        record(failures, "tersoff_R_rounded", left=mixed_row["R"], right=plain(rounded_r))
    if rounded_d != file_d:
        record(failures, "tersoff_D_rounded", left=mixed_row["D"], right=plain(rounded_d))

    version = lammps_version(ROOT / "CppCore/tests/data/lammps_parity/lammps_version.txt")
    if version not in page:
        record(failures, "page_lammps_version", quoted=version, computed="absent")
    if DIMER_R.to_eng_string() not in page and "2.35" not in page:
        record(failures, "page_edip_dimer_r", quoted="2.35", computed="absent")

    print(f"page_lammps_version {version}")
    print(f"page_sw_factor_a {factor_a}")
    print(f"page_sw_factor_b {factor_b}")
    print(f"page_sw_print {printed}")
    print(f"page_sw_product {product}")
    check_relative(failures, page, "page_sw_relative", sw_relative, plain(printed), plain(product))
    print(f"page_sw_print_smaller {str(printed < product).lower()}")
    if not printed < product:
        record(failures, "page_sw_print_smaller", left=plain(printed), right=plain(product))
    check_relative(
        failures,
        page,
        "page_edip_prefactor_relative",
        prefactor_relative,
        plain(shipped_prefactor),
        plain(fortran_prefactor),
    )
    check_relative(
        failures,
        page,
        "page_edip_eta_relative",
        eta_relative,
        plain(params["eta"]),
        plain(fortran_eta),
    )
    check_relative(
        failures,
        page,
        "page_edip_A_relative",
        bond_relative,
        plain(params["A"]),
        plain(bond_scale),
    )
    shared_ok = not any(item.startswith("mismatch edip_shared") for item in failures)
    print(f"page_edip_shared_fields {'match' if shared_ok else 'mismatch'}")
    print(f"page_edip_dimer_r {plain(DIMER_R)}")
    print(f"page_edip_dimer_coordination {plain(coordination)}")
    print(f"page_edip_dimer_fortran {plain(fortran_dimer)}")
    print(f"page_edip_dimer_shipped {plain(shipped_dimer)}")
    check_relative(
        failures,
        page,
        "page_edip_dimer_relative",
        dimer_relative,
        plain(shipped_dimer),
        plain(fortran_dimer),
    )
    dimer_abs = abs(dimer_relative)
    eta_abs = abs(eta_relative)
    prefactor_abs = abs(prefactor_relative)
    if not dimer_abs < eta_abs:
        record(
            failures,
            "edip_dimer_closer_than_eta",
            left=sci(dimer_abs),
            right=sci(eta_abs),
        )
    if not dimer_abs > prefactor_abs:
        record(
            failures,
            "edip_dimer_farther_than_prefactor",
            left=sci(dimer_abs),
            right=sci(prefactor_abs),
        )

    print(f"page_tersoff_chi {plain(chi)}")
    print(f"page_tersoff_lambda1 {mixed_row['lambda1']}")
    print(f"page_tersoff_lambda2 {mixed_row['lambda2']}")
    print(f"page_tersoff_A {mixed_row['A']}")
    print(f"page_tersoff_A_mean {plain(kernel_a)}")
    check_relative(
        failures,
        page,
        "page_tersoff_A_relative",
        relative(file_a, kernel_a),
        mixed_row["A"],
        plain(kernel_a),
    )
    print(f"page_tersoff_B {mixed_row['B']}")
    print(f"page_tersoff_B_kernel {plain(kernel_b)}")
    print(f"page_tersoff_B_kernel_rounded {plain(rounded_b)}")
    check_relative(
        failures,
        page,
        "page_tersoff_B_kernel_relative",
        relative(file_b, kernel_b),
        mixed_row["B"],
        plain(kernel_b),
    )
    print(f"page_tersoff_carbon_B {carbon_b}")
    print(f"page_tersoff_si_lambda2_file {silicon_lambda2}")
    print(f"page_tersoff_si_lambda2_kernel {plain(silicon['lambda2'])}")
    print(f"page_tersoff_carbon_B_kernel {plain(carbon['big_b'])}")
    print(f"page_tersoff_B_file_mix {plain(file_mix_b)}")
    print(f"page_tersoff_B_file_mix_rounded {plain(rounded_file_b)}")
    check_relative(
        failures,
        page,
        "page_tersoff_B_file_relative",
        relative(file_b, file_mix_b),
        mixed_row["B"],
        plain(file_mix_b),
    )
    print(f"page_tersoff_R {mixed_row['R']}")
    print(f"page_tersoff_R_midpoint {plain(midpoint)}")
    check_relative(
        failures,
        page,
        "page_tersoff_R_relative",
        relative(file_r, midpoint),
        mixed_row["R"],
        plain(midpoint),
    )
    print(f"page_tersoff_D {mixed_row['D']}")
    print(f"page_tersoff_D_half {plain(half_width)}")
    check_relative(
        failures,
        page,
        "page_tersoff_D_relative",
        relative(file_d, half_width),
        mixed_row["D"],
        plain(half_width),
    )
    if failures:
        print("\n".join(failures))
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
