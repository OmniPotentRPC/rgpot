# Copyright 2023--present rgpot developers
"""The shared library's rgpot_* export count stays at the measured pin.

75 for a normal link of librgpot_core.a. Two of the umbrella exports are
the Muller-Brown entry points, 22 are the MD session entry points, one is
rgpot_lammpc_potential and one is rgpot_minimage_wrap.
"""

from __future__ import annotations

import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import check_rgpot_exports as exports


def _baseline(name: str) -> set[str]:
    return exports.read_baseline(ROOT / "scripts" / name)


def test_pinned_count():
    assert exports.CORE_ONLY_EXPORTS == 75


def test_core_baseline_is_the_public_archive_set():
    assert len(_baseline("abi_core_baseline.txt")) == 50


def test_abi_baseline_tracks_external_potential_exports():
    baseline = _baseline("abi_baseline.txt")
    assert {
        "rgpot_lammps_potential",
        "rgpot_lammpc_potential",
        "rgpot_gromacs_potential",
        "rgpot_openmm_potential",
        "rgpot_minimage_wrap",
    } <= baseline


def test_core_only_exports_none_of_the_archive():
    wanted = {f"rgpot_abi_{index}" for index in range(42)}
    umbrella = {f"rgpot_cxx_{index}" for index in range(exports.CORE_ONLY_EXPORTS)}
    exports.evaluate(umbrella, wanted, wanted)


def test_core_only_rejects_an_archive_symbol():
    wanted = {f"rgpot_abi_{index}" for index in range(42)}
    umbrella = {f"rgpot_cxx_{index}" for index in range(exports.CORE_ONLY_EXPORTS)}
    umbrella.add("rgpot_abi_0")
    with pytest.raises(SystemExit, match="exported rust archive symbols"):
        exports.evaluate(umbrella, wanted, wanted)


def test_count_mismatch_names_the_pin():
    wanted = {f"rgpot_abi_{index}" for index in range(42)}
    exported = {f"rgpot_cxx_{index}" for index in range(exports.CORE_ONLY_EXPORTS + 1)}
    with pytest.raises(SystemExit, match="expected 75"):
        exports.evaluate(exported, wanted, wanted)


def test_nm_listing_keeps_defined_rgpot_names():
    text = "\n".join(
        [
            "0000000000000000 T rgpot_version",
            "                 U rgpot_potential_new",
            "0000000000000000 T not_rgpot",
            "0000000000000000 R rgpot_abi_stamp",
        ]
    )
    assert exports.rgpot_names(text) == {"rgpot_version", "rgpot_abi_stamp"}
