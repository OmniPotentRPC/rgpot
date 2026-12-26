# Copyright 2023--present rgpot developers
"""The shared library's dynamic symbols stay at the measured pin.

80 rgpot_* symbols from the C++ side, three of them the collinear LEPS
entry points, and rgpot_meam_energy_forces. With rgpot-core's public
object, the core C ABI too: 134, or 142 with rpc. No other name
of the Rust archive.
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


CORE = _baseline("abi_core_baseline.txt")
RPC = _baseline("abi_core_rpc_baseline.txt")
CXX = {f"rgpot_cxx_{index}" for index in range(exports.CXX_EXPORTS)}


def test_pinned_counts():
    assert exports.CXX_EXPORTS == 80
    assert len(CORE) == 54
    assert len(RPC) == 8
    assert CORE.isdisjoint(RPC)
    assert exports.CXX_EXPORTS + len(CORE) == 134
    assert exports.CXX_EXPORTS + len(CORE | RPC) == 142


def test_abi_baseline_tracks_external_potential_exports():
    baseline = _baseline("abi_baseline.txt")
    assert {
        "rgpot_lammps_potential",
        "rgpot_lammpc_potential",
        "rgpot_gromacs_potential",
        "rgpot_openmm_potential",
        "rgpot_minimage_nearest",
        "rgpot_minimage_wrap",
        "rgpot_meam_energy_forces",
    } <= baseline


@pytest.mark.parametrize("wanted", [CORE, CORE | RPC])
def test_public_exports_the_core_abi(wanted):
    cxx_runtime = {"_ZN5rgpot6LJPotC1Ev", "_ZTVN5rgpot6LJPotE", "_init"}
    exports.evaluate(CXX | wanted | cxx_runtime, wanted, wanted, public=True)


def test_public_rejects_a_dropped_name():
    exported = CXX | (CORE - {"rgpot_potential_new"})
    with pytest.raises(SystemExit, match="does not export: rgpot_potential_new"):
        exports.evaluate(exported, CORE, CORE, public=True)


@pytest.mark.parametrize(
    "name",
    [
        "_ZN4core3fmt5write17h0123456789abcdefE",
        "_RNvCs1234_7mycrate3foo",
        "eindir_objective_eval",
        "lc_row_ops_get",
        "minimage_ops_get",
        "rgpot_fast_wrap",
        "__rustc_debug_gdb_scripts_section__",
    ],
)
def test_public_rejects_a_leaked_name(name):
    with pytest.raises(SystemExit, match="names of the Rust archive"):
        exports.evaluate(CXX | CORE | {name}, CORE, CORE, public=True)


def test_core_only_exports_none_of_the_archive():
    exports.evaluate(set(CXX), CORE, CORE, public=False)


def test_core_only_rejects_an_archive_symbol():
    with pytest.raises(SystemExit, match="exported rust archive symbols"):
        exports.evaluate(CXX | {"rgpot_version"}, CORE, CORE, public=False)


def test_count_mismatch_names_the_pin():
    with pytest.raises(SystemExit, match="expected 134"):
        exports.evaluate(CXX | CORE | {"rgpot_extra"}, CORE, CORE, public=True)


def test_static_archive_does_not_use_the_dynamic_count():
    assert exports.dynamic_export_count(Path("librgpot.a")) is False
    assert exports.dynamic_export_count(Path("rgpot_core.lib")) is False
    assert exports.dynamic_export_count(Path("librgpot.so")) is True
    assert exports.dynamic_export_count(Path("librgpot.dylib")) is True
    hidden = {f"rgpot_hidden_{index}" for index in range(39)}
    exports.evaluate(CXX | hidden, CORE, CORE, public=False, enforce_count=False)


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


def test_macho_names_drop_the_leading_underscore(monkeypatch, tmp_path):
    listing = "\n".join(
        [
            "0000000000001000 T _rgpot_version",
            "0000000000002000 T __ZN5rgpot6LJPotC1Ev",
            "                 U _malloc",
        ]
    )

    class Done:
        returncode = 0
        stdout = listing
        stderr = ""

    monkeypatch.setattr(exports.subprocess, "run", lambda *a, **k: Done())
    names = exports.nm_names(tmp_path / "librgpot.dylib", macho=True)
    assert names == {"rgpot_version", "_ZN5rgpot6LJPotC1Ev"}
