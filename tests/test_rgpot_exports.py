# Copyright 2023--present rgpot developers
"""The shared library's dynamic symbols stay at the measured pin.

80 rgpot_* symbols from the C++ side, three of them the collinear LEPS
entry points, and rgpot_meam_energy_forces. With rgpot-core's public
object, the core C ABI too: 135, or 145 with rpc. No other name
of the Rust archive.
"""

from __future__ import annotations

import os
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import check_rgpot_exports as exports
import darwin_fortran_private_object as darwin


def _baseline(name: str) -> set[str]:
    return exports.read_baseline(ROOT / "scripts" / name)


CORE = _baseline("abi_core_baseline.txt")
RPC = _baseline("abi_core_rpc_baseline.txt")
CXX = {f"rgpot_cxx_{index}" for index in range(exports.CXX_EXPORTS)}


def test_pinned_counts():
    assert exports.CXX_EXPORTS == 80
    assert len(CORE) == 55
    assert len(RPC) == 11
    assert CORE.isdisjoint(RPC)
    assert exports.CXX_EXPORTS + len(CORE) == 135
    assert exports.CXX_EXPORTS + len(CORE | RPC) == 146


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
    with pytest.raises(SystemExit, match="expected 135"):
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


# The macOS CI log recorded the count, not the nm listing. These are the
# Mach-O nm -m forms of the names that a Linux static archive's nm -g
# listing counted as 117: 80 exports, 29 kernel entry points, 8 hidden
# symbols. emutls and typeinfo are the forms that must not become rgpot_*.
KERNEL_ENTRIES = (
    "rgpot_cuh2_ensure_params",
    "rgpot_cuh2_force",
    "rgpot_cuh2_force_ws",
    "rgpot_cuh2_hvp_ws",
    "rgpot_eam_al_ensure_params",
    "rgpot_eam_al_force",
    "rgpot_eam_al_force_ws",
    "rgpot_edip_ensure_params",
    "rgpot_edip_force",
    "rgpot_edip_force_ws",
    "rgpot_fehe_ensure_params",
    "rgpot_fehe_force",
    "rgpot_fehe_force_ws",
    "rgpot_fortran_last_error",
    "rgpot_fortran_workspace_error",
    "rgpot_fortran_workspace_free",
    "rgpot_fortran_workspace_new",
    "rgpot_lenosky_ensure_params",
    "rgpot_lenosky_force",
    "rgpot_lenosky_force_ws",
    "rgpot_sw_ensure_params",
    "rgpot_sw_force",
    "rgpot_sw_force_ws",
    "rgpot_tersoff_ensure_params",
    "rgpot_tersoff_force",
    "rgpot_tersoff_force_ws",
    "rgpot_water_h_ensure_params",
    "rgpot_water_h_force",
    "rgpot_water_h_force_ws",
)
HIDDEN_ENTRIES = (
    "rgpot_pair_test_gupta_avx2",
    "rgpot_pair_test_gupta_scalar",
    "rgpot_pair_test_have_avx2_fma",
    "rgpot_pair_test_lj_avx2",
    "rgpot_pair_test_lj_scalar",
    "rgpot_pair_test_morse_avx2",
    "rgpot_pair_test_morse_library_fma",
    "rgpot_pair_test_morse_scalar",
    "rgpot_water_h_image",
)


def _macho_line(kind: str, name: str) -> str:
    return f"0000000000001000 (__TEXT,__text) {kind} _{name}"


def _pinned_macho_listing(*, kernels_private: bool) -> str:
    lines = [_macho_line("external", f"rgpot_pin_{index}") for index in range(exports.CXX_EXPORTS)]
    kernel_kind = "private external" if kernels_private else "external"
    lines += [_macho_line(kernel_kind, name) for name in KERNEL_ENTRIES]
    lines += [_macho_line("private external", name) for name in HIDDEN_ENTRIES]
    lines += [
        "0000000000002000 (__DATA,__data) external ___emutls_v._rgpot_ferror_MOD_message",
        "0000000000002100 (__TEXT,__const) external __ZTSN5rgpot6LJPotE",
        "0000000000002200 (__TEXT,__const) external __ZTIN5rgpot6LJPotE",
        "0000000000002300 (__TEXT,__text) non-external _rgpot_local_helper",
        "                 (undefined) external _malloc",
        "0000000000002400 (__TEXT,__text) private external ___rgpot_sw_MOD_params",
    ]
    return "\n".join(lines)


def test_nm_g_listing_counts_kernels_and_hidden_symbols():
    """The pre-fix reader treats every defined global as an export.

    80 C++ exports, 29 Fortran bind(c) entry points and 8 hidden
    symbols are 117 rgpot_* names. emutls and typeinfo are not.
    """
    lines = [f"0000000000001000 T rgpot_pin_{index}" for index in range(exports.CXX_EXPORTS)]
    lines += [f"0000000000001000 T {name}" for name in (*KERNEL_ENTRIES, *HIDDEN_ENTRIES)]
    lines += [
        "0000000000001000 D __emutls_v.rgpot_ferror_MOD_message",
        "0000000000001000 R _ZTSN5rgpot6LJPotE",
        "0000000000001000 R _ZTIN5rgpot6LJPotE",
    ]
    assert len(exports.rgpot_names("\n".join(lines))) == 117


def test_macho_export_filter_keeps_the_pin_and_drops_private_symbols():
    assert len(KERNEL_ENTRIES) == 29
    assert len(HIDDEN_ENTRIES) == 8
    names = exports.macho_export_names(_pinned_macho_listing(kernels_private=True))
    ours = {name for name in names if name.startswith("rgpot_")}
    assert ours == {f"rgpot_pin_{index}" for index in range(exports.CXX_EXPORTS)}
    # One underscore comes off. The emutls and typeinfo names stay, and
    # neither starts with rgpot_, so they are not part of the pin.
    assert "__emutls_v._rgpot_ferror_MOD_message" in names
    assert "_ZTSN5rgpot6LJPotE" in names
    assert "_ZTIN5rgpot6LJPotE" in names
    assert "___rgpot_sw_MOD_params" not in names
    assert "__rgpot_sw_MOD_params" not in names
    exports.evaluate(ours, CORE, CORE, public=False)


def test_macho_export_filter_counts_an_external_kernel_name():
    names = exports.macho_export_names(_pinned_macho_listing(kernels_private=False))
    ours = {name for name in names if name.startswith("rgpot_")}
    assert len(ours) == exports.CXX_EXPORTS + len(KERNEL_ENTRIES)
    with pytest.raises(SystemExit, match="expected 80"):
        exports.evaluate(ours, CORE, CORE, public=False)


def test_linux_export_set_reads_dynamic_symbols(monkeypatch, tmp_path):
    seen = {}

    class Done:
        returncode = 0
        stdout = "0000000000000000 T rgpot_version\n"
        stderr = ""

    def run(cmd, **kwargs):
        seen["cmd"] = cmd
        return Done()

    monkeypatch.setattr(exports.subprocess, "run", run)
    names = exports.nm_names(tmp_path / "librgpot.so", macho=False, export_set=True)
    assert seen["cmd"][:3] == ["nm", "-D", "--defined-only"]
    assert names == {"rgpot_version"}


def test_unexported_list_keeps_defined_macho_names():
    text = "\n".join(
        [
            "0000000000001000 T _rgpot_cuh2_force",
            "                 U _rgpot_minimage_wrap",
            "0000000000002000 S ___emutls_v._rgpot_x",
            "0000000000003000 T ___rgpot_sw_MOD_params",
        ]
    )
    assert darwin.unexported_symbols(text) == [
        "___emutls_v._rgpot_x",
        "___rgpot_sw_MOD_params",
        "_rgpot_cuh2_force",
    ]


def test_private_link_command_keeps_private_externs():
    argv = darwin.link_command(
        ["clang++"], ["kern.a", "sw.a"], "out.o", "names.txt", "arm64"
    )
    assert argv[:6] == [
        "clang++",
        "-arch",
        "arm64",
        "-r",
        "-nostdlib",
        "-Wl,-keep_private_externs",
    ]
    force = [arg for arg in argv if arg.startswith("-Wl,-force_load,")]
    assert [os.path.basename(arg.split(",", 1)[1]) for arg in force] == ["kern.a", "sw.a"]
    listed = [arg for arg in argv if arg.startswith("-Wl,-unexported_symbols_list,")]
    assert len(listed) == 1
    assert listed[0].endswith("names.txt")
    assert argv[-2:] == ["-o", "out.o"]
    with pytest.raises(SystemExit, match="needs an -arch"):
        darwin.link_command(["clang++"], ["kern.a"], "out.o", "names.txt", "")


def test_unexported_names_must_be_private_external():
    text = "\n".join(
        [
            "0000000000001000 (__TEXT,__text) private external _rgpot_cuh2_force",
            "0000000000001100 (__TEXT,__text) non-external _rgpot_sw_force",
            "0000000000001200 (__TEXT,__text) external _rgpot_edip_force",
            "0000000000001300 (__TEXT,__text) weak private external _rgpot_tersoff_force",
        ]
    )
    required = [
        "_rgpot_cuh2_force",
        "_rgpot_sw_force",
        "_rgpot_edip_force",
        "_rgpot_tersoff_force",
        "_rgpot_fortran_workspace_new",
    ]
    assert darwin.linkage_failures(text, required) == [
        "_rgpot_sw_force (non-external)",
        "_rgpot_edip_force (external)",
        "_rgpot_fortran_workspace_new (missing)",
    ]
