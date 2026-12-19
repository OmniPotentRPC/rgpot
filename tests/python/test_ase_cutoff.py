# MIT License
# Copyright 2023--present rgpot developers
"""Short periodic cells use the cutoff a composite potential really has.

A cell whose width is not more than twice its cutoff is short. The
calculator tiles that cell when ``tile_short_cells`` is true, which is the
default, and passes it through when the flag is false. Pair kernels that
sum every image inside the cutoff match the tiled result on the native
path. ExprPot and SumPot publish the largest cutoff of their terms. The
calculator refuses a potential whose cutoff it cannot determine instead of
assuming zero. The cutoff is the potential's, never an ASE default.
"""

from __future__ import annotations

import math
from typing import Any

import numpy as np
import pytest
from ase.build import bulk

import rgpot
from rgpot.ase import RgpotCalculator
from rgpot.ase.calculator import _call, _kernel_cutoff

needs_expr = pytest.mark.skipif(
    not rgpot.has_expr,
    reason="rgpot.has_expr is False (built without -Dwith_expr)",
)

LJ_DEFAULT_CUTOFF = 15.0
MORSE_DEFAULT_CUTOFF = 9.5

# Argon-like parameters keep the energy of a rattled fcc cell well away from
# zero, so the comparison below is not decided by rounding.
AR_LJ = {"u0": 0.0104, "psi": 3.40}

# Agreement tolerances. Each number is the one the comparison used before
# it was named. None is wider.
_SHORT_REL = 1e-12
_SHORT_ABS = 1e-12
_PER_ATOM_REL = 1e-10
_PER_ATOM_ABS = 1e-14
_COPIED_FORCE_ATOL = 1e-10
_SUPERCELL_ENERGY_REL = 1e-12
_SUPERCELL_ENERGY_ABS = 1e-12
_STRESS_ATOL = 1e-10
_NONTRIVIAL_FORCE = 1e-6

# Largest gaps on a debug Meson build with gcc 13.3 and -O0, over every
# potential and both cells in this file. Energy gaps are absolute except
# the ones marked relative. The tolerances above sit over these gaps.
_MEASURED_UNTILED_ENERGY = 4.884981e-15
_MEASURED_UNTILED_FORCE = 2.766125e-15
_MEASURED_NATIVE_ENERGY = 4.884981e-15
_MEASURED_NATIVE_ENERGY_REL = 2.452939e-15
_MEASURED_NATIVE_FORCE = 1.255940e-15
_MEASURED_NATIVE_STRESS = 1.318390e-16
_MEASURED_PER_ATOM_ENERGY = 2.442491e-15
_MEASURED_PER_ATOM_REL = 2.571585e-15
_MEASURED_COPIED_FORCE = 3.947255e-15
_MEASURED_SUPERCELL_ENERGY_ABS = 0.0
_MEASURED_SUPERCELL_ENERGY_REL = 0.0
_MEASURED_STRESS = 1.665335e-16
AR_MORSE = {"De": 0.02, "a": 1.1, "re": 3.8}


def _lj_expr() -> Any:
    return rgpot.ExprPot("a", {"a": "lj"})


def _lj_morse_expr() -> Any:
    return rgpot.ExprPot("a + 0.5*b", {"a": "lj", "b": "morse"})


def _default_dict_expr() -> Any:
    return rgpot.ExprPot("a", {"a": {"kind": "lj", **AR_LJ}})


def _explicit_expr() -> Any:
    return rgpot.ExprPot(
        "a + b",
        {
            "a": {"kind": "lj", "cutoff": 6.0, **AR_LJ},
            "b": {"kind": "morse", "cutoff": 7.5, **AR_MORSE},
        },
    )


def _sum_shorthand() -> Any:
    return rgpot.SumPot(["lj", {"kind": "morse", "weight": -0.5}])


def _sum_explicit() -> Any:
    return rgpot.SumPot(
        [
            {"kind": "lj", "cutoff": 5.5, **AR_LJ},
            {"kind": "morse", "cutoff": 8.0, "weight": 0.5, **AR_MORSE},
        ]
    )


def _lj_object() -> Any:
    return rgpot.LJPot(cutoff=9.0, **AR_LJ)


def _morse_object() -> Any:
    return rgpot.MorsePot(cutoff=8.5, **AR_MORSE)


def _gromacs_object() -> Any:
    return rgpot.rgpot_gromacs_potential()


EXPR_POTENTIALS = [
    pytest.param(_lj_expr, LJ_DEFAULT_CUTOFF, id="expr-shorthand-lj"),
    pytest.param(
        _lj_morse_expr, LJ_DEFAULT_CUTOFF, id="expr-shorthand-lj-morse"
    ),
    pytest.param(
        _default_dict_expr, LJ_DEFAULT_CUTOFF, id="expr-default-cutoff-term"
    ),
    pytest.param(_explicit_expr, 7.5, id="expr-explicit-cutoffs"),
]

OBJECT_POTENTIALS = [
    pytest.param(_sum_shorthand, LJ_DEFAULT_CUTOFF, id="sum-shorthand"),
    pytest.param(_sum_explicit, 8.0, id="sum-explicit"),
    pytest.param(_lj_object, 9.0, id="lj-object"),
    pytest.param(_morse_object, 8.5, id="morse-object"),
    pytest.param(_gromacs_object, 8.0, id="gromacs-object"),
]


def _short_cells() -> list[Any]:
    cubic = bulk("Ar", "fcc", a=5.26, cubic=True)
    cubic.rattle(0.05, seed=7)
    hexagonal = bulk("Ar", "hcp", a=3.76)
    hexagonal.rattle(0.05, seed=11)
    return [pytest.param(cubic, id="cubic"), pytest.param(hexagonal, id="hexagonal")]


def _perpendicular_widths(cell: np.ndarray) -> np.ndarray:
    volume = abs(np.linalg.det(cell))
    return np.array(
        [
            volume / np.linalg.norm(np.cross(cell[(i + 1) % 3], cell[(i + 2) % 3]))
            for i in range(3)
        ]
    )


def _reference_repeat(atoms: Any, cutoff: float) -> tuple[Any, int]:
    """A supercell whose every width clears twice the cutoff with room to spare."""
    widths = _perpendicular_widths(atoms.cell.array)
    reps = [int(math.ceil(2.0 * cutoff / w)) + 1 for w in widths]
    big = atoms.repeat(reps)
    assert np.all(_perpendicular_widths(big.cell.array) > 2.0 * cutoff)
    return big, int(np.prod(reps))


def _assert_short_cell_matches(
    energy: float,
    forces: np.ndarray,
    reference_energy: float,
    reference_forces: np.ndarray,
) -> None:
    """Native and tiled short-cell results agree inside the named roundoff.

    ``_SHORT_REL`` and ``_SHORT_ABS`` sit above ``_MEASURED_UNTILED_ENERGY``,
    ``_MEASURED_NATIVE_ENERGY`` and ``_MEASURED_UNTILED_FORCE``. A
    minimum-image kernel misses by more than ``_NONTRIVIAL_FORCE``.
    """
    assert energy == pytest.approx(reference_energy, rel=_SHORT_REL, abs=_SHORT_ABS)
    np.testing.assert_allclose(
        forces, reference_forces, rtol=_SHORT_REL, atol=_SHORT_ABS
    )


def _check_against_supercell(
    potential: Any, atoms: Any, expected_cutoff: float
) -> None:
    calc = RgpotCalculator(potential)
    assert calc._tile_short_cells is True
    assert calc._cutoff == pytest.approx(expected_cutoff)
    widths = _perpendicular_widths(atoms.cell.array)
    assert np.any(widths <= 2.0 * expected_cutoff), "the cell must be short"

    small = atoms.copy()
    small.calc = calc
    energy = small.get_potential_energy()
    forces = small.get_forces()

    geometry = calc._geometry(
        atoms.positions, atoms.numbers, atoms.cell.array, atoms.pbc
    )
    assert geometry.copies > 1

    big, copies = _reference_repeat(atoms, expected_cutoff)
    raw = _call(
        potential,
        np.ascontiguousarray(big.positions),
        big.numbers.astype(np.int32),
        np.ascontiguousarray(big.cell.array),
    )
    assert energy / len(atoms) == pytest.approx(
        raw["energy"] / len(big), rel=_PER_ATOM_REL, abs=_PER_ATOM_ABS
    )
    np.testing.assert_allclose(
        forces,
        np.asarray(raw["forces"])[: len(atoms)],
        rtol=0.0,
        atol=_COPIED_FORCE_ATOL,
    )
    assert float(np.max(np.abs(forces))) > _NONTRIVIAL_FORCE, (
        "the forces must be non-trivial"
    )

    reference_calc = RgpotCalculator(potential)
    big.calc = reference_calc
    assert reference_calc._geometry(
        big.positions, big.numbers, big.cell.array, big.pbc
    ).copies == 1
    assert big.get_potential_energy() == pytest.approx(
        raw["energy"], rel=_SUPERCELL_ENERGY_REL, abs=_SUPERCELL_ENERGY_ABS
    )
    if "stress" in calc.implemented_properties:
        np.testing.assert_allclose(
            small.get_stress(), big.get_stress(), rtol=0.0, atol=_STRESS_ATOL
        )

    # The kernel sums every image on this short cell, so the untiled call
    # matches the replicated reference. The tiled calculator is the other path.
    n = len(atoms)
    untiled = _call(
        potential,
        np.ascontiguousarray(atoms.positions),
        atoms.numbers.astype(np.int32),
        np.ascontiguousarray(atoms.cell.array),
    )
    _assert_short_cell_matches(
        untiled["energy"] / n,
        np.asarray(untiled["forces"]),
        raw["energy"] / len(big),
        np.asarray(raw["forces"])[:n],
    )

    native = RgpotCalculator(potential, tile_short_cells=False)
    assert native._tile_short_cells is False
    native_geometry = native._geometry(
        atoms.positions, atoms.numbers, atoms.cell.array, atoms.pbc
    )
    assert native_geometry.copies == 1
    native_atoms = atoms.copy()
    native_atoms.calc = native
    _assert_short_cell_matches(
        native_atoms.get_potential_energy(),
        native_atoms.get_forces(),
        energy,
        forces,
    )
    if "stress" in calc.implemented_properties:
        np.testing.assert_allclose(
            native_atoms.get_stress(),
            small.get_stress(),
            rtol=_SHORT_REL,
            atol=_SHORT_ABS,
        )


@needs_expr
@pytest.mark.parametrize(("build", "cutoff"), EXPR_POTENTIALS)
@pytest.mark.parametrize("atoms", _short_cells())
def test_expr_pot_object_tiles_by_its_term_cutoff(
    build: Any, cutoff: float, atoms: Any
) -> None:
    _check_against_supercell(build(), atoms, cutoff)


@pytest.mark.parametrize(("build", "cutoff"), OBJECT_POTENTIALS)
@pytest.mark.parametrize("atoms", _short_cells())
def test_direct_objects_tile_by_their_cutoff(
    build: Any, cutoff: float, atoms: Any
) -> None:
    _check_against_supercell(build(), atoms, cutoff)


def test_measured_roundoff_is_inside_the_named_tolerances() -> None:
    """Each recorded gap is at most the tolerance that checks that value."""
    assert _MEASURED_UNTILED_ENERGY <= _SHORT_ABS
    assert _MEASURED_UNTILED_FORCE <= _SHORT_ABS
    assert _MEASURED_NATIVE_ENERGY <= _SHORT_ABS
    assert _MEASURED_NATIVE_ENERGY_REL <= _SHORT_REL
    assert _MEASURED_NATIVE_FORCE <= _SHORT_ABS
    assert _MEASURED_NATIVE_STRESS <= _SHORT_ABS
    assert _MEASURED_PER_ATOM_ENERGY <= _PER_ATOM_ABS
    assert _MEASURED_PER_ATOM_REL <= _PER_ATOM_REL
    assert _MEASURED_COPIED_FORCE <= _COPIED_FORCE_ATOL
    assert _MEASURED_SUPERCELL_ENERGY_ABS <= _SUPERCELL_ENERGY_ABS
    assert _MEASURED_SUPERCELL_ENERGY_REL <= _SUPERCELL_ENERGY_REL
    assert _MEASURED_STRESS <= _STRESS_ATOL


def test_tile_short_cells_is_a_calculator_option() -> None:
    """Tiling stays available and is not forwarded to the potential."""
    plain = RgpotCalculator("lj", cutoff=9.0, **AR_LJ)
    assert plain.parameters["tile_short_cells"] is True
    assert "tile_short_cells" not in plain.todict()
    assert plain.potential.config()["cutoff"] == 9.0

    native = RgpotCalculator("lj", cutoff=9.0, tile_short_cells=False, **AR_LJ)
    assert native._tile_short_cells is False
    assert "tile_short_cells" not in native.potential.config()
    assert native.potential.config()["cutoff"] == 9.0
    assert native.todict()["tile_short_cells"] is False
    rebuilt = RgpotCalculator(**native.todict())
    assert rebuilt._tile_short_cells is False
    assert rebuilt.potential.config()["cutoff"] == 9.0

    atoms = bulk("Ar", "fcc", a=5.26, cubic=True)
    atoms.rattle(0.05, seed=7)
    atoms.calc = native
    energy = atoms.get_potential_energy()
    assert native.results
    native.set(tile_short_cells=True)
    assert native.results == {}
    assert native._tile_short_cells is True
    tiled = native._geometry(
        atoms.positions, atoms.numbers, atoms.cell.array, atoms.pbc
    )
    assert tiled.copies > 1
    native.set(tile_short_cells=False)
    assert (
        native._geometry(
            atoms.positions, atoms.numbers, atoms.cell.array, atoms.pbc
        ).copies
        == 1
    )
    assert atoms.get_potential_energy() == pytest.approx(
        energy, rel=_SHORT_REL, abs=_SHORT_ABS
    )


@needs_expr
def test_expr_kind_string_and_object_agree() -> None:
    terms = {"a": "lj", "b": {"kind": "morse", "cutoff": 7.0, **AR_MORSE}}
    by_kind = RgpotCalculator("expr", expression="a + b", terms=terms)
    by_object = RgpotCalculator(rgpot.ExprPot("a + b", terms))
    assert by_kind._cutoff == by_object._cutoff == LJ_DEFAULT_CUTOFF

    atoms = bulk("Ar", "fcc", a=5.26, cubic=True)
    atoms.rattle(0.05, seed=3)
    other = atoms.copy()
    atoms.calc = by_kind
    other.calc = by_object
    assert atoms.get_potential_energy() == other.get_potential_energy()
    np.testing.assert_array_equal(atoms.get_forces(), other.get_forces())


@needs_expr
def test_expr_pot_cutoff_is_the_largest_term_cutoff() -> None:
    assert _lj_expr().cutoff == LJ_DEFAULT_CUTOFF
    assert rgpot.ExprPot("a", {"a": "morse"}).cutoff == MORSE_DEFAULT_CUTOFF
    assert _lj_morse_expr().cutoff == LJ_DEFAULT_CUTOFF
    assert _default_dict_expr().cutoff == LJ_DEFAULT_CUTOFF
    assert _explicit_expr().cutoff == 7.5
    shrunk = rgpot.ExprPot(
        "a + b", {"a": {"kind": "lj", "cutoff": 4.0}, "b": "morse"}
    )
    assert shrunk.cutoff == MORSE_DEFAULT_CUTOFF
    # A term that sums every image itself needs no wider cell.
    assert rgpot.ExprPot("a", {"a": "d2"}).cutoff == 0.0
    assert rgpot.ExprPot("a + b", {"a": "d2", "b": "lj"}).cutoff == LJ_DEFAULT_CUTOFF


def test_sum_pot_cutoff_counts_only_enabled_terms() -> None:
    assert _sum_shorthand().cutoff == LJ_DEFAULT_CUTOFF
    assert _sum_explicit().cutoff == 8.0
    off = rgpot.SumPot(
        [
            {"kind": "morse", "cutoff": 4.0},
            {"kind": "lj", "cutoff": 40.0, "enabled": False},
        ]
    )
    assert off.cutoff == 4.0
    assert rgpot.SumPot([{"kind": "lj", "enabled": False}]).cutoff == 0.0


def test_unknown_sumpot_term_kind_is_an_error_not_a_zero_cutoff() -> None:
    with pytest.raises(ValueError, match="unknown child kind: nope"):
        rgpot.SumPot(["nope"])


@needs_expr
def test_unknown_expr_term_kind_is_an_error_not_a_zero_cutoff() -> None:
    with pytest.raises(ValueError, match="unknown child kind: nope"):
        rgpot.ExprPot("a", {"a": "nope"})


class _NoCutoff:
    """A callable potential that publishes no cutoff in any form."""

    def evaluate(self, positions, numbers, box):
        raise AssertionError("never evaluated")


class _BadCutoff(_NoCutoff):
    def __init__(self, value: float) -> None:
        self.cutoff = value


def test_potential_without_a_cutoff_is_refused() -> None:
    with pytest.raises(ValueError, match="cannot determine the cutoff of _NoCutoff"):
        RgpotCalculator(_NoCutoff())
    with pytest.raises(ValueError, match="cannot determine the cutoff"):
        _kernel_cutoff(_NoCutoff())


@pytest.mark.parametrize("value", [float("nan"), float("inf"), -1.0])
def test_unusable_cutoff_is_refused(value: float) -> None:
    with pytest.raises(ValueError, match="must be finite and not negative"):
        RgpotCalculator(_BadCutoff(value))


def test_every_advertised_kind_resolves_a_cutoff() -> None:
    from rgpot.ase.calculator import _potential_factories

    seen = 0
    for kind in sorted(_potential_factories()):
        try:
            calc = RgpotCalculator(kind)
        except (TypeError, ValueError, RuntimeError) as err:
            if "cannot determine the cutoff" in str(err):
                raise
            continue  # a kind that needs constructor arguments
        assert math.isfinite(calc._cutoff) and calc._cutoff >= 0.0
        seen += 1
    assert seen > 0
