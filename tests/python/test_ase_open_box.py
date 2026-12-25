# MIT License
# Copyright 2023--present rgpot developers
"""The box RgpotCalculator builds along a direction without periodicity.

The kernels keep a neighbour list only while the box is the same. The box must
therefore survive small moves of a large cluster, and it must grow before a
periodic image can come within the cutoff.
"""

from __future__ import annotations

from typing import Any

import numpy as np
import pytest
from ase import Atoms

import rgpot
from rgpot.ase import RgpotCalculator
from rgpot.ase.calculator import _open_side

# Platinum in the default Morse potential, a chain longer than the 50 Angstrom
# at which the box starts to follow the extent.
_SPACING = 2.8


def _chain(n: int = 24) -> Atoms:
    positions = np.zeros((2 * n, 3))
    positions[:, 0] = np.repeat(np.arange(n), 2) * _SPACING
    positions[1::2, 1] = _SPACING
    return Atoms(numbers=np.full(2 * n, 78), positions=positions, pbc=False)


def _box(calc: RgpotCalculator, atoms: Atoms) -> np.ndarray:
    return calc._geometry(
        atoms.positions, atoms.numbers, atoms.cell.array, atoms.pbc
    ).box


def _evaluated(calc: Any, atoms: Atoms) -> tuple[float, np.ndarray]:
    calc.calculate(atoms, ["energy", "forces"])
    return calc.results["energy"], calc.results["forces"]


@pytest.mark.parametrize("cutoff", [0.0, 3.0, 9.5, 15.0, 60.0])
@pytest.mark.parametrize(
    "extent", [0.0, 49.9, 50.0, 50.1, 75.0, 90.5, 100.0, 149.99, 1234.5]
)
def test_open_side_keeps_every_image_out_of_reach(extent: float, cutoff: float) -> None:
    side = _open_side(extent, cutoff)
    assert side >= 100.0
    assert side >= extent + 2.0 * cutoff
    assert side > 2.0 * extent
    assert side % 50.0 == 0.0


def test_small_moves_keep_the_box_of_a_large_cluster() -> None:
    calc = RgpotCalculator(rgpot.MorsePot())
    atoms = _chain()
    assert np.ptp(atoms.positions[:, 0]) > 50.0
    first = _box(calc, atoms)
    rng = np.random.default_rng(5)
    for _ in range(10):
        atoms.positions += 0.02 * rng.standard_normal(atoms.positions.shape)
        assert np.array_equal(_box(calc, atoms), first)


def test_small_moves_keep_the_open_edge_of_a_thick_slab() -> None:
    calc = RgpotCalculator(rgpot.MorsePot())
    atoms = _chain()
    atoms.set_cell([1.0, 25.0, 25.0])
    atoms.pbc = (False, True, True)
    first = _box(calc, atoms)
    atoms.positions[-1, 0] += 0.3
    assert np.array_equal(_box(calc, atoms), first)


def test_a_cluster_that_grows_out_of_its_box_gets_a_larger_one() -> None:
    calc = RgpotCalculator(rgpot.MorsePot())
    atoms = _chain()
    before = _box(calc, atoms)[0, 0]
    _evaluated(calc, atoms)
    atoms.positions[:, 0] *= 1.5
    after = _box(calc, atoms)[0, 0]
    extent = np.ptp(atoms.positions[:, 0])
    assert before < 2.0 * extent < after
    energy, forces = _evaluated(calc, atoms)
    fresh_energy, fresh_forces = _evaluated(RgpotCalculator(rgpot.MorsePot()), atoms)
    assert energy == fresh_energy
    assert np.array_equal(forces, fresh_forces)


def test_moving_cluster_matches_a_fresh_calculator_and_a_wider_box() -> None:
    calc = RgpotCalculator(rgpot.MorsePot())
    atoms = _chain()
    rng = np.random.default_rng(11)
    for _ in range(6):
        atoms.positions += 0.1 * rng.standard_normal(atoms.positions.shape)
        energy, forces = _evaluated(calc, atoms)
        fresh_energy, fresh_forces = _evaluated(
            RgpotCalculator(rgpot.MorsePot()), atoms
        )
        assert energy == pytest.approx(fresh_energy, rel=1e-12)
        np.testing.assert_allclose(forces, fresh_forces, rtol=0, atol=1e-11)
        wide_energy, wide_forces, _ = rgpot.MorsePot()(
            atoms.positions, atoms.numbers.astype(np.int32), np.eye(3) * 1000.0
        )
        assert energy == pytest.approx(wide_energy, rel=1e-12)
        np.testing.assert_allclose(forces, wide_forces, rtol=0, atol=1e-11)


@pytest.mark.parametrize("spacing", [2.0, 9.5])
def test_d2_cluster_does_not_see_its_own_images(spacing: float) -> None:
    grid = np.array(
        [(i, j, k) for i in range(4) for j in range(4) for k in range(4)], dtype=float
    )
    atoms = Atoms(numbers=np.full(64, 6), positions=spacing * grid, pbc=False)
    calc = RgpotCalculator(rgpot.D2Pot())
    calc.calculate(atoms, ["energy", "forces"])
    energy, forces, _ = rgpot.D2Pot()(
        atoms.positions, atoms.numbers.astype(np.int32), np.eye(3) * 2000.0
    )
    assert calc.results["energy"] == pytest.approx(energy, rel=1e-13)
    np.testing.assert_allclose(calc.results["forces"], forces, rtol=0, atol=1e-14)


@pytest.mark.parametrize("terms", [["d2"], ["morse", "d2"]])
def test_composite_with_a_d2_term_does_not_see_its_own_images(terms: list[str]) -> None:
    grid = np.array(
        [(i, j, k) for i in range(4) for j in range(4) for k in range(4)], dtype=float
    )
    atoms = Atoms(numbers=np.full(64, 6), positions=9.5 * grid, pbc=False)
    potential = rgpot.SumPot(terms)
    assert potential.image_cutoff == 150.0
    calc = RgpotCalculator(potential)
    calc.calculate(atoms, ["energy", "forces"])
    energy, forces, _ = rgpot.SumPot(terms)(
        atoms.positions, atoms.numbers.astype(np.int32), np.eye(3) * 2000.0
    )
    assert calc.results["energy"] == pytest.approx(energy, rel=1e-13)
    np.testing.assert_allclose(calc.results["forces"], forces, rtol=0, atol=1e-14)


def test_image_cutoff_counts_enabled_terms_and_their_own_cutoff() -> None:
    off = rgpot.SumPot([{"kind": "d2", "enabled": False}, {"kind": "lj", "cutoff": 9.0}])
    assert (off.cutoff, off.image_cutoff) == (9.0, 9.0)
    near = rgpot.SumPot([{"kind": "d2", "cutoff": 40.0}])
    assert (near.cutoff, near.image_cutoff) == (0.0, 40.0)
    if rgpot.ExprPot is not None:
        expr = rgpot.ExprPot("a + b", {"a": "lj", "b": "d2"})
        assert expr.cutoff < expr.image_cutoff == 150.0
