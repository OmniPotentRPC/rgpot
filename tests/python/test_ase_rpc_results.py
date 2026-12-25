# MIT License
# Copyright 2023--present rgpot developers
"""What one call of the Cap'n Proto calculator sends and leaves behind."""

from __future__ import annotations

import os
from collections.abc import Iterator
from pathlib import Path

import numpy as np
import pytest
from ase import Atoms

pytest.importorskip("capnp")

from rgpot.ase import RgpotCalculator, RgpotRpcCalculator  # noqa: E402
from rgpot.ase.rpc import _request_box  # noqa: E402
from support import lj_crystal  # noqa: E402

import rgpot  # noqa: E402


@pytest.fixture
def morse() -> Iterator[RgpotRpcCalculator]:
    binary = os.environ.get("RGPOT_POTSERV_BIN")
    if not binary or not Path(binary).is_file():
        pytest.skip("RGPOT_POTSERV_BIN is not set")
    with RgpotRpcCalculator.spawn(binary, potential="Morse") as calc:
        yield calc


def _chain(length: float) -> Atoms:
    positions = np.zeros((40, 3))
    positions[:, 0] = np.linspace(0.0, length, 40)
    return Atoms(numbers=np.full(40, 78), positions=positions)


@pytest.mark.parametrize("length", [40.0, 60.0, 99.0, 150.0])
def test_cluster_without_a_cell_does_not_see_its_images(
    morse: RgpotRpcCalculator, length: float
) -> None:
    atoms = _chain(length)
    morse.calculate(atoms, ["energy", "forces"])
    energy, forces, _ = rgpot.MorsePot()(
        atoms.positions, atoms.numbers.astype(np.int32), np.eye(3) * 2000.0
    )
    assert morse.results["energy"] == pytest.approx(energy, rel=1e-12)
    np.testing.assert_allclose(morse.results["forces"], forces, rtol=0, atol=1e-11)


def test_slab_without_a_third_vector_keeps_its_lattice(
    morse: RgpotRpcCalculator,
) -> None:
    grid = np.array([(i, j, 0) for i in range(8) for j in range(8)], dtype=float)
    atoms = Atoms(
        numbers=np.full(64, 78),
        positions=2.8 * grid,
        cell=[[22.4, 0.0, 0.0], [0.0, 22.4, 0.0], [0.0, 0.0, 0.0]],
        pbc=(True, True, False),
    )
    morse.calculate(atoms, ["energy", "forces"])
    local = RgpotCalculator(rgpot.MorsePot())
    local.calculate(atoms, ["energy", "forces"])
    assert morse.results["energy"] == pytest.approx(local.results["energy"], rel=1e-12)
    np.testing.assert_allclose(
        morse.results["forces"], local.results["forces"], rtol=0, atol=1e-11
    )


@pytest.mark.parametrize("pbc", [False, True])
def test_box_of_a_small_molecule_is_the_100_angstrom_cube(pbc: bool) -> None:
    atoms = _chain(49.0)
    atoms.pbc = pbc
    assert np.array_equal(_request_box(atoms), 100.0 * np.eye(3))


def test_full_cell_is_sent_as_it_is() -> None:
    atoms = _chain(10.0)
    atoms.set_cell([[12.0, 0.0, 0.0], [1.0, 13.0, 0.0], [0.0, 2.0, 14.0]])
    assert np.array_equal(_request_box(atoms), atoms.cell.array)


def test_calculate_drops_the_stress_of_the_previous_geometry(
    morse: RgpotRpcCalculator,
) -> None:
    atoms = lj_crystal()
    morse.calculate(atoms, ["energy", "forces", "stress"])
    assert "stress" in morse.results
    atoms.positions[0, 0] += 0.1
    morse.calculate(atoms, ["energy", "forces"])
    assert "stress" not in morse.results
