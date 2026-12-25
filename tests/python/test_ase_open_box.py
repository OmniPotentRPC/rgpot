# MIT License
# Copyright 2023--present rgpot developers
"""The box RgpotCalculator builds along a direction without periodicity."""

from __future__ import annotations

import numpy as np
import pytest
from ase import Atoms

import rgpot
from rgpot.ase import RgpotCalculator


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
