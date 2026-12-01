# Copyright 2023--present rgpot developers
"""The default per-atom call does not invent a virial."""

from __future__ import annotations

import numpy as np

import rgpot

POSITIONS = np.array([[0.0, 0.0, 0.0], [1.5, 0.0, 0.0]])
BOX = np.eye(3) * 20.0


def test_default_evaluate_per_atom_returns_no_virial() -> None:
    pot = rgpot.LJPot(u0=1.0, cutoff=8.0, psi=1.0)
    default = pot.evaluate_per_atom(POSITIONS, [1, 1], BOX)
    assert default["stress"] is None
    assert default["virials"] is None
    assert default["energies"].shape == (2,)

    asked = pot.evaluate_per_atom(POSITIONS, [1, 1], BOX, compute_stress=True)
    assert asked["stress"] is not None
    virials = np.asarray(asked["virials"])
    assert virials.shape == (2, 6)
    assert not np.all(virials == 0.0)
    stress = np.asarray(asked["stress"])
    voigt = np.array(
        [
            stress[0, 0],
            stress[1, 1],
            stress[2, 2],
            stress[1, 2],
            stress[0, 2],
            stress[0, 1],
        ]
    )
    np.testing.assert_allclose(virials.sum(axis=0), -float(np.linalg.det(BOX)) * voigt)
