# Copyright 2023--present rgpot developers

"""Opt-in per-atom EMT energy and virial.

A call that does not ask for the split keeps the energy, forces and stress
of the build this was compared with.
"""

from __future__ import annotations

import numpy as np
import pytest
from ase import Atoms
from ase.calculators.emt import EMT

import rgpot
from rgpot.ase import RgpotCalculator

ATOL = 1e-9
CLUSTER = np.array(
    [
        [8.1925, 8.1925, 8.1925],
        [10.0, 10.0, 8.1925],
        [10.0, 8.1925, 10.0],
        [8.1925, 10.0, 10.0],
    ],
    dtype=np.float64,
)
COPPER = np.array([29, 29, 29, 29])
CUBE = np.eye(3) * 20.0
# evaluate() of EMTPot on this cluster, printed from the base build.
BASE_ENERGY = 5.12916734874268
BASE_FORCE = 1.1052004536303262
BASE_STRESS = 0.0004994124549842


def test_default_evaluate_matches_the_base_cluster() -> None:
    out = rgpot.EMTPot().evaluate(CLUSTER, COPPER, CUBE, compute_stress=True)
    assert out["energy"] == pytest.approx(BASE_ENERGY, abs=ATOL)
    assert out["forces"][0, 0] == pytest.approx(BASE_FORCE, abs=ATOL)
    assert out["stress"][0, 0] == pytest.approx(BASE_STRESS, abs=ATOL)
    assert out["energies"] is None


def test_per_atom_totals_match_the_default_call() -> None:
    pot = rgpot.EMTPot()
    plain = pot.evaluate(CLUSTER, COPPER, CUBE, compute_stress=True)
    split = pot.evaluate_per_atom(CLUSTER, COPPER, CUBE, compute_stress=True)
    assert split["energy"] == plain["energy"]
    np.testing.assert_array_equal(split["forces"], plain["forces"])
    np.testing.assert_array_equal(split["stress"], plain["stress"])
    assert split["energies"].shape == (4,)
    assert split["virials"].shape == (4, 6)
    assert split["energies"].sum() == pytest.approx(split["energy"], abs=ATOL)
    volume = abs(np.linalg.det(CUBE))
    stress = split["stress"]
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
    np.testing.assert_allclose(split["virials"].sum(axis=0), -volume * voigt, atol=ATOL, rtol=0.0)

    quiet = pot.evaluate_per_atom(CLUSTER, COPPER, CUBE, compute_stress=False)
    assert quiet["virials"] is None
    assert quiet["stress"] is None
    assert quiet["energies"].sum() == pytest.approx(quiet["energy"], abs=ATOL)


def test_ase_energies_follow_ase_emt_and_stresses_sum() -> None:
    atoms = Atoms("Cu4", positions=CLUSTER, cell=[20.0, 20.0, 20.0], pbc=True)
    atoms.calc = RgpotCalculator("emt")
    assert "energies" in atoms.calc.implemented_properties
    assert "stresses" in atoms.calc.implemented_properties
    reference = atoms.copy()
    reference.calc = EMT(asap_cutoff=True)
    np.testing.assert_allclose(
        atoms.get_potential_energies(),
        reference.get_potential_energies(),
        atol=1e-6,
        rtol=0.0,
    )
    assert atoms.get_potential_energies().sum() == pytest.approx(
        atoms.get_potential_energy(), abs=ATOL
    )
    np.testing.assert_allclose(
        atoms.get_stresses().sum(axis=0), atoms.get_stress(), atol=ATOL, rtol=0.0
    )
