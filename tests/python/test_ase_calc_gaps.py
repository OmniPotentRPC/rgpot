# Copyright 2023--present rgpot developers

"""ASE 3.29 calculator contract points that one frame of stress did not cover."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest
from ase import Atoms
from ase.build import bulk
from ase.calculators.calculator import PropertyNotImplementedError
from ase.calculators.lj import LennardJones
from ase.db import connect

import rgpot
from rgpot.ase import RgpotCalculator

ATOL = 1e-9
LJ = {"u0": 0.0104, "psi": 3.40, "cutoff": 8.5}


class _CallCount:
    """Counts kernel calls without changing the cutoff or the capabilities."""

    def __init__(self, inner) -> None:
        self._inner = inner
        self.evaluate_calls = 0
        self.per_atom_calls = 0
        # The calculator looks up a cutoff by class name for kernels such as
        # EMT. A wrapper has to publish the same number itself.
        from rgpot.ase.calculator import _KERNEL_CUTOFF_ANGSTROM

        cfg = inner.config() if callable(getattr(inner, "config", None)) else {}
        if isinstance(cfg, dict) and cfg.get("cutoff") is not None:
            self.cutoff = float(cfg["cutoff"])
        else:
            self.cutoff = float(_KERNEL_CUTOFF_ANGSTROM[type(inner).__name__])
        if not hasattr(inner, "evaluate_per_atom"):
            self.evaluate_per_atom = None

    def caps(self):
        return self._inner.caps()

    def config(self):
        return self._inner.config()

    def evaluate(self, positions, numbers, box):
        self.evaluate_calls += 1
        return self._inner.evaluate(positions, numbers, box)

    def evaluate_per_atom(self, positions, numbers, box):
        self.per_atom_calls += 1
        return self._inner.evaluate_per_atom(positions, numbers, box)


def _argon():
    atoms = bulk("Ar", "fcc", a=5.26, cubic=True)
    atoms.rattle(0.04, seed=3)
    return atoms


def test_numerical_stress_parameters_round_trip_through_set_and_todict() -> None:
    """stress_step and numerical_stress belong to the calculator, not the kernel."""
    calc = RgpotCalculator("emt", numerical_stress=True, stress_step=2.5e-6)
    assert calc.parameters.numerical_stress is True
    assert calc.parameters.stress_step == pytest.approx(2.5e-6)
    data = calc.todict()
    assert data["numerical_stress"] is True
    assert data["stress_step"] == pytest.approx(2.5e-6)
    rebuilt = RgpotCalculator(**data)
    assert rebuilt.parameters.numerical_stress is True
    assert rebuilt.parameters.stress_step == pytest.approx(2.5e-6)
    assert "stress" in rebuilt.implemented_properties
    assert rebuilt.todict()["numerical_stress"] is True

    plain = RgpotCalculator("emt")
    assert plain.parameters.numerical_stress is False
    assert plain.parameters.stress_step == pytest.approx(1e-6)
    assert "numerical_stress" not in plain.todict()
    assert "stress_step" not in plain.todict()
    again = RgpotCalculator(**plain.todict())
    assert again.parameters.numerical_stress is False
    assert again.parameters.stress_step == pytest.approx(1e-6)

    # set must not forward these names into the EMT constructor.
    plain.set(numerical_stress=True, stress_step=3e-6)
    assert plain.parameters.numerical_stress is True
    assert plain.parameters.stress_step == pytest.approx(3e-6)
    assert "stress" in plain.implemented_properties
    plain.set(numerical_stress=False)
    # EMT advertises analytic stress, so the property stays without the
    # numerical flag.
    assert "stress" in plain.implemented_properties


def test_omitted_properties_match_ase_lj_and_energy_stays_cheap() -> None:
    """A bare calculate fills every implemented property. get_energy does not."""
    counter = _CallCount(rgpot.LJPot(**LJ))
    watched = _argon()
    watched.calc = RgpotCalculator(counter)
    watched.get_potential_energy()
    assert counter.evaluate_calls == 1
    assert counter.per_atom_calls == 0

    ours = _argon()
    ref = ours.copy()
    ours.calc = RgpotCalculator("lj", **LJ)
    ref.calc = LennardJones(
        epsilon=LJ["u0"], sigma=LJ["psi"], rc=LJ["cutoff"], smooth=False
    )
    ours.calc.calculate(ours)
    ref.calc.calculate(ref)
    for key in ("energy", "free_energy", "forces", "energies", "stress", "stresses"):
        assert key in ref.calc.results
        assert key in ours.calc.results
        np.testing.assert_allclose(
            ours.calc.results[key], ref.calc.results[key], atol=ATOL, rtol=0.0
        )

    # The list get_property passes is one name, so numerical stress stays idle.
    emt_count = _CallCount(rgpot.EMTPot())
    copper = bulk("Cu", "fcc", a=3.61, cubic=True)
    copper.calc = RgpotCalculator(emt_count, numerical_stress=True)
    copper.get_potential_energy()
    assert emt_count.evaluate_calls == 1
    assert emt_count.per_atom_calls == 0


def test_ase_db_stores_the_registry_name(tmp_path: Path) -> None:
    atoms = _argon()
    atoms.calc = RgpotCalculator("lj", **LJ)
    atoms.get_potential_energy()
    database = connect(tmp_path / "argon.db")
    database.write(atoms)
    assert database.get(1).calculator == "rgpot"


def test_empty_system_changes_replaces_results() -> None:
    """A lying empty change list must not keep a per-atom key."""
    atoms = _argon()
    calc = RgpotCalculator("lj", **LJ)
    calc.calculate(
        atoms,
        properties=["energy", "forces", "energies", "stress", "stresses"],
        system_changes=["positions"],
    )
    assert "stresses" in calc.results
    atoms.positions[0, 0] += 0.15
    calc.calculate(atoms, properties=["energy"], system_changes=[])
    assert "energy" in calc.results
    assert "energies" not in calc.results
    assert "stresses" not in calc.results
    fresh = atoms.copy()
    fresh.calc = RgpotCalculator("lj", **LJ)
    assert calc.results["energy"] == pytest.approx(
        fresh.get_potential_energy(), abs=ATOL
    )


def _rank0_cluster() -> Atoms:
    """Two atoms and no lattice vectors. The cell rank is 0."""
    return Atoms("Ar2", positions=[[0.0, 0.0, 0.0], [0.0, 0.0, 3.8]])


def test_default_calculate_on_a_cluster_omits_stress() -> None:
    """calculate(atoms) with no properties succeeds and leaves stress out."""
    atoms = _rank0_cluster()
    assert int(atoms.cell.rank) < 3
    calc = RgpotCalculator("lj", **LJ)
    calc.calculate(atoms)
    assert "energy" in calc.results
    assert "stress" not in calc.results


def test_explicit_stress_on_a_cluster_raises() -> None:
    """An explicit stress request on rank below 3 still raises."""
    atoms = _rank0_cluster()
    calc = RgpotCalculator("lj", **LJ)
    with pytest.raises(PropertyNotImplementedError):
        calc.calculate(atoms, properties=["stress"])


def test_default_calculate_on_a_periodic_cell_includes_stress() -> None:
    """The periodic default still asks for stress and stores it."""
    atoms = _argon()
    assert int(atoms.cell.rank) == 3
    calc = RgpotCalculator("lj", **LJ)
    calc.calculate(atoms)
    assert "stress" in calc.results


def test_energies_then_stresses_is_not_a_cached_zero() -> None:
    """An energies-only per-atom call must not cache a zero virial."""
    atoms = _argon()
    atoms.calc = RgpotCalculator("lj", **LJ)
    energies = atoms.get_potential_energies()
    assert energies.shape == (len(atoms),)
    assert "stresses" not in atoms.calc.results
    stresses = atoms.get_stresses()
    assert stresses.shape == (len(atoms), 6)
    assert not np.all(stresses == 0.0)
    fresh = atoms.copy()
    fresh.calc = RgpotCalculator("lj", **LJ)
    np.testing.assert_array_equal(stresses, fresh.get_stresses())
