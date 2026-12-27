# Copyright 2023--present rgpot developers

"""The LJ7 tutorial states the energies a current ASE and scipy run gives.

``docs/orgmode/tutorials/molecular-global-optimization.org`` shows an
RgpotRpcCalculator on a 7-atom Lennard-Jones cluster. That calculator
passes the rank-3 cell through even when ``pbc`` is left false, which is
the periodic box ``RgpotCalculator("lj")`` uses when ``pbc`` is true.

The tests compare the energies, the force limit and the shape of the
cluster. The number of steps depends on the kernel OpenBLAS picks for the
processor, so no test compares it.

The numbers come from the tutorial in the checkout, so the tests skip where
no checkout is present.

The free-threading job repeats each test across parallel threads. Nothing
here tests thread safety and dual annealing takes seconds, so
``thread_unsafe`` and ``iterations(1)`` run each test once.
"""

from __future__ import annotations

import os
import re

import numpy as np
import pytest
from ase import Atoms
from ase.optimize import LBFGSLineSearch
from repo_data import source_file, source_root
from rgpot.ase import RgpotCalculator
from scipy.optimize import dual_annealing

_ROOT = source_root()
_TUTORIAL = source_file(
    _ROOT, "docs/orgmode/tutorials/molecular-global-optimization.org"
)

pytestmark = [
    pytest.mark.thread_unsafe,
    pytest.mark.iterations(1),
    pytest.mark.skipif(_ROOT is None, reason="no rgpot checkout with the tutorial"),
]

_N = 7
_BOX = [40.0, 40.0, 40.0]
_FMAX = 1e-3
# A minimizer stops at the force limit, about 1e-7 above the minimum.
_ENERGY_TOLERANCE = 1e-5


def _start() -> np.ndarray:
    return np.random.RandomState(1).uniform(-2.3, 2.3, size=(_N, 3))


def _atoms(positions: np.ndarray) -> Atoms:
    atoms = Atoms(numbers=[0] * _N, positions=positions, cell=_BOX, pbc=True)
    atoms.calc = RgpotCalculator("lj")
    return atoms


def _stated(pattern: str) -> float:
    found = re.findall(pattern, _TUTORIAL.read_text(encoding="utf-8"))
    assert len(found) == 1, pattern
    return float(found[0])


def _global_minimum() -> float:
    return _stated(r"global minimum =(-\d+\.\d+)=\)")


def _largest_force(atoms: Atoms) -> float:
    return float(np.linalg.norm(atoms.get_forces(), axis=1).max())


def _widest_gap(atoms: Atoms) -> float:
    """Largest distance from an atom to its nearest neighbour."""
    distances = atoms.get_all_distances(mic=True)
    np.fill_diagonal(distances, np.inf)
    return float(distances.min(axis=1).max())


def test_local_search_ends_in_the_minimum_of_the_tutorial() -> None:
    atoms = _atoms(_start())
    assert LBFGSLineSearch(atoms, logfile=None).run(fmax=_FMAX, steps=500)
    energy = atoms.get_potential_energy()

    assert _largest_force(atoms) < _FMAX
    assert _widest_gap(atoms) < 1.5
    table = _stated(r"ASE ~LBFGSLineSearch~ \(local\)\s+\|\s+(-?\d+\.\d+)")
    assert energy == pytest.approx(table, abs=_ENERGY_TOLERANCE)
    text = _stated(r"converges to a minimum at (-?\d+\.\d+)")
    assert f"{energy:.4f}" == f"{text:.4f}"
    assert energy > _global_minimum() + 0.5


@pytest.mark.skipif(
    "TSAN_OPTIONS" in os.environ,
    reason="ThreadSanitizer needs about the whole pytest timeout for dual annealing",
)
def test_dual_annealing_reaches_the_global_minimum() -> None:
    start = _start()
    scratch = _atoms(start)
    dim = _N * 3

    def energy(x: np.ndarray) -> float:
        scratch.set_positions(np.asarray(x).reshape(_N, 3))
        return float(scratch.get_potential_energy())

    def jac(x: np.ndarray) -> np.ndarray:
        scratch.set_positions(np.asarray(x).reshape(_N, 3))
        return (-scratch.get_forces()).ravel()

    result = dual_annealing(
        energy,
        list(zip([-3.0] * dim, [3.0] * dim)),
        x0=np.asarray(start).ravel(),
        maxiter=400,
        seed=11,
        minimizer_kwargs={"method": "L-BFGS-B", "jac": jac},
    )
    table = _stated(r"scipy ~dual_annealing~ \(global\)\s+\|\s+(-?\d+\.\d+)")
    assert result.fun == pytest.approx(table, abs=_ENERGY_TOLERANCE)
    assert result.fun == pytest.approx(_global_minimum(), abs=1e-4)
