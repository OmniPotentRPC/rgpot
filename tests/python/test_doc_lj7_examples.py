# Copyright 2023--present rgpot developers

"""The LJ7 tutorial states the numbers a current ASE run prints.

``docs/orgmode/tutorials/molecular-global-optimization.org`` shows an
RgpotRpcCalculator on a 7-atom Lennard-Jones cluster. That calculator
passes the rank-3 cell through even when ``pbc`` is left false, which is
the periodic box ``RgpotCalculator("lj")`` uses when ``pbc`` is true.

ASE 3.30 scales an L-BFGS step by the reciprocal of a curvature product.
NumPy evaluates the product with OpenBLAS, so the tutorial records the
selected-kernel walk and the Haswell walk. A live run has to match one
of those two. The 500-step energy and the dual-annealing count are the
pair recorded for that walk.

The unlimited walk takes tens of seconds on the selected kernel.
``_measure_unlimited`` runs it once per process, and all three tests
reuse that result. The free-threading job repeats each test across
parallel threads. ``thread_unsafe`` keeps these tests on one worker,
and ``iterations(1)`` stops that job from running each test again.
A ThreadSanitizer run takes neither recorded walk, so the checks
skip when the interpreter is instrumented.
"""

from __future__ import annotations

import os
import re
from pathlib import Path

import numpy as np
import pytest
from ase import Atoms
from ase.optimize import LBFGS
from rgpot.ase import RgpotCalculator
from scipy.optimize import dual_annealing


def _under_thread_sanitizer() -> bool:
    if os.environ.get("TSAN_OPTIONS"):
        return True
    try:
        maps = Path("/proc/self/maps").read_text(errors="replace")
    except OSError:
        return False
    return "libtsan" in maps


pytestmark = [
    pytest.mark.thread_unsafe,
    pytest.mark.iterations(1),
    pytest.mark.skipif(
        _under_thread_sanitizer(),
        reason="The tutorial step counts are recorded for unsanitized BLAS kernels.",
    ),
]

_TUTORIAL = (
    Path(__file__).resolve().parents[2]
    / "docs"
    / "orgmode"
    / "tutorials"
    / "molecular-global-optimization.org"
)
_N = 7
_BOX = [40.0, 40.0, 40.0]


def _start() -> np.ndarray:
    return np.random.RandomState(1).uniform(-2.3, 2.3, size=(_N, 3))


def _atoms(positions: np.ndarray) -> Atoms:
    atoms = Atoms(numbers=[0] * _N, positions=positions, cell=_BOX, pbc=True)
    atoms.calc = RgpotCalculator("lj")
    return atoms


def _tutorial() -> str:
    return _TUTORIAL.read_text(encoding="utf-8")


def _unlimited_pairs(text: str) -> dict[int, str]:
    found = re.findall(
        r"converges in (\d+) steps to a minimum at (-?\d+\.\d+)",
        text,
    )
    pairs = {int(steps): energy for steps, energy in found}
    assert len(found) == 2 and len(pairs) == 2
    return pairs


def _capped_by_walk(text: str) -> dict[str, str]:
    found = re.findall(
        r"ASE L-BFGS, 500 steps, (selected|Haswell)\s+\|\s+(-?\d+\.\d+)",
        text,
    )
    pairs = {walk: energy for walk, energy in found}
    assert len(found) == 2 and len(pairs) == 2
    assert len(set(pairs.values())) == 2
    assert set(pairs) == {"selected", "Haswell"}
    return pairs


def _dual_annealing_by_walk(text: str) -> tuple[str, dict[str, int]]:
    match = re.search(
        r"scipy ~dual_annealing~ \(global\)\s+\|\s+"
        r"(-?\d+\.\d+)\s+\|\s+(\d+) selected, (\d+) Haswell",
        text,
    )
    assert match is not None
    counts = {
        "selected": int(match.group(2)),
        "Haswell": int(match.group(3)),
    }
    assert len(counts) == 2 and len(set(counts.values())) == 2
    return match.group(1), counts


def _walk_pairs(text: str) -> dict[str, tuple[str, int]]:
    """Capped energy and dual-annealing nfev for each recorded walk."""
    energies = _capped_by_walk(text)
    _energy, counts = _dual_annealing_by_walk(text)
    assert set(energies) == set(counts)
    return {walk: (energies[walk], counts[walk]) for walk in sorted(energies)}


def _walk_by_steps(text: str) -> dict[int, str]:
    found = re.findall(
        r"converges in (\d+) steps to a minimum at -?\d+\.\d+\s+"
        r"on the (long walk|Haswell\s+kernel)",
        text,
    )
    phrase = {"long walk": "selected", "Haswell kernel": "Haswell"}
    walks = {
        int(steps): phrase[" ".join(name.split())] for steps, name in found
    }
    assert len(found) == 2 and len(walks) == 2
    assert set(walks.values()) == {"selected", "Haswell"}
    return walks


_measured: tuple[int, str] | None = None


def _measure_unlimited() -> tuple[int, str]:
    global _measured
    if _measured is None:
        atoms = _atoms(_start())
        opt = LBFGS(atoms, logfile=None)
        assert opt.run(fmax=1e-3)
        _measured = (
            opt.get_number_of_steps(),
            f"{atoms.get_potential_energy():.4f}",
        )
    return _measured


def _live_walk(text: str) -> str:
    """Name the walk from its unlimited step count, then use that key."""
    steps, energy = _measure_unlimited()
    unlimited = _unlimited_pairs(text)
    assert steps in unlimited
    assert energy == unlimited[steps]
    named = _walk_by_steps(text)
    assert steps in named
    return named[steps]


def test_unlimited_lbfgs_matches_the_tutorial() -> None:
    pairs = _unlimited_pairs(_tutorial())
    steps, energy = _measure_unlimited()
    assert steps in pairs
    assert energy == pairs[steps]


def test_capped_lbfgs_matches_the_tutorial_table() -> None:
    text = _tutorial()
    pairs = _walk_pairs(text)
    walk = _live_walk(text)
    atoms = _atoms(_start())
    opt = LBFGS(atoms, logfile=None)
    opt.run(fmax=1e-3, steps=500)
    assert opt.get_number_of_steps() == 500
    assert f"{atoms.get_potential_energy():.6f}" == pairs[walk][0]


def test_dual_annealing_matches_the_tutorial_table() -> None:
    text = _tutorial()
    expected_energy, counts = _dual_annealing_by_walk(text)
    walk = _live_walk(text)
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
    assert f"{float(result.fun):.6f}" == expected_energy
    assert int(result.nfev) == counts[walk]
    assert int(result.nfev) == _walk_pairs(text)[walk][1]
