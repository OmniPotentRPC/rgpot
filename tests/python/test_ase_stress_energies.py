# Copyright 2023--present rgpot developers

"""ASE stress, per-atom energies and result caching for every bound potential."""

from __future__ import annotations

import gc
import os
import threading
from pathlib import Path

import numpy as np
import pytest
from ase import Atoms
from ase.build import bulk
from ase.calculators.calculator import PropertyNotImplementedError
from ase.calculators.emt import EMT
from ase.calculators.lj import LennardJones
from ase.calculators.socketio import SocketClient
from ase.filters import FrechetCellFilter
from ase.optimize import BFGS

import rgpot
from rgpot.ase import RgpotCalculator

CU_FUNCFL = (
    Path(__file__).resolve().parents[2]
    / "CppCore"
    / "tests"
    / "data"
    / "eam_table"
    / "Cu_u3.eam"
)

H = 1e-6
STRESS_RTOL = 1e-6
STRESS_ATOL = 1e-9
ENERGY_SUM_ATOL = 1e-9


def _case_id(case: object) -> str:
    values = getattr(case, "values", case)
    return str(values[0])

needs_fortran = pytest.mark.skipif(
    not rgpot.has_fortran_pots, reason="this build has no Fortran potentials"
)
needs_eam_table = pytest.mark.skipif(
    not rgpot.has_eam_table, reason="this build has no EAM tables"
)
needs_ipi = pytest.mark.skipif(
    not rgpot.has_ipi, reason="this build has no IPIPot"
)
needs_dftd3 = pytest.mark.skipif(
    not rgpot.has_dftd3, reason="this build has no D3Pot"
)
needs_dftd4 = pytest.mark.skipif(
    not rgpot.has_dftd4, reason="this build has no D4Pot"
)
needs_expr = pytest.mark.skipif(
    not rgpot.has_expr, reason="this build has no ExprPot"
)


def _shear(atoms: Atoms, amount: float) -> None:
    cell = np.array(atoms.cell.array, dtype=np.float64)
    strain = np.array(
        [[0.0, amount, 0.015], [amount, 0.0, -0.02], [0.015, -0.02, 0.0]],
        dtype=np.float64,
    )
    atoms.set_cell(cell @ (np.eye(3) + strain), scale_atoms=True)


def argon() -> Atoms:
    atoms = bulk("Ar", "fcc", a=5.26, cubic=True).repeat(2)
    atoms.rattle(0.02, seed=11)
    _shear(atoms, 0.03)
    return atoms


def argon_crystal() -> Atoms:
    atoms = bulk("Ar", "fcc", a=5.26, cubic=True).repeat(2)
    _shear(atoms, 0.03)
    return atoms


def silicon() -> Atoms:
    atoms = bulk("Si", "diamond", a=5.431, cubic=True).repeat(2)
    atoms.rattle(0.012, seed=4)
    _shear(atoms, 0.025)
    return atoms


def copper() -> Atoms:
    atoms = bulk("Cu", "fcc", a=3.615, cubic=True).repeat(2)
    atoms.rattle(0.015, seed=9)
    _shear(atoms, 0.02)
    return atoms


def aluminium() -> Atoms:
    atoms = bulk("Al", "fcc", a=4.05, cubic=True).repeat(2)
    atoms.rattle(0.015, seed=6)
    return atoms


def iron() -> Atoms:
    return bulk("Fe", "bcc", a=2.87, cubic=True).repeat(3)


def water() -> Atoms:
    """Two molecules in a cell wider than twice an 8 Angstrom cutoff."""
    return Atoms(
        numbers=[8, 1, 1, 8, 1, 1],
        positions=[
            [2.0, 2.0, 2.0],
            [2.96, 2.0, 2.0],
            [2.24, 2.93, 2.0],
            [8.5, 8.2, 7.8],
            [9.4, 8.2, 7.8],
            [8.74, 9.1, 7.9],
        ],
        cell=[20.0, 21.0, 22.0],
        pbc=True,
    )


def cuh2() -> Atoms:
    return Atoms(
        numbers=[29, 29, 1, 1],
        positions=[
            [0.6394, 0.9048, 6.9752],
            [3.1965, 0.9042, 6.9755],
            [8.9836, 9.9470, 7.8356],
            [7.6408, 9.9470, 7.8356],
        ],
        cell=[15.3456, 21.702, 20.0],
        pbc=True,
    )


def cluster(symbol: str = "Ar3") -> Atoms:
    return Atoms(
        symbol,
        positions=[[5.0, 5.0, 5.0], [8.7, 5.1, 5.0], [6.8, 8.4, 5.2]],
        cell=[18.0, 19.0, 20.0],
        pbc=False,
    )


def symmetric_fd_stress(atoms: Atoms, h: float = H) -> np.ndarray:
    """Central difference of the energy under a symmetric cell strain.

    Voigt order is xx, yy, zz, yz, xz, xy. Off-diagonal strains put h in
    both triangles, so the denominator is 4 h V.
    """
    cell = np.array(atoms.cell.array, dtype=np.float64)
    positions = np.array(atoms.positions, dtype=np.float64)
    volume = abs(float(np.linalg.det(cell)))
    saved_cell = atoms.cell.copy()
    saved_positions = atoms.positions.copy()

    def energy(strain: np.ndarray) -> float:
        deform = np.eye(3) + strain
        atoms.set_cell(cell @ deform, scale_atoms=False)
        atoms.set_positions(positions @ deform)
        return float(atoms.get_potential_energy())

    try:
        stress = np.zeros(6)
        for index, slot in enumerate((0, 1, 2)):
            strain = np.zeros((3, 3))
            strain[index, index] = h
            plus = energy(strain)
            strain[index, index] = -h
            minus = energy(strain)
            stress[slot] = (plus - minus) / (2.0 * h * volume)
        for (row, col), slot in (((1, 2), 3), ((0, 2), 4), ((0, 1), 5)):
            strain = np.zeros((3, 3))
            strain[row, col] = strain[col, row] = h
            plus = energy(strain)
            strain[row, col] = strain[col, row] = -h
            minus = energy(strain)
            stress[slot] = (plus - minus) / (4.0 * h * volume)
        return stress
    finally:
        atoms.set_cell(saved_cell, scale_atoms=False)
        atoms.set_positions(saved_positions)


def _assert_stress_matches_fd(atoms: Atoms) -> None:
    calc = atoms.calc
    assert isinstance(calc, RgpotCalculator)
    assert "stress" in calc.implemented_properties
    voigt = calc.get_stress(atoms)
    assert voigt.shape == (6,)
    assert voigt.dtype == np.float64
    full = atoms.get_stress(voigt=False)
    assert full.shape == (3, 3)
    np.testing.assert_allclose(full, full.T, atol=STRESS_ATOL)
    np.testing.assert_allclose(
        voigt,
        [full[0, 0], full[1, 1], full[2, 2], full[1, 2], full[0, 2], full[0, 1]],
        rtol=0.0,
        atol=STRESS_ATOL,
    )
    reference = symmetric_fd_stress(atoms)
    np.testing.assert_allclose(voigt, reference, rtol=STRESS_RTOL, atol=STRESS_ATOL)


def _assert_energies(atoms: Atoms, present: bool) -> None:
    calc = atoms.calc
    assert isinstance(calc, RgpotCalculator)
    if present:
        assert "energies" in calc.implemented_properties
        total = atoms.get_potential_energy()
        parts = atoms.get_potential_energies()
        assert parts.shape == (len(atoms),)
        assert abs(float(parts.sum()) - float(total)) <= ENERGY_SUM_ATOL
    else:
        assert "energies" not in calc.implemented_properties
        with pytest.raises(PropertyNotImplementedError):
            atoms.get_potential_energies()


class _CallCounter:
    """Count evaluate() calls without hiding the kernel cutoff."""

    def __init__(self, inner) -> None:
        self._inner = inner
        self.calls = 0
        if callable(getattr(inner, "evaluate_per_atom", None)):
            self.evaluate_per_atom = self._per_atom

    def caps(self):
        return self._inner.caps()

    def config(self):
        return self._inner.config()

    def evaluate(self, positions, numbers, box, compute_stress=False):
        self.calls += 1
        if compute_stress:
            return self._inner.evaluate(
                positions, numbers, box, compute_stress=True
            )
        return self._inner.evaluate(positions, numbers, box)

    def _per_atom(self, positions, numbers, box, compute_stress=False):
        if compute_stress:
            return self._inner.evaluate_per_atom(
                positions, numbers, box, compute_stress=True
            )
        return self._inner.evaluate_per_atom(positions, numbers, box)


# kind, geometry, kwargs, periodic stress, per-atom energies
STRESS_CASES = [
    ("lj", argon, {"u0": 0.0104, "psi": 3.40, "cutoff": 8.5}, True, True),
    ("morse", argon, {"cutoff": 9.0}, True, True),
    ("d2", water, {"cutoff": 8.0}, True, False),
    ("d2cpmd", water, {}, True, False),
    ("stillingerwebersi", silicon, {}, True, False),
    ("tersoffsic", silicon, {}, True, False),
    (
        "sum",
        argon,
        {
            "terms": [
                {"kind": "lj", "cutoff": 8.0, "u0": 0.0104, "psi": 3.4},
                {"kind": "morse", "weight": 0.25, "cutoff": 8.0},
            ]
        },
        True,
        False,
    ),
    ("gromacs", argon, {"u0": 0.0104, "psi": 3.40, "cutoff": 8.5}, True, False),
    ("openmm", argon, {"u0": 0.0104, "psi": 3.40, "cutoff": 8.5}, True, False),
    pytest.param(
        "d4",
        argon_crystal,
        {"periodic": True},
        True,
        False,
        marks=needs_dftd4,
        id="d4",
    ),
    ("ljcluster", cluster, {"u0": 0.0104, "psi": 3.40, "cutoff": 8.5}, True, True),
    ("emt", copper, {}, True, True),
    pytest.param(
        "d3",
        cluster,
        {},
        True,
        False,
        marks=needs_dftd3,
        id="d3",
    ),
]

FORTRAN_STRESS = [
    ("sw", silicon, {}, True, False),
    ("tersoff", silicon, {}, True, False),
    ("lenosky", silicon, {}, True, False),
    ("edip", silicon, {}, True, False),
    ("cuh2", cuh2, {}, True, False),
    ("eam_al", aluminium, {}, True, False),
    ("fehe", iron, {}, True, False),
]

NO_STRESS = [
    (
        "mullerbrown",
        lambda: Atoms(
            "H2",
            positions=[[-0.558, 1.442, 0.0], [0.6, 0.2, 0.0]],
            cell=[8.0, 8.0, 8.0],
            pbc=False,
        ),
        {},
        False,
    ),
    pytest.param(
        "expr",
        argon,
        {
            "expression": "a",
            "terms": {
                "a": {"kind": "lj", "u0": 0.0104, "psi": 3.40, "cutoff": 8.5}
            },
        },
        False,
        marks=needs_expr,
        id="expr",
    ),
]

FORTRAN_NO_STRESS = [
    (
        "waterh",
        lambda: Atoms(
            "OH2H",
            positions=[[0.0, 0.0, 0.0], [0.96, 0.0, 0.0], [0.24, 0.93, 0.0], [4.0, 4.0, 4.0]],
            cell=[12.0, 12.0, 12.0],
            pbc=False,
        ),
        {},
        False,
    ),
]


@pytest.mark.parametrize(
    ("kind", "geometry", "kwargs", "has_stress", "has_energies"),
    STRESS_CASES,
    ids=[_case_id(case) for case in STRESS_CASES],
)
def test_stress_capable_potential_matches_symmetric_strain(
    kind, geometry, kwargs, has_stress, has_energies
) -> None:
    atoms = geometry()
    atoms.calc = RgpotCalculator(kind, **kwargs)
    assert has_stress
    _assert_stress_matches_fd(atoms)
    _assert_energies(atoms, has_energies)
    if "stresses" in atoms.calc.implemented_properties:
        stresses = atoms.get_stresses()
        np.testing.assert_allclose(
            stresses.sum(axis=0), atoms.get_stress(), rtol=0.0, atol=ENERGY_SUM_ATOL
        )


@needs_fortran
@pytest.mark.parametrize(
    ("kind", "geometry", "kwargs", "has_stress", "has_energies"),
    FORTRAN_STRESS,
    ids=[case[0] for case in FORTRAN_STRESS],
)
def test_fortran_stress_matches_symmetric_strain(
    kind, geometry, kwargs, has_stress, has_energies
) -> None:
    atoms = geometry()
    atoms.calc = RgpotCalculator(kind, **kwargs)
    _assert_stress_matches_fd(atoms)
    _assert_energies(atoms, has_energies)


@needs_eam_table
def test_eam_table_stress_flag_and_energies() -> None:
    plain = copper()
    plain.calc = RgpotCalculator("eam_table", file=str(CU_FUNCFL), format="funcfl")
    assert plain.calc._caps.get("stress") is True
    assert "stress" in plain.calc.implemented_properties
    assert "stresses" in plain.calc.implemented_properties
    _assert_stress_matches_fd(plain)
    _assert_energies(plain, True)
    np.testing.assert_allclose(
        plain.get_stresses().sum(axis=0),
        plain.get_stress(),
        rtol=0.0,
        atol=ENERGY_SUM_ATOL,
    )
    force_only = plain.calc.potential.evaluate(
        plain.positions, plain.numbers, plain.cell.array
    )
    assert force_only["stress"] is None

    stressed = copper()
    stressed.calc = RgpotCalculator(
        "eam_table", file=str(CU_FUNCFL), format="funcfl", stress=True
    )
    assert stressed.calc._caps.get("stress") is True
    _assert_stress_matches_fd(stressed)
    _assert_energies(stressed, True)
    np.testing.assert_allclose(
        stressed.get_stresses().sum(axis=0),
        stressed.get_stress(),
        rtol=0.0,
        atol=ENERGY_SUM_ATOL,
    )


@pytest.mark.parametrize(
    ("kind", "geometry", "kwargs", "has_energies"),
    NO_STRESS,
    ids=[_case_id(case) for case in NO_STRESS],
)
def test_potentials_without_stress_raise(kind, geometry, kwargs, has_energies) -> None:
    atoms = geometry()
    atoms.calc = RgpotCalculator(kind, **kwargs)
    assert atoms.calc._caps.get("stress") is False
    assert "stress" not in atoms.calc.implemented_properties
    assert "stresses" not in atoms.calc.implemented_properties
    with pytest.raises(PropertyNotImplementedError):
        atoms.calc.get_stress(atoms)
    _assert_energies(atoms, has_energies)


@needs_fortran
@pytest.mark.parametrize(
    ("kind", "geometry", "kwargs", "has_energies"),
    FORTRAN_NO_STRESS,
    ids=[case[0] for case in FORTRAN_NO_STRESS],
)
def test_fortran_potentials_without_stress_raise(
    kind, geometry, kwargs, has_energies
) -> None:
    atoms = geometry()
    atoms.calc = RgpotCalculator(kind, **kwargs)
    assert "stress" not in atoms.calc.implemented_properties
    with pytest.raises(PropertyNotImplementedError):
        atoms.get_stress()
    _assert_energies(atoms, has_energies)


def test_compressed_cell_relaxes_outward_like_ase_lj_and_emt() -> None:
    """Negative diagonal stress expands a compressed cell, as ASE LJ and EMT do.

    The argon cell is sheared, so a swap of the yz and xz Voigt slots
    disagrees with ASE Lennard-Jones.
    """
    compressed = bulk("Ar", "fcc", a=4.6, cubic=True)
    _shear(compressed, 0.03)
    ours = compressed.copy()
    ours.calc = RgpotCalculator("lj", u0=0.0104, psi=3.40, cutoff=8.5)
    reference = compressed.copy()
    reference.calc = LennardJones(epsilon=0.0104, sigma=3.40, rc=8.5)

    stress = ours.calc.get_stress(ours)
    assert stress.shape == (6,)
    assert np.all(stress[:3] < 0.0)
    assert abs(float(stress[3] - stress[4])) > 1e-8
    np.testing.assert_allclose(stress, reference.get_stress(), rtol=0.0, atol=1e-8)
    full = ours.get_stress(voigt=False)
    assert full.shape == (3, 3)
    assert np.all(np.diag(full) < 0.0)

    copper_cell = bulk("Cu", "fcc", a=3.2, cubic=True)
    copper_cell.calc = EMT()
    assert np.all(copper_cell.get_stress()[:3] < 0.0)

    volume = ours.get_volume()
    BFGS(FrechetCellFilter(ours), logfile=None).run(fmax=1e-3, steps=8)
    assert ours.get_volume() > volume


def test_unchanged_atoms_do_not_recompute_and_changes_do() -> None:
    """Repeated reads of a cached property do not call the kernel again.

    Energy and forces share the first call. Stress is a separate
    request, so the first get_stress evaluates once more. A second
    get_stress is cached.
    """
    counter = _CallCounter(rgpot.LJPot(u0=0.0104, psi=3.40, cutoff=8.5))
    calc = RgpotCalculator(counter)
    atoms = argon()
    atoms.calc = calc

    atoms.get_potential_energy()
    atoms.get_forces()
    assert counter.calls == 1
    atoms.get_potential_energy()
    atoms.get_stress()
    atoms.get_stress(voigt=False)
    assert counter.calls == 2
    assert calc.check_state(atoms) == []

    def _touches(name: str, mutate) -> None:
        before = counter.calls
        altered = atoms.copy()
        mutate(altered)
        assert name in calc.check_state(altered)
        altered.calc = calc
        altered.get_potential_energy()
        assert counter.calls == before + 1
        atoms.get_potential_energy()

    def move(frame: Atoms) -> None:
        frame.positions[0, 0] += 0.04

    _touches("positions", move)
    _touches(
        "cell",
        lambda frame: frame.set_cell(frame.cell.array * 1.02, scale_atoms=False),
    )
    _touches("pbc", lambda frame: frame.set_pbc(False))
    def relabel(frame: Atoms) -> None:
        frame.numbers[0] = 10

    _touches("numbers", relabel)


@needs_ipi
def test_ipi_stress_matches_symmetric_strain(tmp_path) -> None:
    socket_name = f"rgpot_ase_stress_{os.getpid()}_{tmp_path.name}"
    atoms = cluster()
    atoms.pbc = True
    driver_atoms = atoms.copy()
    driver_atoms.calc = LennardJones(epsilon=0.2, sigma=3.0, rc=7.0)
    calc = RgpotCalculator("ipi", address=f"unix:{socket_name}", timeout_s=5.0)
    errors: list[BaseException] = []

    def drive() -> None:
        try:
            SocketClient(unixsocket=socket_name, timeout=5.0).run(
                driver_atoms, use_stress=True
            )
        except BaseException as err:  # pragma: no cover - asserted below
            errors.append(err)

    driver = threading.Thread(target=drive)
    driver.start()
    atoms.calc = calc
    try:
        assert "stress" in calc.implemented_properties
        assert "energies" not in calc.implemented_properties
        _assert_stress_matches_fd(atoms)
        calls_mark = atoms.get_potential_energy()
        assert atoms.get_potential_energy() == calls_mark
        assert calc.check_state(atoms) == []
    finally:
        atoms.calc = None
        del calc
        gc.collect()
        driver.join(timeout=10.0)
    assert not driver.is_alive()
    assert errors == []


@needs_ipi
def test_ipi_use_stress_false_returns_zero_stress(tmp_path) -> None:
    """SocketClient.run with use_stress false sends a zero virial.

    The cell volume is positive, so get_stress returns zeros.
    """
    socket_name = f"rgpot_ase_stress0_{os.getpid()}_{tmp_path.name}"
    atoms = cluster()
    atoms.pbc = True
    assert abs(float(np.linalg.det(atoms.cell.array))) > 0.0
    driver_atoms = atoms.copy()
    driver_atoms.calc = LennardJones(epsilon=0.2, sigma=3.0, rc=7.0)
    calc = RgpotCalculator("ipi", address=f"unix:{socket_name}", timeout_s=5.0)
    errors: list[BaseException] = []

    def drive() -> None:
        try:
            SocketClient(unixsocket=socket_name, timeout=5.0).run(
                driver_atoms, use_stress=False
            )
        except BaseException as err:  # pragma: no cover - asserted below
            errors.append(err)

    driver = threading.Thread(target=drive)
    driver.start()
    atoms.calc = calc
    try:
        np.testing.assert_allclose(atoms.get_stress(), 0.0, rtol=0.0, atol=0.0)
        np.testing.assert_allclose(
            atoms.get_stress(voigt=False), 0.0, rtol=0.0, atol=0.0
        )
    finally:
        atoms.calc = None
        del calc
        gc.collect()
        driver.join(timeout=10.0)
    assert not driver.is_alive()
    assert errors == []


def _native_lj_engine() -> str:
    """The built native LJ engine beside the shifted engine, when that path is set."""
    named = os.environ.get("RGPOT_NATIVE_LJ_ENGINE", "")
    if named:
        return named
    shifted = os.environ.get("RGPOT_LJ_ENGINE", "")
    if not shifted:
        return ""
    candidate = Path(shifted).with_name("libnative_lj_engine.so")
    return str(candidate) if candidate.is_file() else ""


def _stored_determinant(cell: np.ndarray) -> float:
    """Cofactor expansion of a row-major cell, matching the kernel."""
    box = np.asarray(cell, dtype=np.float64).reshape(9)
    with np.errstate(over="ignore", invalid="ignore"):
        return float(
            box[0] * (box[4] * box[8] - box[5] * box[7])
            - box[1] * (box[3] * box[8] - box[5] * box[6])
            + box[2] * (box[3] * box[7] - box[4] * box[6])
        )


def _row_times_scalars(row: np.ndarray, scalars: np.ndarray) -> np.ndarray:
    base = np.asarray(row, dtype=np.float64)
    scale = np.asarray(scalars, dtype=np.float64)
    return np.ascontiguousarray(scale[:, None] * base)


def _scalar_rank1_cells() -> tuple[np.ndarray, np.ndarray]:
    """Rank-1 cells built from one row times scalars.

    The fixed row is multiplied by 1, 2 and 3. The other row and its
    scalars come from Generator(2). At least one stored determinant is
    not zero.
    """
    fixed = _row_times_scalars(
        np.array(
            [-0.818230227390307, 0.7316522837854408, -0.5014400184670523],
            dtype=np.float64,
        ),
        np.array([1.0, 2.0, 3.0], dtype=np.float64),
    )
    rng = np.random.default_rng(2)
    drawn = _row_times_scalars(rng.normal(size=3), rng.normal(size=3))
    return fixed, drawn


def _rank2_rounding_cell() -> np.ndarray:
    """A rank-2 cell whose third row is a rounded combination of the others."""
    row0 = np.array([1.0, -0.4, 0.2], dtype=np.float64)
    row1 = np.array([0.3, 1.1, -0.7], dtype=np.float64)
    row2 = 0.5 * row0 - 1.25 * row1
    return np.stack((row0, row1, row2))


def _seeded_rank1_cells(count: int = 30, seed: int = 1) -> list[np.ndarray]:
    """Thirty rank-1 cells from Generator(seed), rows 1, 2 and 3 times one vector."""
    rng = np.random.default_rng(seed)
    cells = []
    scales = np.array([1.0, 2.0, 3.0], dtype=np.float64)
    for _ in range(count):
        cells.append(_row_times_scalars(rng.normal(size=3), scales))
    return cells


def _overflow_equal_rows() -> np.ndarray:
    return np.full((3, 3), 1e200, dtype=np.float64)


def _non_finite_diagonals() -> list[np.ndarray]:
    """Diagonals that are not finite, including positive infinity.

    Positive infinity compares as orthorhombic when the off-diagonal
    entries are zero. The rejection has to run before that branch.
    """
    cells: list[np.ndarray] = []
    for value in (np.inf, -np.inf):
        for axis in range(3):
            cell = np.diag([5.0, 5.0, 5.0]).astype(np.float64)
            cell[axis, axis] = value
            cells.append(cell)
        cells.append(np.diag([value, value, value]).astype(np.float64))
    cells.append(np.diag([np.inf, 0.0, 0.0]).astype(np.float64))
    for axis in range(3):
        cell = np.diag([5.0, 5.0, 5.0]).astype(np.float64)
        cell[axis, axis] = np.nan
        cells.append(cell)
    return cells


def _zero_row_overflow_cells() -> tuple[np.ndarray, np.ndarray]:
    """Cells with a zero row whose other rows are too long to square.

    The roundoff limit is not finite, so comparing the stored
    determinant with it does not reject the cell.
    """
    mixed = np.array(
        [
            [1.0e200, 1.0e200, 1.0e200],
            [1.0e200, -1.0e200, 1.0e200],
            [0.0, 0.0, 0.0],
        ],
        dtype=np.float64,
    )
    scaled = np.array(
        [
            [1.0e200, 0.0, 0.0],
            [2.0e200, 0.0, 0.0],
            [0.0, 0.0, 0.0],
        ],
        dtype=np.float64,
    )
    return mixed, scaled


def _orthorhombic(cell: np.ndarray) -> bool:
    box = np.asarray(cell, dtype=np.float64).reshape(9)
    return bool(
        box[1] == 0.0
        and box[2] == 0.0
        and box[3] == 0.0
        and box[5] == 0.0
        and box[6] == 0.0
        and box[7] == 0.0
        and box[0] >= 0.0
        and box[4] >= 0.0
        and box[8] >= 0.0
    )


def _zero_row(cell: np.ndarray) -> bool:
    box = np.asarray(cell, dtype=np.float64)
    return any(
        float(np.hypot(np.hypot(row[0], row[1]), row[2])) == 0.0 for row in box
    )


def _roundoff_limit(cell: np.ndarray) -> float:
    box = np.asarray(cell, dtype=np.float64)
    norms = [
        float(np.hypot(np.hypot(row[0], row[1]), row[2])) for row in box
    ]
    with np.errstate(over="ignore", invalid="ignore"):
        return float(
            (32.0 * np.finfo(np.float64).eps)
            * ((norms[0] * norms[1]) * norms[2])
        )


def _assert_skew_singular(
    potential,
    cell: np.ndarray,
    message: str = "periodic cell must be nonsingular",
) -> None:
    """Two atoms raise. One atom returns energy 0.

    A finite positive volume records a zero stress when the call asks.
    A volume that is not positive records no stress.
    """
    positions = np.array([[0.0, 0.0, 0.0], [1.2, 0.4, 0.3]], dtype=np.float64)
    types = np.array([18, 18], dtype=np.int32)
    one = np.array([[0.0, 0.0, 0.0]], dtype=np.float64)
    one_type = np.array([18], dtype=np.int32)
    with pytest.raises(ValueError, match=message):
        potential.evaluate(positions, types, cell)
    with pytest.raises(ValueError, match=message):
        potential(positions, types, cell)
    alone = potential.evaluate(one, one_type, cell, compute_stress=True)
    assert alone["energy"] == 0.0
    volume = abs(_stored_determinant(cell))
    if not np.isfinite(volume) or volume == 0.0:
        assert alone["stress"] is None
    else:
        stress = np.asarray(alone["stress"])
        assert stress.shape == (3, 3)
        assert np.all(np.isfinite(stress))
        assert np.all(stress == 0.0)


def test_in_process_gromacs_and_openmm_singular_cells() -> None:
    """In-process GROMACS and OpenMM reject every singular skew cell.

    An all-zero box and a zero-volume orthorhombic edge return no stress
    when the atoms are distinct. Coincident atoms raise NumericalError
    first. Rank-1, equal rows, repeated rows and a zero column raise
    ValueError. One atom returns energy 0.
    A finite positive volume records a zero stress, and a volume that
    is not positive records no stress.
    """
    positions = np.array([[0.0, 0.0, 0.0], [1.2, 0.4, 0.3]], dtype=np.float64)
    types = np.array([18, 18], dtype=np.int32)
    zero = np.zeros((3, 3), dtype=np.float64)
    orthorhombic_zero_edge = np.diag([0.0, 5.0, 5.0])
    positive = np.diag([8.0, 9.0, 10.0])
    repeated_rows = np.array(
        [[1.0, 2.0, 3.0], [1.0, 2.0, 3.0], [0.0, 0.0, 4.0]],
        dtype=np.float64,
    )
    zero_column = np.array(
        [[1.0, 0.0, 0.0], [2.0, 0.0, 0.0], [0.0, 0.0, 1.0]],
        dtype=np.float64,
    )
    rank1 = np.array(
        [[1.0, 2.0, 3.0], [2.0, 4.0, 6.0], [3.0, 6.0, 9.0]],
        dtype=np.float64,
    )
    equal_rows = np.array(
        [[2.0, 2.0, 2.0], [4.0, 4.0, 4.0], [6.0, 6.0, 6.0]],
        dtype=np.float64,
    )
    one = np.array([[0.0, 0.0, 0.0]], dtype=np.float64)
    one_type = np.array([18], dtype=np.int32)
    coincident = np.zeros((2, 3), dtype=np.float64)
    singular = (repeated_rows, zero_column, rank1, equal_rows)
    for factory in (rgpot.rgpot_gromacs_potential, rgpot.rgpot_openmm_potential):
        potential = factory()
        assert potential.caps()["stress"] is True
        assert potential.evaluate(positions, types, zero)["stress"] is None
        assert (
            potential.evaluate(positions, types, orthorhombic_zero_edge)["stress"]
            is None
        )
        for cell in (zero, positive):
            with pytest.raises(
                rgpot.NumericalError,
                match="LJPot force is undefined for coincident atoms",
            ):
                potential.evaluate(coincident, types, cell)
        for cell in singular:
            with pytest.raises(ValueError, match="periodic cell must be nonsingular"):
                potential.evaluate(positions, types, cell)
            with pytest.raises(ValueError, match="periodic cell must be nonsingular"):
                potential(positions, types, cell)
            alone = potential.evaluate(one, one_type, cell)
            assert alone["stress"] is None


def test_native_gromacs_and_openmm_singular_cells_raise_before_the_engine() -> None:
    """A loaded native engine is not asked to evaluate a singular skew cell.

    Repeated rows, a zero column, a rank-1 cell, equal rows, rank-1 cells built from one row times scalars, a rank-2 cell
    and equal rows of size 1e200 raise ValueError from evaluate and
    __call__. A cell that reaches the engine returns stress None.
    """
    path = _native_lj_engine()
    if not path:
        pytest.skip(
            "libnative_lj_engine.so was not next to RGPOT_LJ_ENGINE; "
            "the native GROMACS and OpenMM constructors load that library"
        )
    positions = np.array([[0.0, 0.0, 0.0], [1.2, 0.4, 0.3]], dtype=np.float64)
    types = np.array([18, 18], dtype=np.int32)
    repeated_rows = np.array(
        [[1.0, 2.0, 3.0], [1.0, 2.0, 3.0], [0.0, 0.0, 4.0]],
        dtype=np.float64,
    )
    zero_column = np.array(
        [[1.0, 0.0, 0.0], [2.0, 0.0, 0.0], [0.0, 0.0, 1.0]],
        dtype=np.float64,
    )
    rank1 = np.array(
        [[1.0, 2.0, 3.0], [2.0, 4.0, 6.0], [3.0, 6.0, 9.0]],
        dtype=np.float64,
    )
    equal_rows = np.array(
        [[2.0, 2.0, 2.0], [4.0, 4.0, 4.0], [6.0, 6.0, 6.0]],
        dtype=np.float64,
    )
    good = np.diag([10.0, 11.0, 12.0])
    one = np.array([[0.0, 0.0, 0.0]], dtype=np.float64)
    one_type = np.array([18], dtype=np.int32)
    singular = (
        repeated_rows,
        zero_column,
        rank1,
        equal_rows,
        *_scalar_rank1_cells(),
        _rank2_rounding_cell(),
        *_seeded_rank1_cells(),
    )
    huge = _overflow_equal_rows()
    for factory in (rgpot.rgpot_gromacs_potential, rgpot.rgpot_openmm_potential):
        potential = factory(engine_path=path)
        assert potential.caps()["stress"] is False
        host = factory().evaluate(positions, types, good)
        native = potential.evaluate(positions, types, good)
        assert native["stress"] is None
        assert native["energy"] == pytest.approx(host["energy"])
        called = potential(positions, types, good)
        assert called[0] == pytest.approx(host["energy"])
        for cell in singular:
            with pytest.raises(ValueError, match="periodic cell must be nonsingular"):
                potential.evaluate(positions, types, cell)
            with pytest.raises(ValueError, match="periodic cell must be nonsingular"):
                potential(positions, types, cell)
            alone = potential.evaluate(one, one_type, cell)
            assert alone["stress"] is None
        with pytest.raises(ValueError, match="periodic cell must be nonsingular"):
            potential.evaluate(positions, types, huge)
        with pytest.raises(ValueError, match="periodic cell must be nonsingular"):
            potential(positions, types, huge)
        ortho_zero = np.diag([0.0, 5.0, 5.0])
        host_zero = factory().evaluate(positions, types, ortho_zero)
        native_zero = potential.evaluate(positions, types, ortho_zero)
        assert native_zero["stress"] is None
        assert native_zero["energy"] == host_zero["energy"]
        assert np.isfinite(native_zero["energy"])


def test_gromacs_and_openmm_take_a_zero_row_as_open() -> None:
    """A slab in a slanted cell has the energy and forces of LJPot.

    One row is zero, in each of the three places. A long vector in its
    place gives the same energy. There is no volume, so no stress.
    A loaded native engine agrees.
    """
    positions = np.array([[0.0, 0.0, 0.0], [1.2, 0.4, 0.3]], dtype=np.float64)
    types = np.array([18, 18], dtype=np.int32)
    rows = np.array([[-5.0, 0.4, 0.2], [1.7, 5.1, -0.3], [0.6, -1.1, 5.6]])
    makers = [{}]
    if _native_lj_engine():
        makers.append({"engine_path": _native_lj_engine()})
    own = rgpot.LJPot(u0=1.0, psi=1.0, cutoff=8.0)
    for axis in range(3):
        slab = rows.copy()
        slab[axis] = 0.0
        normal = np.cross(rows[(axis + 1) % 3], rows[(axis + 2) % 3])
        wide = rows.copy()
        wide[axis] = 60.0 * normal / np.linalg.norm(normal)
        reference = own.evaluate(positions, types, slab)
        for factory in (rgpot.rgpot_gromacs_potential, rgpot.rgpot_openmm_potential):
            for options in makers:
                potential = factory(cutoff=8.0, **options)
                got = potential.evaluate(positions, types, slab)
                assert got["energy"] == pytest.approx(reference["energy"], rel=1e-12)
                assert np.allclose(
                    got["forces"], reference["forces"], rtol=1e-10, atol=1e-10
                )
                assert got["stress"] is None
                closed = potential.evaluate(positions, types, wide)
                assert got["energy"] == pytest.approx(closed["energy"], rel=1e-12)


def test_scalar_rank1_cells_raise() -> None:
    """In-process GROMACS and OpenMM reject a rank-1 cell of one row times scalars.

    One stored determinant is not zero. One atom does not raise.
    """
    cells = _scalar_rank1_cells()
    assert any(_stored_determinant(cell) != 0.0 for cell in cells)
    for factory in (rgpot.rgpot_gromacs_potential, rgpot.rgpot_openmm_potential):
        potential = factory()
        for cell in cells:
            _assert_skew_singular(potential, cell)


def test_rank2_rounding_cell_raises() -> None:
    """A rank-2 cell with a rounded dependent row raises ValueError.

    The stored determinant is 2.220446049250313e-16. One atom returns
    energy 0 and a zero stress.
    """
    cell = _rank2_rounding_cell()
    assert _stored_determinant(cell) == 2.220446049250313e-16
    for factory in (rgpot.rgpot_gromacs_potential, rgpot.rgpot_openmm_potential):
        _assert_skew_singular(factory(), cell)


def test_one_atom_image_cap_raises_like_a_pair() -> None:
    """A nonsingular cell past an image cap raises for one atom.

    A 0.25 Angstrom cube at cutoff 8 exceeds the image count.
    ``diag(1e-6, 4, 4)`` at cutoff 5 exceeds the extent on axis 0.
    LJ, in-process GROMACS and OpenMM raise the same ``ValueError``
    for one atom as for two.
    """
    one = np.array([[0.2, 0.3, 0.4]], dtype=np.float64)
    two = np.array([[0.0, 0.0, 0.0], [0.1, 0.0, 0.0]], dtype=np.float64)
    one_type = np.array([18], dtype=np.int32)
    two_type = np.array([18, 18], dtype=np.int32)
    cases = (
        (np.diag([0.25, 0.25, 0.25]), 8.0, "image count exceeds cap"),
        (np.diag([1.0e-6, 4.0, 4.0]), 5.0, "image extent on axis 0 exceeds cap"),
    )
    for cell, cutoff, part in cases:
        potentials = (
            rgpot.LJPot(u0=1.0, psi=1.0, cutoff=cutoff),
            rgpot.rgpot_gromacs_potential(cutoff=cutoff),
            rgpot.rgpot_openmm_potential(cutoff=cutoff),
        )
        for potential in potentials:
            with pytest.raises(ValueError) as alone:
                potential.evaluate(one, one_type, cell)
            with pytest.raises(ValueError) as pair:
                potential.evaluate(two, two_type, cell)
            assert part in str(alone.value)
            assert str(alone.value) == str(pair.value)


def test_rank2_cell_is_not_tiled() -> None:
    """The calculator does not allocate the replica tile of a rank-2 cell.

    The perpendicular widths are far below twice the GROMACS cutoff, so
    the image count is above the tile limit. get_potential_energy raises
    ValueError. Direct evaluate still raises the nonsingular message.
    """
    cell = _rank2_rounding_cell()
    atoms = Atoms(
        "Ar2",
        positions=[[0.0, 0.0, 0.0], [2.7, 0.0, 0.0]],
        cell=cell,
        pbc=True,
    )
    for factory in (rgpot.rgpot_gromacs_potential, rgpot.rgpot_openmm_potential):
        atoms.calc = RgpotCalculator(factory())
        with pytest.raises(
            ValueError, match="periodic cell is too small to tile for this cutoff"
        ):
            atoms.get_potential_energy()
        with pytest.raises(ValueError, match="periodic cell must be nonsingular"):
            factory().evaluate(
                np.asarray(atoms.positions, dtype=np.float64),
                np.array([18, 18], dtype=np.int32),
                cell,
            )


def test_seeded_rank1_cells_raise() -> None:
    """Thirty seeded rank-1 cells raise ValueError.

    Generator(1) draws each base row, and the cell is that row times 1, 2
    and 3. Some stored determinants are not zero. One atom does not raise.
    """
    cells = _seeded_rank1_cells()
    assert len(cells) == 30
    assert any(_stored_determinant(cell) != 0.0 for cell in cells)
    for factory in (rgpot.rgpot_gromacs_potential, rgpot.rgpot_openmm_potential):
        potential = factory()
        for cell in cells:
            _assert_skew_singular(potential, cell)


def test_overflow_equal_rows_raise() -> None:
    """Equal rows of size 1e200 raise ValueError.

    The stored determinant is not finite. The normalized-determinant
    comparison rejects the cell. Without that comparison the cell raises
    linkcell: singular or non-positive cell and LJPot, GromacsPot and
    OpenMMPot return no energy. One atom does not raise.
    """
    cell = _overflow_equal_rows()
    assert not np.isfinite(_stored_determinant(cell))
    for factory in (rgpot.rgpot_gromacs_potential, rgpot.rgpot_openmm_potential):
        _assert_skew_singular(factory(), cell)


def test_non_finite_skew_cell_is_not_reported_as_singular() -> None:
    """A non-finite skew entry is reported as a non-finite cell.

    In-process GROMACS and OpenMM raise ValueError, periodic cell must
    be finite, from evaluate and __call__.
    """
    positions = np.array([[0.0, 0.0, 0.0], [1.2, 0.4, 0.3]], dtype=np.float64)
    types = np.array([18, 18], dtype=np.int32)
    cell = np.diag([10.0, 10.0, 10.0]).astype(np.float64)
    cell[0, 1] = np.nan
    for factory in (rgpot.rgpot_gromacs_potential, rgpot.rgpot_openmm_potential):
        potential = factory()
        with pytest.raises(ValueError, match="periodic cell must be finite"):
            potential.evaluate(positions, types, cell)
        with pytest.raises(ValueError, match="periodic cell must be finite"):
            potential(positions, types, cell)


def _assert_finite_rejected(potential, cell: np.ndarray) -> None:
    """Two atoms raise periodic cell must be finite. One atom does not."""
    positions = np.array([[0.0, 0.0, 0.0], [2.7, 0.0, 0.0]], dtype=np.float64)
    types = np.array([18, 18], dtype=np.int32)
    one = np.array([[0.0, 0.0, 0.0]], dtype=np.float64)
    one_type = np.array([18], dtype=np.int32)
    with pytest.raises(ValueError, match="periodic cell must be finite"):
        potential.evaluate(positions, types, cell)
    with pytest.raises(ValueError, match="periodic cell must be finite"):
        potential(positions, types, cell)
    alone = potential.evaluate(one, one_type, cell)
    assert alone["stress"] is None


def test_non_finite_diagonals_raise() -> None:
    """Positive infinity, negative infinity and NaN on a diagonal raise.

    The message is periodic cell must be finite, from evaluate and
    __call__. One atom does not raise.
    """
    for factory in (rgpot.rgpot_gromacs_potential, rgpot.rgpot_openmm_potential):
        potential = factory()
        for cell in _non_finite_diagonals():
            _assert_finite_rejected(potential, cell)


def test_zero_row_overflow_limit_raises() -> None:
    """A zero row with an overflowing norm product raises ValueError.

    A zero row is an open direction. The squared lengths of the other
    two rows overflow, so the cell has no direction across them. One atom
    does not raise.
    """
    for cell in _zero_row_overflow_cells():
        assert not _orthorhombic(cell)
        assert _zero_row(cell)
        assert _stored_determinant(cell) == 0.0
        limit = _roundoff_limit(cell)
        assert not np.isfinite(limit)
        assert not (abs(_stored_determinant(cell)) <= limit)
        for factory in (rgpot.rgpot_gromacs_potential, rgpot.rgpot_openmm_potential):
            _assert_skew_singular(
                factory(), cell, "a periodic cell vector is zero or not finite"
            )


def _finite_limit_nonfinite_det_cell() -> np.ndarray:
    """Skew cell whose determinant is not finite and whose limit is."""
    return np.array(
        [
            [1.0e-200, 0.0, 0.0],
            [0.0, 0.0, 1.0e200],
            [0.0, 1.0e200, 0.0],
        ],
        dtype=np.float64,
    )


def test_nonfinite_determinant_with_finite_limit_raises() -> None:
    """An infinite stored determinant does not decide the gate.

    No row is zero. The row-normalized determinant is finite and larger
    than the bound, so the gate accepts the cell. The MinimumImage
    constructor rejects the cell with periodic cell must be nonsingular.
    The neighbour list is not what raises that message. A native engine
    is called and raises RuntimeError.
    """
    cell = _finite_limit_nonfinite_det_cell()
    assert not _orthorhombic(cell)
    assert not _zero_row(cell)
    determinant = _stored_determinant(cell)
    limit = _roundoff_limit(cell)
    assert not np.isfinite(determinant)
    assert np.isfinite(limit)
    assert not (abs(determinant) <= limit)
    assert abs(_normalized_det(cell)) > _normalized_bound()
    assert np.isfinite(_inf_norm(cell))
    positions = np.array([[0.0, 0.0, 0.0], [1.2, 0.4, 0.3]], dtype=np.float64)
    types = np.array([18, 18], dtype=np.int32)
    for factory in (rgpot.rgpot_gromacs_potential, rgpot.rgpot_openmm_potential):
        _assert_skew_singular(factory(), cell)
    path = _native_lj_engine()
    if not path:
        pytest.skip(
            "libnative_lj_engine.so was not next to RGPOT_LJ_ENGINE; "
            "the native GROMACS and OpenMM constructors load that library"
        )
    for factory in (rgpot.rgpot_gromacs_potential, rgpot.rgpot_openmm_potential):
        potential = factory(engine_path=path)
        assert potential.caps()["stress"] is False
        with pytest.raises(RuntimeError, match="rgpot_md_native_force failed"):
            potential.evaluate(positions, types, cell)
        with pytest.raises(RuntimeError, match="rgpot_md_native_force failed"):
            potential(positions, types, cell)


def test_native_non_finite_and_zero_row_raise_before_the_engine() -> None:
    """A native engine is not asked to evaluate these cells.

    A non-finite diagonal raises periodic cell must be finite. A zero
    row beside rows of size 1e200 raises a periodic cell vector is zero
    or not finite.
    """
    path = _native_lj_engine()
    if not path:
        pytest.skip(
            "libnative_lj_engine.so was not next to RGPOT_LJ_ENGINE; "
            "the native GROMACS and OpenMM constructors load that library"
        )
    positions = np.array([[0.0, 0.0, 0.0], [2.7, 0.0, 0.0]], dtype=np.float64)
    types = np.array([18, 18], dtype=np.int32)
    for factory in (rgpot.rgpot_gromacs_potential, rgpot.rgpot_openmm_potential):
        potential = factory(engine_path=path)
        assert potential.caps()["stress"] is False
        for cell in _non_finite_diagonals():
            with pytest.raises(ValueError, match="periodic cell must be finite"):
                potential.evaluate(positions, types, cell)
            with pytest.raises(ValueError, match="periodic cell must be finite"):
                potential(positions, types, cell)
        for cell in _zero_row_overflow_cells():
            with pytest.raises(ValueError, match="a periodic cell vector is zero or not finite"):
                potential.evaluate(positions, types, cell)
            with pytest.raises(ValueError, match="a periodic cell vector is zero or not finite"):
                potential(positions, types, cell)


def _unit_tri() -> np.ndarray:
    """Skew cell whose minimum image stays valid when the cell is scaled."""
    return np.array(
        [[4.0, 0.2, 0.1], [0.3, 5.0, -0.2], [0.1, -0.3, 6.0]],
        dtype=np.float64,
    )


def _normalized_det(cell: np.ndarray) -> float:
    """Determinant after each row is scaled to unit Euclidean length."""
    box = np.asarray(cell, dtype=np.float64).reshape(3, 3).copy()
    with np.errstate(over="ignore", invalid="ignore"):
        for row in range(3):
            maxabs = max(
                abs(float(box[row, 0])),
                abs(float(box[row, 1])),
                abs(float(box[row, 2])),
            )
            if not (maxabs > 0.0) or not np.isfinite(maxabs):
                return float("nan")
            box[row] /= maxabs
            norm = float(np.hypot(np.hypot(box[row, 0], box[row, 1]), box[row, 2]))
            if not (norm > 0.0) or not np.isfinite(norm):
                return float("nan")
            box[row] /= norm
        return _stored_determinant(box)


def _inf_norm(cell: np.ndarray) -> float:
    """Largest sum of absolute values in a row."""
    box = np.asarray(cell, dtype=np.float64).reshape(3, 3)
    norm = 0.0
    with np.errstate(over="ignore", invalid="ignore"):
        for row in box:
            total = (abs(float(row[0])) + abs(float(row[1]))) + abs(float(row[2]))
            if total > norm:
                norm = float(total)
    return norm


def _normalized_bound() -> float:
    return 32.0 * float(np.finfo(np.float64).eps)


def _require_native() -> str:
    path = _native_lj_engine()
    if not path:
        pytest.skip(
            "libnative_lj_engine.so was not next to RGPOT_LJ_ENGINE; "
            "the native GROMACS and OpenMM constructors load that library"
        )
    return path


def test_overflowing_well_conditioned_cells_are_rejected_by_the_list() -> None:
    """A uniform scale that overflows the stored determinant passes the gate.

    The row-normalized determinant stays finite and above the bound, and
    every row sum is finite. The neighbour list rejects the cell. In
    process the call raises ValueError. A native engine raises
    RuntimeError.
    """
    positions = np.array([[0.0, 0.0, 0.0], [1.2, 0.4, 0.3]], dtype=np.float64)
    types = np.array([18, 18], dtype=np.int32)
    ordinary = np.diag([10.0, 11.0, 12.0])
    shapes = {
        "row": np.array([[1.0, 0.1, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]),
        "shear": np.array(
            [[1.0, 1.0e-6, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]
        ),
        "percent": np.array(
            [[1.0, 0.01, 0.0], [0.01, 1.0, 0.01], [0.0, 0.01, 1.0]]
        ),
        "lower": np.array([[1.0, 0.0, 0.0], [0.1, 1.0, 0.0], [0.0, 0.1, 1.0]]),
        "tri": np.array([[2.0, 0.1, 0.05], [0.0, 3.0, 0.2], [0.0, 0.0, 4.0]]),
        "off": np.array([[1.0, 1.0, 0.0], [0.0, 1.0, 1.0], [0.0, 0.0, 1.0]]),
    }
    scales = {
        "row": (1.0e103, 1.0e200),
        "shear": (1.0e103, 1.0e106, 1.0e200),
        "percent": (1.0e103,),
        "lower": (1.0e103,),
        "tri": (1.0e120,),
        "off": (1.0e200,),
    }
    tiny = np.array([[1.0, 1.0e-12, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]])
    cells = [
        shape * scale
        for name, shape in shapes.items()
        for scale in scales[name]
    ]
    cells.extend(tiny * 10.0**exp for exp in range(103, 111))
    bound = _normalized_bound()
    for cell in cells:
        assert np.isfinite(_normalized_det(cell))
        assert abs(_normalized_det(cell)) > bound
        assert np.isfinite(_inf_norm(cell))
        assert not np.isfinite(_stored_determinant(cell))
    path = _native_lj_engine()
    for factory in (rgpot.rgpot_gromacs_potential, rgpot.rgpot_openmm_potential):
        host = factory()
        for cell in cells:
            with pytest.raises(
                ValueError, match="linkcell: singular or non-positive cell"
            ):
                host.evaluate(positions, types, cell)
            with pytest.raises(
                ValueError, match="linkcell: singular or non-positive cell"
            ):
                host(positions, types, cell)
        if path:
            native = factory(engine_path=path)
            for cell in cells:
                with pytest.raises(RuntimeError, match="rgpot_md_native_force failed"):
                    native.evaluate(positions, types, cell)
                with pytest.raises(RuntimeError, match="rgpot_md_native_force failed"):
                    native(positions, types, cell)
    # The calls below check energy equality with the ordinary cell and
    # whether a stress is present. They do not check the binning path.
    # The C++ neighbour update covers the binning brackets.
    row = np.array([[1.0, 0.1, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]])
    scaled = row * 1.0e20
    assert np.isfinite(_stored_determinant(scaled))
    assert np.isfinite(_inf_norm(scaled))
    assert abs(_normalized_det(scaled)) > bound
    for factory in (rgpot.rgpot_gromacs_potential, rgpot.rgpot_openmm_potential):
        host = factory()
        host_energy = host.evaluate(positions, types, ordinary)["energy"]
        out = host.evaluate(positions, types, scaled, compute_stress=True)
        assert out["energy"] == host_energy
        assert out["stress"] is not None
        if path:
            native = factory(engine_path=path)
            native_out = native.evaluate(positions, types, scaled)
            assert native_out["energy"] == host_energy
            assert native_out["stress"] is None
    wide = np.diag([1.0e8, 1.0e8, 1.0e8])
    for factory in (rgpot.rgpot_gromacs_potential, rgpot.rgpot_openmm_potential):
        host = factory()
        host_energy = host.evaluate(positions, types, ordinary)["energy"]
        out = host.evaluate(positions, types, wide, compute_stress=True)
        assert out["energy"] == host_energy
        assert out["stress"] is not None
        if path:
            native = factory(engine_path=path)
            native_out = native.evaluate(positions, types, wide)
            assert native_out["energy"] == host_energy
            assert native_out["stress"] is None


def test_scaled_skew_cells_are_accepted() -> None:
    """A well-conditioned skew cell scaled by 1e-110 or 1e200 passes the gate.

    Atoms at ordinary positions in the 1e200 cell are rejected by the
    neighbour list. In process the call raises ValueError. A native
    engine raises RuntimeError. Atoms inside the 1e-110 cell reach the
    kernel: the energy is not finite, which is NumericalError rather
    than periodic cell must be nonsingular.
    """
    positions = np.array([[0.0, 0.0, 0.0], [1.2, 0.4, 0.3]], dtype=np.float64)
    types = np.array([18, 18], dtype=np.int32)
    huge = _unit_tri() * 1e200
    tiny = _unit_tri() * 1e-110
    bound = _normalized_bound()
    assert np.isnan(_stored_determinant(huge))
    assert abs(_normalized_det(huge)) > bound
    assert np.isfinite(_inf_norm(huge))
    assert _stored_determinant(tiny) == 0.0
    assert abs(_normalized_det(tiny)) > bound
    assert np.isfinite(_inf_norm(tiny))
    inside = np.array([[0.0, 0.0, 0.0], 0.3 * tiny[0]], dtype=np.float64)
    path = _require_native()
    for factory in (rgpot.rgpot_gromacs_potential, rgpot.rgpot_openmm_potential):
        host = factory()
        native = factory(engine_path=path)
        with pytest.raises(
            ValueError, match="linkcell: singular or non-positive cell"
        ):
            host.evaluate(positions, types, huge)
        with pytest.raises(RuntimeError, match="rgpot_md_native_force failed"):
            native.evaluate(positions, types, huge)
        for potential in (host, native):
            with pytest.raises(rgpot.NumericalError, match="energy is not finite"):
                potential.evaluate(inside, types, tiny)


def test_mild_nan_limit_rejects_before_the_native_engine() -> None:
    """A skew cell with a NaN roundoff limit never reaches a native engine.

    No row is zero and the stored determinant is zero. The limit is NaN
    and a row sum is not finite. In-process GROMACS and OpenMM, and the
    same classes with a native engine, raise ValueError.
    """
    cell = np.array(
        [[1e-170, 0.0, 0.0], [0.0, 1e-170, 0.0], [1.3e308, 1.3e308, 0.0]],
        dtype=np.float64,
    )
    with np.errstate(over="ignore", invalid="ignore"):
        assert not _orthorhombic(cell)
        assert not _zero_row(cell)
        assert _stored_determinant(cell) == 0.0
        assert not np.isfinite(_roundoff_limit(cell))
        assert not np.isfinite(_inf_norm(cell))
    positions = np.array([[0.0, 0.0, 0.0], [1.2, 0.4, 0.3]], dtype=np.float64)
    types = np.array([18, 18], dtype=np.int32)
    path = _require_native()
    for factory in (rgpot.rgpot_gromacs_potential, rgpot.rgpot_openmm_potential):
        for potential in (factory(), factory(engine_path=path)):
            with pytest.raises(ValueError, match="periodic cell must be nonsingular"):
                potential.evaluate(positions, types, cell)
            with pytest.raises(ValueError, match="periodic cell must be nonsingular"):
                potential(positions, types, cell)


def test_overflowing_row_sum_rejects_before_the_native_engine() -> None:
    """A native engine is not called for this skew cell.

    No row is zero. The stored determinant and the roundoff limit are
    finite, and the row-normalized determinant is larger than the bound.
    A row sum is not finite. MinimumImage constructs the cell and
    invertCell throws periodic cell must be nonsingular, so the
    in-process call raises that message even when the infinity-norm
    check is absent. The native assertion is the one that changes.
    """
    cell = np.array(
        [[1e-170, 0.0, 0.0], [0.0, 1e-170, 0.0], [1e308, 1e308, 1e308]],
        dtype=np.float64,
    )
    assert not _orthorhombic(cell)
    assert not _zero_row(cell)
    assert np.isfinite(_stored_determinant(cell))
    assert np.isfinite(_roundoff_limit(cell))
    assert abs(_normalized_det(cell)) > _normalized_bound()
    assert not np.isfinite(_inf_norm(cell))
    positions = np.array([[0.0, 0.0, 0.0], [1.2, 0.4, 0.3]], dtype=np.float64)
    types = np.array([18, 18], dtype=np.int32)
    path = _require_native()
    for factory in (rgpot.rgpot_gromacs_potential, rgpot.rgpot_openmm_potential):
        potential = factory(engine_path=path)
        with pytest.raises(ValueError, match="periodic cell must be nonsingular"):
            potential.evaluate(positions, types, cell)
        with pytest.raises(ValueError, match="periodic cell must be nonsingular"):
            potential(positions, types, cell)


def test_native_engine_runs_on_a_turned_slab() -> None:
    """A zero first row reaches the native engine as an open direction.

    The rows are (0, 0, 0), (1, 0, 0) and (0, 1, 0). A first row of 60
    Angstrom along z gives the same energy. One atom does not raise.
    """
    cell = np.array(
        [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]],
        dtype=np.float64,
    )
    wide = cell.copy()
    wide[0, 2] = 60.0
    assert not _orthorhombic(cell)
    positions = np.array([[0.0, 0.0, 0.0], [1.2, 0.4, 0.3]], dtype=np.float64)
    types = np.array([18, 18], dtype=np.int32)
    path = _require_native()
    for factory in (rgpot.rgpot_gromacs_potential, rgpot.rgpot_openmm_potential):
        potential = factory(engine_path=path)
        slab = potential.evaluate(positions, types, cell)
        closed = potential.evaluate(positions, types, wide)
        assert slab["energy"] == pytest.approx(closed["energy"], rel=1e-12)
        assert slab["stress"] is None
        alone = potential.evaluate(positions[:1], types[:1], cell)
        assert alone["stress"] is None


def test_positive_volume_skew_is_too_ill_conditioned_to_bin() -> None:
    """In-process GROMACS and OpenMM name the binning failure.

    The cell has positive volume and its row-normalized determinant is
    above the roundoff bound, so the singularity gate accepts it. The
    neighbour list raises periodic cell is too ill conditioned to bin.
    """
    cell = np.array(
        [[1.0, 0.0, 0.0], [1.0, 1e-10, 0.0], [0.0, 0.0, 1.0]],
        dtype=np.float64,
    )
    assert _stored_determinant(cell) > 0.0
    assert abs(_normalized_det(cell)) > _normalized_bound()
    positions = np.array([[0.0, 0.0, 0.0], [1.2, 0.4, 0.3]], dtype=np.float64)
    types = np.array([18, 18], dtype=np.int32)
    for factory in (rgpot.rgpot_gromacs_potential, rgpot.rgpot_openmm_potential):
        potential = factory()
        with pytest.raises(
            ValueError, match="periodic cell is too ill conditioned to bin"
        ):
            potential.evaluate(positions, types, cell)
        with pytest.raises(
            ValueError, match="periodic cell is too ill conditioned to bin"
        ):
            potential(positions, types, cell)


def test_native_ill_conditioned_cell_raises_runtime_error() -> None:
    """A native engine does not raise the in-process binning ValueError.

    The rows are (1, 0, 0), (1, 1e-10, 0) and (0, 0, 1). The gate
    accepts the cell. evaluate and __call__ raise RuntimeError,
    rgpot_md_native_force failed, for GROMACS and OpenMM.
    """
    cell = np.array(
        [[1.0, 0.0, 0.0], [1.0, 1e-10, 0.0], [0.0, 0.0, 1.0]],
        dtype=np.float64,
    )
    positions = np.array([[0.0, 0.0, 0.0], [1.2, 0.4, 0.3]], dtype=np.float64)
    types = np.array([18, 18], dtype=np.int32)
    path = _require_native()
    for factory in (rgpot.rgpot_gromacs_potential, rgpot.rgpot_openmm_potential):
        potential = factory(engine_path=path)
        with pytest.raises(RuntimeError, match="rgpot_md_native_force failed"):
            potential.evaluate(positions, types, cell)
        with pytest.raises(RuntimeError, match="rgpot_md_native_force failed"):
            potential(positions, types, cell)


def test_native_engine_runs_on_a_finite_orthorhombic_cell() -> None:
    """A finite orthorhombic cell returns from the singular check.

    Two argon atoms at 0 and 2.7 in a 10 by 11 by 12 box reach the
    native engine. evaluate returns an energy and __call__ returns
    that energy.
    """
    positions = np.array([[0.0, 0.0, 0.0], [2.7, 0.0, 0.0]], dtype=np.float64)
    types = np.array([18, 18], dtype=np.int32)
    cell = np.diag([10.0, 11.0, 12.0])
    path = _require_native()
    for factory in (rgpot.rgpot_gromacs_potential, rgpot.rgpot_openmm_potential):
        host = factory().evaluate(positions, types, cell)
        potential = factory(engine_path=path)
        out = potential.evaluate(positions, types, cell)
        assert out["energy"] == host["energy"]
        assert np.isfinite(out["energy"])
        assert out["stress"] is None
        energy, _forces, _variance = potential(positions, types, cell)
        assert energy == out["energy"]


def test_shifted_lammps_engine_reports_no_stress() -> None:
    """The shifted 12-6 engine declares no stress."""
    path = os.environ.get("RGPOT_LJ_ENGINE", "")
    if not path:
        pytest.skip(
            "liblj_engine.so was not provided (RGPOT_LJ_ENGINE); "
            "the LAMMPS constructor keeps that plugin as its backend"
        )
    potential = rgpot.rgpot_lammps_potential(0.0104, 8.5, 3.40, engine_path=path)
    assert potential.caps()["stress"] is False
    assert potential.evaluate is not None
    atoms = argon()
    atoms.calc = RgpotCalculator(potential)
    assert "stress" not in atoms.calc.implemented_properties
    assert "energies" not in atoms.calc.implemented_properties
    with pytest.raises(PropertyNotImplementedError):
        atoms.get_stress()
