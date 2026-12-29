# Copyright 2023--present rgpot developers

"""Run a Python rgpot potential through LAMMPS ``fix external``.

The module imports neither LAMMPS nor mpi4py.  :class:`FixExternal` accepts an
already-created ``lammps.lammps`` object and imports mpi4py only when that
object reports more than one rank.
"""

from __future__ import annotations

import importlib
import inspect
import re
from typing import Any, Callable, Mapping, Sequence, cast

import numpy as np

from . import atomic_number, unit_conversion_factor

__all__ = ["UNIT_STYLES", "FixExternal", "box_rows", "type_numbers", "unit_factors"]

# LAMMPS unit style -> (LAMMPS length units per Angstrom,
# LAMMPS energy units per eV).  Conversion comes from rgpot's unit parser.
UNIT_STYLES: dict[str, tuple[float, float]] = {
    "metal": (
        unit_conversion_factor("angstrom", "angstrom"),
        unit_conversion_factor("eV", "eV"),
    ),
    "real": (
        unit_conversion_factor("angstrom", "angstrom"),
        unit_conversion_factor("eV", "kcal/mol"),
    ),
    "electron": (
        unit_conversion_factor("angstrom", "bohr"),
        unit_conversion_factor("eV", "hartree"),
    ),
}


def _accepts_compute_stress(callable_obj: Any) -> bool:
    """True when evaluate takes compute_stress, as the ASE calculator checks."""
    nb_sig = getattr(callable_obj, "__nb_signature__", None)
    if nb_sig is not None:
        return any(
            isinstance(entry, tuple)
            and entry
            and re.search(r"\bcompute_stress\b", entry[0]) is not None
            for entry in nb_sig
        )
    try:
        signature = inspect.signature(callable_obj)
    except (TypeError, ValueError):
        return False
    parameter = signature.parameters.get("compute_stress")
    if parameter is None:
        return False
    return parameter.kind in (
        inspect.Parameter.POSITIONAL_OR_KEYWORD,
        inspect.Parameter.KEYWORD_ONLY,
    )


def unit_factors(style: str) -> tuple[float, float]:
    """Return LAMMPS length units per Angstrom and energy units per eV."""
    try:
        return UNIT_STYLES[style]
    except KeyError:
        raise ValueError(
            "rgpot supports LAMMPS units metal, real, and electron; "
            f"this input uses units {style!r}"
        ) from None


def box_rows(
    boxlo: Sequence[float],
    boxhi: Sequence[float],
    xy: float,
    yz: float,
    xz: float,
) -> np.ndarray:
    """LAMMPS' restricted triclinic box, one lattice vector per row."""
    lx, ly, lz = (float(boxhi[k]) - float(boxlo[k]) for k in range(3))
    return np.array([[lx, 0.0, 0.0], [xy, ly, 0.0], [xz, yz, lz]], dtype=float)


def type_numbers(elements: str | Sequence[str | int], n_types: int) -> np.ndarray:
    """Map one element symbol or atomic number per LAMMPS atom type."""
    items = elements.split() if isinstance(elements, str) else list(elements)
    numbers: list[int] = []
    for item in items:
        if isinstance(item, bool):
            raise ValueError(f"atomic number {item!r} must be an element or integer")
        if isinstance(item, (int, np.integer)) or (isinstance(item, str) and item.isdigit()):
            number = int(item)
            if not 1 <= number <= 118:
                raise ValueError(f"atomic number {number} is outside 1..118")
        else:
            number = atomic_number(str(item))
        numbers.append(number)
    if len(numbers) != n_types:
        raise ValueError(
            f"elements names {len(numbers)} atom types, but the LAMMPS box has {n_types}"
        )
    return np.asarray(numbers, dtype=np.int32)


def _mpi_world(comm: Any, size: int) -> Any:
    if comm is None:
        if size <= 1:
            return None
        try:
            MPI = importlib.import_module("mpi4py.MPI")
        except ImportError as exc:
            raise RuntimeError(
                f"LAMMPS runs on {size} MPI ranks; rgpot.lammps needs mpi4py "
                "to gather the atoms on rank 0"
            ) from exc
        comm = MPI.COMM_WORLD
    if comm.Get_size() != size:
        raise RuntimeError(
            f"comm has {comm.Get_size()} ranks, but LAMMPS runs on {size}; "
            "pass the communicator the lammps object was created with"
        )
    return comm if size > 1 else None


def _boundary_support(potential: Any) -> str:
    """How ``potential.caps()`` says the potential treats the cell.

    ``"cell_optional"``
        ``cell_optional`` is true: the potential takes a periodic cell and also
        evaluates an open system when the cell is all zero.  This wins over
        ``periodic``, which only says that periodic boundaries are supported.
    ``"periodic"``
        ``periodic`` is true and ``cell_optional`` is not: the potential
        always applies periodic boundaries to the cell it is given.
    ``"open"``
        ``periodic`` is false: the potential has no periodic boundaries.
    ``"unclassified"``
        There is no ``caps`` method, it does not return a mapping, or the
        mapping reports neither key.
    """
    caps_method = getattr(potential, "caps", None)
    if not callable(caps_method):
        return "unclassified"
    caps = caps_method()
    if not isinstance(caps, Mapping):
        return "unclassified"
    if bool(caps.get("cell_optional", False)):
        return "cell_optional"
    if "periodic" not in caps:
        return "unclassified"
    return "periodic" if bool(caps["periodic"]) else "open"


def _exception_text(error: BaseException) -> str:
    detail = str(error)
    name = type(error).__name__
    return f"{name}: {detail}" if detail else name


class _CollectiveError(RuntimeError):
    pass


class FixExternal:
    """Evaluate any Python rgpot potential from ``fix external pf/callback``.

    ``potential`` follows rgpot's Python potential protocol: either
    ``evaluate(positions, atomic_numbers, cell)`` returns a result dictionary,
    or the object is callable and returns ``(energy, forces, variance)``.
    Native rgpot units are Angstrom, eV, and eV/Angstrom.

    ``virial="auto"`` uses the potential's analytic stress. A periodic box
    whose potential reports no stress is an error. A non-periodic box with
    no stress gets a zero virial. ``virial="none"`` sends a zero virial.

    With ``boundary f f f`` the cell handed to the potential is the box
    extent, not a periodic cell. A potential whose ``caps()`` reports
    ``periodic`` then wraps interactions through that box and returns a
    wrong energy, so ``FixExternal`` raises ``ValueError``; use a
    non-periodic potential such as :class:`rgpot.LJClusterPot`. Pass
    ``allow_periodic_on_free_box=True`` to evaluate it on the box anyway.

    On a periodic box a potential whose ``caps()`` reports ``periodic`` as
    false sums no image, so its stress would drive a barostat with the
    pressure of the isolated atoms. ``virial="auto"`` then raises
    ``ValueError``; ``virial="none"`` runs it with a zero virial.
    """

    def __init__(
        self,
        lmp: Any,
        potential: Any,
        elements: str | Sequence[str | int],
        *,
        fix_id: str = "rgpot",
        create: bool = True,
        comm: Any = None,
        virial: str = "auto",
        allow_periodic_on_free_box: bool = False,
    ) -> None:
        if not callable(potential) and not callable(getattr(potential, "evaluate", None)):
            raise TypeError("potential must be a Python rgpot potential object")
        if virial not in {"auto", "none"}:
            raise ValueError("virial must be 'auto' or 'none'")

        self._lmp: Any = lmp
        self.potential: Any = potential
        self.fix_id = fix_id
        self.virial = virial
        self.units = str(lmp.extract_global("units"))
        self.length_per_angstrom, self.energy_per_ev = unit_factors(self.units)
        self._scale_length = self.length_per_angstrom != 1.0
        self._scale_energy = self.energy_per_ev != 1.0
        self._force_factor = self.energy_per_ev / self.length_per_angstrom
        self.type_numbers = type_numbers(elements, int(lmp.extract_global("ntypes")))

        periodicity = list(lmp.extract_box()[5])
        if any(periodicity) and not all(periodicity):
            names = [axis for axis, flag in zip("xyz", periodicity) if not flag]
            raise ValueError(
                "rgpot takes a fully periodic LAMMPS box or none; "
                "non-periodic axes: " + ", ".join(names)
            )
        self.periodic = all(periodicity)
        support = _boundary_support(potential)
        self._open_cell = (
            not self.periodic and support == "cell_optional" and not allow_periodic_on_free_box
        )
        if not self.periodic and not allow_periodic_on_free_box and support == "periodic":
            raise ValueError(
                f"{type(potential).__name__} is a periodic potential, but the "
                "LAMMPS box is non-periodic in every direction (e.g. boundary f f f), "
                "so the box extents would be passed as a periodic cell and the "
                "energy would be wrong. Its caps() does not report cell_optional, "
                "so it cannot be evaluated without a cell. Use a non-periodic "
                "potential such as rgpot.LJClusterPot, or a potential whose "
                "caps() reports cell_optional such as rgpot.D2Pot, or pass "
                "allow_periodic_on_free_box=True to keep this behavior"
            )
        if self.periodic and virial == "auto" and support == "open":
            raise ValueError(
                f"{type(potential).__name__} sees no periodic image, but the "
                "LAMMPS box is periodic, so its stress is the virial of the "
                "isolated atoms and would give fix npt, fix nph or "
                "fix box/relax a pressure that ignores every pair across a "
                "face. Use a periodic potential such as rgpot.LJPot, or pass "
                "virial='none' to send a zero virial"
            )

        size = int(lmp.extract_setting("world_size"))
        self._comm = _mpi_world(comm, size)
        self._size = size
        self._root = self._comm is None or self._comm.Get_rank() == 0
        self._imgmask = int(lmp.extract_setting("IMGMASK"))
        self._imgmax = int(lmp.extract_setting("IMGMAX"))
        self._imgbits = int(lmp.extract_setting("IMGBITS"))
        self._img2bits = int(lmp.extract_setting("IMG2BITS"))
        self.error: BaseException | None = None
        self.energy = 0.0
        self.evaluations = 0
        self._flag = f"{fix_id}_failed"
        self._halt_registered = False
        self._fix_registered = False
        self._callback_registered = False
        self._cached_tags: np.ndarray | None = None
        self._cached_index: np.ndarray | None = None

        try:
            if create:
                lmp.command(f"fix {fix_id} all external pf/callback 1 1")
                self._fix_registered = True
                lmp.command(f"fix_modify {fix_id} energy yes virial yes")
            lmp.command(f"variable {self._flag} internal 0")
            lmp.command(f"fix {fix_id}_halt all halt 1 v_{self._flag} > 0.5 error hard message yes")
            self._halt_registered = True
            lmp.set_fix_external_callback(fix_id, self._callback, None)
            self._callback_registered = True
            self._fix_registered = True
        except BaseException:
            try:
                self.close()
            except BaseException:
                pass
            raise

    def _callback(self, _caller: Any, _step: int, nlocal: int, tag: Any, x: Any, f: Any) -> None:
        if self.error is not None:
            try:
                f[:nlocal] = 0.0
            except BaseException:
                pass
            return
        try:
            self._step(int(nlocal), tag, x, f)
        except BaseException as exc:
            self.error = exc
            try:
                f[:nlocal] = 0.0
            except BaseException:
                pass
            try:
                if self._lmp is not None:
                    self._lmp.set_internal_variable(self._flag, 1.0)
            except BaseException:
                pass

    def _unwrapped(self, lmp: Any, nlocal: int, x: Any, rows: np.ndarray) -> np.ndarray:
        xu = np.array(x[:nlocal], dtype=float).reshape(nlocal, 3)
        if self.periodic and nlocal:
            image = np.asarray(lmp.numpy.extract_atom("image")[:nlocal], dtype=np.int64)
            shifts = np.empty((nlocal, 3), dtype=float)
            shifts[:, 0] = (image & self._imgmask) - self._imgmax
            shifts[:, 1] = ((image >> self._imgbits) & self._imgmask) - self._imgmax
            shifts[:, 2] = (image >> self._img2bits) - self._imgmax
            xu += shifts @ rows
        return xu

    def _raw(
        self,
        positions: np.ndarray,
        numbers: np.ndarray,
        rows: np.ndarray,
        want_stress: bool,
    ) -> tuple[float, np.ndarray, np.ndarray | None]:
        evaluate = getattr(self.potential, "evaluate", None)
        if callable(evaluate):
            eval_fn = cast(
                Callable[..., Mapping[str, Any]],
                evaluate,
            )
            if want_stress and _accepts_compute_stress(eval_fn):
                result = eval_fn(positions, numbers, rows, compute_stress=True)
            else:
                result = eval_fn(positions, numbers, rows)
            energy = float(result["energy"])
            forces = np.asarray(result["forces"], dtype=float)
            stress = result.get("stress")
        else:
            call_fn = cast(
                Callable[[np.ndarray, np.ndarray, np.ndarray], tuple[Any, Any, Any]],
                self.potential,
            )
            raw_energy, raw_forces, _variance = call_fn(positions, numbers, rows)
            energy = float(raw_energy)
            forces = np.asarray(raw_forces, dtype=float)
            stress_method = getattr(self.potential, "stress", None)
            stress = stress_method() if callable(stress_method) else None
        if forces.shape != positions.shape:
            raise ValueError(
                f"potential returned forces with shape {forces.shape}, expected {positions.shape}"
            )
        tensor = None if stress is None else np.asarray(stress, dtype=float).reshape(3, 3)
        return energy, np.ascontiguousarray(forces), tensor

    def _evaluate(
        self, tags: np.ndarray, xu: np.ndarray, numbers: np.ndarray, rows: np.ndarray
    ) -> tuple[float, np.ndarray, np.ndarray]:
        """Energy, local-order forces, and virial in LAMMPS units."""
        natoms = tags.size
        if (
            self._cached_tags is None
            or self._cached_tags.shape != tags.shape
            or not np.array_equal(self._cached_tags, tags)
        ):
            ids = np.arange(1, natoms + 1, dtype=np.int64)
            in_order = natoms and np.array_equal(tags, ids)
            if not in_order and (natoms == 0 or not np.array_equal(np.sort(tags), ids)):
                low = int(tags.min()) if natoms else "-"
                high = int(tags.max()) if natoms else "-"
                raise RuntimeError(
                    f"rgpot needs atom IDs 1..N; LAMMPS holds {natoms} atoms with IDs {low}..{high}"
                )
            self._cached_tags = tags.copy()
            self._cached_index = None if in_order else tags - 1
        index = self._cached_index
        if index is None:
            positions = xu / self.length_per_angstrom if self._scale_length else xu
            ordered = numbers
        else:
            positions = np.empty((natoms, 3), dtype=float)
            positions[index] = xu / self.length_per_angstrom if self._scale_length else xu
            ordered = np.empty(natoms, dtype=np.int32)
            ordered[index] = numbers
        if self._open_cell:
            native_rows = np.zeros((3, 3), dtype=float)
        elif self._scale_length:
            native_rows = np.ascontiguousarray(rows / self.length_per_angstrom)
        else:
            native_rows = rows
        # LAMMPS' restricted triclinic cell is lower triangular, so its
        # determinant is the product of the diagonal.
        volume = abs(float(native_rows[0, 0] * native_rows[1, 1] * native_rows[2, 2]))

        energy, forces, stress = self._raw(
            positions,
            ordered,
            native_rows,
            self.periodic and self.virial != "none",
        )
        if not self.periodic or self.virial == "none":
            virial = np.zeros((3, 3))
        elif stress is None:
            raise RuntimeError(
                f"{type(self.potential).__name__} lacks analytic stress on a periodic LAMMPS box"
            )
        else:
            virial = -volume * stress

        if index is not None:
            forces = forces[index]
        if self._scale_energy or self._scale_length:
            forces = forces * self._force_factor
        if self._scale_energy:
            return energy * self.energy_per_ev, forces, virial * self.energy_per_ev
        return energy, forces, virial

    def _collective_problem(self, error: BaseException | None, phase: str) -> str | None:
        comm = self._comm
        assert comm is not None
        successes = comm.allreduce(int(error is None))
        if successes == self._size:
            return None
        report = None if error is None else _exception_text(error)
        reports = comm.gather(report, root=0)
        problem: str | None = None
        if self._root:
            assert reports is not None
            for rank, item in enumerate(reports):
                if item is not None:
                    problem = f"rank {rank} failed while {phase}: {item}"
                    break
            assert problem is not None
        broadcast = comm.bcast(problem, root=0)
        if broadcast is not None and not isinstance(broadcast, str):
            raise TypeError("MPI broadcast returned a non-string error report")
        return broadcast

    def _step(self, nlocal: int, tag: Any, x: Any, f: Any) -> None:
        lmp: Any = self._lmp
        local_error: BaseException | None = None
        rows = np.zeros((3, 3), dtype=float)
        tags = np.empty(0, dtype=np.int64)
        numbers = np.empty(0, dtype=np.int32)
        xu = np.empty((0, 3), dtype=float)
        try:
            if lmp is None:
                raise RuntimeError("FixExternal is closed")
            boxlo, boxhi, xy, yz, xz = lmp.extract_box()[:5]
            rows = box_rows(boxlo, boxhi, xy, yz, xz)
            tags = np.asarray(tag[:nlocal], dtype=np.int64)
            types = np.asarray(lmp.numpy.extract_atom("type")[:nlocal], dtype=np.int64)
            numbers = self.type_numbers[types - 1]
            xu = self._unwrapped(lmp, nlocal, x, rows)
        except BaseException as exc:
            local_error = exc

        if self._comm is None:
            if local_error is not None:
                raise local_error
            energy, forces, virial = self._evaluate(tags, xu, numbers, rows)
        else:
            comm = self._comm
            problem = self._collective_problem(local_error, "preparing local atoms")
            if problem is not None:
                raise _CollectiveError(problem)
            parts = comm.gather((tags, xu, numbers), root=0)
            outcome: tuple[float, np.ndarray] | None = None
            shares: list[Any] | None = None
            caught: BaseException | None = None
            if self._root:
                try:
                    assert parts is not None
                    all_tags = np.concatenate([part[0] for part in parts])
                    energy, ordered, virial = self._evaluate(
                        all_tags,
                        np.concatenate([part[1] for part in parts]),
                        np.concatenate([part[2] for part in parts]),
                        rows,
                    )
                    outcome = (energy, virial)
                    shares = []
                    start = 0
                    for part in parts:
                        stop = start + part[0].size
                        shares.append(ordered[start:stop])
                        start = stop
                except BaseException as exc:
                    caught = exc
            problem = self._collective_problem(caught, "evaluating the potential")
            if problem is not None:
                raise _CollectiveError(problem)
            assert outcome is not None or not self._root
            energy, virial = comm.bcast(outcome, root=0)
            forces = comm.scatter(shares, root=0)

        assert lmp is not None
        f[:nlocal] = forces
        v = virial.tolist()
        lmp.fix_external_set_energy_global(self.fix_id, float(energy))
        lmp.fix_external_set_virial_global(
            self.fix_id,
            [
                v[0][0],
                v[1][1],
                v[2][2],
                0.5 * (v[0][1] + v[1][0]),
                0.5 * (v[0][2] + v[2][0]),
                0.5 * (v[1][2] + v[2][1]),
            ],
        )
        self.energy = float(energy)
        self.evaluations += 1

    def run(self, steps: int, *keywords: str) -> None:
        """Issue ``run`` and re-raise a callback failure in Python."""
        if self._lmp is None:
            raise RuntimeError("FixExternal is closed")
        command = " ".join(["run", str(int(steps)), *keywords])
        try:
            self._lmp.command(command)
        except BaseException as exc:
            if self.error is not None:
                raise self._take_error() from exc
            raise
        if self.error is not None:
            raise self._take_error()

    def _take_error(self) -> BaseException:
        error, self.error = self.error, None
        lmp = self._lmp
        if lmp is not None:
            lmp.set_internal_variable(self._flag, 0.0)
        assert error is not None
        return error

    def close(self) -> None:
        """Remove the fixes and callback, then release the LAMMPS object."""
        lmp = self._lmp
        if lmp is None:
            return
        if self._halt_registered:
            lmp.command(f"unfix {self.fix_id}_halt")
            self._halt_registered = False
        if self._fix_registered:
            lmp.command(f"unfix {self.fix_id}")
            self._fix_registered = False
        if self._callback_registered:
            callbacks = getattr(lmp, "callback", None)
            if callbacks is not None:
                callbacks.pop(self.fix_id, None)
            self._callback_registered = False
        self._lmp = None

    def __enter__(self) -> FixExternal:
        return self

    def __exit__(self, *_exc: object) -> None:
        self.close()
