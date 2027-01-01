"""In-process ASE calculator over an rgpot potential.

Units are ASE units: energy in eV, forces in eV/Angstrom, stress in
eV/Angstrom^3. Stress is Voigt order ``(xx, yy, zz, yz, xz, xy)`` with
ASE's sign, ``sigma = (1/V) dE/dstrain``. Per-atom ``stresses`` are the
per-atom virials over the same volume and sum to ``stress``.

``free_energy`` equals ``energy``. The classical potentials have no
electronic entropy, so the two results are the same value.

The ASE calculator contract is that of
Hjorth Larsen et al., J. Phys.: Condens. Matter 29, 273002 (2017),
doi:10.1088/1361-648X/aa680e.

``protocol_reentrant`` is True for :meth:`RgpotCalculator.__rg_evaluate__`
only (F5). :meth:`calculate` and ``get_property`` mutate ``self.atoms``
and ``self.results`` and must not run on two threads at once. A bound
kernel keeps one workspace per calling thread (F2), except for a kernel
that shares one instance. :class:`rgpot.XTBDlopen` has a single engine
handle: concurrent calls on one object run one at a time.

The bound kernels are fully periodic. On a cell at least twice the
cutoff wide, each pair contributes its minimum image. On a narrower
face, some kernels sum every image inside the cutoff, and others still
keep one minimum image.

``tile_short_cells`` chooses the call. It defaults to true. The
default turns an ASE geometry into a kernel call that reproduces the
infinite system. ``tile_short_cells`` false does that only for a
kernel that sums every image, not for one that keeps one minimum
image:

- With ``tile_short_cells`` true, a cell whose perpendicular width along
  a periodic axis is not more than twice the kernel cutoff is tiled into
  a supercell that is. The energy is divided by the number of copies,
  and the forces (and per-atom values) of the first copy are returned.
  Stress is intensive and needs no correction.
- With ``tile_short_cells`` false, that short cell is passed through.
  A kernel that sums every image matches the tiled result. A kernel
  that keeps one minimum image does not. A kernel that refuses a short
  cell raises.
- Every periodic flag false is a cluster: the kernel receives a cubic box
  whose side is at least 100 Angstrom and at least the cluster extent
  plus twice the kernel cutoff, so a periodic image cannot enter the
  cutoff. The side is a multiple of 50 Angstrom, so small moves keep the
  box and with it the kernel's neighbour list.
- A mixed periodic flag (a slab or a wire) keeps the periodic cell
  vectors and replaces each non-periodic one with a vector orthogonal to
  them, padded the same way as the cluster box.

Energy and forces of a cluster or a slab do not depend on the caller's
cell along a non-periodic axis. Stress is the virial divided by the
caller's cell volume, which is what ``calculate_numerical_stress``
differentiates. That result exists only when the cell has three nonzero
lattice vectors (``Atoms.cell.rank`` is 3), periodic or not. A shorter
cell omits ``stress`` and ``stresses`` and raises
``PropertyNotImplementedError`` when either was requested, matching
ASE's Lennard-Jones and EMT calculators.
"""

from __future__ import annotations

import itertools
import inspect
import math
import re
from typing import Any, Iterable, Sequence, SupportsFloat, SupportsIndex

import numpy as np
from ase.atoms import Atoms
from ase.calculators.calculator import (
    Calculator,
    PropertyNotImplementedError,
    all_changes,
)
from ase.calculators.singlepoint import SinglePointCalculator

from rgpot.ase._registry import register_calculator as _register_calculator

_ASE_KEYS = {
    "restart",
    "ignore_bad_restart_file",
    "label",
    "atoms",
    "directory",
}

# Calculator parameters. They are not arguments of the potential constructor.
_CALCULATOR_PARAMETERS = {
    "numerical_stress",
    "stress_step",
    "tile_short_cells",
}

# Names that are not derived from a class name. Every bound potential
# class is also reachable by its own name, lower case, with or without
# the "Pot" suffix and with "_", "-", "." and spaces ignored.
_ALIASES = {
    "lennardjones": "LJPot",
    "gromacs": "rgpot_gromacs_potential",
    "openmm": "rgpot_openmm_potential",
}

# These are result types returned by engine factory functions. nanobind
# does not expose constructors for them, so listing their class names as
# accepted kinds would be dishonest.
_FACTORY_ONLY_TYPES = {"LammpsPot", "GromacsPot", "OpenMMPot"}

_FACTORY_DEFAULTS = {
    "rgpot_gromacs_potential": {
        "u0": 1.0,
        "cutoff": 8.0,
        "psi": 1.0,
        "engine_path": "",
    },
    "rgpot_openmm_potential": {
        "u0": 1.0,
        "cutoff": 8.0,
        "psi": 1.0,
        "engine_path": "",
    },
}


def _has_tail_correction(config: object) -> bool:
    if not isinstance(config, dict):
        return False
    if bool(config.get("tail_correction")):
        return True
    children = config.get("children")
    if not isinstance(children, (list, tuple)):
        return False
    return any(_has_tail_correction(child) for child in children)


# Cutoffs, in Angstrom, that the calculator uses for tiling and, unless the
# entry is 0.0, for the open box (``_open_reach``). The table is read before a published ``cutoff``,
# ``native_cutoff`` or ``config()["cutoff"]``, so a listed class keeps this
# entry even when the binding publishes a cutoff. ``MEAMPot`` publishes
# ``cutoff`` (the radial rc) and is listed at 0.0: the kernel sums every
# image itself, and a short cell is not tiled. A cell narrower than twice
# a positive value is tiled for a minimum-image kernel. A 0.0 entry means
# no wider cell is needed: the kernel sums every image itself (D2Pot,
# D4Pot, MEAMPot), is not periodic (D3Pot, MullerBrownPot), has no cutoff
# (WaterHPot), is defined by a single minimum image (D2CpmdPot), or hands
# the geometry to an engine that owns the neighbour search (IPIPot,
# LammpsPot, XTBDlopen). A class in neither this table nor one of the three published
# forms has no known cutoff, and ``_kernel_cutoff`` raises for it.
_KERNEL_CUTOFF_ANGSTROM = {
    "SWPot": 1.8 * 2.0951,
    "StillingerWeberSi": 1.8 * 2.0951,
    "EDIPPot": 3.1213820,
    "LenoskyPot": 4.5,
    "TersoffPot": 3.0,
    "TersoffSiC": 3.0,
    "EAMAlPot": 7.1,
    "FeHePot": 5.4,
    "CuH2Pot": 6.1,
    # Asap wants a cell height of twice 1.1 * 1.045 * the Fermi cutoff.
    # Mg has the widest cutoff of the covered elements, 5.9627, so 6.8542
    # is the bound for every element, with either provider.
    "EMTPot": 6.855,
    "WaterHPot": 0.0,
    "MEAMPot": 0.0,
    "D2Pot": 0.0,
    "D2CpmdPot": 0.0,
    "D3Pot": 0.0,
    "MullerBrownPot": 0.0,
    "XTBDlopen": 0.0,
    "D4Pot": 0.0,
    "IPIPot": 0.0,
    "LammpsPot": 0.0,
}

# GromacsPot and OpenMMPot report ``native_cutoff()`` in nanometres.
_NANOMETRE_IN_ANGSTROM = 10.0

_OPEN_BOX_FLOOR_ANGSTROM = 100.0
# Open box lengths are multiples of this. The kernels keep a neighbour list
# only while the box is the same, so a length that followed the extent of the
# atoms would discard the list at every step.
_OPEN_BOX_STEP_ANGSTROM = 50.0


def _normalise(name: str) -> str:
    return re.sub(r"[\s_\-.]", "", name).lower()


def _potential_factories() -> dict[str, Any]:
    """Kind string -> bound potential constructor, from the compiled module."""
    import rgpot

    found: dict[str, Any] = {}
    for name in dir(rgpot):
        cls = getattr(rgpot, name, None)
        if not isinstance(cls, type) or issubclass(cls, BaseException):
            continue
        if name in _FACTORY_ONLY_TYPES:
            continue
        if not str(getattr(cls, "__module__", "")).startswith("rgpot"):
            continue
        if "__call__" not in vars(cls):
            continue
        key = _normalise(name)
        found.setdefault(key, cls)
        if key.endswith("pot") and len(key) > 3:
            found.setdefault(key[:-3], cls)
    for alias, target in _ALIASES.items():
        factory = getattr(rgpot, target, None)
        if callable(factory):
            found.setdefault(alias, factory)
    return found


def available_kinds() -> list[str]:
    """Kind strings :class:`RgpotCalculator` accepts in this build."""
    return sorted(_potential_factories())


def _init_parameters(factory: Any) -> list[str] | None:
    """Keyword names of the bound constructor, None when unknown."""
    callable_obj = getattr(factory, "__init__", None) if isinstance(factory, type) else factory
    sigs = getattr(callable_obj, "__nb_signature__", None)
    if not sigs:
        return None
    names: set[str] = set()
    for sig in sigs:
        text = str(sig[0])
        inner = text[text.find("(") + 1 : text.rfind(")")]
        for part in inner.split(","):
            match = re.match(r"\s*(\w+)\s*:", part)
            if match:
                names.add(match.group(1))
    return sorted(names)


def _build(factory: Any, params: dict[str, Any]) -> Any:
    accepted = _init_parameters(factory)
    if accepted is not None:
        unknown = sorted(set(params) - set(accepted))
        if unknown:
            raise ValueError(
                f"unknown {factory.__name__} parameters: {unknown}; accepted: {accepted}"
            )
    try:
        return factory(**params)
    except TypeError as err:
        raise ValueError(f"{factory.__name__} rejected parameters {sorted(params)}: {err}") from err


def _resolve_potential(
    potential: Any, params: dict[str, Any]
) -> tuple[Any, tuple[str, dict[str, Any]] | None]:
    """The potential object, and the (class name, parameters) that rebuild it."""
    if not isinstance(potential, str):
        if params:
            raise ValueError("potential parameters are accepted only with a kind string")
        if not (hasattr(potential, "evaluate") or callable(potential)):
            raise TypeError("potential must be an rgpot potential or a kind string")
        return potential, _spec_of(potential)
    factories = _potential_factories()
    factory = factories.get(_normalise(potential))
    if factory is None:
        raise ValueError(
            f"unknown potential kind {potential!r}; this build has {sorted(factories)}"
        )
    full = {**_FACTORY_DEFAULTS.get(factory.__name__, {}), **params}
    return _build(factory, full), (factory.__name__, full)


def _spec_of(potential: Any) -> tuple[str, dict[str, Any]] | None:
    """How to rebuild a bound potential object, None for anything else."""
    import rgpot

    cls = type(potential)
    if cls.__name__ in _FACTORY_ONLY_TYPES:
        return None
    if getattr(rgpot, cls.__name__, None) is not cls:
        return None
    config = getattr(potential, "config", None)
    if callable(config):
        cfg = config()
        accepted = _init_parameters(cls)
        if isinstance(cfg, dict) and accepted is not None and set(cfg).issubset(accepted):
            return cls.__name__, dict(cfg)
    if _init_parameters(cls) == []:
        return cls.__name__, {}
    return None


def _checked_cutoff(name: str, value: Any) -> float:
    cutoff = float(value)
    if not math.isfinite(cutoff) or cutoff < 0.0:
        raise ValueError(
            f"{name} reports the cutoff {cutoff!r}; it must be finite and not negative"
        )
    return cutoff


def _published_cutoff(potential: Any) -> float | None:
    """Cutoff the binding reports, in Angstrom, or None when it reports none."""
    name = type(potential).__name__
    native = getattr(potential, "native_cutoff", None)
    if callable(native):
        raw_native = native()
        if not isinstance(raw_native, (SupportsFloat, SupportsIndex)):
            raise TypeError(f"{name}.native_cutoff() returned {raw_native!r}; expected a number")
        return _checked_cutoff(name, float(raw_native) * _NANOMETRE_IN_ANGSTROM)
    cutoff = getattr(potential, "cutoff", None)
    if cutoff is not None and not callable(cutoff):
        return _checked_cutoff(name, cutoff)
    config = getattr(potential, "config", None)
    if callable(config):
        cfg = config()
        if isinstance(cfg, dict) and cfg.get("cutoff") is not None:
            return _checked_cutoff(name, cfg["cutoff"])
    return None


def _open_reach(potential: Any, cutoff: float) -> float:
    """Distance an open box keeps between periodic images, in Angstrom.

    It is the kernel cutoff. A kernel listed at 0.0 because it sums every
    image itself (D2Pot, MEAMPot) needs no supercell, but in an open box those
    images are not there, so the cutoff it publishes counts. ``ExprPot`` and
    ``SumPot`` say in ``image_cutoff`` how far such a term reaches.
    """
    image_cutoff = getattr(potential, "image_cutoff", None)
    if image_cutoff is not None:
        return _checked_cutoff(type(potential).__name__, image_cutoff)
    return cutoff if cutoff > 0.0 else (_published_cutoff(potential) or 0.0)


def _kernel_cutoff(potential: Any) -> float:
    """Cutoff the supercell has to clear, in Angstrom.

    A class listed in ``_KERNEL_CUTOFF_ANGSTROM`` uses that entry.
    ``MEAMPot`` publishes ``cutoff`` and is still listed at 0.0, so a short
    cell is not tiled. Otherwise the cutoff is ``native_cutoff()`` in
    nanometres, a ``cutoff`` property (``EAMTablePot``, ``ExprPot``,
    ``SumPot``) or ``config()["cutoff"]``. A kernel with none of these
    raises ``ValueError``. Assuming 0 would skip tiling, and a
    minimum-image kernel would then return the wrong energy in a short
    cell, without a message.
    """
    name = type(potential).__name__
    if name in _KERNEL_CUTOFF_ANGSTROM:
        return _checked_cutoff(name, _KERNEL_CUTOFF_ANGSTROM[name])
    published = _published_cutoff(potential)
    if published is not None:
        return published
    raise ValueError(
        f"cannot determine the cutoff of {name}: it has no cutoff property, "
        "native_cutoff() or config()['cutoff'], and no built-in entry. "
        "Without it the calculator cannot tell whether a short periodic "
        "cell should be tiled, so it refuses the potential instead of "
        "assuming 0"
    )


def _caps(potential: Any) -> dict[str, Any]:
    caps = getattr(potential, "caps", None)
    result = caps() if callable(caps) else None
    if isinstance(result, dict):
        return dict(result)
    # IPIPot publishes the stress of its last socket exchange through a
    # separate method. A binding with neither caps() nor stress() has none.
    return {"stress": callable(getattr(potential, "stress", None))}


def _pbc_flags(pbc: Any) -> np.ndarray:
    flags = np.asarray(pbc, dtype=bool).reshape(-1)
    if flags.size == 1:
        flags = np.repeat(flags, 3)
    if flags.size != 3:
        raise ValueError(f"pbc must be one flag or three, got {int(flags.size)}")
    return flags


def _cluster_extent(positions: Any) -> float:
    """Longest cartesian span of the cluster, in Angstrom."""
    pos = np.asarray(positions, dtype=np.float64).reshape(-1, 3)
    if pos.shape[0] == 0:
        return 0.0
    span = np.max(pos, axis=0) - np.min(pos, axis=0)
    return float(np.max(span))


def _open_side(extent: float, cutoff: float) -> float:
    """Box length along a non-periodic direction.

    At least 100 Angstrom and at least the extent plus twice the kernel
    cutoff. It is also longer than twice the extent, so a minimum-image
    kernel does not fold the structure. The length is the next multiple of
    ``_OPEN_BOX_STEP_ANGSTROM``. It depends on this geometry only, so a call
    gives the same result whatever was evaluated before it.
    """
    side = max(_OPEN_BOX_FLOOR_ANGSTROM, extent + 2.0 * float(cutoff))
    if side <= 2.0 * extent:
        side = 2.0 * extent + 2.0 * float(cutoff)
    steps = np.ceil(side / _OPEN_BOX_STEP_ANGSTROM)
    if steps * _OPEN_BOX_STEP_ANGSTROM <= 2.0 * extent:
        steps += 1.0
    return float(steps * _OPEN_BOX_STEP_ANGSTROM)


def _open_box(positions: Any, cutoff: float) -> np.ndarray:
    """Cubic cell for a non-periodic cluster."""
    side = _open_side(_cluster_extent(positions), cutoff)
    return np.eye(3, dtype=np.float64) * side


def _unit(vector: np.ndarray) -> np.ndarray:
    return vector / np.linalg.norm(vector)


def _complement(periodic: np.ndarray, seeds: np.ndarray) -> list[np.ndarray]:
    """Orthonormal directions orthogonal to the periodic cell vectors."""
    if len(periodic) == 2:
        normal = np.cross(periodic[0], periodic[1])
        if np.linalg.norm(normal) <= 1e-12 * np.prod(np.linalg.norm(periodic, axis=1)):
            raise ValueError("periodic cell vectors are parallel")
        return [_unit(normal)]
    axis = _unit(periodic[0])
    candidates = list(seeds) + list(np.eye(3))
    for seed in candidates:
        ortho = seed - np.dot(seed, axis) * axis
        if np.linalg.norm(ortho) > 1e-6 * max(np.linalg.norm(seed), 1.0):
            first = _unit(ortho)
            return [first, np.cross(axis, first)]
    raise ValueError("cannot build directions orthogonal to the periodic axis")


def _mixed_box(
    positions: np.ndarray, cell: np.ndarray, flags: np.ndarray, cutoff: float
) -> np.ndarray:
    """Kernel cell for a slab or a wire.

    The periodic rows are the caller's cell vectors. Each non-periodic row
    is orthogonal to them, so the kernel cell has the same lattice in the
    periodic directions, and long enough that no image comes within the
    cutoff.
    """
    periodic_idx = [i for i in range(3) if flags[i]]
    open_idx = [i for i in range(3) if not flags[i]]
    periodic = cell[periodic_idx]
    if np.any(np.linalg.norm(periodic, axis=1) == 0.0):
        names = [("x", "y", "z")[i] for i in periodic_idx]
        raise ValueError(f"periodic axes {', '.join(names)} need non-zero cell vectors")
    directions = _complement(periodic, cell[open_idx])
    box = np.zeros((3, 3), dtype=np.float64)
    box[periodic_idx] = periodic
    for row, direction in zip(open_idx, directions):
        projected = positions @ direction
        extent = float(np.ptp(projected)) if projected.size else 0.0
        box[row] = _open_side(extent, cutoff) * direction
    if np.linalg.det(box) < 0.0:
        box[open_idx[-1]] *= -1.0
    return box


def _kernel_box(
    positions: np.ndarray, cell: np.ndarray, flags: np.ndarray, cutoff: float
) -> np.ndarray:
    """Row-major cell passed to a fully periodic kernel."""
    if bool(flags.all()):
        return np.ascontiguousarray(cell, dtype=np.float64)
    if not bool(flags.any()):
        return _open_box(positions, cutoff)
    return _mixed_box(positions, cell, flags, cutoff)


# A minimum-image tile above this many images is not allocated.
_MAX_TILE_COPIES = 1048576


def _replicas(box: np.ndarray, flags: np.ndarray, cutoff: float) -> tuple[int, int, int]:
    """Copies along each periodic axis so every width exceeds twice the cutoff.

    A minimum-image kernel sees every neighbour within the cutoff exactly
    once when the perpendicular width of the cell along each axis is more
    than twice the cutoff. A tile larger than ``_MAX_TILE_COPIES`` raises
    ``ValueError`` instead of allocating it.
    """
    if cutoff <= 0.0 or not bool(flags.any()):
        return (1, 1, 1)
    volume = abs(float(np.linalg.det(box)))
    if volume == 0.0:
        raise ValueError("periodic cell has zero volume")
    reps = [1, 1, 1]
    for i in range(3):
        if not flags[i]:
            continue
        j, k = (i + 1) % 3, (i + 2) % 3
        width = volume / float(np.linalg.norm(np.cross(box[j], box[k])))
        if width <= 2.0 * cutoff:
            span = 2.0 * cutoff / width
            if not np.isfinite(span):
                raise ValueError("periodic cell is too small to tile for this cutoff")
            reps[i] = int(np.floor(span)) + 1
    copies = reps[0] * reps[1] * reps[2]
    if copies > _MAX_TILE_COPIES:
        raise ValueError("periodic cell is too small to tile for this cutoff")
    return (reps[0], reps[1], reps[2])


def _tile(
    positions: np.ndarray, numbers: np.ndarray, box: np.ndarray, reps: tuple[int, int, int]
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Supercell whose first len(positions) atoms are the originals."""
    shifts = np.array(
        list(itertools.product(range(reps[0]), range(reps[1]), range(reps[2]))),
        dtype=np.float64,
    )
    offsets = shifts @ box
    tiled = (positions[None, :, :] + offsets[:, None, :]).reshape(-1, 3)
    tiled_numbers = np.tile(numbers, len(shifts))
    super_box = box * np.asarray(reps, dtype=np.float64)[:, None]
    return (
        np.ascontiguousarray(tiled),
        np.ascontiguousarray(tiled_numbers, dtype=np.int32),
        np.ascontiguousarray(super_box),
    )


def _cell_volume(cell: Any) -> float:
    """Absolute volume of a 3x3 cell. A singular cell has volume 0."""
    matrix = np.asarray(cell, dtype=np.float64).reshape(3, 3)
    return float(abs(np.linalg.det(matrix)))


def _voigt(stress: np.ndarray) -> np.ndarray:
    """Row-major 3x3 Cauchy stress to ASE Voigt (xx, yy, zz, yz, xz, xy)."""
    s = np.asarray(stress, dtype=np.float64).reshape(3, 3)
    return np.ascontiguousarray(
        [s[0, 0], s[1, 1], s[2, 2], s[1, 2], s[0, 2], s[0, 1]],
        dtype=np.float64,
    )


def _as_f64(array: Any, what: str) -> np.ndarray:
    out = np.ascontiguousarray(np.asarray(array, dtype=np.float64))
    if out.dtype != np.float64:
        raise TypeError(f"{what} must be float64")
    return out


# What rgpot has for a periodic cell where a kernel refuses one.
_PERIODIC_ALTERNATIVE = {
    "XTBDlopen": (
        ", or evaluate GFN1-xTB or GFN2-xTB on the periodic cell with a potserv "
        "that has tblite (potserv <port> TBLiteGFN1 or TBLiteGFN2) and "
        "RgpotRpcCalculator"
    ),
}


class _Geometry:
    """One ASE structure as the kernel sees it."""

    __slots__ = (
        "positions",
        "numbers",
        "box",
        "n_atoms",
        "copies",
        "volume",
        "_stress_scale",
    )

    def __init__(
        self,
        positions: Any,
        numbers: Any,
        cell: Any,
        pbc: Any,
        cutoff: float,
        kernel_periodic: bool,
        tail_correction: bool,
        name: str,
        open_reach: float,
        tile_short_cells: bool = True,
        cell_optional: bool = False,
        want_stress: bool = False,
    ) -> None:
        pos = _as_f64(positions, "positions").reshape(-1, 3)
        num = np.ascontiguousarray(np.asarray(numbers, dtype=np.int32))
        user_cell = np.asarray(cell, dtype=np.float64).reshape(3, 3)
        flags = _pbc_flags(pbc)
        if not kernel_periodic and bool(flags.any()):
            other = _PERIODIC_ALTERNATIVE.get(name, "")
            raise ValueError(f"{name} has no periodic boundaries; set pbc=False{other}")
        if tail_correction and not bool(flags.all()):
            raise ValueError(
                f"{name} with tail_correction=True requires 3D periodic "
                "boundary conditions (pbc=True)"
            )
        if cell_optional and not bool(flags.any()) and not want_stress:
            box = np.zeros((3, 3), dtype=np.float64)
        else:
            box = _kernel_box(pos, user_cell, flags, open_reach)
        user_volume = _cell_volume(user_cell)
        self.volume = user_volume if user_volume > 0.0 else _cell_volume(box)
        self.n_atoms = int(pos.shape[0])
        # Default tiling keeps the supercell a minimum-image kernel needs.
        # A kernel that sums every image can take the cell as given.
        tile = bool(tile_short_cells) and kernel_periodic
        reps = _replicas(box, flags, cutoff) if tile else (1, 1, 1)
        self.copies = reps[0] * reps[1] * reps[2]
        if self.copies > 1:
            pos, num, box = _tile(pos, num, box, reps)
        self.positions = pos
        self.numbers = num
        self.box = np.ascontiguousarray(box)
        # Kernel stress is -W / V(kernel cell); ASE's is -W / V(caller).
        # A periodic kernel cell is copies times the caller's cell.
        if bool(flags.all()) or self.volume == 0.0:
            self._stress_scale = 1.0
        else:
            self._stress_scale = _cell_volume(self.box) / (self.copies * self.volume)

    def finish(self, raw: dict[str, Any]) -> dict[str, Any]:
        n = self.n_atoms
        energy = float(raw["energy"])
        forces = np.asarray(raw["forces"], dtype=np.float64)
        if self.copies > 1:
            energy /= self.copies
            forces = forces[:n]
        forces = np.ascontiguousarray(forces)
        out: dict[str, Any] = {
            "energy": energy,
            "free_energy": energy,
            "forces": forces,
        }
        stress = raw.get("stress")
        if stress is not None:
            voigt = _voigt(stress)
            if self._stress_scale != 1.0:
                voigt = voigt * self._stress_scale
            out["stress"] = voigt
        energies = raw.get("energies")
        if energies is not None:
            out["energies"] = np.ascontiguousarray(np.asarray(energies, dtype=np.float64)[:n])
        virials = raw.get("virials")
        if virials is not None:
            out["stresses"] = np.ascontiguousarray(
                -np.asarray(virials, dtype=np.float64)[:n] / self.volume
            )
        return out


def _call(
    potential: Any,
    positions: np.ndarray,
    numbers: np.ndarray,
    box: np.ndarray,
    *,
    compute_stress: bool = False,
) -> dict[str, Any]:
    evaluate = getattr(potential, "evaluate", None)
    if evaluate is not None:
        if compute_stress and _supports_compute_stress(evaluate):
            return evaluate(positions, numbers, box, compute_stress=True)
        return evaluate(positions, numbers, box)
    energy, forces, _variance = potential(positions, numbers, box)
    stress = getattr(potential, "stress", None)
    return {
        "energy": energy,
        "forces": forces,
        "stress": stress() if callable(stress) else None,
    }


def _supports_compute_stress(callable_obj: Any) -> bool:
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


class RgpotCalculator(Calculator):
    """ASE calculator that evaluates an rgpot potential in process.

    Parameters
    ----------
    potential:
        An rgpot potential object, or a kind string naming any potential
        class of this build (``"lj"``, ``"morse"``, ``"qsc"``, ``"eam_al"``,
        ``"sw"``, ...; :func:`available_kinds` lists them). Keyword arguments
        that are not ASE calculator arguments are the constructor arguments of
        that class (``u0``, ``cutoff``, ``psi``, ``switch_width``, ``tail_correction`` for LJ;
        ``De``, ``a``, ``re``, ``cutoff``, ``switch_width`` for Morse;
        ``cutoff``, ``verlet_skin``, ``periodic``, ``stress`` for QSC).
    numerical_stress:
        For a potential whose kernel writes no stress, add ``stress``
        from a central difference of the energy under six cell strains
        of ``stress_step``. Off by default: each stress then costs twelve
        energy calls. Both are calculator parameters
        (``default_parameters``, ``set`` and ``todict``). ``set`` does
        not forward them to the potential constructor.
    tile_short_cells:
        When true (the default), tile a periodic cell whose perpendicular
        width is not more than twice the kernel cutoff. When false, pass
        that cell to the kernel. A kernel that sums every image matches
        the tiled energy and forces. A kernel that keeps one minimum
        image does not. The cutoff is the potential's, not an ASE default.
        This is a calculator parameter, like ``numerical_stress``.
    """

    # Keep ASE's fallback on the class. Storing a bound method on the
    # instance retains the native potential and its RocksDB writer lock.
    if not hasattr(Calculator, "get_spin_polarized") and hasattr(
        Calculator, "_deprecated_get_spin_polarized"
    ):
        get_spin_polarized = Calculator._deprecated_get_spin_polarized

    implemented_properties = ["energy", "free_energy", "forces"]
    default_parameters = {
        "numerical_stress": False,
        "stress_step": 1e-6,
        "tile_short_cells": True,
    }
    # The pure protocol may run concurrently. calculate() writes
    # self.atoms and self.results, so this name is not "calculate is
    # reentrant".
    protocol_reentrant = True

    def _get_name(self) -> str:
        """Name ``ase.db`` stores. Matches :func:`register_calculator`."""
        return "rgpot"

    def __init__(
        self,
        potential: Any,
        *,
        numerical_stress: bool = False,
        stress_step: float = 1e-6,
        tile_short_cells: bool = True,
        **kwargs: Any,
    ) -> None:
        pot_kw = {k: v for k, v in kwargs.items() if k not in _ASE_KEYS}
        ase_kw = {k: v for k, v in kwargs.items() if k in _ASE_KEYS}
        self._potential, self._spec = _resolve_potential(potential, pot_kw)
        self._numerical_stress = bool(numerical_stress)
        self._stress_step = float(stress_step)
        self._tile_short_cells = bool(tile_short_cells)
        Calculator.__init__(self, **ase_kw)
        if self.parameters is not None:
            if self._spec is not None:
                self.parameters.update(self._spec[1])
                self.parameters["potential"] = self._spec[0]
            # Constructor values win over default_parameters. Kept after the
            # potential spec so a config key cannot hide them.
            self.parameters["numerical_stress"] = self._numerical_stress
            self.parameters["stress_step"] = self._stress_step
            self.parameters["tile_short_cells"] = self._tile_short_cells
        self._configure()

    def _configure(self) -> None:
        pot = self._potential
        self._cutoff = _kernel_cutoff(pot)
        self._open_reach = _open_reach(pot, self._cutoff)
        self._caps = _caps(pot)
        self._kernel_periodic = bool(self._caps.get("periodic", True))
        self._cell_optional = bool(self._caps.get("cell_optional", False))
        cfg = pot.config() if callable(getattr(pot, "config", None)) else {}
        self._tail_correction = _has_tail_correction(cfg)
        self._name = type(pot).__name__
        self._analytic_stress = bool(self._caps.get("stress"))
        self._per_atom = callable(getattr(pot, "evaluate_per_atom", None))
        props = ["energy", "free_energy", "forces"]
        if self._analytic_stress or self._numerical_stress:
            props.append("stress")
        if self._per_atom:
            props.append("energies")
            if self._analytic_stress:
                props.append("stresses")
        self.implemented_properties = props

    @property
    def potential(self) -> Any:
        """The rgpot potential this calculator evaluates."""
        return self._potential

    def set(self, **kwargs: Any) -> dict[str, Any]:
        """ASE ``set``. A changed potential parameter rebuilds the potential.

        ``numerical_stress``, ``stress_step`` and ``tile_short_cells`` stay
        on the calculator.
        """
        if "numerical_stress" in kwargs:
            kwargs["numerical_stress"] = bool(kwargs["numerical_stress"])
        if "stress_step" in kwargs:
            kwargs["stress_step"] = float(kwargs["stress_step"])
        if "tile_short_cells" in kwargs:
            kwargs["tile_short_cells"] = bool(kwargs["tile_short_cells"])
        pot_kw = {
            key: value
            for key, value in kwargs.items()
            if key not in _ASE_KEYS and key not in _CALCULATOR_PARAMETERS
        }
        if pot_kw and self._spec is None:
            raise ValueError(
                "potential parameters can be set only on a calculator built "
                "from a kind string or a bound potential"
            )
        if "potential" in pot_kw:
            raise ValueError("build a new calculator to change the potential kind")
        changed = Calculator.set(self, **kwargs)
        if (
            "numerical_stress" in changed
            or "stress_step" in changed
            or "tile_short_cells" in changed
        ):
            parameters = self.parameters
            if parameters is None:
                raise TypeError("calculator parameters are unset")
            self._numerical_stress = bool(parameters["numerical_stress"])
            self._stress_step = float(parameters["stress_step"])
            self._tile_short_cells = bool(parameters["tile_short_cells"])
            self._configure()
            self.reset()
        if pot_kw and any(k in changed for k in pot_kw):
            assert self._spec is not None
            name, params = self._spec
            params = {**params, **pot_kw}
            import rgpot

            self._potential = _build(getattr(rgpot, name), params)
            self._spec = (name, params)
            self._configure()
            self.reset()
        return changed

    def __getstate__(self) -> dict[str, Any]:
        """Pickle and deepcopy rebuild the potential from its parameters."""
        if self._spec is None:
            raise TypeError(
                f"cannot pickle a calculator over {self._name}: build it from "
                "a kind string or a bound rgpot potential"
            )
        if self._name == "IPIPot":
            raise TypeError(
                "cannot pickle a calculator over IPIPot: the potential owns "
                "a live socket; construct a new calculator with the address"
            )
        state = self.__dict__.copy()
        del state["_potential"]
        return state

    def __setstate__(self, state: dict[str, Any]) -> None:
        import rgpot

        vars(self).update(state)
        if not hasattr(self, "_tile_short_cells"):
            self._tile_short_cells = True
        if self.parameters is not None and "tile_short_cells" not in self.parameters:
            self.parameters["tile_short_cells"] = self._tile_short_cells
        assert self._spec is not None
        name, params = self._spec
        self._potential = _build(getattr(rgpot, name), params)
        self._configure()

    def calculate(
        self,
        atoms: Atoms | None = None,
        properties: Sequence[str] | None = None,
        system_changes: Any = all_changes,
    ) -> None:
        """Fill ``self.results``. ``free_energy`` equals ``energy``.

        A missing ``properties`` list means every implemented property,
        as in ASE's Lennard-Jones calculator. ``stress`` and ``stresses``
        are added only when the cell rank is 3. ``get_property`` still
        passes only the name it was asked for, so an energy request does
        not add per-atom or numerical stress work. A request for
        ``stresses`` asks for the virial the same way a request for
        ``stress`` does.

        Results are replaced on every call. An empty ``system_changes``
        list must not keep a key this call did not produce.

        ``stress`` and ``stresses`` are omitted when the cell has fewer
        than three nonzero lattice vectors. Requesting either then raises
        ``PropertyNotImplementedError``.
        """
        if properties is None:
            # Stress joins the default list only for a three-vector cell.
            # An explicit request still reaches the rank check below.
            system = atoms if atoms is not None else self.atoms
            rank = int(system.cell.rank) if system is not None else 0
            properties = [
                name
                for name in self.implemented_properties
                if rank == 3 or name not in {"stress", "stresses"}
            ]
        Calculator.calculate(self, atoms, properties, system_changes)
        assert self.atoms is not None
        wanted = set(properties)
        per_atom = self._per_atom and bool(wanted & {"energies", "stresses"})
        evaluated = self.__rg_evaluate__(
            self.atoms.positions,
            self.atoms.numbers,
            self.atoms.cell.array,
            self.atoms.pbc,
            per_atom=per_atom,
            compute_stress=(bool({"stress", "stresses"} & wanted) and self._analytic_stress),
        )
        if int(self.atoms.cell.rank) != 3:
            # ASE reports stress only for a three-vector cell. A padded
            # kernel box is not that cell, so drop its virial.
            evaluated.pop("stress", None)
            evaluated.pop("stresses", None)
            self.results = evaluated
            if {"stress", "stresses"} & wanted:
                raise PropertyNotImplementedError(
                    "stress requires a cell with three nonzero lattice vectors"
                )
            return
        if "stress" not in evaluated and self._numerical_stress and "stress" in wanted:
            evaluated["stress"] = self._finite_difference_stress(self.atoms)
        self.results = evaluated

    def __rg_evaluate__(
        self,
        positions: Any,
        numbers: Any,
        cell: Any,
        pbc: Any,
        *,
        per_atom: bool = False,
        compute_stress: bool = False,
    ) -> dict[str, Any]:
        """Pure evaluation. Does not read or write ``self`` state (F5).

        Returns energy (eV), free_energy (equal to energy), forces
        (eV/Angstrom, shape (N, 3)), and stress in ASE Voigt order when
        the potential reports it. ``per_atom=True`` on a potential with
        ``evaluate_per_atom`` adds ``energies`` (N,) and, when the call
        asks for the virial, ``stresses`` (N, 6). A call that can skip
        the virial does not return a zero ``stresses`` array.
        """
        geom = self._geometry(
            positions, numbers, cell, pbc, want_stress=compute_stress
        )
        if per_atom and self._per_atom:
            evaluate_per_atom = self._potential.evaluate_per_atom
            asked = compute_stress and _supports_compute_stress(evaluate_per_atom)
            if asked:
                raw = self._potential.evaluate_per_atom(
                    geom.positions,
                    geom.numbers,
                    geom.box,
                    compute_stress=True,
                )
            else:
                raw = self._potential.evaluate_per_atom(geom.positions, geom.numbers, geom.box)
            out = geom.finish(raw)
            if not asked and _supports_compute_stress(evaluate_per_atom):
                out.pop("stresses", None)
            return out
        raw = _call(
            self._potential,
            geom.positions,
            geom.numbers,
            geom.box,
            compute_stress=compute_stress,
        )
        return geom.finish(raw)

    def _geometry(
        self,
        positions: Any,
        numbers: Any,
        cell: Any,
        pbc: Any,
        *,
        want_stress: bool = False,
    ) -> _Geometry:
        return _Geometry(
            positions,
            numbers,
            cell,
            pbc,
            self._cutoff,
            self._kernel_periodic,
            self._tail_correction,
            self._name,
            self._open_reach,
            tile_short_cells=self._tile_short_cells,
            cell_optional=self._cell_optional,
            want_stress=want_stress,
        )

    def _finite_difference_stress(self, atoms: Atoms) -> np.ndarray:
        """Central difference of the energy under cell strain, ASE Voigt."""
        if int(atoms.cell.rank) != 3:
            raise PropertyNotImplementedError(
                "stress requires a cell with three nonzero lattice vectors"
            )
        cell = np.asarray(atoms.cell.array, dtype=np.float64)
        volume = _cell_volume(cell)
        if volume == 0.0:
            raise ValueError("numerical stress needs a cell with non-zero volume")
        positions = np.asarray(atoms.positions, dtype=np.float64)
        numbers, pbc = atoms.numbers, atoms.pbc
        step = self._stress_step

        def energy(strain: np.ndarray) -> float:
            deform = np.eye(3) + strain
            row = self.__rg_evaluate__(positions @ deform, numbers, cell @ deform, pbc)
            return float(row["energy"])

        # A symmetric shear strain d puts d in both (i, j) and (j, i), so
        # it moves the energy by 2 V sigma_ij d, against V sigma_ii d on
        # the diagonal.
        stress = np.zeros((3, 3))
        for i in range(3):
            for j in range(i, 3):
                strain = np.zeros((3, 3))
                strain[i, j] = strain[j, i] = step
                denominator = (2.0 if i == j else 4.0) * step * volume
                value = (energy(strain) - energy(-strain)) / denominator
                stress[i, j] = stress[j, i] = value
        return _voigt(stress)

    def get_hessian(self, atoms: Atoms) -> np.ndarray:
        """Analytic Hessian, shape (3N, 3N).

        Raises NotImplementedError. No bound potential reports an analytic
        Hessian.
        """
        del atoms
        raise NotImplementedError(f"{self._name} has no analytic Hessian")

    def calculate_many(
        self,
        frames: Iterable[Atoms],
        properties: Sequence[str] = ("energy", "forces"),
        *,
        attach: bool = False,
        threads: int = 0,
    ) -> list[dict[str, Any]]:
        """Evaluate many structures in one detached batch.

        Results match N single :meth:`calculate` calls, bit for bit, for
        energy and forces. A cell with fewer than three nonzero lattice
        vectors omits stress. Requesting stress or stresses for that cell
        raises ``PropertyNotImplementedError``, as :meth:`calculate` does.
        Inputs are not mutated. ``attach=True`` writes a
        :class:`~ase.calculators.singlepoint.SinglePointCalculator` onto
        each :class:`~ase.Atoms`.

        ``threads`` is the BatchEvaluator worker count. 0 selects the
        hardware concurrency. The worker count is not part of the result.
        """
        wanted = tuple(properties)
        frames_list = list(frames)
        # Read the arrays ASE stores. get_positions copies, and that copy
        # was comparable to an EAM evaluation of Pt7. The C++ batch copies
        # into BatchInput before it detaches, so the Atoms objects are not
        # mutated and are not read again.
        geoms = [
            self._geometry(
                atoms.positions,
                atoms.numbers,
                atoms.cell.array,
                atoms.pbc,
                want_stress=(
                    "stress" in wanted
                    and self._analytic_stress
                    and int(atoms.cell.rank) == 3
                ),
            )
            for atoms in frames_list
        ]
        batch = getattr(self._potential, "evaluate_batch", None)
        if batch is not None:
            raw_rows = batch(
                [g.positions for g in geoms],
                [g.numbers for g in geoms],
                [g.box for g in geoms],
                int(threads),
            )
        else:
            raw_rows = [_call(self._potential, g.positions, g.numbers, g.box) for g in geoms]
        rows: list[dict[str, Any]] = []
        for atoms, geom, raw in zip(frames_list, geoms, raw_rows):
            done = geom.finish({"energy": raw["energy"], "forces": raw["forces"]})
            row: dict[str, Any] = {}
            if "energy" in wanted or "free_energy" in wanted:
                row["energy"] = done["energy"]
                row["free_energy"] = done["energy"]
            if "forces" in wanted:
                row["forces"] = done["forces"]
            if int(atoms.cell.rank) != 3:
                # Same gate as calculate. The padded kernel box is not the
                # caller's cell, so its virial is not an ASE stress.
                if "stress" in wanted or "stresses" in wanted:
                    raise PropertyNotImplementedError(
                        "stress requires a cell with three nonzero lattice vectors"
                    )
            elif "stress" in wanted and self._analytic_stress:
                # BatchEvaluator returns energy and forces. Stress comes
                # from the same kernel on the copied geometry.
                stress_eval = _call(
                    self._potential,
                    geom.positions,
                    geom.numbers,
                    geom.box,
                    compute_stress=True,
                )
                stressed = geom.finish(stress_eval)
                if "stress" in stressed:
                    row["stress"] = stressed["stress"]
            rows.append(row)
            if attach:
                spc_kw = {key: row[key] for key in ("energy", "forces", "stress") if key in row}
                atoms.calc = SinglePointCalculator(atoms, **spc_kw)
        return rows


_register_calculator("rgpot", RgpotCalculator)
