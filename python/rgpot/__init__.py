"""rgpot: potential energy surfaces for atomistic simulation.

Positions and cells are in Angstrom, energies in eV and forces in eV/Angstrom.
Names that depend on a build option (``D3Pot``, ``D4Pot``, ``ExprPot``,
``XcKernel``, ``PotentialCache``, the Fortran potentials and others) are
``None`` when the build left them out; the ``has_*`` flags say which parts
were compiled.

Metatomic models run through an engine library opened with ``dlopen``.
``default_metatomic_engine_path`` looks for a bundled engine under
``rgpot/lib/torch-X.Y/`` for the installed torch, then under any other
``torch-X.Y`` directory, then in legacy layouts, then for the file named by ``RGPOT_METATOMIC_ENGINE`` or ``METATOMIC_ENGINE``.
Wheels bundle engines for torch 2.7 and newer.
"""

from __future__ import annotations

import os
import typing
from pathlib import Path

import rgpot._core as _core

if typing.TYPE_CHECKING:
    from . import ase as ase
    from . import lammps as lammps

__version__: str = str(getattr(_core, "__version__", "0"))
LJPot = _core.LJPot
EMTPot = _core.EMTPot
MEAMPot = _core.MEAMPot
rgpot_lammps_potential = _core.rgpot_lammps_potential
rgpot_gromacs_potential = _core.rgpot_gromacs_potential
rgpot_openmm_potential = _core.rgpot_openmm_potential
LammpsPot = _core.LammpsPot
GromacsPot = _core.GromacsPot
OpenMMPot = _core.OpenMMPot
LJClusterPot = _core.LJClusterPot
MorsePot = _core.MorsePot
D2Pot = _core.D2Pot
D2CpmdPot = _core.D2CpmdPot
SumPot = _core.SumPot
MullerBrownPot = _core.MullerBrownPot
QSCPot = _core.QSCPot
NumericalError = _core.NumericalError
atomic_number = _core.atomic_number
unit_conversion_factor = _core.unit_conversion_factor
evaluate_lj = _core.evaluate_lj
neighbor_list = _core.neighbor_list
FreeAtomsMap = _core.FreeAtomsMap
FrozenAtomsMap = _core.FrozenAtomsMap
RigidBody = _core.RigidBody
RigidBodiesMap = _core.RigidBodiesMap
VariableCellMap = _core.VariableCellMap
XTBDlopen = _core.XTBDlopen
SccNotConverged = _core.SccNotConverged
EVAL_SCC_RESCUED = _core.EVAL_SCC_RESCUED
EVAL_SCC_RETRIED = _core.EVAL_SCC_RETRIED
EVAL_CACHED = _core.EVAL_CACHED
has_cache = _core.has_cache
has_dftd3 = _core.has_dftd3
has_dftd4 = _core.has_dftd4
has_expr = _core.has_expr
has_eam_table = _core.has_eam_table
has_fortran_pots = _core.has_fortran_pots
has_metatomic_dlopen = _core.has_metatomic_dlopen
has_xckernel = _core.has_xckernel
has_ipi = _core.has_ipi

# Absent when the matching meson flag was off. getattr keeps import rgpot
# working for a reduced build and for the full wheel.
evaluate_metatomic_dlopen: typing.Any = getattr(
    _core, "evaluate_metatomic_dlopen", None
)
PotentialCache: typing.Any = getattr(_core, "PotentialCache", None)
D3Pot: typing.Any = getattr(_core, "D3Pot", None)
D4Pot: typing.Any = getattr(_core, "D4Pot", None)
ExprPot: typing.Any = getattr(_core, "ExprPot", None)
XcKernel: typing.Any = getattr(_core, "XcKernel", None)
StillingerWeberSi: typing.Any = getattr(_core, "StillingerWeberSi", None)
TersoffSiC: typing.Any = getattr(_core, "TersoffSiC", None)
SWPot: typing.Any = getattr(_core, "SWPot", None)
EDIPPot: typing.Any = getattr(_core, "EDIPPot", None)
LenoskyPot: typing.Any = getattr(_core, "LenoskyPot", None)
TersoffPot: typing.Any = getattr(_core, "TersoffPot", None)
EAMAlPot: typing.Any = getattr(_core, "EAMAlPot", None)
EAMTablePot: typing.Any = getattr(_core, "EAMTablePot", None)
FeHePot: typing.Any = getattr(_core, "FeHePot", None)
CuH2Pot: typing.Any = getattr(_core, "CuH2Pot", None)
WaterHPot: typing.Any = getattr(_core, "WaterHPot", None)

try:
    from rgpot._core import IPIPot
except ImportError:  # compiled without -DRGPOT_HAS_IPI
    IPIPot = None  # type: ignore[misc, assignment]


from rgpot._citations import (
    enable_atexit_citations as _enable_atexit_citations,
    format_bibtex as citation_bibtex,
    please_cite as _please_cite,
)

_enable_atexit_citations()


def _torch_major() -> str | None:
    """Return installed torch X.Y, or None if torch is not importable."""
    try:
        import torch  # pyright: ignore[reportMissingImports]

        v = torch.__version__.split("+", 1)[0]
        parts = v.split(".")
        return f"{parts[0]}.{parts[1]}"
    except Exception:
        return None


def default_metatomic_engine_path() -> str | None:
    """Return the path of a Metatomic engine library, or None.

    Bundled engines for the installed torch come first, then any bundled
    engine, then legacy layouts, then the file named by
    ``RGPOT_METATOMIC_ENGINE`` or ``METATOMIC_ENGINE`` if it exists.
    """
    here = Path(__file__).resolve().parent
    maj = _torch_major()
    candidates: list[Path] = []
    # Multi-ABI layout first (rgpot/lib/torch-X.Y/) — preferred product path
    if maj:
        candidates.append(here / "lib" / f"torch-{maj}" / "librgpot_metatomic_engine.so")
        candidates.append(here / "lib" / f"torch-{maj}" / "libmetatomic_engine.so")
    lib_root = here / "lib"
    if lib_root.is_dir():
        for d in sorted(lib_root.glob("torch-*")):
            candidates.append(d / "librgpot_metatomic_engine.so")
            candidates.append(d / "libmetatomic_engine.so")
    # Legacy single-engine layouts (last resort). The librgpot_ name is the
    # engine. libmetatomic_engine.so remains for one release.
    candidates.extend(
        [
            here / "lib" / "librgpot_metatomic_engine.so",
            here / "lib" / "libmetatomic_engine.so",
            here.parent / ".rgpot.mesonpy.libs" / "librgpot_metatomic_engine.so",
            here.parent / ".rgpot.mesonpy.libs" / "libmetatomic_engine.so",
            here / "librgpot_metatomic_engine.so",
            here / "libmetatomic_engine.so",
        ]
    )

    for c in candidates:
        if c.is_file():
            return str(c)

    env = os.environ.get("RGPOT_METATOMIC_ENGINE") or os.environ.get(
        "METATOMIC_ENGINE"
    )
    if env and Path(env).is_file():
        return env
    return None


def available_metatomic_engine_abis() -> list[str]:
    """List torch-X.Y majors for which a bundled engine is present.

    PyPI wheels ship engines for torch 2.7+ (see package README).
    """
    here = Path(__file__).resolve().parent / "lib"
    out: list[str] = []
    if not here.is_dir():
        return out
    for d in sorted(here.glob("torch-*")):
        if (d / "librgpot_metatomic_engine.so").is_file() or (
            d / "libmetatomic_engine.so"
        ).is_file():
            out.append(d.name.removeprefix("torch-"))
    return out


def __getattr__(name: str) -> typing.Any:
    """Lazy frontend exports."""
    if name in {"ase", "lammps"}:
        import importlib

        module = importlib.import_module(f"rgpot.{name}")
        globals()[name] = module
        return module
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")


def __dir__() -> list[str]:
    return sorted(set(globals()) | {"ase", "lammps"})


def evaluate_metatomic(
    positions: typing.Any,
    atom_types: typing.Any,
    box: typing.Any,
    *,
    model_path: str,
    engine_path: str | None = None,
    device: str = "cpu",
) -> typing.Any:
    """Evaluate a Metatomic model through the dlopen engine.

    The frontend is part of every build. The engine library is opened
    at runtime.
    """
    # Load torch via the Python extension first so the engine's DT_NEEDED
    # libtorch resolves to the same process image (avoids dual-load races).
    try:
        import torch  # noqa: F401  # pyright: ignore[reportMissingImports]
    except ImportError:
        pass
    if evaluate_metatomic_dlopen is None:
        raise RuntimeError("this build has no MetatomicDlopen frontend")
    eng = engine_path or default_metatomic_engine_path() or ""
    _please_cite("metatomic")
    return evaluate_metatomic_dlopen(
        positions, atom_types, box, model_path, eng, device
    )


__all__ = [
    "LJPot",
    "EMTPot",
    "MEAMPot",
    "LJClusterPot",
    "MorsePot",
    "D2Pot",
    "D2CpmdPot",
    "SumPot",
    "MullerBrownPot",
    "QSCPot",
    "LammpsPot",
    "GromacsPot",
    "OpenMMPot",
    "rgpot_lammps_potential",
    "rgpot_gromacs_potential",
    "rgpot_openmm_potential",
    "NumericalError",
    "atomic_number",
    "unit_conversion_factor",
    "StillingerWeberSi",
    "TersoffSiC",
    "D3Pot",
    "D4Pot",
    "ExprPot",
    "IPIPot",
    "XcKernel",
    "PotentialCache",
    "SWPot",
    "EDIPPot",
    "LenoskyPot",
    "TersoffPot",
    "EAMAlPot",
    "EAMTablePot",
    "FeHePot",
    "CuH2Pot",
    "WaterHPot",
    "evaluate_lj",
    "neighbor_list",
    "FreeAtomsMap",
    "FrozenAtomsMap",
    "RigidBody",
    "RigidBodiesMap",
    "VariableCellMap",
    "XTBDlopen",
    "SccNotConverged",
    "EVAL_SCC_RESCUED",
    "EVAL_SCC_RETRIED",
    "EVAL_CACHED",
    "evaluate_metatomic",
    "evaluate_metatomic_dlopen",
    "default_metatomic_engine_path",
    "available_metatomic_engine_abis",
    "has_metatomic_dlopen",
    "has_cache",
    "has_expr",
    "has_eam_table",
    "has_ipi",
    "has_dftd3",
    "has_dftd4",
    "has_xckernel",
    "has_fortran_pots",
    "ase",
    "lammps",
    "citation_bibtex",
    "__version__",
]
