"""
rgpot Python bindings (nanobind). Classes that need a build option, such as ExprPot, D3Pot, D4Pot, XcKernel and the Fortran kernels, are absent when the build left them out. Evaluations release the interpreter while the kernel runs.
"""

from collections.abc import Sequence
from typing import Annotated, overload

import numpy
from numpy.typing import NDArray


class NumericalError(ArithmeticError):
    pass

has_metatomic_dlopen: bool = True

has_cache: bool = False

has_expr: bool = True

has_dftd3: bool = True

has_dftd4: bool = True

has_xckernel: bool = True

has_fortran_pots: bool = True

has_eam_table: bool = True

has_ipi: bool = True

def atomic_number(symbol: str) -> int:
    """Atomic number of an element symbol."""

def unit_conversion_factor(from_unit: str, to_unit: str) -> float:
    """
    Multiplicative conversion factor between compatible unit expressions. The letter case of a symbol counts: meV is 1e-3 eV, MeV is 1e6 eV. An unknown spelling raises ValueError.
    """

def echo_f64(values: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)]) -> NDArray[numpy.float64]: ...

def evaluate_lj(positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)]) -> tuple: ...

def evaluate_metatomic_dlopen(positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], model_path: str, engine_path: str = '', device: str = 'cpu') -> tuple:
    """
    Evaluate forces through a Metatomic engine opened with dlopen. With an empty engine_path the search is RGPOT_METATOMIC_ENGINE, METATOMIC_ENGINE, libmetatomic_engine.so on the loader path, then the directories in EON_POTENTIALS_PATH and RGPOT_ENGINE_PATH. rgpot.evaluate_metatomic also tries the engines bundled with the package. Each call builds its own frontend.
    """

EVAL_SCC_RESCUED: int = 1

EVAL_SCC_RETRIED: int = 2

EVAL_CACHED: int = 4

class SccNotConverged(RuntimeError):
    pass

class XTBDlopen:
    def __init__(self, engine_path: str = '', method: str = 'GFN2-xTB', accuracy: float = 1.0, electronic_temperature: float = 300.0, max_iterations: int = 250, charge: float = 0.0, uhf: int = 0, scc_rescue: bool = True) -> None:
        """
        GFN-xTB through libxtb_engine opened with dlopen. With an empty engine_path the search is RGPOT_XTB_ENGINE, XTB_ENGINE, the bare soname, then EON_POTENTIALS_PATH and RGPOT_ENGINE_PATH. scc_rescue=False makes an SCC that does not converge raise SccNotConverged instead of retrying with a smeared occupation; an engine too old to switch it off refuses construction.
        """

    def __call__(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)]) -> tuple:
        """
        Energy (eV), forces (eV/Angstrom) and variance. Raises SccNotConverged when the SCC fails and the rescue is off.
        """

    def caps(self) -> dict: ...

    @property
    def last_eval_flags(self) -> int:
        """
        EVAL_* bits of the last successful call, zero after a failed one. EVAL_SCC_RESCUED marks an energy from the smeared-occupation rescue.
        """

    @property
    def last_scc_rescued(self) -> bool:
        """True when the last successful call needed the SCC rescue."""

    @property
    def scc_rescue(self) -> bool:
        """
        Whether the engine retries a nonconverged SCC with a smeared occupation.
        """

    @scc_rescue.setter
    def scc_rescue(self, arg: bool, /) -> None: ...

    @property
    def reports_eval_flags(self) -> bool:
        """
        False for an engine that predates evaluation flags; last_eval_flags is then always zero.
        """

    @property
    def engine_revision(self) -> str:
        """Source revision the engine was built from, empty when it does not say."""

class LJPot:
    def __init__(self, u0: float = 1.0, cutoff: float = 15.0, psi: float = 1.0, switch_width: float = 0.0, tail_correction: bool = False) -> None:
        """
        Shifted 12-6 Lennard-Jones. u0 is the well depth (eV), cutoff and psi are Angstrom. A positive switch_width (Angstrom) replaces the shift with the C^2 quintic switch over [cutoff - switch_width, cutoff]; it must not exceed cutoff. tail_correction adds the continuum long-range correction on a periodic cell and leaves the pair term unshifted.
        """

    def config(self) -> dict: ...

    def caps(self) -> dict: ...

    def __call__(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)]) -> tuple: ...

    def evaluate(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], compute_stress: bool = False) -> dict:
        """
        Energy, forces, variance, and the Cauchy stress when compute_stress is true and the kernel computes one. The kernel runs with the interpreter released.
        """

    def evaluate_per_atom(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], compute_stress: bool = False) -> dict:
        """
        evaluate() plus energies, shape (N,), eV, summing to energy. virials is None unless compute_stress is true. When compute_stress is true, virials has shape (N, 6), eV, Voigt xx yy zz yz xz xy, and its rows sum to -volume * stress. A pair term goes half to each atom. The kernel runs with the interpreter released.
        """

    def evaluate_batch(self, positions: list, atom_types: list, box: list, n_threads: int = 0) -> list:
        """
        One detached BatchEvaluator call. results[i] matches a serial call on inputs[i], bit for bit. n_threads 0 uses the hardware concurrency.
        """

    def hvp(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], direction: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], step: float = 0.0, scheme: str = 'auto') -> Annotated[NDArray[numpy.float64], dict(order='C')]:
        """
        Hessian-vector product H @ direction, shape (N, 3). 'forward' reuses the forces of the last geometry this object evaluated, so k products at one geometry cost k + 1 force calls; 'central' costs 2 a product and is second order in step; 'analytic' uses the kernel's own product and 'ad' its dual-number product; 'exact' is analytic, else ad, and never differences; 'auto' is analytic where the kernel has one, otherwise forward. hvp_resolved() also returns the scheme that ran. step 0 is 1e-3 Angstrom. The kernel runs with the interpreter released.
        """

    def hvp_resolved(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], direction: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], step: float = 0.0, scheme: str = 'auto') -> tuple:
        """
        hvp() as (product, scheme): scheme is the one that ran, so 'auto' reports 'analytic' or 'forward' and 'exact' reports 'analytic' or 'ad'.
        """

    def hessian(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], scheme: str, step: float = 0.0) -> tuple:
        """
        (hessian, scheme): the dense Hessian, shape (3N, 3N), coordinate 3 i + k for axis k of atom i, and the scheme that ran. scheme has no default: 'analytic' and 'ad' use the kernel's closed-form and dual-number Hessians, 'exact' is analytic, else ad, and each is refused when the kernel lacks it; 'central' differences the forces with 6N calls. step 0 is 1e-3 Angstrom. The kernel runs with the interpreter released.
        """

    def hvp_centre(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)]) -> tuple:
        """
        (energy, forces, variance) at the geometry, from the centre that hvp() reuses. A search that needs the centre forces asks here so the forward products that follow make one force call each.
        """

    def invalidate_hvp(self) -> None:
        """Drop the centre hvp() reuses."""

    def hvp_counts(self) -> dict:
        """
        Products, force calls, centre reuses and analytic products of hvp() and hvp_centre() so far.
        """

    def reset_hvp_counts(self) -> None:
        """Zero hvp_counts(). The centre stays."""

    def has_analytic_hvp(self) -> bool:
        """Whether hvp(scheme='auto') uses the kernel's own product."""

    def derivative_caps(self) -> dict:
        """
        Which analytic, dual-number and finite-difference schemes hvp() and hessian() have here, with the force calls of the differenced ones.
        """

    def derivative_counts(self) -> dict:
        """
        Products and Hessians by the scheme that ran, and the force calls of central Hessians, so far. reset_hvp_counts() zeros them.
        """

class LJClusterPot:
    def __init__(self, u0: float = 1.0, cutoff: float = 15.0, psi: float = 1.0, switch_width: float = 0.0) -> None:
        """
        Free-boundary shifted 12-6 Lennard-Jones. u0 is the well depth (eV), cutoff and psi are Angstrom. An input cell does not fold pair vectors. A positive switch_width (Angstrom) replaces the shift with the C^2 quintic switch over [cutoff - switch_width, cutoff]; it must not exceed cutoff.
        """

    def config(self) -> dict: ...

    def caps(self) -> dict: ...

    def __call__(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)]) -> tuple: ...

    def evaluate(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], compute_stress: bool = False) -> dict:
        """
        Energy, forces, variance, and the Cauchy stress when compute_stress is true and the kernel computes one. The kernel runs with the interpreter released.
        """

    def evaluate_per_atom(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], compute_stress: bool = False) -> dict:
        """
        evaluate() plus energies, shape (N,), eV, summing to energy. virials is None unless compute_stress is true. When compute_stress is true, virials has shape (N, 6), eV, Voigt xx yy zz yz xz xy, and its rows sum to -volume * stress. A pair term goes half to each atom. The kernel runs with the interpreter released.
        """

    def evaluate_batch(self, positions: list, atom_types: list, box: list, n_threads: int = 0) -> list:
        """
        One detached BatchEvaluator call. results[i] matches a serial call on inputs[i], bit for bit. n_threads 0 uses the hardware concurrency.
        """

    def hvp(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], direction: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], step: float = 0.0, scheme: str = 'auto') -> Annotated[NDArray[numpy.float64], dict(order='C')]:
        """
        Hessian-vector product H @ direction, shape (N, 3). 'forward' reuses the forces of the last geometry this object evaluated, so k products at one geometry cost k + 1 force calls; 'central' costs 2 a product and is second order in step; 'analytic' uses the kernel's own product and 'ad' its dual-number product; 'exact' is analytic, else ad, and never differences; 'auto' is analytic where the kernel has one, otherwise forward. hvp_resolved() also returns the scheme that ran. step 0 is 1e-3 Angstrom. The kernel runs with the interpreter released.
        """

    def hvp_resolved(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], direction: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], step: float = 0.0, scheme: str = 'auto') -> tuple:
        """
        hvp() as (product, scheme): scheme is the one that ran, so 'auto' reports 'analytic' or 'forward' and 'exact' reports 'analytic' or 'ad'.
        """

    def hessian(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], scheme: str, step: float = 0.0) -> tuple:
        """
        (hessian, scheme): the dense Hessian, shape (3N, 3N), coordinate 3 i + k for axis k of atom i, and the scheme that ran. scheme has no default: 'analytic' and 'ad' use the kernel's closed-form and dual-number Hessians, 'exact' is analytic, else ad, and each is refused when the kernel lacks it; 'central' differences the forces with 6N calls. step 0 is 1e-3 Angstrom. The kernel runs with the interpreter released.
        """

    def hvp_centre(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)]) -> tuple:
        """
        (energy, forces, variance) at the geometry, from the centre that hvp() reuses. A search that needs the centre forces asks here so the forward products that follow make one force call each.
        """

    def invalidate_hvp(self) -> None:
        """Drop the centre hvp() reuses."""

    def hvp_counts(self) -> dict:
        """
        Products, force calls, centre reuses and analytic products of hvp() and hvp_centre() so far.
        """

    def reset_hvp_counts(self) -> None:
        """Zero hvp_counts(). The centre stays."""

    def has_analytic_hvp(self) -> bool:
        """Whether hvp(scheme='auto') uses the kernel's own product."""

    def derivative_caps(self) -> dict:
        """
        Which analytic, dual-number and finite-difference schemes hvp() and hessian() have here, with the force calls of the differenced ones.
        """

    def derivative_counts(self) -> dict:
        """
        Products and Hessians by the scheme that ran, and the force calls of central Hessians, so far. reset_hvp_counts() zeros them.
        """

class MorsePot:
    def __init__(self, De: float = 0.7102, a: float = 1.6047, re: float = 2.897, cutoff: float = 9.5, switch_width: float = 0.0) -> None:
        """
        Shifted Morse pair potential. De is the well depth (eV), a is 1/Angstrom, re and cutoff are Angstrom. Defaults are the platinum parameters. A positive switch_width (Angstrom) replaces the shift with the C^2 quintic switch over [cutoff - switch_width, cutoff]; it must not exceed cutoff.
        """

    def config(self) -> dict: ...

    def caps(self) -> dict: ...

    def __call__(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)]) -> tuple: ...

    def evaluate(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], compute_stress: bool = False) -> dict:
        """
        Energy, forces, variance, and the Cauchy stress when compute_stress is true and the kernel computes one. The kernel runs with the interpreter released.
        """

    def evaluate_per_atom(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], compute_stress: bool = False) -> dict:
        """
        evaluate() plus energies, shape (N,), eV, summing to energy. virials is None unless compute_stress is true. When compute_stress is true, virials has shape (N, 6), eV, Voigt xx yy zz yz xz xy, and its rows sum to -volume * stress. A pair term goes half to each atom. The kernel runs with the interpreter released.
        """

    def evaluate_batch(self, positions: list, atom_types: list, box: list, n_threads: int = 0) -> list:
        """
        One detached BatchEvaluator call. results[i] matches a serial call on inputs[i], bit for bit. n_threads 0 uses the hardware concurrency.
        """

    def hvp(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], direction: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], step: float = 0.0, scheme: str = 'auto') -> Annotated[NDArray[numpy.float64], dict(order='C')]:
        """
        Hessian-vector product H @ direction, shape (N, 3). 'forward' reuses the forces of the last geometry this object evaluated, so k products at one geometry cost k + 1 force calls; 'central' costs 2 a product and is second order in step; 'analytic' uses the kernel's own product and 'ad' its dual-number product; 'exact' is analytic, else ad, and never differences; 'auto' is analytic where the kernel has one, otherwise forward. hvp_resolved() also returns the scheme that ran. step 0 is 1e-3 Angstrom. The kernel runs with the interpreter released.
        """

    def hvp_resolved(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], direction: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], step: float = 0.0, scheme: str = 'auto') -> tuple:
        """
        hvp() as (product, scheme): scheme is the one that ran, so 'auto' reports 'analytic' or 'forward' and 'exact' reports 'analytic' or 'ad'.
        """

    def hessian(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], scheme: str, step: float = 0.0) -> tuple:
        """
        (hessian, scheme): the dense Hessian, shape (3N, 3N), coordinate 3 i + k for axis k of atom i, and the scheme that ran. scheme has no default: 'analytic' and 'ad' use the kernel's closed-form and dual-number Hessians, 'exact' is analytic, else ad, and each is refused when the kernel lacks it; 'central' differences the forces with 6N calls. step 0 is 1e-3 Angstrom. The kernel runs with the interpreter released.
        """

    def hvp_centre(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)]) -> tuple:
        """
        (energy, forces, variance) at the geometry, from the centre that hvp() reuses. A search that needs the centre forces asks here so the forward products that follow make one force call each.
        """

    def invalidate_hvp(self) -> None:
        """Drop the centre hvp() reuses."""

    def hvp_counts(self) -> dict:
        """
        Products, force calls, centre reuses and analytic products of hvp() and hvp_centre() so far.
        """

    def reset_hvp_counts(self) -> None:
        """Zero hvp_counts(). The centre stays."""

    def has_analytic_hvp(self) -> bool:
        """Whether hvp(scheme='auto') uses the kernel's own product."""

    def derivative_caps(self) -> dict:
        """
        Which analytic, dual-number and finite-difference schemes hvp() and hessian() have here, with the force calls of the differenced ones.
        """

    def derivative_counts(self) -> dict:
        """
        Products and Hessians by the scheme that ran, and the force calls of central Hessians, so far. reset_hvp_counts() zeros them.
        """

class D2Pot:
    def __init__(self, s6: float = 1.2, d: float = 20.0, sr: float = 1.1, cutoff: float = 150.0, functional: str | None = None) -> None:
        """
        Grimme's DFT-D2 (J. Comput. Chem. 27, 1787 (2006)) as a lattice sum over every periodic image within cutoff (Angstrom), in eV. The defaults are BLYP. A functional takes s6 and d from dftd3's D2 table in place of the arguments.
        """

    def config(self) -> dict: ...

    def caps(self) -> dict: ...

    def __call__(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)]) -> tuple: ...

    def evaluate(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], compute_stress: bool = False) -> dict:
        """
        Energy, forces, variance, and the Cauchy stress when compute_stress is true and the kernel computes one. The kernel runs with the interpreter released.
        """

    def evaluate_batch(self, positions: list, atom_types: list, box: list, n_threads: int = 0) -> list:
        """
        One detached BatchEvaluator call. results[i] matches a serial call on inputs[i], bit for bit. n_threads 0 uses the hardware concurrency.
        """

    def hvp(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], direction: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], step: float = 0.0, scheme: str = 'auto') -> Annotated[NDArray[numpy.float64], dict(order='C')]:
        """
        Hessian-vector product H @ direction, shape (N, 3). 'forward' reuses the forces of the last geometry this object evaluated, so k products at one geometry cost k + 1 force calls; 'central' costs 2 a product and is second order in step; 'analytic' uses the kernel's own product and 'ad' its dual-number product; 'exact' is analytic, else ad, and never differences; 'auto' is analytic where the kernel has one, otherwise forward. hvp_resolved() also returns the scheme that ran. step 0 is 1e-3 Angstrom. The kernel runs with the interpreter released.
        """

    def hvp_resolved(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], direction: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], step: float = 0.0, scheme: str = 'auto') -> tuple:
        """
        hvp() as (product, scheme): scheme is the one that ran, so 'auto' reports 'analytic' or 'forward' and 'exact' reports 'analytic' or 'ad'.
        """

    def hessian(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], scheme: str, step: float = 0.0) -> tuple:
        """
        (hessian, scheme): the dense Hessian, shape (3N, 3N), coordinate 3 i + k for axis k of atom i, and the scheme that ran. scheme has no default: 'analytic' and 'ad' use the kernel's closed-form and dual-number Hessians, 'exact' is analytic, else ad, and each is refused when the kernel lacks it; 'central' differences the forces with 6N calls. step 0 is 1e-3 Angstrom. The kernel runs with the interpreter released.
        """

    def hvp_centre(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)]) -> tuple:
        """
        (energy, forces, variance) at the geometry, from the centre that hvp() reuses. A search that needs the centre forces asks here so the forward products that follow make one force call each.
        """

    def invalidate_hvp(self) -> None:
        """Drop the centre hvp() reuses."""

    def hvp_counts(self) -> dict:
        """
        Products, force calls, centre reuses and analytic products of hvp() and hvp_centre() so far.
        """

    def reset_hvp_counts(self) -> None:
        """Zero hvp_counts(). The centre stays."""

    def has_analytic_hvp(self) -> bool:
        """Whether hvp(scheme='auto') uses the kernel's own product."""

    def derivative_caps(self) -> dict:
        """
        Which analytic, dual-number and finite-difference schemes hvp() and hessian() have here, with the force calls of the differenced ones.
        """

    def derivative_counts(self) -> dict:
        """
        Products and Hessians by the scheme that ran, and the force calls of central Hessians, so far. reset_hvp_counts() zeros them.
        """

class D2CpmdPot:
    def __init__(self, s6: float = 1.2, alpha: float = 20.0, vdweps: float = 0.01, functional: str | None = None, symmetry: int = -1) -> None:
        """
        OpenCPMD's built-in empirical D2 (EMPIRICAL CORRECTION, ALL DFT-D2) with its tables, damping, truncation and minimum image, in eV, to subtract from a CPMD run that had it on. The defaults are CPMD's for BLYP; a functional takes s6 from CPMD's set_s6. symmetry is the run's SYMMETRY code, which picks the branch of CPMD's pbc3 (-1 reads it from the box, which cannot name 12).
        """

    def config(self) -> dict: ...

    def caps(self) -> dict: ...

    def __call__(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)]) -> tuple: ...

    def evaluate(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], compute_stress: bool = False) -> dict:
        """
        Energy, forces, variance, and the Cauchy stress when compute_stress is true and the kernel computes one. The kernel runs with the interpreter released.
        """

    def evaluate_batch(self, positions: list, atom_types: list, box: list, n_threads: int = 0) -> list:
        """
        One detached BatchEvaluator call. results[i] matches a serial call on inputs[i], bit for bit. n_threads 0 uses the hardware concurrency.
        """

    def hvp(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], direction: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], step: float = 0.0, scheme: str = 'auto') -> Annotated[NDArray[numpy.float64], dict(order='C')]:
        """
        Hessian-vector product H @ direction, shape (N, 3). 'forward' reuses the forces of the last geometry this object evaluated, so k products at one geometry cost k + 1 force calls; 'central' costs 2 a product and is second order in step; 'analytic' uses the kernel's own product and 'ad' its dual-number product; 'exact' is analytic, else ad, and never differences; 'auto' is analytic where the kernel has one, otherwise forward. hvp_resolved() also returns the scheme that ran. step 0 is 1e-3 Angstrom. The kernel runs with the interpreter released.
        """

    def hvp_resolved(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], direction: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], step: float = 0.0, scheme: str = 'auto') -> tuple:
        """
        hvp() as (product, scheme): scheme is the one that ran, so 'auto' reports 'analytic' or 'forward' and 'exact' reports 'analytic' or 'ad'.
        """

    def hessian(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], scheme: str, step: float = 0.0) -> tuple:
        """
        (hessian, scheme): the dense Hessian, shape (3N, 3N), coordinate 3 i + k for axis k of atom i, and the scheme that ran. scheme has no default: 'analytic' and 'ad' use the kernel's closed-form and dual-number Hessians, 'exact' is analytic, else ad, and each is refused when the kernel lacks it; 'central' differences the forces with 6N calls. step 0 is 1e-3 Angstrom. The kernel runs with the interpreter released.
        """

    def hvp_centre(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)]) -> tuple:
        """
        (energy, forces, variance) at the geometry, from the centre that hvp() reuses. A search that needs the centre forces asks here so the forward products that follow make one force call each.
        """

    def invalidate_hvp(self) -> None:
        """Drop the centre hvp() reuses."""

    def hvp_counts(self) -> dict:
        """
        Products, force calls, centre reuses and analytic products of hvp() and hvp_centre() so far.
        """

    def reset_hvp_counts(self) -> None:
        """Zero hvp_counts(). The centre stays."""

    def has_analytic_hvp(self) -> bool:
        """Whether hvp(scheme='auto') uses the kernel's own product."""

    def derivative_caps(self) -> dict:
        """
        Which analytic, dual-number and finite-difference schemes hvp() and hessian() have here, with the force calls of the differenced ones.
        """

    def derivative_counts(self) -> dict:
        """
        Products and Hessians by the scheme that ran, and the force calls of central Hessians, so far. reset_hvp_counts() zeros them.
        """

class EAMTablePot:
    def __init__(self, file: str, format: str, periodic: bool = True, stress: bool = False, skin: float = 1.0) -> None:
        """
        Tabulated EAM or Finnis-Sinclair potential. format is funcfl, setfl, or fs. Energies and lengths use the table's units.
        """

    @property
    def cutoff(self) -> float:
        """Radial cutoff read from the table."""

    def caps(self) -> dict: ...

    def __call__(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)]) -> tuple: ...

    def evaluate(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], compute_stress: bool = False) -> dict:
        """
        Energy, forces, variance, and the Cauchy stress when compute_stress is true and the kernel computes one. The kernel runs with the interpreter released.
        """

    def evaluate_per_atom(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], compute_stress: bool = False) -> dict:
        """
        evaluate() plus energies, shape (N,), eV, summing to energy. virials is None unless compute_stress is true. When compute_stress is true, virials has shape (N, 6), eV, Voigt xx yy zz yz xz xy, and its rows sum to -volume * stress. A pair term goes half to each atom. The kernel runs with the interpreter released.
        """

    def evaluate_batch(self, positions: list, atom_types: list, box: list, n_threads: int = 0) -> list:
        """
        One detached BatchEvaluator call. results[i] matches a serial call on inputs[i], bit for bit. n_threads 0 uses the hardware concurrency.
        """

    def hvp(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], direction: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], step: float = 0.0, scheme: str = 'auto') -> Annotated[NDArray[numpy.float64], dict(order='C')]:
        """
        Hessian-vector product H @ direction, shape (N, 3). 'forward' reuses the forces of the last geometry this object evaluated, so k products at one geometry cost k + 1 force calls; 'central' costs 2 a product and is second order in step; 'analytic' uses the kernel's own product and 'ad' its dual-number product; 'exact' is analytic, else ad, and never differences; 'auto' is analytic where the kernel has one, otherwise forward. hvp_resolved() also returns the scheme that ran. step 0 is 1e-3 Angstrom. The kernel runs with the interpreter released.
        """

    def hvp_resolved(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], direction: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], step: float = 0.0, scheme: str = 'auto') -> tuple:
        """
        hvp() as (product, scheme): scheme is the one that ran, so 'auto' reports 'analytic' or 'forward' and 'exact' reports 'analytic' or 'ad'.
        """

    def hessian(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], scheme: str, step: float = 0.0) -> tuple:
        """
        (hessian, scheme): the dense Hessian, shape (3N, 3N), coordinate 3 i + k for axis k of atom i, and the scheme that ran. scheme has no default: 'analytic' and 'ad' use the kernel's closed-form and dual-number Hessians, 'exact' is analytic, else ad, and each is refused when the kernel lacks it; 'central' differences the forces with 6N calls. step 0 is 1e-3 Angstrom. The kernel runs with the interpreter released.
        """

    def hvp_centre(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)]) -> tuple:
        """
        (energy, forces, variance) at the geometry, from the centre that hvp() reuses. A search that needs the centre forces asks here so the forward products that follow make one force call each.
        """

    def invalidate_hvp(self) -> None:
        """Drop the centre hvp() reuses."""

    def hvp_counts(self) -> dict:
        """
        Products, force calls, centre reuses and analytic products of hvp() and hvp_centre() so far.
        """

    def reset_hvp_counts(self) -> None:
        """Zero hvp_counts(). The centre stays."""

    def has_analytic_hvp(self) -> bool:
        """Whether hvp(scheme='auto') uses the kernel's own product."""

    def derivative_caps(self) -> dict:
        """
        Which analytic, dual-number and finite-difference schemes hvp() and hessian() have here, with the force calls of the differenced ones.
        """

    def derivative_counts(self) -> dict:
        """
        Products and Hessians by the scheme that ran, and the force calls of central Hessians, so far. reset_hvp_counts() zeros them.
        """

class MullerBrownPot:
    def __init__(self, amplitude: Sequence[float] = [-200.0, -100.0, -170.0, 15.0], a: Sequence[float] = [-1.0, -1.0, -6.5, 0.7], b: Sequence[float] = [0.0, 0.0, 11.0, 0.6], c: Sequence[float] = [-10.0, -10.0, -6.5, 0.7], x0: Sequence[float] = [1.0, 0.0, -0.5, -1.0], y0: Sequence[float] = [0.0, 0.5, 1.5, 1.0]) -> None:
        """
        The Muller-Brown two-dimensional model surface. The first atom's x and y coordinates are active; every other coordinate has zero force.
        """

    def config(self) -> dict: ...

    def caps(self) -> dict: ...

    def __call__(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)]) -> tuple: ...

    def evaluate(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], compute_stress: bool = False) -> dict:
        """
        Energy, forces, variance, and the Cauchy stress when compute_stress is true and the kernel computes one. The kernel runs with the interpreter released.
        """

    def evaluate_batch(self, positions: list, atom_types: list, box: list, n_threads: int = 0) -> list:
        """
        One detached BatchEvaluator call. results[i] matches a serial call on inputs[i], bit for bit. n_threads 0 uses the hardware concurrency.
        """

    def hvp(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], direction: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], step: float = 0.0, scheme: str = 'auto') -> Annotated[NDArray[numpy.float64], dict(order='C')]:
        """
        Hessian-vector product H @ direction, shape (N, 3). 'forward' reuses the forces of the last geometry this object evaluated, so k products at one geometry cost k + 1 force calls; 'central' costs 2 a product and is second order in step; 'analytic' uses the kernel's own product and 'ad' its dual-number product; 'exact' is analytic, else ad, and never differences; 'auto' is analytic where the kernel has one, otherwise forward. hvp_resolved() also returns the scheme that ran. step 0 is 1e-3 Angstrom. The kernel runs with the interpreter released.
        """

    def hvp_resolved(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], direction: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], step: float = 0.0, scheme: str = 'auto') -> tuple:
        """
        hvp() as (product, scheme): scheme is the one that ran, so 'auto' reports 'analytic' or 'forward' and 'exact' reports 'analytic' or 'ad'.
        """

    def hessian(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], scheme: str, step: float = 0.0) -> tuple:
        """
        (hessian, scheme): the dense Hessian, shape (3N, 3N), coordinate 3 i + k for axis k of atom i, and the scheme that ran. scheme has no default: 'analytic' and 'ad' use the kernel's closed-form and dual-number Hessians, 'exact' is analytic, else ad, and each is refused when the kernel lacks it; 'central' differences the forces with 6N calls. step 0 is 1e-3 Angstrom. The kernel runs with the interpreter released.
        """

    def hvp_centre(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)]) -> tuple:
        """
        (energy, forces, variance) at the geometry, from the centre that hvp() reuses. A search that needs the centre forces asks here so the forward products that follow make one force call each.
        """

    def invalidate_hvp(self) -> None:
        """Drop the centre hvp() reuses."""

    def hvp_counts(self) -> dict:
        """
        Products, force calls, centre reuses and analytic products of hvp() and hvp_centre() so far.
        """

    def reset_hvp_counts(self) -> None:
        """Zero hvp_counts(). The centre stays."""

    def has_analytic_hvp(self) -> bool:
        """Whether hvp(scheme='auto') uses the kernel's own product."""

    def derivative_caps(self) -> dict:
        """
        Which analytic, dual-number and finite-difference schemes hvp() and hessian() have here, with the force calls of the differenced ones.
        """

    def derivative_counts(self) -> dict:
        """
        Products and Hessians by the scheme that ran, and the force calls of central Hessians, so far. reset_hvp_counts() zeros them.
        """

class EMTPot:
    def __init__(self, rasmussen: bool = False) -> None:
        """
        Asap effective-medium potential for H, Mg, Al, Ni, Cu, Pd, Ag, Pt and Au. rasmussen selects the Al, Cu, Ag and Au parameter provider.
        """

    def config(self) -> dict: ...

    def caps(self) -> dict: ...

    def __call__(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)]) -> tuple: ...

    def evaluate(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], compute_stress: bool = False) -> dict:
        """
        Energy, forces, variance, and the Cauchy stress when compute_stress is true and the kernel computes one. The kernel runs with the interpreter released.
        """

    def evaluate_per_atom(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], compute_stress: bool = False) -> dict:
        """
        evaluate() plus energies, shape (N,), eV, summing to energy. virials is None unless compute_stress is true. When compute_stress is true, virials has shape (N, 6), eV, Voigt xx yy zz yz xz xy, and its rows sum to -volume * stress. The kernel runs with the interpreter released.
        """

    def evaluate_batch(self, positions: list, atom_types: list, box: list, n_threads: int = 0) -> list:
        """
        One detached BatchEvaluator call. results[i] matches a serial call on inputs[i], bit for bit. n_threads 0 uses the hardware concurrency.
        """

    def hvp(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], direction: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], step: float = 0.0, scheme: str = 'auto') -> Annotated[NDArray[numpy.float64], dict(order='C')]:
        """
        Hessian-vector product H @ direction, shape (N, 3). 'forward' reuses the forces of the last geometry this object evaluated, so k products at one geometry cost k + 1 force calls; 'central' costs 2 a product and is second order in step; 'analytic' uses the kernel's own product and 'ad' its dual-number product; 'exact' is analytic, else ad, and never differences; 'auto' is analytic where the kernel has one, otherwise forward. hvp_resolved() also returns the scheme that ran. step 0 is 1e-3 Angstrom. The kernel runs with the interpreter released.
        """

    def hvp_resolved(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], direction: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], step: float = 0.0, scheme: str = 'auto') -> tuple:
        """
        hvp() as (product, scheme): scheme is the one that ran, so 'auto' reports 'analytic' or 'forward' and 'exact' reports 'analytic' or 'ad'.
        """

    def hessian(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], scheme: str, step: float = 0.0) -> tuple:
        """
        (hessian, scheme): the dense Hessian, shape (3N, 3N), coordinate 3 i + k for axis k of atom i, and the scheme that ran. scheme has no default: 'analytic' and 'ad' use the kernel's closed-form and dual-number Hessians, 'exact' is analytic, else ad, and each is refused when the kernel lacks it; 'central' differences the forces with 6N calls. step 0 is 1e-3 Angstrom. The kernel runs with the interpreter released.
        """

    def hvp_centre(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)]) -> tuple:
        """
        (energy, forces, variance) at the geometry, from the centre that hvp() reuses. A search that needs the centre forces asks here so the forward products that follow make one force call each.
        """

    def invalidate_hvp(self) -> None:
        """Drop the centre hvp() reuses."""

    def hvp_counts(self) -> dict:
        """
        Products, force calls, centre reuses and analytic products of hvp() and hvp_centre() so far.
        """

    def reset_hvp_counts(self) -> None:
        """Zero hvp_counts(). The centre stays."""

    def has_analytic_hvp(self) -> bool:
        """Whether hvp(scheme='auto') uses the kernel's own product."""

    def derivative_caps(self) -> dict:
        """
        Which analytic, dual-number and finite-difference schemes hvp() and hessian() have here, with the force calls of the differenced ones.
        """

    def derivative_counts(self) -> dict:
        """
        Products and Hessians by the scheme that ran, and the force calls of central Hessians, so far. reset_hvp_counts() zeros them.
        """

class MEAMPot:
    def __init__(self, library: str, parameters: str = '', elements: Sequence[str] = [], atomic_numbers: Sequence[int] = [], periodic: bool = True, stress: bool = False) -> None:
        """
        Modified embedded-atom potential. library is a LAMMPS meam library file and parameters the optional parameter file. elements selects and orders the library entries; an empty list loads every entry in file order and validates each one, including a later row that repeats a name. atomic_numbers overrides the number read from each name. An empty list uses the ielement column when the name has none. A zero entry uses that column. periodic counts every image inside the screening reach, and stress writes the Cauchy stress.
        """

    def config(self) -> dict: ...

    @property
    def cutoff(self) -> float:
        """Radial cutoff rc of the model, in Angstrom."""

    def caps(self) -> dict: ...

    def __call__(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)]) -> tuple: ...

    def evaluate(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], compute_stress: bool = False) -> dict:
        """
        Energy, forces, variance, and the Cauchy stress when this potential was built with stress true, or when compute_stress is true. The kernel runs with the interpreter released.
        """

    def evaluate_batch(self, positions: list, atom_types: list, box: list, n_threads: int = 0) -> list:
        """
        One detached BatchEvaluator call. results[i] matches a serial call on inputs[i], bit for bit. n_threads 0 uses the hardware concurrency.
        """

    def hvp(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], direction: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], step: float = 0.0, scheme: str = 'auto') -> Annotated[NDArray[numpy.float64], dict(order='C')]:
        """
        Hessian-vector product H @ direction, shape (N, 3). 'forward' reuses the forces of the last geometry this object evaluated, so k products at one geometry cost k + 1 force calls; 'central' costs 2 a product and is second order in step; 'analytic' uses the kernel's own product and 'ad' its dual-number product; 'exact' is analytic, else ad, and never differences; 'auto' is analytic where the kernel has one, otherwise forward. hvp_resolved() also returns the scheme that ran. step 0 is 1e-3 Angstrom. The kernel runs with the interpreter released.
        """

    def hvp_resolved(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], direction: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], step: float = 0.0, scheme: str = 'auto') -> tuple:
        """
        hvp() as (product, scheme): scheme is the one that ran, so 'auto' reports 'analytic' or 'forward' and 'exact' reports 'analytic' or 'ad'.
        """

    def hessian(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], scheme: str, step: float = 0.0) -> tuple:
        """
        (hessian, scheme): the dense Hessian, shape (3N, 3N), coordinate 3 i + k for axis k of atom i, and the scheme that ran. scheme has no default: 'analytic' and 'ad' use the kernel's closed-form and dual-number Hessians, 'exact' is analytic, else ad, and each is refused when the kernel lacks it; 'central' differences the forces with 6N calls. step 0 is 1e-3 Angstrom. The kernel runs with the interpreter released.
        """

    def hvp_centre(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)]) -> tuple:
        """
        (energy, forces, variance) at the geometry, from the centre that hvp() reuses. A search that needs the centre forces asks here so the forward products that follow make one force call each.
        """

    def invalidate_hvp(self) -> None:
        """Drop the centre hvp() reuses."""

    def hvp_counts(self) -> dict:
        """
        Products, force calls, centre reuses and analytic products of hvp() and hvp_centre() so far.
        """

    def reset_hvp_counts(self) -> None:
        """Zero hvp_counts(). The centre stays."""

    def has_analytic_hvp(self) -> bool:
        """Whether hvp(scheme='auto') uses the kernel's own product."""

    def derivative_caps(self) -> dict:
        """
        Which analytic, dual-number and finite-difference schemes hvp() and hessian() have here, with the force calls of the differenced ones.
        """

    def derivative_counts(self) -> dict:
        """
        Products and Hessians by the scheme that ran, and the force calls of central Hessians, so far. reset_hvp_counts() zeros them.
        """

class QSCPot:
    def __init__(self, cutoff: float = 8.0, verlet_skin: float = 0.5, periodic: bool = True, stress: bool = False) -> None:
        """
        Quantum Sutton-Chen multi-element alloy potential (Qi, Cagin, Kimura and Goddard, Phys. Rev. B 59, 3527, 1999; Rafii-Tabar and Sutton, Philos. Mag. Lett. 63, 217, 1991). Default table covers Ni (28), Cu (29), Rh (45), Pd (46), Ag (47), Ir (77), Pt (78) and Au (79).
        """

    def config(self) -> dict: ...

    def set_element_parameter(self, z: int, n: float, m: float, epsilon: float, c: float, a: float) -> None:
        """Add or replace the Quantum Sutton-Chen parameters of atomic number z."""

    def caps(self) -> dict: ...

    def __call__(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)]) -> tuple: ...

    def evaluate(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], compute_stress: bool = False) -> dict:
        """
        Energy, forces, variance, and the Cauchy stress when compute_stress is true and the kernel computes one. The kernel runs with the interpreter released.
        """

    def evaluate_per_atom(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], compute_stress: bool = False) -> dict:
        """
        evaluate() plus energies, shape (N,), eV, summing to energy. virials is None unless compute_stress is true. When compute_stress is true, virials has shape (N, 6), eV, Voigt xx yy zz yz xz xy, and its rows sum to -volume * stress. A pair term goes half to each atom. The kernel runs with the interpreter released.
        """

    def evaluate_batch(self, positions: list, atom_types: list, box: list, n_threads: int = 0) -> list:
        """
        One detached BatchEvaluator call. results[i] matches a serial call on inputs[i], bit for bit. n_threads 0 uses the hardware concurrency.
        """

    def hvp(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], direction: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], step: float = 0.0, scheme: str = 'auto') -> Annotated[NDArray[numpy.float64], dict(order='C')]:
        """
        Hessian-vector product H @ direction, shape (N, 3). 'forward' reuses the forces of the last geometry this object evaluated, so k products at one geometry cost k + 1 force calls; 'central' costs 2 a product and is second order in step; 'analytic' uses the kernel's own product and 'ad' its dual-number product; 'exact' is analytic, else ad, and never differences; 'auto' is analytic where the kernel has one, otherwise forward. hvp_resolved() also returns the scheme that ran. step 0 is 1e-3 Angstrom. The kernel runs with the interpreter released.
        """

    def hvp_resolved(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], direction: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], step: float = 0.0, scheme: str = 'auto') -> tuple:
        """
        hvp() as (product, scheme): scheme is the one that ran, so 'auto' reports 'analytic' or 'forward' and 'exact' reports 'analytic' or 'ad'.
        """

    def hessian(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], scheme: str, step: float = 0.0) -> tuple:
        """
        (hessian, scheme): the dense Hessian, shape (3N, 3N), coordinate 3 i + k for axis k of atom i, and the scheme that ran. scheme has no default: 'analytic' and 'ad' use the kernel's closed-form and dual-number Hessians, 'exact' is analytic, else ad, and each is refused when the kernel lacks it; 'central' differences the forces with 6N calls. step 0 is 1e-3 Angstrom. The kernel runs with the interpreter released.
        """

    def hvp_centre(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)]) -> tuple:
        """
        (energy, forces, variance) at the geometry, from the centre that hvp() reuses. A search that needs the centre forces asks here so the forward products that follow make one force call each.
        """

    def invalidate_hvp(self) -> None:
        """Drop the centre hvp() reuses."""

    def hvp_counts(self) -> dict:
        """
        Products, force calls, centre reuses and analytic products of hvp() and hvp_centre() so far.
        """

    def reset_hvp_counts(self) -> None:
        """Zero hvp_counts(). The centre stays."""

    def has_analytic_hvp(self) -> bool:
        """Whether hvp(scheme='auto') uses the kernel's own product."""

    def derivative_caps(self) -> dict:
        """
        Which analytic, dual-number and finite-difference schemes hvp() and hessian() have here, with the force calls of the differenced ones.
        """

    def derivative_counts(self) -> dict:
        """
        Products and Hessians by the scheme that ran, and the force calls of central Hessians, so far. reset_hvp_counts() zeros them.
        """

class SWPot:
    def __init__(self) -> None: ...

    def caps(self) -> dict: ...

    def __call__(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)]) -> tuple: ...

    def evaluate(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], compute_stress: bool = False) -> dict:
        """
        Energy, forces, variance, and the Cauchy stress when compute_stress is true and the kernel computes one. The kernel runs with the interpreter released.
        """

    def evaluate_batch(self, positions: list, atom_types: list, box: list, n_threads: int = 0) -> list:
        """
        One detached BatchEvaluator call. results[i] matches a serial call on inputs[i], bit for bit. n_threads 0 uses the hardware concurrency.
        """

    def hvp(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], direction: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], step: float = 0.0, scheme: str = 'auto') -> Annotated[NDArray[numpy.float64], dict(order='C')]:
        """
        Hessian-vector product H @ direction, shape (N, 3). 'forward' reuses the forces of the last geometry this object evaluated, so k products at one geometry cost k + 1 force calls; 'central' costs 2 a product and is second order in step; 'analytic' uses the kernel's own product and 'ad' its dual-number product; 'exact' is analytic, else ad, and never differences; 'auto' is analytic where the kernel has one, otherwise forward. hvp_resolved() also returns the scheme that ran. step 0 is 1e-3 Angstrom. The kernel runs with the interpreter released.
        """

    def hvp_resolved(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], direction: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], step: float = 0.0, scheme: str = 'auto') -> tuple:
        """
        hvp() as (product, scheme): scheme is the one that ran, so 'auto' reports 'analytic' or 'forward' and 'exact' reports 'analytic' or 'ad'.
        """

    def hessian(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], scheme: str, step: float = 0.0) -> tuple:
        """
        (hessian, scheme): the dense Hessian, shape (3N, 3N), coordinate 3 i + k for axis k of atom i, and the scheme that ran. scheme has no default: 'analytic' and 'ad' use the kernel's closed-form and dual-number Hessians, 'exact' is analytic, else ad, and each is refused when the kernel lacks it; 'central' differences the forces with 6N calls. step 0 is 1e-3 Angstrom. The kernel runs with the interpreter released.
        """

    def hvp_centre(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)]) -> tuple:
        """
        (energy, forces, variance) at the geometry, from the centre that hvp() reuses. A search that needs the centre forces asks here so the forward products that follow make one force call each.
        """

    def invalidate_hvp(self) -> None:
        """Drop the centre hvp() reuses."""

    def hvp_counts(self) -> dict:
        """
        Products, force calls, centre reuses and analytic products of hvp() and hvp_centre() so far.
        """

    def reset_hvp_counts(self) -> None:
        """Zero hvp_counts(). The centre stays."""

    def has_analytic_hvp(self) -> bool:
        """Whether hvp(scheme='auto') uses the kernel's own product."""

    def derivative_caps(self) -> dict:
        """
        Which analytic, dual-number and finite-difference schemes hvp() and hessian() have here, with the force calls of the differenced ones.
        """

    def derivative_counts(self) -> dict:
        """
        Products and Hessians by the scheme that ran, and the force calls of central Hessians, so far. reset_hvp_counts() zeros them.
        """

class EDIPPot:
    def __init__(self) -> None: ...

    def caps(self) -> dict: ...

    def __call__(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)]) -> tuple: ...

    def evaluate(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], compute_stress: bool = False) -> dict:
        """
        Energy, forces, variance, and the Cauchy stress when compute_stress is true and the kernel computes one. The kernel runs with the interpreter released.
        """

    def evaluate_batch(self, positions: list, atom_types: list, box: list, n_threads: int = 0) -> list:
        """
        One detached BatchEvaluator call. results[i] matches a serial call on inputs[i], bit for bit. n_threads 0 uses the hardware concurrency.
        """

    def hvp(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], direction: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], step: float = 0.0, scheme: str = 'auto') -> Annotated[NDArray[numpy.float64], dict(order='C')]:
        """
        Hessian-vector product H @ direction, shape (N, 3). 'forward' reuses the forces of the last geometry this object evaluated, so k products at one geometry cost k + 1 force calls; 'central' costs 2 a product and is second order in step; 'analytic' uses the kernel's own product and 'ad' its dual-number product; 'exact' is analytic, else ad, and never differences; 'auto' is analytic where the kernel has one, otherwise forward. hvp_resolved() also returns the scheme that ran. step 0 is 1e-3 Angstrom. The kernel runs with the interpreter released.
        """

    def hvp_resolved(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], direction: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], step: float = 0.0, scheme: str = 'auto') -> tuple:
        """
        hvp() as (product, scheme): scheme is the one that ran, so 'auto' reports 'analytic' or 'forward' and 'exact' reports 'analytic' or 'ad'.
        """

    def hessian(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], scheme: str, step: float = 0.0) -> tuple:
        """
        (hessian, scheme): the dense Hessian, shape (3N, 3N), coordinate 3 i + k for axis k of atom i, and the scheme that ran. scheme has no default: 'analytic' and 'ad' use the kernel's closed-form and dual-number Hessians, 'exact' is analytic, else ad, and each is refused when the kernel lacks it; 'central' differences the forces with 6N calls. step 0 is 1e-3 Angstrom. The kernel runs with the interpreter released.
        """

    def hvp_centre(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)]) -> tuple:
        """
        (energy, forces, variance) at the geometry, from the centre that hvp() reuses. A search that needs the centre forces asks here so the forward products that follow make one force call each.
        """

    def invalidate_hvp(self) -> None:
        """Drop the centre hvp() reuses."""

    def hvp_counts(self) -> dict:
        """
        Products, force calls, centre reuses and analytic products of hvp() and hvp_centre() so far.
        """

    def reset_hvp_counts(self) -> None:
        """Zero hvp_counts(). The centre stays."""

    def has_analytic_hvp(self) -> bool:
        """Whether hvp(scheme='auto') uses the kernel's own product."""

    def derivative_caps(self) -> dict:
        """
        Which analytic, dual-number and finite-difference schemes hvp() and hessian() have here, with the force calls of the differenced ones.
        """

    def derivative_counts(self) -> dict:
        """
        Products and Hessians by the scheme that ran, and the force calls of central Hessians, so far. reset_hvp_counts() zeros them.
        """

class LenoskyPot:
    def __init__(self) -> None: ...

    def caps(self) -> dict: ...

    def __call__(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)]) -> tuple: ...

    def evaluate(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], compute_stress: bool = False) -> dict:
        """
        Energy, forces, variance, and the Cauchy stress when compute_stress is true and the kernel computes one. The kernel runs with the interpreter released.
        """

    def evaluate_batch(self, positions: list, atom_types: list, box: list, n_threads: int = 0) -> list:
        """
        One detached BatchEvaluator call. results[i] matches a serial call on inputs[i], bit for bit. n_threads 0 uses the hardware concurrency.
        """

    def hvp(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], direction: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], step: float = 0.0, scheme: str = 'auto') -> Annotated[NDArray[numpy.float64], dict(order='C')]:
        """
        Hessian-vector product H @ direction, shape (N, 3). 'forward' reuses the forces of the last geometry this object evaluated, so k products at one geometry cost k + 1 force calls; 'central' costs 2 a product and is second order in step; 'analytic' uses the kernel's own product and 'ad' its dual-number product; 'exact' is analytic, else ad, and never differences; 'auto' is analytic where the kernel has one, otherwise forward. hvp_resolved() also returns the scheme that ran. step 0 is 1e-3 Angstrom. The kernel runs with the interpreter released.
        """

    def hvp_resolved(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], direction: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], step: float = 0.0, scheme: str = 'auto') -> tuple:
        """
        hvp() as (product, scheme): scheme is the one that ran, so 'auto' reports 'analytic' or 'forward' and 'exact' reports 'analytic' or 'ad'.
        """

    def hessian(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], scheme: str, step: float = 0.0) -> tuple:
        """
        (hessian, scheme): the dense Hessian, shape (3N, 3N), coordinate 3 i + k for axis k of atom i, and the scheme that ran. scheme has no default: 'analytic' and 'ad' use the kernel's closed-form and dual-number Hessians, 'exact' is analytic, else ad, and each is refused when the kernel lacks it; 'central' differences the forces with 6N calls. step 0 is 1e-3 Angstrom. The kernel runs with the interpreter released.
        """

    def hvp_centre(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)]) -> tuple:
        """
        (energy, forces, variance) at the geometry, from the centre that hvp() reuses. A search that needs the centre forces asks here so the forward products that follow make one force call each.
        """

    def invalidate_hvp(self) -> None:
        """Drop the centre hvp() reuses."""

    def hvp_counts(self) -> dict:
        """
        Products, force calls, centre reuses and analytic products of hvp() and hvp_centre() so far.
        """

    def reset_hvp_counts(self) -> None:
        """Zero hvp_counts(). The centre stays."""

    def has_analytic_hvp(self) -> bool:
        """Whether hvp(scheme='auto') uses the kernel's own product."""

    def derivative_caps(self) -> dict:
        """
        Which analytic, dual-number and finite-difference schemes hvp() and hessian() have here, with the force calls of the differenced ones.
        """

    def derivative_counts(self) -> dict:
        """
        Products and Hessians by the scheme that ran, and the force calls of central Hessians, so far. reset_hvp_counts() zeros them.
        """

class TersoffPot:
    def __init__(self) -> None: ...

    def caps(self) -> dict: ...

    def __call__(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)]) -> tuple: ...

    def evaluate(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], compute_stress: bool = False) -> dict:
        """
        Energy, forces, variance, and the Cauchy stress when compute_stress is true and the kernel computes one. The kernel runs with the interpreter released.
        """

    def evaluate_batch(self, positions: list, atom_types: list, box: list, n_threads: int = 0) -> list:
        """
        One detached BatchEvaluator call. results[i] matches a serial call on inputs[i], bit for bit. n_threads 0 uses the hardware concurrency.
        """

    def hvp(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], direction: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], step: float = 0.0, scheme: str = 'auto') -> Annotated[NDArray[numpy.float64], dict(order='C')]:
        """
        Hessian-vector product H @ direction, shape (N, 3). 'forward' reuses the forces of the last geometry this object evaluated, so k products at one geometry cost k + 1 force calls; 'central' costs 2 a product and is second order in step; 'analytic' uses the kernel's own product and 'ad' its dual-number product; 'exact' is analytic, else ad, and never differences; 'auto' is analytic where the kernel has one, otherwise forward. hvp_resolved() also returns the scheme that ran. step 0 is 1e-3 Angstrom. The kernel runs with the interpreter released.
        """

    def hvp_resolved(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], direction: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], step: float = 0.0, scheme: str = 'auto') -> tuple:
        """
        hvp() as (product, scheme): scheme is the one that ran, so 'auto' reports 'analytic' or 'forward' and 'exact' reports 'analytic' or 'ad'.
        """

    def hessian(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], scheme: str, step: float = 0.0) -> tuple:
        """
        (hessian, scheme): the dense Hessian, shape (3N, 3N), coordinate 3 i + k for axis k of atom i, and the scheme that ran. scheme has no default: 'analytic' and 'ad' use the kernel's closed-form and dual-number Hessians, 'exact' is analytic, else ad, and each is refused when the kernel lacks it; 'central' differences the forces with 6N calls. step 0 is 1e-3 Angstrom. The kernel runs with the interpreter released.
        """

    def hvp_centre(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)]) -> tuple:
        """
        (energy, forces, variance) at the geometry, from the centre that hvp() reuses. A search that needs the centre forces asks here so the forward products that follow make one force call each.
        """

    def invalidate_hvp(self) -> None:
        """Drop the centre hvp() reuses."""

    def hvp_counts(self) -> dict:
        """
        Products, force calls, centre reuses and analytic products of hvp() and hvp_centre() so far.
        """

    def reset_hvp_counts(self) -> None:
        """Zero hvp_counts(). The centre stays."""

    def has_analytic_hvp(self) -> bool:
        """Whether hvp(scheme='auto') uses the kernel's own product."""

    def derivative_caps(self) -> dict:
        """
        Which analytic, dual-number and finite-difference schemes hvp() and hessian() have here, with the force calls of the differenced ones.
        """

    def derivative_counts(self) -> dict:
        """
        Products and Hessians by the scheme that ran, and the force calls of central Hessians, so far. reset_hvp_counts() zeros them.
        """

class EAMAlPot:
    def __init__(self) -> None: ...

    def caps(self) -> dict: ...

    def __call__(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)]) -> tuple: ...

    def evaluate(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], compute_stress: bool = False) -> dict:
        """
        Energy, forces, variance, and the Cauchy stress when compute_stress is true and the kernel computes one. The kernel runs with the interpreter released.
        """

    def evaluate_batch(self, positions: list, atom_types: list, box: list, n_threads: int = 0) -> list:
        """
        One detached BatchEvaluator call. results[i] matches a serial call on inputs[i], bit for bit. n_threads 0 uses the hardware concurrency.
        """

    def hvp(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], direction: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], step: float = 0.0, scheme: str = 'auto') -> Annotated[NDArray[numpy.float64], dict(order='C')]:
        """
        Hessian-vector product H @ direction, shape (N, 3). 'forward' reuses the forces of the last geometry this object evaluated, so k products at one geometry cost k + 1 force calls; 'central' costs 2 a product and is second order in step; 'analytic' uses the kernel's own product and 'ad' its dual-number product; 'exact' is analytic, else ad, and never differences; 'auto' is analytic where the kernel has one, otherwise forward. hvp_resolved() also returns the scheme that ran. step 0 is 1e-3 Angstrom. The kernel runs with the interpreter released.
        """

    def hvp_resolved(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], direction: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], step: float = 0.0, scheme: str = 'auto') -> tuple:
        """
        hvp() as (product, scheme): scheme is the one that ran, so 'auto' reports 'analytic' or 'forward' and 'exact' reports 'analytic' or 'ad'.
        """

    def hessian(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], scheme: str, step: float = 0.0) -> tuple:
        """
        (hessian, scheme): the dense Hessian, shape (3N, 3N), coordinate 3 i + k for axis k of atom i, and the scheme that ran. scheme has no default: 'analytic' and 'ad' use the kernel's closed-form and dual-number Hessians, 'exact' is analytic, else ad, and each is refused when the kernel lacks it; 'central' differences the forces with 6N calls. step 0 is 1e-3 Angstrom. The kernel runs with the interpreter released.
        """

    def hvp_centre(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)]) -> tuple:
        """
        (energy, forces, variance) at the geometry, from the centre that hvp() reuses. A search that needs the centre forces asks here so the forward products that follow make one force call each.
        """

    def invalidate_hvp(self) -> None:
        """Drop the centre hvp() reuses."""

    def hvp_counts(self) -> dict:
        """
        Products, force calls, centre reuses and analytic products of hvp() and hvp_centre() so far.
        """

    def reset_hvp_counts(self) -> None:
        """Zero hvp_counts(). The centre stays."""

    def has_analytic_hvp(self) -> bool:
        """Whether hvp(scheme='auto') uses the kernel's own product."""

    def derivative_caps(self) -> dict:
        """
        Which analytic, dual-number and finite-difference schemes hvp() and hessian() have here, with the force calls of the differenced ones.
        """

    def derivative_counts(self) -> dict:
        """
        Products and Hessians by the scheme that ran, and the force calls of central Hessians, so far. reset_hvp_counts() zeros them.
        """

class FeHePot:
    def __init__(self) -> None: ...

    def caps(self) -> dict: ...

    def __call__(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)]) -> tuple: ...

    def evaluate(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], compute_stress: bool = False) -> dict:
        """
        Energy, forces, variance, and the Cauchy stress when compute_stress is true and the kernel computes one. The kernel runs with the interpreter released.
        """

    def evaluate_batch(self, positions: list, atom_types: list, box: list, n_threads: int = 0) -> list:
        """
        One detached BatchEvaluator call. results[i] matches a serial call on inputs[i], bit for bit. n_threads 0 uses the hardware concurrency.
        """

    def hvp(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], direction: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], step: float = 0.0, scheme: str = 'auto') -> Annotated[NDArray[numpy.float64], dict(order='C')]:
        """
        Hessian-vector product H @ direction, shape (N, 3). 'forward' reuses the forces of the last geometry this object evaluated, so k products at one geometry cost k + 1 force calls; 'central' costs 2 a product and is second order in step; 'analytic' uses the kernel's own product and 'ad' its dual-number product; 'exact' is analytic, else ad, and never differences; 'auto' is analytic where the kernel has one, otherwise forward. hvp_resolved() also returns the scheme that ran. step 0 is 1e-3 Angstrom. The kernel runs with the interpreter released.
        """

    def hvp_resolved(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], direction: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], step: float = 0.0, scheme: str = 'auto') -> tuple:
        """
        hvp() as (product, scheme): scheme is the one that ran, so 'auto' reports 'analytic' or 'forward' and 'exact' reports 'analytic' or 'ad'.
        """

    def hessian(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], scheme: str, step: float = 0.0) -> tuple:
        """
        (hessian, scheme): the dense Hessian, shape (3N, 3N), coordinate 3 i + k for axis k of atom i, and the scheme that ran. scheme has no default: 'analytic' and 'ad' use the kernel's closed-form and dual-number Hessians, 'exact' is analytic, else ad, and each is refused when the kernel lacks it; 'central' differences the forces with 6N calls. step 0 is 1e-3 Angstrom. The kernel runs with the interpreter released.
        """

    def hvp_centre(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)]) -> tuple:
        """
        (energy, forces, variance) at the geometry, from the centre that hvp() reuses. A search that needs the centre forces asks here so the forward products that follow make one force call each.
        """

    def invalidate_hvp(self) -> None:
        """Drop the centre hvp() reuses."""

    def hvp_counts(self) -> dict:
        """
        Products, force calls, centre reuses and analytic products of hvp() and hvp_centre() so far.
        """

    def reset_hvp_counts(self) -> None:
        """Zero hvp_counts(). The centre stays."""

    def has_analytic_hvp(self) -> bool:
        """Whether hvp(scheme='auto') uses the kernel's own product."""

    def derivative_caps(self) -> dict:
        """
        Which analytic, dual-number and finite-difference schemes hvp() and hessian() have here, with the force calls of the differenced ones.
        """

    def derivative_counts(self) -> dict:
        """
        Products and Hessians by the scheme that ran, and the force calls of central Hessians, so far. reset_hvp_counts() zeros them.
        """

class CuH2Pot:
    def __init__(self) -> None: ...

    def caps(self) -> dict: ...

    def __call__(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)]) -> tuple: ...

    def evaluate(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], compute_stress: bool = False) -> dict:
        """
        Energy, forces, variance, and the Cauchy stress when compute_stress is true and the kernel computes one. The kernel runs with the interpreter released.
        """

    def evaluate_batch(self, positions: list, atom_types: list, box: list, n_threads: int = 0) -> list:
        """
        One detached BatchEvaluator call. results[i] matches a serial call on inputs[i], bit for bit. n_threads 0 uses the hardware concurrency.
        """

    def hvp(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], direction: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], step: float = 0.0, scheme: str = 'auto') -> Annotated[NDArray[numpy.float64], dict(order='C')]:
        """
        Hessian-vector product H @ direction, shape (N, 3). 'forward' reuses the forces of the last geometry this object evaluated, so k products at one geometry cost k + 1 force calls; 'central' costs 2 a product and is second order in step; 'analytic' uses the kernel's own product and 'ad' its dual-number product; 'exact' is analytic, else ad, and never differences; 'auto' is analytic where the kernel has one, otherwise forward. hvp_resolved() also returns the scheme that ran. step 0 is 1e-3 Angstrom. The kernel runs with the interpreter released.
        """

    def hvp_resolved(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], direction: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], step: float = 0.0, scheme: str = 'auto') -> tuple:
        """
        hvp() as (product, scheme): scheme is the one that ran, so 'auto' reports 'analytic' or 'forward' and 'exact' reports 'analytic' or 'ad'.
        """

    def hessian(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], scheme: str, step: float = 0.0) -> tuple:
        """
        (hessian, scheme): the dense Hessian, shape (3N, 3N), coordinate 3 i + k for axis k of atom i, and the scheme that ran. scheme has no default: 'analytic' and 'ad' use the kernel's closed-form and dual-number Hessians, 'exact' is analytic, else ad, and each is refused when the kernel lacks it; 'central' differences the forces with 6N calls. step 0 is 1e-3 Angstrom. The kernel runs with the interpreter released.
        """

    def hvp_centre(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)]) -> tuple:
        """
        (energy, forces, variance) at the geometry, from the centre that hvp() reuses. A search that needs the centre forces asks here so the forward products that follow make one force call each.
        """

    def invalidate_hvp(self) -> None:
        """Drop the centre hvp() reuses."""

    def hvp_counts(self) -> dict:
        """
        Products, force calls, centre reuses and analytic products of hvp() and hvp_centre() so far.
        """

    def reset_hvp_counts(self) -> None:
        """Zero hvp_counts(). The centre stays."""

    def has_analytic_hvp(self) -> bool:
        """Whether hvp(scheme='auto') uses the kernel's own product."""

    def derivative_caps(self) -> dict:
        """
        Which analytic, dual-number and finite-difference schemes hvp() and hessian() have here, with the force calls of the differenced ones.
        """

    def derivative_counts(self) -> dict:
        """
        Products and Hessians by the scheme that ran, and the force calls of central Hessians, so far. reset_hvp_counts() zeros them.
        """

class WaterHPot:
    def __init__(self) -> None: ...

    def caps(self) -> dict: ...

    def __call__(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)]) -> tuple: ...

    def evaluate(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], compute_stress: bool = False) -> dict:
        """
        Energy, forces, variance, and the Cauchy stress when compute_stress is true and the kernel computes one. The kernel runs with the interpreter released.
        """

    def evaluate_batch(self, positions: list, atom_types: list, box: list, n_threads: int = 0) -> list:
        """
        One detached BatchEvaluator call. results[i] matches a serial call on inputs[i], bit for bit. n_threads 0 uses the hardware concurrency.
        """

    def hvp(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], direction: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], step: float = 0.0, scheme: str = 'auto') -> Annotated[NDArray[numpy.float64], dict(order='C')]:
        """
        Hessian-vector product H @ direction, shape (N, 3). 'forward' reuses the forces of the last geometry this object evaluated, so k products at one geometry cost k + 1 force calls; 'central' costs 2 a product and is second order in step; 'analytic' uses the kernel's own product and 'ad' its dual-number product; 'exact' is analytic, else ad, and never differences; 'auto' is analytic where the kernel has one, otherwise forward. hvp_resolved() also returns the scheme that ran. step 0 is 1e-3 Angstrom. The kernel runs with the interpreter released.
        """

    def hvp_resolved(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], direction: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], step: float = 0.0, scheme: str = 'auto') -> tuple:
        """
        hvp() as (product, scheme): scheme is the one that ran, so 'auto' reports 'analytic' or 'forward' and 'exact' reports 'analytic' or 'ad'.
        """

    def hessian(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], scheme: str, step: float = 0.0) -> tuple:
        """
        (hessian, scheme): the dense Hessian, shape (3N, 3N), coordinate 3 i + k for axis k of atom i, and the scheme that ran. scheme has no default: 'analytic' and 'ad' use the kernel's closed-form and dual-number Hessians, 'exact' is analytic, else ad, and each is refused when the kernel lacks it; 'central' differences the forces with 6N calls. step 0 is 1e-3 Angstrom. The kernel runs with the interpreter released.
        """

    def hvp_centre(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)]) -> tuple:
        """
        (energy, forces, variance) at the geometry, from the centre that hvp() reuses. A search that needs the centre forces asks here so the forward products that follow make one force call each.
        """

    def invalidate_hvp(self) -> None:
        """Drop the centre hvp() reuses."""

    def hvp_counts(self) -> dict:
        """
        Products, force calls, centre reuses and analytic products of hvp() and hvp_centre() so far.
        """

    def reset_hvp_counts(self) -> None:
        """Zero hvp_counts(). The centre stays."""

    def has_analytic_hvp(self) -> bool:
        """Whether hvp(scheme='auto') uses the kernel's own product."""

    def derivative_caps(self) -> dict:
        """
        Which analytic, dual-number and finite-difference schemes hvp() and hessian() have here, with the force calls of the differenced ones.
        """

    def derivative_counts(self) -> dict:
        """
        Products and Hessians by the scheme that ran, and the force calls of central Hessians, so far. reset_hvp_counts() zeros them.
        """

class StillingerWeberSi:
    def __init__(self) -> None:
        """
        Stillinger-Weber silicon, Stillinger and Weber, Phys. Rev. B 31, 5262 (1985). Epsilon is the published 2.16723920 eV, not eOn's 2.3149945 eV (ratio 1.068176741337). Energy is eV, lengths are Angstrom. The gradient is dE/dx.
        """

    def __call__(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)]) -> tuple:
        """
        Return (energy, forces, variance) for one configuration. Forces are -dE/dx.
        """

    def caps(self) -> dict: ...

    def evaluate(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], compute_stress: bool = False) -> dict:
        """
        Energy, forces, variance, and, when compute_stress is true, the Cauchy stress, shape (3, 3), in eV/Angstrom^3. The kernel runs detached.
        """

    def energy_gradient(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)]) -> tuple:
        """
        Energy and dE/dx. positions is (n_atoms, 3) or (n_config, n_atoms, 3). A batch shares atom_types and box, and crosses into the library once.
        """

class TersoffSiC:
    def __init__(self) -> None:
        """
        Tersoff silicon-carbon kernel, Tersoff, Phys. Rev. B 39, 5566 (1989). The 1990 erratum sets carbon B to 346.74 eV and d to 4.3484. Carbon beta is dimensionless. Atomic numbers 14 and 6. This class always evaluates the 1989 kernel. The engine name tersoff uses the Fortran silicon gather when every atom is silicon. Energy is eV, lengths are Angstrom. The gradient is dE/dx.
        """

    def __call__(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)]) -> tuple:
        """
        Return (energy, forces, variance) for one configuration. Forces are -dE/dx.
        """

    def caps(self) -> dict: ...

    def evaluate(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], compute_stress: bool = False) -> dict:
        """
        Energy, forces, variance, and, when compute_stress is true, the Cauchy stress, shape (3, 3), in eV/Angstrom^3. The kernel runs detached.
        """

    def energy_gradient(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)]) -> tuple:
        """
        Energy and dE/dx. positions is (n_atoms, 3) or (n_config, n_atoms, 3). A batch shares atom_types and box, and crosses into the library once.
        """

class D3Pot:
    def __init__(self, damping: str = 'bj', functional: str = 'pbe', atm: bool = True) -> None: ...

    def caps(self) -> dict: ...

    def __call__(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)]) -> tuple: ...

    def evaluate(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], compute_stress: bool = False) -> dict:
        """
        Energy, forces, variance, and the Cauchy stress when compute_stress is true and the kernel computes one. The kernel runs with the interpreter released.
        """

    def evaluate_batch(self, positions: list, atom_types: list, box: list, n_threads: int = 0) -> list:
        """
        One detached BatchEvaluator call. results[i] matches a serial call on inputs[i], bit for bit. n_threads 0 uses the hardware concurrency.
        """

    def hvp(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], direction: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], step: float = 0.0, scheme: str = 'auto') -> Annotated[NDArray[numpy.float64], dict(order='C')]:
        """
        Hessian-vector product H @ direction, shape (N, 3). 'forward' reuses the forces of the last geometry this object evaluated, so k products at one geometry cost k + 1 force calls; 'central' costs 2 a product and is second order in step; 'analytic' uses the kernel's own product and 'ad' its dual-number product; 'exact' is analytic, else ad, and never differences; 'auto' is analytic where the kernel has one, otherwise forward. hvp_resolved() also returns the scheme that ran. step 0 is 1e-3 Angstrom. The kernel runs with the interpreter released.
        """

    def hvp_resolved(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], direction: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], step: float = 0.0, scheme: str = 'auto') -> tuple:
        """
        hvp() as (product, scheme): scheme is the one that ran, so 'auto' reports 'analytic' or 'forward' and 'exact' reports 'analytic' or 'ad'.
        """

    def hessian(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], scheme: str, step: float = 0.0) -> tuple:
        """
        (hessian, scheme): the dense Hessian, shape (3N, 3N), coordinate 3 i + k for axis k of atom i, and the scheme that ran. scheme has no default: 'analytic' and 'ad' use the kernel's closed-form and dual-number Hessians, 'exact' is analytic, else ad, and each is refused when the kernel lacks it; 'central' differences the forces with 6N calls. step 0 is 1e-3 Angstrom. The kernel runs with the interpreter released.
        """

    def hvp_centre(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)]) -> tuple:
        """
        (energy, forces, variance) at the geometry, from the centre that hvp() reuses. A search that needs the centre forces asks here so the forward products that follow make one force call each.
        """

    def invalidate_hvp(self) -> None:
        """Drop the centre hvp() reuses."""

    def hvp_counts(self) -> dict:
        """
        Products, force calls, centre reuses and analytic products of hvp() and hvp_centre() so far.
        """

    def reset_hvp_counts(self) -> None:
        """Zero hvp_counts(). The centre stays."""

    def has_analytic_hvp(self) -> bool:
        """Whether hvp(scheme='auto') uses the kernel's own product."""

    def derivative_caps(self) -> dict:
        """
        Which analytic, dual-number and finite-difference schemes hvp() and hessian() have here, with the force calls of the differenced ones.
        """

    def derivative_counts(self) -> dict:
        """
        Products and Hessians by the scheme that ran, and the force calls of central Hessians, so far. reset_hvp_counts() zeros them.
        """

class D4Pot:
    def __init__(self, functional: str = 'pbe', charge: float = 0.0, atm: bool = True, periodic: bool = False) -> None:
        """
        Grimme D4 through dftd4, in eV. functional is a dftd4 method key whose rational damping parameters dftd4 supplies. periodic passes the box as a 3D lattice. The Cauchy stress is returned only when periodic is set and compute_stress is true. Off, the box is ignored.
        """

    def config(self) -> dict: ...

    def caps(self) -> dict: ...

    def __call__(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)]) -> tuple: ...

    def evaluate(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], compute_stress: bool = False) -> dict:
        """
        Energy, forces, variance, and the Cauchy stress when compute_stress is true and the kernel computes one. The kernel runs with the interpreter released.
        """

    def evaluate_batch(self, positions: list, atom_types: list, box: list, n_threads: int = 0) -> list:
        """
        One detached BatchEvaluator call. results[i] matches a serial call on inputs[i], bit for bit. n_threads 0 uses the hardware concurrency.
        """

    def hvp(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], direction: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], step: float = 0.0, scheme: str = 'auto') -> Annotated[NDArray[numpy.float64], dict(order='C')]:
        """
        Hessian-vector product H @ direction, shape (N, 3). 'forward' reuses the forces of the last geometry this object evaluated, so k products at one geometry cost k + 1 force calls; 'central' costs 2 a product and is second order in step; 'analytic' uses the kernel's own product and 'ad' its dual-number product; 'exact' is analytic, else ad, and never differences; 'auto' is analytic where the kernel has one, otherwise forward. hvp_resolved() also returns the scheme that ran. step 0 is 1e-3 Angstrom. The kernel runs with the interpreter released.
        """

    def hvp_resolved(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], direction: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], step: float = 0.0, scheme: str = 'auto') -> tuple:
        """
        hvp() as (product, scheme): scheme is the one that ran, so 'auto' reports 'analytic' or 'forward' and 'exact' reports 'analytic' or 'ad'.
        """

    def hessian(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], scheme: str, step: float = 0.0) -> tuple:
        """
        (hessian, scheme): the dense Hessian, shape (3N, 3N), coordinate 3 i + k for axis k of atom i, and the scheme that ran. scheme has no default: 'analytic' and 'ad' use the kernel's closed-form and dual-number Hessians, 'exact' is analytic, else ad, and each is refused when the kernel lacks it; 'central' differences the forces with 6N calls. step 0 is 1e-3 Angstrom. The kernel runs with the interpreter released.
        """

    def hvp_centre(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)]) -> tuple:
        """
        (energy, forces, variance) at the geometry, from the centre that hvp() reuses. A search that needs the centre forces asks here so the forward products that follow make one force call each.
        """

    def invalidate_hvp(self) -> None:
        """Drop the centre hvp() reuses."""

    def hvp_counts(self) -> dict:
        """
        Products, force calls, centre reuses and analytic products of hvp() and hvp_centre() so far.
        """

    def reset_hvp_counts(self) -> None:
        """Zero hvp_counts(). The centre stays."""

    def has_analytic_hvp(self) -> bool:
        """Whether hvp(scheme='auto') uses the kernel's own product."""

    def derivative_caps(self) -> dict:
        """
        Which analytic, dual-number and finite-difference schemes hvp() and hessian() have here, with the force calls of the differenced ones.
        """

    def derivative_counts(self) -> dict:
        """
        Products and Hessians by the scheme that ran, and the force calls of central Hessians, so far. reset_hvp_counts() zeros them.
        """

class SumPot:
    def __init__(self, terms: list) -> None:
        """
        Weighted sum of child potentials. terms is a list of kind strings or dicts with kind, name (term<i>), weight (1.0, sign allowed), enabled (True) and the kind's fields as for ExprPot. A disabled term is never built or evaluated.
        """

    @property
    def cutoff(self) -> float:
        """
        Largest minimum-image cutoff of the enabled terms, in Angstrom: the periodic cell width the sum needs to exceed twice. A term with no such radius (d2, d2cpmd, d3, d4) counts 0, and a sum of only those is 0.
        """

    @property
    def image_cutoff(self) -> float:
        """
        Largest distance, in Angstrom, at which an enabled term counts a periodic image. It is cutoff, or the cutoff of a d2 term when that is larger.
        """

    def components(self) -> list:
        """
        Per-term record of this thread's last call: name, weight, enabled, evaluated, energy (eV, before the weight), forces (N, 3), variance and stress (3, 3, or None).
        """

    def config(self) -> dict: ...

    def caps(self) -> dict: ...

    def __call__(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)]) -> tuple: ...

    def evaluate(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], compute_stress: bool = False) -> dict:
        """
        Energy, forces, variance, and the Cauchy stress when compute_stress is true and the kernel computes one. The kernel runs with the interpreter released.
        """

    def evaluate_batch(self, positions: list, atom_types: list, box: list, n_threads: int = 0) -> list:
        """
        One detached BatchEvaluator call. results[i] matches a serial call on inputs[i], bit for bit. n_threads 0 uses the hardware concurrency.
        """

    def hvp(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], direction: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], step: float = 0.0, scheme: str = 'auto') -> Annotated[NDArray[numpy.float64], dict(order='C')]:
        """
        Hessian-vector product H @ direction, shape (N, 3). 'forward' reuses the forces of the last geometry this object evaluated, so k products at one geometry cost k + 1 force calls; 'central' costs 2 a product and is second order in step; 'analytic' uses the kernel's own product and 'ad' its dual-number product; 'exact' is analytic, else ad, and never differences; 'auto' is analytic where the kernel has one, otherwise forward. hvp_resolved() also returns the scheme that ran. step 0 is 1e-3 Angstrom. The kernel runs with the interpreter released.
        """

    def hvp_resolved(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], direction: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], step: float = 0.0, scheme: str = 'auto') -> tuple:
        """
        hvp() as (product, scheme): scheme is the one that ran, so 'auto' reports 'analytic' or 'forward' and 'exact' reports 'analytic' or 'ad'.
        """

    def hessian(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], scheme: str, step: float = 0.0) -> tuple:
        """
        (hessian, scheme): the dense Hessian, shape (3N, 3N), coordinate 3 i + k for axis k of atom i, and the scheme that ran. scheme has no default: 'analytic' and 'ad' use the kernel's closed-form and dual-number Hessians, 'exact' is analytic, else ad, and each is refused when the kernel lacks it; 'central' differences the forces with 6N calls. step 0 is 1e-3 Angstrom. The kernel runs with the interpreter released.
        """

    def hvp_centre(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)]) -> tuple:
        """
        (energy, forces, variance) at the geometry, from the centre that hvp() reuses. A search that needs the centre forces asks here so the forward products that follow make one force call each.
        """

    def invalidate_hvp(self) -> None:
        """Drop the centre hvp() reuses."""

    def hvp_counts(self) -> dict:
        """
        Products, force calls, centre reuses and analytic products of hvp() and hvp_centre() so far.
        """

    def reset_hvp_counts(self) -> None:
        """Zero hvp_counts(). The centre stays."""

    def has_analytic_hvp(self) -> bool:
        """Whether hvp(scheme='auto') uses the kernel's own product."""

    def derivative_caps(self) -> dict:
        """
        Which analytic, dual-number and finite-difference schemes hvp() and hessian() have here, with the force calls of the differenced ones.
        """

    def derivative_counts(self) -> dict:
        """
        Products and Hessians by the scheme that ran, and the force calls of central Hessians, so far. reset_hvp_counts() zeros them.
        """

class ExprPot:
    def __init__(self, expression: str, terms: dict) -> None:
        """
        expression is a Lepton string; terms maps names to 'lj'/'morse'/'d3'/'d4' or a dict with kind plus that kind's fields: u0, cutoff, psi, switch_width, tail_correction (lj); De, a, re, cutoff, switch_width (morse); the D3/D4 fields.
        """

    @property
    def expression(self) -> str: ...

    def config(self) -> dict: ...

    @property
    def cutoff(self) -> float:
        """
        Largest minimum-image cutoff of the terms, in Angstrom: the periodic cell width the expression needs to exceed twice. A term with no such radius (d2, d2cpmd, d3, d4) counts 0, and an expression of only those is 0.
        """

    @property
    def image_cutoff(self) -> float:
        """
        Largest distance, in Angstrom, at which a term counts a periodic image. It is cutoff, or the cutoff of a d2 term when that is larger.
        """

    def d_energy_d_term(self, name: str) -> float: ...

    def caps(self) -> dict: ...

    def __call__(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)]) -> tuple: ...

    def evaluate(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], compute_stress: bool = False) -> dict:
        """
        Energy, forces, variance, and the Cauchy stress when compute_stress is true and the kernel computes one. The kernel runs with the interpreter released.
        """

    def evaluate_batch(self, positions: list, atom_types: list, box: list, n_threads: int = 0) -> list:
        """
        One detached BatchEvaluator call. results[i] matches a serial call on inputs[i], bit for bit. n_threads 0 uses the hardware concurrency.
        """

    def hvp(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], direction: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], step: float = 0.0, scheme: str = 'auto') -> Annotated[NDArray[numpy.float64], dict(order='C')]:
        """
        Hessian-vector product H @ direction, shape (N, 3). 'forward' reuses the forces of the last geometry this object evaluated, so k products at one geometry cost k + 1 force calls; 'central' costs 2 a product and is second order in step; 'analytic' uses the kernel's own product and 'ad' its dual-number product; 'exact' is analytic, else ad, and never differences; 'auto' is analytic where the kernel has one, otherwise forward. hvp_resolved() also returns the scheme that ran. step 0 is 1e-3 Angstrom. The kernel runs with the interpreter released.
        """

    def hvp_resolved(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], direction: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], step: float = 0.0, scheme: str = 'auto') -> tuple:
        """
        hvp() as (product, scheme): scheme is the one that ran, so 'auto' reports 'analytic' or 'forward' and 'exact' reports 'analytic' or 'ad'.
        """

    def hessian(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], scheme: str, step: float = 0.0) -> tuple:
        """
        (hessian, scheme): the dense Hessian, shape (3N, 3N), coordinate 3 i + k for axis k of atom i, and the scheme that ran. scheme has no default: 'analytic' and 'ad' use the kernel's closed-form and dual-number Hessians, 'exact' is analytic, else ad, and each is refused when the kernel lacks it; 'central' differences the forces with 6N calls. step 0 is 1e-3 Angstrom. The kernel runs with the interpreter released.
        """

    def hvp_centre(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)]) -> tuple:
        """
        (energy, forces, variance) at the geometry, from the centre that hvp() reuses. A search that needs the centre forces asks here so the forward products that follow make one force call each.
        """

    def invalidate_hvp(self) -> None:
        """Drop the centre hvp() reuses."""

    def hvp_counts(self) -> dict:
        """
        Products, force calls, centre reuses and analytic products of hvp() and hvp_centre() so far.
        """

    def reset_hvp_counts(self) -> None:
        """Zero hvp_counts(). The centre stays."""

    def has_analytic_hvp(self) -> bool:
        """Whether hvp(scheme='auto') uses the kernel's own product."""

    def derivative_caps(self) -> dict:
        """
        Which analytic, dual-number and finite-difference schemes hvp() and hessian() have here, with the force calls of the differenced ones.
        """

    def derivative_counts(self) -> dict:
        """
        Products and Hessians by the scheme that ran, and the force calls of central Hessians, so far. reset_hvp_counts() zeros them.
        """

class IPIPot:
    def __init__(self, address: str, timeout_s: float = 30.0) -> None:
        """
        i-PI socket server. address is unix:/absolute/path, unix:<name> (binds /tmp/ipi_<name>), tcp:<host>:<port>, or tcp:<port>. The driver connects and returns forces. Wire units are bohr and hartree. timeout_s covers connecting and one force exchange.
        """

    def __call__(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)]) -> tuple: ...

    def stress(self) -> object:
        """
        Cauchy stress from the last call, shape (3, 3), in eV/Angstrom^3. None before a successful call.
        """

    @property
    def endpoint(self) -> str: ...

class XcKernel:
    def __init__(self, name: str) -> None: ...

    @staticmethod
    def catalog() -> list[str]: ...

    @property
    def name(self) -> str: ...

    def scal_names(self) -> list[str]: ...

    def contract(self, chi: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], dchi: object | None = None, scal: dict | None = None, lapl_chi: object | None = None, hess_chi: object | None = None) -> Annotated[NDArray[numpy.float64], dict(order='C')]: ...

    @staticmethod
    def fields_from_density(chi: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], dchi: object, density: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], lapl_chi: object | None = None, hess_chi: object | None = None) -> dict: ...

def neighbor_list(positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], cell: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], cutoff: float, quantities: str = 'ijd', full: bool = False, offsets: bool = False) -> object:
    """
    Neighbour arrays selected by quantities. i and j are indices, d is the distance, D is r_j - r_i with shape (npairs, 3), S is the integer shift with that shape. offsets=True appends a CSR row pointer of length natoms + 1 after sorting pairs by i, then j. `i, j, d = rgpot.neighbor_list(positions, cell, cutoff)`.
    """

class LammpsPot:
    def __call__(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)]) -> tuple:
        """Energy, forces and variance. Positions are Angstrom, energy is eV."""

    def caps(self) -> dict: ...

    def evaluate(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], compute_stress: bool = False) -> dict:
        """
        Energy, forces, variance, and the Cauchy stress when compute_stress is true and the kernel computes one. The kernel runs with the interpreter released.
        """

class GromacsPot:
    def __call__(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)]) -> tuple:
        """Energy, forces and variance. Positions are Angstrom, energy is eV."""

    def native_u0(self) -> float:
        """Well depth stored for GROMACS, kJ/mol."""

    def native_cutoff(self) -> float:
        """Cutoff stored for GROMACS, nanometres."""

    def native_psi(self) -> float:
        """Zero crossing stored for GROMACS, nanometres."""

    def caps(self) -> dict: ...

    def evaluate(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], compute_stress: bool = False) -> dict:
        """
        Energy, forces, variance, and the Cauchy stress when compute_stress is true and the kernel computes one. The kernel runs with the interpreter released.
        """

class OpenMMPot:
    def __call__(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)]) -> tuple:
        """Energy, forces and variance. Positions are Angstrom, energy is eV."""

    def native_u0(self) -> float:
        """Well depth stored for OpenMM, kJ/mol."""

    def native_cutoff(self) -> float:
        """Cutoff stored for OpenMM, nanometres."""

    def native_psi(self) -> float:
        """Zero crossing stored for OpenMM, nanometres."""

    def caps(self) -> dict: ...

    def evaluate(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], compute_stress: bool = False) -> dict:
        """
        Energy, forces, variance, and the Cauchy stress when compute_stress is true and the kernel computes one. The kernel runs with the interpreter released.
        """

@overload
def rgpot_lammps_potential(u0: float = 1.0, cutoff: float = 8.0, psi: float = 1.0, engine_path: str = '') -> LammpsPot:
    """
    Shifted 12-6 Lennard-Jones. The constructor dlopens an engine plugin, which stays the backend. engine_path empty searches RGPOT_LAMMPS_ENGINE, LAMMPS_ENGINE, liblammps_engine.so, then liblj_engine.so. u0 is eV; cutoff and psi are Angstrom.
    """

@overload
def rgpot_lammps_potential(config_bytes: bytes, engine_path: str = '') -> LammpsPot:
    """
    Lammpc-backed LAMMPS backend. config_bytes is a flat PotentialConfig message with the lammps arm. engine_path empty tries LAMMPC_LIBRARY and RGPOT_LAMMPC_ENGINE when either is set, else liblammpc.so; any other engine_path is the only library tried.
    """

def rgpot_gromacs_potential(u0: float = 1.0, cutoff: float = 8.0, psi: float = 1.0, engine_path: str = '') -> GromacsPot:
    """
    Shifted 12-6 Lennard-Jones. Nanometres and kJ/mol are stored once. An empty engine_path evaluates in process. A path is a library whose rgpot_md_native_force uses those units.
    """

def rgpot_openmm_potential(u0: float = 1.0, cutoff: float = 8.0, psi: float = 1.0, engine_path: str = '') -> OpenMMPot:
    """
    Shifted 12-6 Lennard-Jones. Nanometres and kJ/mol are stored once. An empty engine_path evaluates in process. A path is a library whose rgpot_md_native_force uses those units, such as libopenmm_engine.so.
    """

class FreeAtomsMap:
    def __init__(self, n_atoms: int) -> None:
        """
        Identity degrees-of-freedom map on 3*n_atoms Cartesian site coordinates.
        """

    @property
    def n_atoms(self) -> int:
        """Number of atoms in the system."""

    @property
    def n_dof(self) -> int:
        """Number of active degrees of freedom (3 * n_atoms)."""

    def pack(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)]) -> Annotated[NDArray[numpy.float64], dict(order='C')]:
        """
        Flatten (n_atoms, 3) Cartesian positions into a 1D coordinate vector of length n_dof.
        """

    def forward(self, q: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)]) -> Annotated[NDArray[numpy.float64], dict(order='C')]:
        """
        Unpack a 1D coordinate vector of length n_dof into (n_atoms, 3) Cartesian positions.
        """

    def pullback(self, forces: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)]) -> Annotated[NDArray[numpy.float64], dict(order='C')]:
        """
        Pull back (n_atoms, 3) Cartesian forces into dE/dq = -forces flattened to length n_dof.
        """

    def evaluate(self, potential: object, q: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], compute_stress: bool = False) -> dict:
        """
        Evaluate a potential through the identity map and return energy, gradient, variance, site positions, site forces, box and stress.
        """

class FrozenAtomsMap:
    def __init__(self, reference_positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], fixed: object) -> None:
        """
        Frozen-atom coordinate map. fixed has shape (n_atoms,) for per-atom masks or (n_atoms, 3) for per-atom per-axis masks (matching readcon's fixed[3]).
        """

    @property
    def n_atoms(self) -> int:
        """Number of atoms in the system."""

    @property
    def n_dof(self) -> int:
        """Number of free Cartesian coordinate components."""

    @property
    def reference_positions(self) -> Annotated[NDArray[numpy.float64], dict(order='C')]:
        """Reference (n_atoms, 3) Cartesian positions for frozen directions."""

    @property
    def fixed_mask(self) -> Annotated[NDArray[numpy.bool_], dict(order='C')]:
        """Boolean (n_atoms, 3) mask where True marks a frozen direction."""

    def pack(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)]) -> Annotated[NDArray[numpy.float64], dict(order='C')]:
        """
        Extract the n_dof free Cartesian coordinates from (n_atoms, 3) positions.
        """

    def forward(self, q: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)]) -> Annotated[NDArray[numpy.float64], dict(order='C')]:
        """
        Scatter n_dof free coordinates onto reference_positions, keeping frozen directions fixed.
        """

    def pullback(self, forces: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)]) -> Annotated[NDArray[numpy.float64], dict(order='C')]:
        """
        Pull back (n_atoms, 3) Cartesian forces into the reduced dE/dq gradient of length n_dof.
        """

    def project_forces(self, forces: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)]) -> Annotated[NDArray[numpy.float64], dict(order='C')]:
        """
        Return a copy of (n_atoms, 3) forces with exact 0.0 on every frozen direction.
        """

    def project_gradient(self, gradient: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)]) -> Annotated[NDArray[numpy.float64], dict(order='C')]:
        """
        Return a copy of an (n_atoms, 3) gradient with exact 0.0 on every frozen direction.
        """

    def evaluate(self, potential: object, q: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], compute_stress: bool = False) -> dict:
        """
        Evaluate a potential at reduced free coordinates q and return the unconstrained energy with reduced gradient of length n_dof.
        """

    def evaluate_projected(self, potential: object, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], compute_stress: bool = False) -> dict:
        """
        Evaluate a potential at full (n_atoms, 3) positions and return the same energy with an (n_atoms, 3) gradient that is exact 0.0 on every frozen direction.
        """

class RigidBody:
    def __init__(self, atom_indices: object, local_positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)]) -> None:
        """
        Definition of one rigid body from system atom indices and (k, 3) body-frame offsets in Angstrom.
        """

    @staticmethod
    def from_positions(atom_indices: object, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], masses: object | None = None) -> tuple:
        """
        Construct a RigidBody and its initial pivot centre (mass-weighted centre of mass when masses is given, geometric centroid otherwise).
        """

    @property
    def atom_indices(self) -> list[int]:
        """System atom indices belonging to this rigid body."""

    @property
    def local_positions(self) -> Annotated[NDArray[numpy.float64], dict(order='C')]:
        """Body-frame offsets d_a with shape (k, 3) in Angstrom."""

class RigidBodiesMap:
    def __init__(self, reference_positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], bodies: Sequence[RigidBody], fixed_ungrouped: object | None = None) -> None:
        """
        Rigid-body degrees-of-freedom map: 6 coordinates (centre, rotvec) per rigid body plus any free ungrouped site coordinates.
        """

    @staticmethod
    def rotation_matrix(rotvec: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)]) -> Annotated[NDArray[numpy.float64], dict(order='C')]:
        """SO(3) exponential map R(theta) = exp([theta]_x), shape (3, 3)."""

    @staticmethod
    def left_jacobian(rotvec: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)]) -> Annotated[NDArray[numpy.float64], dict(order='C')]:
        """SO(3) left Jacobian J_L(theta), shape (3, 3)."""

    @property
    def n_atoms(self) -> int:
        """Total number of atoms in the system."""

    @property
    def n_bodies(self) -> int:
        """Number of rigid bodies."""

    @property
    def n_free_ungrouped(self) -> int:
        """Number of free ungrouped Cartesian coordinate components."""

    @property
    def n_dof(self) -> int:
        """Total degrees of freedom (6 * n_bodies + n_free_ungrouped)."""

    def pack(self, centres: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], rotvecs: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], positions: object | None = None) -> Annotated[NDArray[numpy.float64], dict(order='C')]:
        """
        Pack body centres (n_bodies, 3), rotation vectors (n_bodies, 3) and optional (n_atoms, 3) ungrouped positions into a flat vector.
        """

    def forward(self, q: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)]) -> Annotated[NDArray[numpy.float64], dict(order='C')]:
        """
        Place all rigid-body and ungrouped atoms at Cartesian sites (n_atoms, 3).
        """

    def pullback_body_forces(self, q: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], forces: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)]) -> dict:
        """
        Pull back site forces into per-body net forces, spatial torques, exact dE/dtheta rotation-vector gradients and free ungrouped gradients.
        """

    def pullback(self, q: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], forces: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)]) -> Annotated[NDArray[numpy.float64], dict(order='C')]:
        """Pull back site forces into the flat gradient dE/dq of length n_dof."""

    def evaluate(self, potential: object, q: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object, box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], compute_stress: bool = False) -> dict:
        """
        Evaluate a potential at rigid-body coordinates q and return energy, flat gradient dE/dq, body_forces, body_torques, body_rotvec_gradients, site positions, site forces, box and stress.
        """

class VariableCellMap:
    def __init__(self, reference_positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], reference_box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], fixed_sites: object | None = None, fixed_cell: object | None = None) -> None:
        """
        Variable-cell degrees-of-freedom map over fractional site coordinates s (r_i = s_i H) and row-major 3x3 cell H.
        """

    @property
    def n_atoms(self) -> int:
        """Number of atoms in the system."""

    @property
    def n_free_site_dof(self) -> int:
        """Number of active fractional site coordinate components."""

    @property
    def n_free_cell_dof(self) -> int:
        """Number of active cell matrix components."""

    @property
    def n_dof(self) -> int:
        """Total degrees of freedom (n_free_site_dof + n_free_cell_dof)."""

    def pack(self, positions: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], box: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)]) -> Annotated[NDArray[numpy.float64], dict(order='C')]:
        """
        Pack Cartesian (n_atoms, 3) positions and (3, 3) cell matrix into active fractional-site and cell variables.
        """

    def forward(self, q: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)]) -> tuple:
        """Map active (s, H) variables to Cartesian (positions, box)."""

    def pullback(self, q: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], forces: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], stress: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)]) -> Annotated[NDArray[numpy.float64], dict(order='C')]:
        """
        Pull back (n_atoms, 3) forces and (3, 3) Cauchy stress into (dE/ds, dE/dH).
        """

    def evaluate(self, potential: object, q: Annotated[NDArray[numpy.float64], dict(order='C', device='cpu', writable=False)], atom_types: object) -> dict:
        """
        Evaluate a potential with stress enabled and pull back forces and Cauchy stress into exact (dE/ds, dE/dH).
        """
