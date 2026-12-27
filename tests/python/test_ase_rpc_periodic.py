# MIT License
# Copyright 2023--present rgpot developers
"""Periodic capability on the potserv stress path.

A potential that publishes stress without applying periodic boundaries is
refused when the client asks for stress on a fully periodic cell. A
potential that does apply them still returns stress. When a server predates
the field or leaves ``periodic`` unset, the client reads ``unknown`` and
keeps the previous behaviour, returning stress.
"""

from __future__ import annotations

import asyncio
from pathlib import Path
from types import SimpleNamespace
from typing import Any

import numpy as np
import pytest
from ase.calculators.calculator import Calculator, PropertyNotImplementedError

pytest.importorskip("capnp")

from rgpot.ase import RgpotCalculator, RgpotRpcCalculator
from rgpot.ase.claim import ConnectionClaim
from rgpot.ase.rpc import _capnp, _periodic_support, _schema_path
from support import lj_crystal, lj_dimer


_DIAGONAL_STRESS = [1.0, 0.0, 0.0, 0.0, 2.0, 0.0, 0.0, 0.0, 3.0]
_DIAGONAL_VOIGT = [1.0, 2.0, 3.0, 0.0, 0.0, 0.0]


class _FakePotential:
    """Cap'n Proto stand-in whose capabilities message the test supplies."""

    def __init__(self, capabilities: Any, stress: list[float]) -> None:
        self._capabilities = capabilities
        self._stress = stress
        self.stress_calls = 0

    async def getCapabilities(self) -> Any:
        return SimpleNamespace(capabilities=self._capabilities)

    async def _reply(self, natoms: int) -> Any:
        result = SimpleNamespace(
            energy=-1.25,
            forces=[0.0] * (3 * natoms),
            stress=self._stress,
        )
        return SimpleNamespace(result=result)

    async def calculate(self, fip: Any) -> Any:
        return await self._reply(len(fip.atmnrs))

    async def calculateStress(self, fip: Any) -> Any:
        self.stress_calls += 1
        return await self._reply(len(fip.atmnrs))


class _OfflineCalculator(RgpotRpcCalculator):
    """Calculator wired to a fake capability instead of a socket."""

    def __init__(self, pot: _FakePotential) -> None:
        Calculator.__init__(self)
        self._claim = ConnectionClaim("RgpotRpcCalculator")
        self._schema = _capnp().load(str(_schema_path()))
        self._loop = asyncio.new_event_loop()
        self._closed = False
        self._pot = pot
        self._server_proc = None
        self._orbital_key = None
        self._server_has_stress = False
        self._server_has_forces = True
        self._server_energy_stochastic = False
        self._server_periodic = None

    def close(self) -> None:
        if not self._closed:
            self._closed = True
            self._loop.close()


def _capabilities(*operations: str, periodic: str | None = None) -> Any:
    message = _capnp().load(str(_schema_path())).Capabilities.new_message()
    message.operations = list(operations)
    if periodic is not None:
        message.periodic = periodic
    return message


def _triclinic_lj() -> Any:
    atoms = lj_crystal()
    atoms.set_cell(
        [[35.0, 0.0, 0.0], [3.0, 34.0, 0.0], [2.0, -1.0, 33.0]],
        scale_atoms=False,
    )
    return atoms


def test_unset_periodic_capability_keeps_stress_on_a_periodic_cell() -> None:
    """An older reply, and an unset field, still return stress."""
    bare = SimpleNamespace(operations=["energy", "forces", "stress"])
    assert _periodic_support(bare) is None

    unset = _capabilities("energy", "forces", "stress")
    assert str(unset.periodic) == "unknown"
    assert int(unset.periodic.raw) == 0
    assert _periodic_support(unset) is None
    explicit = _capabilities("energy", "forces", "stress", periodic="unknown")
    assert _periodic_support(explicit) is None

    pot = _FakePotential(unset, _DIAGONAL_STRESS)
    calc = _OfflineCalculator(pot)
    try:
        atoms = lj_crystal()
        atoms.calc = calc
        np.testing.assert_allclose(atoms.get_stress(), _DIAGONAL_VOIGT)
        assert pot.stress_calls == 1
        assert calc._server_periodic is None
        assert "stress" in calc.implemented_properties
    finally:
        calc.close()


def test_unsupported_periodic_capability_refuses_before_the_stress_call() -> None:
    """The refusal is client-side and does not replace the older errors."""
    message = _capabilities(
        "energy", "forces", "stress", periodic="unsupported"
    )
    assert _periodic_support(message) is False
    pot = _FakePotential(message, _DIAGONAL_STRESS)
    calc = _OfflineCalculator(pot)
    try:
        atoms = lj_crystal()
        atoms.calc = calc
        assert atoms.get_potential_energy() == -1.25
        assert "stress" not in calc.results
        assert pot.stress_calls == 0
        with pytest.raises(
            PropertyNotImplementedError,
            match="does not apply periodic boundaries",
        ):
            atoms.get_stress()
        assert pot.stress_calls == 0
        assert "stress" in calc.implemented_properties

        cluster = lj_dimer()
        cluster.calc = calc
        with pytest.raises(PropertyNotImplementedError, match="fully periodic"):
            cluster.get_stress()
        assert pot.stress_calls == 0
    finally:
        calc.close()

    missing = _capabilities("energy", "forces", periodic="unsupported")
    pot = _FakePotential(missing, _DIAGONAL_STRESS)
    calc = _OfflineCalculator(pot)
    try:
        atoms = lj_crystal()
        atoms.calc = calc
        with pytest.raises(
            PropertyNotImplementedError, match="does not provide stress"
        ):
            atoms.get_stress()
        assert pot.stress_calls == 0
    finally:
        calc.close()


def test_supported_periodic_capability_and_reconfigure_to_unsupported() -> None:
    """Supported returns stress; a later switch to unsupported refuses cached stress."""
    supported = _capabilities("energy", "forces", "stress", periodic="supported")
    assert _periodic_support(supported) is True
    pot = _FakePotential(supported, _DIAGONAL_STRESS)
    calc = _OfflineCalculator(pot)
    try:
        atoms = lj_crystal()
        atoms.calc = calc
        np.testing.assert_allclose(atoms.get_stress(), _DIAGONAL_VOIGT)
        assert pot.stress_calls == 1
        assert calc._server_periodic is True

        pot._capabilities = _capabilities(
            "energy", "forces", "stress", periodic="unsupported"
        )
        with pytest.raises(
            PropertyNotImplementedError,
            match="does not apply periodic boundaries",
        ):
            atoms.get_stress()
        assert pot.stress_calls == 1
        assert calc._server_periodic is False
    finally:
        calc.close()


@pytest.mark.parametrize("periodic", [None, "unknown", "supported", "unsupported"])
@pytest.mark.parametrize(
    "pbc",
    [(True, True, False), (True, False, False)],
)
def test_partially_periodic_cell_behaves_consistently(
    periodic: str | None, pbc: tuple[bool, bool, bool]
) -> None:
    """Partially periodic cells allow energy/forces and refuse stress with the cell error."""
    message = _capabilities("energy", "forces", "stress", periodic=periodic)
    pot = _FakePotential(message, _DIAGONAL_STRESS)
    calc = _OfflineCalculator(pot)
    try:
        atoms = lj_crystal()
        atoms.set_pbc(pbc)
        atoms.calc = calc
        assert atoms.get_potential_energy() == -1.25
        assert atoms.get_forces().shape == (len(atoms), 3)
        assert "stress" not in calc.results
        with pytest.raises(PropertyNotImplementedError, match="fully periodic"):
            atoms.get_stress()
        assert pot.stress_calls == 0
    finally:
        calc.close()


@pytest.mark.rpc
def test_nonperiodic_potential_refuses_stress_on_a_periodic_cell(
    potserv_bin: Path,
) -> None:
    atoms = lj_crystal()
    with RgpotRpcCalculator.spawn(str(potserv_bin), potential="LJCluster") as rpc:
        assert rpc._server_periodic is False
        assert "stress" in rpc.implemented_properties
        atoms.calc = rpc
        energy = atoms.get_potential_energy()
        assert np.isfinite(energy)
        with pytest.raises(
            PropertyNotImplementedError,
            match="does not apply periodic boundaries",
        ):
            atoms.get_stress()
        forces = atoms.get_forces()
        assert forces.shape == (len(atoms), 3)
        assert np.all(np.isfinite(forces))


@pytest.mark.rpc
def test_periodic_capable_potential_still_returns_stress(
    potserv_bin: Path,
) -> None:
    atoms = _triclinic_lj()
    local = atoms.copy()
    local.calc = RgpotCalculator("lj")
    reference = local.get_stress()
    assert reference.shape == (6,)

    remote = atoms.copy()
    with RgpotRpcCalculator.spawn(str(potserv_bin), potential="LJ") as rpc:
        assert rpc._server_periodic is True
        assert "stress" in rpc.implemented_properties
        remote.calc = rpc
        got = remote.get_stress()
    np.testing.assert_allclose(got, reference, rtol=1e-10, atol=1e-12)
