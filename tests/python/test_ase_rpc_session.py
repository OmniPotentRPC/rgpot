# MIT License
# Copyright 2023--present rgpot developers
"""What RgpotRpcCalculator asks of a server.

The calculator keeps the capabilities it read when it connected. These tests
count its requests and change the server behind the connection.
"""

from __future__ import annotations

import asyncio
import subprocess
from pathlib import Path
from types import SimpleNamespace
from typing import Any

import numpy as np
import pytest
from ase.calculators.calculator import Calculator, PropertyNotImplementedError

pytest.importorskip("capnp")

from rgpot._schema import load_potentials_schema
from rgpot.ase import RgpotCalculator, RgpotRpcCalculator
from rgpot.ase.claim import ConnectionClaim
from support import lj_crystal, lj_dimer

_STRESS = [1.0, 0.0, 0.0, 0.0, 2.0, 0.0, 0.0, 0.0, 3.0]


class _Server:
    """Stand-in for the Cap'n Proto capability that counts its requests."""

    def __init__(self, *operations: str, periodic: str = "supported") -> None:
        self.asked = 0
        self.fail = False
        self.unasked_stress = False
        self.serve(*operations, periodic=periodic)

    def serve(self, *operations: str, periodic: str = "supported") -> None:
        """Serve another potential from here on, as ``configure`` does."""
        self._capabilities = SimpleNamespace(
            operations=list(operations),
            energyStochastic="forces" not in operations,
            periodic=periodic,
        )
        self._forces = "forces" in operations

    async def getCapabilities(self) -> Any:
        self.asked += 1
        return SimpleNamespace(capabilities=self._capabilities)

    async def calculate(self, fip: Any, stress: bool = False) -> Any:
        if self.fail:
            raise ConnectionError("peer closed")
        return SimpleNamespace(
            result=SimpleNamespace(
                energy=-1.0,
                forces=[0.0] * len(fip.pos) if self._forces else [],
                forcesValid=self._forces,
                energyUncertainty=0.0 if self._forces else 0.5,
                stress=_STRESS if stress or self.unasked_stress else [],
            )
        )

    async def calculateStress(self, fip: Any) -> Any:
        return await self.calculate(fip, stress=True)


class _OfflineCalculator(RgpotRpcCalculator):
    """Calculator connected to a :class:`_Server` instead of a socket."""

    def __init__(self, server: _Server) -> None:
        Calculator.__init__(self)
        self._claim = ConnectionClaim("RgpotRpcCalculator")
        self._schema = load_potentials_schema()
        self._loop = asyncio.new_event_loop()
        self._closed = False
        self._pot = server
        self._server_proc = None
        self._orbital_key = None
        self._loop.run_until_complete(self._refresh_capabilities_async())

    def close(self) -> None:
        if not self._closed:
            self._closed = True
            self._loop.close()


def _moved(atoms: Any, step: int) -> Any:
    moved = atoms.copy()
    moved.positions[0, 0] += 1e-3 * step
    return moved


def test_energy_and_forces_ask_once_per_connection() -> None:
    server = _Server("energy", "forces", "stress")
    with _OfflineCalculator(server) as calc:
        for step in range(5):
            calc.calculate(_moved(lj_crystal(), step), ["energy", "forces"])
        assert server.asked == 1


def test_each_stress_asks_once_more() -> None:
    server = _Server("energy", "forces", "stress")
    with _OfflineCalculator(server) as calc:
        atoms = lj_crystal()
        atoms.calc = calc
        atoms.get_stress()
        assert server.asked == 2
        # A stored stress is checked too.
        atoms.get_stress()
        assert server.asked == 3
        calc.calculate(_moved(atoms, 1), ["stress"])
        assert server.asked == 4


def test_a_server_that_stops_returning_forces_is_noticed() -> None:
    server = _Server("energy", "forces")
    with _OfflineCalculator(server) as calc:
        atoms = lj_dimer()
        calc.calculate(atoms, ["energy", "forces"])
        server.serve("energy")
        with pytest.raises(PropertyNotImplementedError, match="no forces"):
            calc.calculate(_moved(atoms, 1), ["energy", "forces"])
        assert calc.energy_stochastic
        assert calc.implemented_properties == ["energy", "free_energy"]


def test_a_server_that_starts_returning_forces_is_noticed() -> None:
    server = _Server("energy")
    with _OfflineCalculator(server) as calc:
        atoms = lj_dimer()
        with pytest.raises(PropertyNotImplementedError, match="no forces"):
            calc.calculate(atoms, ["forces"])
        server.serve("energy", "forces")
        calc.calculate(_moved(atoms, 1), ["forces"])
        assert calc.results["forces"].shape == (2, 3)

        server.serve("energy")
        calc.calculate(_moved(atoms, 2), ["energy"])
        assert calc.implemented_properties == ["energy", "free_energy"]
        server.serve("energy", "forces")
        calc.calculate(_moved(atoms, 3), ["energy"])
        assert calc.implemented_properties == ["energy", "free_energy", "forces"]


def test_an_unasked_stress_is_kept_only_from_a_periodic_potential() -> None:
    server = _Server("energy", "forces", "stress")
    server.unasked_stress = True
    with _OfflineCalculator(server) as calc:
        atoms = lj_crystal()
        calc.calculate(atoms, ["energy", "forces"])
        assert calc.results["stress"].tolist() == [1.0, 2.0, 3.0, 0.0, 0.0, 0.0]

        server.serve("energy", "forces", "stress", periodic="unsupported")
        calc.reset()
        calc.calculate(_moved(atoms, 1), ["energy", "forces"])
        assert "stress" not in calc.results


def test_a_failed_call_asks_again() -> None:
    server = _Server("energy", "forces")
    with _OfflineCalculator(server) as calc:
        atoms = lj_dimer()
        server.fail = True
        with pytest.raises(RuntimeError, match="RPC calculate failed"):
            calc.calculate(atoms, ["energy"])
        server.fail = False
        server.serve("energy", "forces", "stress")
        calc.calculate(atoms, ["energy"])
        assert server.asked == 2
        assert "stress" in calc.implemented_properties


@pytest.mark.rpc
def test_a_restarted_server_is_an_error_and_not_another_potential(
    potserv_factory: Any,
) -> None:
    server = potserv_factory("LJ")
    atoms = lj_crystal()
    with RgpotRpcCalculator(host=server.host, port=server.port) as calc:
        calc.calculate(atoms, ["energy", "forces"])
        server.process.kill()
        server.process.wait(timeout=5)
        replacement = subprocess.Popen(
            [str(server.binary), str(server.port), "Morse"],
            stdout=subprocess.DEVNULL,
            stderr=subprocess.DEVNULL,
        )
        try:
            for step in (1, 2):
                with pytest.raises(RuntimeError, match="RPC"):
                    calc.calculate(_moved(atoms, step), ["energy", "forces"])
        finally:
            replacement.kill()
            replacement.wait(timeout=5)


@pytest.mark.rpc
def test_rpc_energy_and_forces_are_those_of_the_potential(
    potserv_bin: Path,
) -> None:
    local = RgpotCalculator("lj")
    with RgpotRpcCalculator.spawn(str(potserv_bin), potential="LJ") as calc:
        for step in range(3):
            atoms = _moved(lj_crystal() * (3, 3, 3), step)
            calc.calculate(atoms, ["energy", "forces"])
            local.calculate(atoms, ["energy", "forces"])
            np.testing.assert_allclose(
                calc.results["energy"], local.results["energy"], rtol=1e-12
            )
            np.testing.assert_allclose(
                calc.results["forces"], local.results["forces"], rtol=0, atol=1e-10
            )
