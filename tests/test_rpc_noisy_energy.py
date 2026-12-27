# Copyright 2023--present rgpot developers
"""RgpotRpcCalculator against a server whose energy carries an error bar.

The potentials here are in-process stand-ins for the Cap'n Proto client, as
in test_rpc_orbital_key.py. One answers as a QMCPACK server does (an energy,
its standard error and sample count, forcesValid false, no forces); one
answers as a server that predates those fields, whose reply objects do not
have them at all; one as a server of a fitted model (forces, and the
standard deviation of an energy that is not sampled); and one as a server
whose engine library said something with the result.
"""

from __future__ import annotations

import asyncio
import importlib.util
from pathlib import Path
import sys
import types

from ase import Atoms
from ase.calculators.calculator import (
    Calculator,
    PropertyNotImplementedError,
    all_changes,
)
import numpy as np
import pytest

capnp = pytest.importorskip("capnp")

ROOT = Path(__file__).parents[1]
SCHEMA = capnp.load(str(ROOT / "CppCore/rgpot/rpc/Potentials.capnp"))


def _rpc_module():
    rgpot_package = types.ModuleType("rgpot")
    rgpot_package.__path__ = [str(ROOT / "python/rgpot")]
    ase_package = types.ModuleType("rgpot.ase")
    ase_package.__path__ = [str(ROOT / "python/rgpot/ase")]
    sys.modules.setdefault("rgpot", rgpot_package)
    sys.modules.setdefault("rgpot.ase", ase_package)
    for name in ("claim", "rpc"):
        qualified = f"rgpot.ase.{name}"
        spec = importlib.util.spec_from_file_location(
            qualified, ROOT / f"python/rgpot/ase/{name}.py"
        )
        assert spec is not None and spec.loader is not None
        module = importlib.util.module_from_spec(spec)
        sys.modules[qualified] = module
        spec.loader.exec_module(module)
    return sys.modules["rgpot.ase.rpc"]


class NoisyPotential:
    """Answers as potserv does for the QMCPACK backend."""

    def __init__(self) -> None:
        self.calls = 0
        self.keys: list[int | None] = []

    async def getCapabilities(self):
        class Capabilities:
            protocolFamily = "rgpot.potentials"
            protocolMajor = 1
            protocolMinor = 2
            operations = ["energy"]  # noqa: RUF012
            energyStochastic = True

        class Reply:
            capabilities = Capabilities()

        return Reply()

    async def calculate(self, fip):
        self.calls += 1
        self.keys.append(int(fip.orbitalKey) if fip.hasOrbitalKey else None)

        class PotentialResult:
            energy = -30.2125
            forces: list = []  # noqa: RUF012
            stress: list = []  # noqa: RUF012
            energyUncertainty = 0.0063
            energySamples = 31
            forcesValid = False

        class Reply:
            result = PotentialResult()

        return Reply()


class LegacyPotential:
    """Answers as a server built before the stochastic-energy fields."""

    async def getCapabilities(self):
        class Capabilities:
            protocolFamily = "rgpot.potentials"
            protocolMajor = 1
            protocolMinor = 2
            operations = ["energy", "forces"]  # noqa: RUF012

        class Reply:
            capabilities = Capabilities()

        return Reply()

    async def calculate(self, fip):
        class PotentialResult:
            energy = 1.5
            forces = [0.25, 0.0, -0.25]  # noqa: RUF012
            stress: list = []  # noqa: RUF012

        class Reply:
            result = PotentialResult()

        return Reply()


class ModelPotential(LegacyPotential):
    """Answers as potserv does for the GPR backend."""

    async def getCapabilities(self):
        reply = await super().getCapabilities()
        reply.capabilities.energyStochastic = False
        return reply

    async def calculate(self, fip):
        reply = await super().calculate(fip)
        reply.result.energyUncertainty = 0.0125
        reply.result.energySamples = 0
        reply.result.forcesValid = True
        return reply


class TalkingPotential(LegacyPotential):
    """Answers with what the engine of the server said."""

    message = "onec: ok (state not guarded)\ntwoc: second"

    async def calculate(self, fip):
        reply = await super().calculate(fip)
        reply.result.engineMessage = self.message
        return reply


def _calculator(potential):
    rpc = _rpc_module()
    calculator = object.__new__(rpc.RgpotRpcCalculator)
    Calculator.__init__(calculator)
    calculator._schema = SCHEMA
    calculator._pot = potential
    calculator._server_protocol_minor = None
    calculator._orbital_key = None
    calculator._server_has_stress = False
    calculator._claim = sys.modules["rgpot.ase.claim"].ConnectionClaim(
        "RgpotRpcCalculator"
    )
    calculator._loop = asyncio.new_event_loop()
    return calculator


def test_stochastic_reply_carries_the_error_bar_and_no_forces() -> None:
    calculator = _calculator(NoisyPotential())
    evaluated = asyncio.run(
        calculator._calculate_async(np.zeros((2, 3)), [1, 1], np.eye(3))
    )
    assert evaluated["energy"] == -30.2125
    assert evaluated["free_energy"] == -30.2125
    assert evaluated["energy_uncertainty"] == 0.0063
    assert evaluated["energy_samples"] == 31
    assert "forces" not in evaluated


def test_legacy_reply_decodes_with_the_defaults() -> None:
    calculator = _calculator(LegacyPotential())
    evaluated = asyncio.run(
        calculator._calculate_async(np.zeros((1, 3)), [8], np.eye(3))
    )
    assert evaluated["energy"] == 1.5
    assert evaluated["forces"].shape == (1, 3)
    assert evaluated["forces"].tolist() == [[0.25, 0.0, -0.25]]
    assert "energy_uncertainty" not in evaluated
    assert "energy_samples" not in evaluated


def test_ase_properties_follow_the_stochastic_capability() -> None:
    calculator = _calculator(NoisyPotential())
    atoms = Atoms("H2", positions=[[0.0, 0.0, 0.0], [0.0, 0.0, 0.74]])
    atoms.info["rgpot_orbital_key"] = 5
    try:
        calculator.calculate(atoms, ["energy"], all_changes)
        assert calculator.energy_stochastic
        assert calculator.implemented_properties == ["energy", "free_energy"]
        assert calculator.results["energy"] == -30.2125
        assert calculator.results["energy_uncertainty"] == 0.0063
        assert calculator.results["energy_samples"] == 31
        assert "forces" not in calculator.results
        assert calculator._pot.keys == [5]

        atoms.calc = calculator
        assert atoms.get_potential_energy() == -30.2125
        assert calculator.get_energy_uncertainty(atoms) == 0.0063
        assert calculator.get_energy_samples(atoms) == 31
        with pytest.raises(PropertyNotImplementedError):
            atoms.get_forces()
        with pytest.raises(PropertyNotImplementedError, match="no forces"):
            calculator.calculate(atoms, ["forces"], all_changes)
    finally:
        calculator._loop.close()


def test_a_fitted_model_states_its_deviation_beside_the_forces() -> None:
    calculator = _calculator(ModelPotential())
    atoms = Atoms("O", positions=[[0.0, 0.0, 0.0]])
    try:
        calculator.calculate(atoms, ["energy", "forces"], all_changes)
        assert not calculator.energy_stochastic
        assert calculator.implemented_properties == [
            "energy",
            "free_energy",
            "forces",
        ]
        assert calculator.results["forces"].tolist() == [[0.25, 0.0, -0.25]]
        assert calculator.results["energy_uncertainty"] == 0.0125
        assert calculator.results["energy_samples"] == 0
        atoms.calc = calculator
        assert calculator.get_energy_uncertainty(atoms) == 0.0125
        assert calculator.get_energy_samples(atoms) == 0
    finally:
        calculator._loop.close()


def test_ase_properties_of_a_legacy_server_are_unchanged() -> None:
    calculator = _calculator(LegacyPotential())
    atoms = Atoms("O", positions=[[0.0, 0.0, 0.0]])
    try:
        calculator.calculate(atoms, ["energy", "forces"], all_changes)
        assert not calculator.energy_stochastic
        assert calculator.implemented_properties == [
            "energy",
            "free_energy",
            "forces",
        ]
        assert calculator.results["forces"].shape == (1, 3)
        atoms.calc = calculator
        assert calculator.get_energy_uncertainty(atoms) == 0.0
        assert calculator.get_energy_samples(atoms) == 0
    finally:
        calculator._loop.close()


def test_the_engine_message_comes_with_the_energy(capsys) -> None:
    potential = TalkingPotential()
    calculator = _calculator(potential)
    atoms = Atoms("O", positions=[[0.0, 0.0, 0.0]])
    atoms.calc = calculator
    try:
        assert calculator.get_engine_message(atoms) == potential.message
        assert calculator.results["engine_message"] == potential.message
        assert calculator.results["energy"] == 1.5
        shown = "rgpot: onec: ok (state not guarded)\nrgpot: twoc: second\n"
        assert capsys.readouterr().err == shown

        # A line shows once in the process, and the result keeps it each time.
        atoms.positions[0, 0] = 0.1
        potential.message = "twoc: second\nonec: third"
        assert atoms.get_potential_energy() == 1.5
        assert calculator.get_engine_message() == potential.message
        assert capsys.readouterr().err == "rgpot: onec: third\n"

        # Nothing of an earlier result stays with a later one.
        atoms.positions[0, 0] = 0.2
        potential.message = ""
        assert calculator.get_engine_message(atoms) == ""
        assert "engine_message" not in calculator.results
        assert capsys.readouterr().err == ""
    finally:
        calculator._loop.close()


def test_a_server_of_this_process_shows_the_message_itself(capsys) -> None:
    calculator = _calculator(TalkingPotential())
    calculator._server_proc = object()
    atoms = Atoms("O", positions=[[0.0, 0.0, 0.0]])
    try:
        assert calculator.get_engine_message(atoms) == TalkingPotential.message
        assert capsys.readouterr().err == ""
    finally:
        calculator._server_proc = None
        calculator._loop.close()


def test_a_server_that_predates_the_message_has_none(capsys) -> None:
    calculator = _calculator(LegacyPotential())
    atoms = Atoms("O", positions=[[0.0, 0.0, 0.0]])
    try:
        assert calculator.get_engine_message(atoms) == ""
        assert "engine_message" not in calculator.results
        assert capsys.readouterr().err == ""
    finally:
        calculator._loop.close()
