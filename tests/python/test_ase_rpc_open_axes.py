# MIT License
# Copyright 2023--present rgpot developers
"""``pbc`` with an open axis in a full cell, through ``RgpotRpcCalculator``.

The in-process calculator is the reference. It leaves the open axes out of the
box that it hands to the kernel.
"""

from __future__ import annotations

import warnings
from types import SimpleNamespace
from typing import Any

import numpy as np
import pytest
from ase import Atoms
from ase.calculators.calculator import CalculatorError

pytest.importorskip("capnp")

from rgpot.ase import RgpotCalculator, RgpotRpcCalculator
from test_ase_rpc_session import _OfflineCalculator, _Server

_SKEWED = [[12.0, 0.0, 0.0], [2.0, 12.0, 0.0], [-1.0, 1.5, 12.0]]


def _chain(pbc: Any) -> Atoms:
    """Platinum over 10 Angstrom, in a cell of 12."""
    return Atoms(
        "Pt5", positions=[[2.5 * i, 0, 0] for i in range(5)], cell=[12] * 3, pbc=pbc
    )


class _FlagServer(_Server):
    """Stand-in server that says ``open_axes`` and keeps the flags it got."""

    def __init__(self, open_axes: str | None) -> None:
        super().__init__("energy", "forces")
        self.flags: list[list[bool]] = []
        self.answer(open_axes)

    def answer(self, open_axes: str | None) -> None:
        """Serve another potential, as ``configure`` does."""
        if open_axes is None:
            vars(self._capabilities).pop("openAxes", None)
        else:
            self._capabilities.openAxes = SimpleNamespace(name=open_axes)

    async def calculate(self, fip: Any, stress: bool = False) -> Any:
        self.flags.append(list(fip.periodic))
        return await super().calculate(fip, stress)


@pytest.mark.parametrize("support", ["supported", "simulationBox"])
def test_the_flags_go_with_the_cell_of_the_user(support: str) -> None:
    server = _FlagServer(support)
    with _OfflineCalculator(server) as calc, warnings.catch_warnings():
        warnings.simplefilter("error")
        for pbc in (False, True, (True, True, False)):
            calc.calculate(_chain(pbc), ["energy"])
        calc.calculate(Atoms("Pt", positions=[[0, 0, 0]]), ["energy"])
    assert server.flags == [[False] * 3, [], [True, True, False], []]


@pytest.mark.parametrize("answer", ["unknown", None])
def test_a_server_that_does_not_say_is_warned_about_once(answer: Any) -> None:
    server = _FlagServer(answer)
    with _OfflineCalculator(server) as calc:
        with pytest.warns(UserWarning, match="does not say whether") as caught:
            calc.calculate(_chain(False), ["energy"])
            calc.calculate(_chain((True, True, False)), ["energy"])
        assert len(caught) == 1
    assert server.flags == [[], []]


def test_a_reconfigured_server_is_asked_before_each_open_axis() -> None:
    server = _FlagServer("supported")
    with _OfflineCalculator(server) as calc:
        calc.calculate(_chain(False), ["energy"])
        server.answer("unsupported")
        with pytest.raises(CalculatorError, match="pbc leaves one open"):
            calc.calculate(_chain(False), ["energy"])
        calc.calculate(_chain(True), ["energy"])
        server.answer("supported")
        calc.calculate(_chain(False), ["energy"])
    assert server.flags == [[False] * 3, [], [False] * 3]


def test_each_frame_of_a_batch_carries_its_flags() -> None:
    server = _FlagServer("supported")
    frames = [_chain(pbc) for pbc in (False, True, (True, True, False))]
    with _OfflineCalculator(server) as calc:
        calc.calculate_many(frames)
        server.answer("unsupported")
        with pytest.raises(CalculatorError, match=r"leaves one open.*geometry 1\)"):
            calc.calculate_many([_chain(True), _chain(False)])
    assert server.flags == [[False] * 3, [], [True, True, False]]


@pytest.mark.rpc
def test_a_batch_leaves_the_same_axes_open(potserv_factory: Any) -> None:
    server = potserv_factory("LJ")
    frames = [_chain(pbc) for pbc in (False, True, (True, True, False))]
    direction = np.random.default_rng(3).normal(size=(5, 3))
    with RgpotRpcCalculator(host=server.host, port=server.port) as calc:
        results = calc.calculate_many(frames)
        for frame, result in zip(frames, results, strict=True):
            calc.calculate(frame, ["energy", "forces"])
            assert result["energy"] == calc.results["energy"]
            np.testing.assert_array_equal(result["forces"], calc.results["forces"])
        assert len({result["energy"] for result in results}) == 3
        if calc._server_has_hvp:
            free, periodic = calc.calculate_hvp_many(frames[:2], [direction] * 2)
            alone = _chain(False)
            alone.cell = None
            alone.pbc = False
            [want] = calc.calculate_hvp_many([alone], [direction])
            np.testing.assert_allclose(free, want, rtol=0, atol=1e-10)
            assert np.abs(periodic - want).max() > 1e-6


@pytest.mark.rpc
@pytest.mark.parametrize("name", ["LJ", "Morse"])
@pytest.mark.parametrize("cell", [[12] * 3, _SKEWED], ids=["cube", "skewed"])
@pytest.mark.parametrize(
    "pbc", [False, (True, True, False), (False, False, True), True]
)
def test_an_open_axis_gives_the_in_process_result(
    potserv_factory: Any, name: str, cell: Any, pbc: Any
) -> None:
    server = potserv_factory(name)
    atoms = _chain(pbc)
    atoms.set_cell(cell)
    atoms.rattle(0.05, seed=3)
    local = RgpotCalculator(name.lower())
    local.calculate(atoms, ["energy", "forces"])
    with RgpotRpcCalculator(host=server.host, port=server.port) as calc:
        calc.calculate(atoms, ["energy", "forces"])
        np.testing.assert_allclose(
            calc.results["energy"], local.results["energy"], rtol=1e-12
        )
        np.testing.assert_allclose(
            calc.results["forces"], local.results["forces"], rtol=0, atol=1e-10
        )


@pytest.mark.rpc
def test_configure_between_two_calls_changes_the_reach_of_an_open_axis(
    potserv_factory: Any,
) -> None:
    """The second Morse reaches farther, so the server needs a longer box."""
    server = potserv_factory("Morse")
    atoms = _chain(False)

    async def configure(calc: Any, cutoff: float) -> None:
        config = calc._schema.PotentialConfig.new_message()
        config.init("morse").cutoff = cutoff
        reply = await calc._pot.configure(config)
        assert reply.ok, reply.message

    with RgpotRpcCalculator(host=server.host, port=server.port) as calc:
        for cutoff in (5.0, 40.0):
            calc._loop.run_until_complete(configure(calc, cutoff))
            calc.calculate(atoms, ["energy"])
            local = RgpotCalculator("morse", cutoff=cutoff)
            local.calculate(atoms, ["energy"])
            np.testing.assert_allclose(
                calc.results["energy"], local.results["energy"], rtol=1e-12
            )
