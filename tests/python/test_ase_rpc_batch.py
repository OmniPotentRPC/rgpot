# MIT License
# Copyright 2023--present rgpot developers
"""Many frames in one call of RgpotRpcCalculator.

A batch returns what one call per frame returns, bit for bit, sends its
requests without waiting for each reply, and names the frame that fails.
"""

from __future__ import annotations

import asyncio
from pathlib import Path
from types import SimpleNamespace
from typing import Any

import numpy as np
import pytest
from ase import Atoms
from ase.calculators.calculator import Calculator, PropertyNotImplementedError

pytest.importorskip("capnp")

from rgpot._schema import load_potentials_schema
from rgpot.ase import RgpotRpcCalculator
from rgpot.ase.claim import ConnectionClaim


def _frames(count: int) -> list[Atoms]:
    """Clusters of 1 to 5 atoms, every second one in a periodic cell."""
    rng = np.random.default_rng(3)
    grid = 2.6 * np.array(
        [[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1], [1, 1, 0]], dtype=float
    )
    frames = []
    for index in range(count):
        size = 1 + index % 5
        frames.append(
            Atoms(
                numbers=[78] * size,
                positions=grid[:size] + rng.normal(scale=0.05, size=(size, 3)),
                cell=[12.0, 13.0, 14.0] if index % 2 else None,
                pbc=bool(index % 2),
            )
        )
    return frames


class _WaitingServer:
    """Answers a request only after the client has sent all it is going to."""

    def __init__(self) -> None:
        self.waiting = 0
        self.most_waiting = 0

    async def getCapabilities(self) -> Any:
        return SimpleNamespace(
            capabilities=SimpleNamespace(operations=["energy", "forces"])
        )

    def calculate(self, fip: Any) -> Any:
        self.waiting += 1
        self.most_waiting = max(self.most_waiting, self.waiting)

        async def answer() -> Any:
            await asyncio.sleep(0)
            self.waiting -= 1
            return SimpleNamespace(
                result=SimpleNamespace(energy=fip.pos[0], forces=list(fip.pos))
            )

        return answer()


class _OfflineCalculator(RgpotRpcCalculator):
    def __init__(self, server: Any) -> None:
        Calculator.__init__(self)
        self._claim = ConnectionClaim("RgpotRpcCalculator")
        self._schema = load_potentials_schema()
        self._loop = asyncio.new_event_loop()
        self._closed = False
        self._pot = server
        self._server_proc = None
        self._orbital_key = None

    def close(self) -> None:
        if not self._closed:
            self._closed = True
            self._loop.close()


def _line(atoms: int, first: float) -> Atoms:
    positions = np.zeros((atoms, 3))
    positions[0, 0] = first
    return Atoms(numbers=np.ones(atoms, dtype=int), positions=positions)


@pytest.mark.parametrize(
    ("atoms", "count", "most"), [(1, 200, 64), (100_000, 4, 1), (60_000, 5, 2)]
)
def test_requests_overlap_within_limits(atoms: int, count: int, most: int) -> None:
    server = _WaitingServer()
    with _OfflineCalculator(server) as calc:
        rows = calc.calculate_many(_line(atoms, float(i)) for i in range(count))
    assert [row["energy"] for row in rows] == [float(i) for i in range(count)]
    assert server.most_waiting == most


def test_an_empty_batch_needs_no_server() -> None:
    with _OfflineCalculator(None) as calc:
        assert calc.calculate_many([]) == []
        assert calc.calculate_hvp_many([], []) == []


def test_directions_must_fit_the_frames() -> None:
    with _OfflineCalculator(None) as calc:
        with pytest.raises(ValueError, match="2 frames and 1 directions"):
            calc.calculate_hvp_many(_frames(2), [np.zeros((1, 3))])
        with pytest.raises(ValueError, match="geometry 1: the direction has shape"):
            calc.calculate_hvp_many(_frames(2), [np.zeros((1, 3))] * 2)


@pytest.mark.rpc
def test_a_batch_returns_what_single_calls_return(potserv_bin: Path) -> None:
    frames = _frames(150)
    with RgpotRpcCalculator.spawn(str(potserv_bin), potential="Morse") as calc:
        rows = calc.calculate_many(frames)
        assert calc.atoms is None
        assert calc.results == {}
        for frame, row in zip(frames, rows, strict=True):
            calc.calculate(frame, ["energy", "forces"])
            assert row.keys() == {"energy", "free_energy", "forces"}
            assert row["energy"] == calc.results["energy"]
            assert row["forces"].tobytes() == calc.results["forces"].tobytes()


@pytest.mark.rpc
def test_a_wide_open_frame_gets_the_box_of_a_single_call(potserv_bin: Path) -> None:
    chain = Atoms("Pt2", positions=[[0.0, 0.0, 0.0], [99.0, 0.0, 0.0]])
    with RgpotRpcCalculator.spawn(str(potserv_bin), potential="Morse") as calc:
        row = calc.calculate_many([chain])[0]
        calc.calculate(chain, ["energy", "forces"])
        assert row["energy"] == calc.results["energy"] == 0.0
        assert row["forces"].tobytes() == calc.results["forces"].tobytes()


@pytest.mark.rpc
def test_products_are_the_derivatives_of_the_forces(potserv_bin: Path) -> None:
    frames = _frames(80)
    rng = np.random.default_rng(5)
    directions = [rng.standard_normal((len(frame), 3)) for frame in frames]
    step = 1e-5
    with RgpotRpcCalculator.spawn(str(potserv_bin), potential="Morse") as calc:
        products = calc.calculate_hvp_many(frames, directions)
        shifted = []
        for sign in (1.0, -1.0):
            moved = [frame.copy() for frame in frames]
            for frame, direction in zip(moved, directions, strict=True):
                frame.positions += sign * step * direction
            shifted.append(calc.calculate_many(moved))
        for product, up, down in zip(products, *shifted, strict=True):
            slope = (down["forces"] - up["forces"]) / (2.0 * step)
            np.testing.assert_allclose(product, slope, rtol=0, atol=1e-5)

        once = calc.calculate_hvp_many([frames[4]], [directions[4]])
        assert once[0].tobytes() == products[4].tobytes()


@pytest.mark.rpc
def test_a_failed_batch_names_the_frame(potserv_bin: Path) -> None:
    frames = _frames(100)
    frames[70].info["rgpot_orbital_key"] = 1
    with RgpotRpcCalculator.spawn(str(potserv_bin), potential="Morse") as calc:
        with pytest.raises(RuntimeError, match="geometry 70: .*orbitalKey"):
            calc.calculate_many(frames)
        del frames[70].info["rgpot_orbital_key"]
        assert len(calc.calculate_many(frames)) == 100


@pytest.mark.rpc
def test_a_potential_without_products_is_refused(potserv_bin: Path) -> None:
    with RgpotRpcCalculator.spawn(str(potserv_bin), potential="SWSi") as calc:
        with pytest.raises(PropertyNotImplementedError, match="Hessian-vector"):
            calc.calculate_hvp_many(_frames(1), [np.zeros((1, 3))])
