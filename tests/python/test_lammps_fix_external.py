# Copyright 2023--present rgpot developers

from __future__ import annotations

import concurrent.futures
import os
import shutil
import subprocess
import sys
import threading
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

import rgpot
from rgpot.lammps import FixExternal, box_rows, type_numbers, unit_factors


def image(ix: int, iy: int, iz: int) -> int:
    return (ix + 512) | ((iy + 512) << 10) | ((iz + 512) << 20)


class FakeLammps:
    def __init__(
        self,
        *,
        units="metal",
        tags=(1, 2),
        types=(1, 2),
        positions=((1.0, 2.0, 3.0), (4.0, 5.0, 6.0)),
        images=None,
        periodic=(1, 1, 1),
        world_size=1,
    ):
        self.tags = np.asarray(tags, dtype=np.int64)
        self.positions = np.asarray(positions, dtype=float)
        self.types = np.asarray(types, dtype=np.int64)
        self.images = np.asarray(
            images if images is not None else [image(0, 0, 0)] * len(tags),
            dtype=np.int64,
        )
        self.units = units
        self.periodic = periodic
        self.world_size = world_size
        self.commands = []
        self.variables = {}
        self.energy = None
        self.virial = None
        self.callback = {}
        self.fail_command = None
        self.numpy = SimpleNamespace(extract_atom=self._extract_atom)

    def _extract_atom(self, name):
        return {"type": self.types, "image": self.images}[name]

    def extract_global(self, name):
        return {"units": self.units, "ntypes": 2}[name]

    def extract_setting(self, name):
        return {
            "world_size": self.world_size,
            "IMGMASK": 1023,
            "IMGMAX": 512,
            "IMGBITS": 10,
            "IMG2BITS": 20,
        }[name]

    def extract_box(self):
        return (
            [1.0, 2.0, 3.0],
            [10.0, 10.5, 12.4],
            1.2,
            0.9,
            -0.7,
            self.periodic,
            0,
        )

    def command(self, command):
        self.commands.append(command)
        if command == self.fail_command:
            raise RuntimeError(f"failed command: {command}")
        if command.startswith("run ") and self.variables.get("rgpot_failed"):
            raise RuntimeError("fix halt")

    def set_fix_external_callback(self, fix_id, callback, _caller):
        self.callback[fix_id] = callback

    def set_internal_variable(self, name, value):
        self.variables[name] = value

    def fix_external_set_energy_global(self, _fix_id, energy):
        self.energy = energy

    def fix_external_set_virial_global(self, _fix_id, virial):
        self.virial = np.asarray(virial)


class RecordingPotential:
    def __init__(self, stress=None):
        self.calls = []
        self.reported_stress = stress

    def evaluate(self, positions, numbers, cell):
        self.calls.append((positions.copy(), numbers.copy(), cell.copy()))
        forces = np.column_stack((numbers, numbers + 1, numbers + 2)).astype(float)
        return {
            "energy": 2.5,
            "forces": forces,
            "stress": self.reported_stress,
        }


def test_units_and_elements_use_rgpot_conventions():
    assert unit_factors("metal") == (1.0, 1.0)
    assert unit_factors("real") == pytest.approx(
        (1.0, rgpot.unit_conversion_factor("eV", "kcal/mol"))
    )
    assert unit_factors("electron") == pytest.approx(
        (
            rgpot.unit_conversion_factor("angstrom", "bohr"),
            rgpot.unit_conversion_factor("eV", "hartree"),
        )
    )
    np.testing.assert_array_equal(type_numbers("O H", 2), [8, 1])
    np.testing.assert_array_equal(type_numbers([1, "Si"], 2), [1, 14])
    with pytest.raises(ValueError, match="names 1 atom types"):
        type_numbers(["H"], 2)
    with pytest.raises(ValueError, match="unknown element"):
        type_numbers(["Qq", "H"], 2)
    with pytest.raises(ValueError, match="must be an element or integer"):
        type_numbers([True, "H"], 2)


def test_triclinic_cell_unwrapping_id_order_and_virial():
    rows = box_rows([1.0, 2.0, 3.0], [10.0, 10.5, 12.4], 1.2, 0.9, -0.7)
    expected_rows = np.array(
        [[9.0, 0.0, 0.0], [1.2, 8.5, 0.0], [-0.7, 0.9, 9.4]]
    )
    np.testing.assert_array_equal(rows, expected_rows)

    stress = np.array([[1.0, 2.0, 3.0], [4.0, 5.0, 6.0], [7.0, 8.0, 9.0]])
    pot = RecordingPotential(stress)
    lmp = FakeLammps(
        tags=(2, 1),
        types=(2, 1),
        positions=((1.0, 2.0, 3.0), (4.0, 5.0, 6.0)),
        images=(image(1, -1, 0), image(0, 0, 1)),
    )
    driver = FixExternal(lmp, pot, "O H")
    forces = np.zeros((2, 3))
    driver._step(2, lmp.tags, lmp.positions, forces)

    received, numbers, cell = pot.calls[0]
    local_unwrapped = lmp.positions + np.array([[1.0, -1.0, 0.0], [0, 0, 1]]) @ rows
    np.testing.assert_allclose(received, local_unwrapped[[1, 0]])
    np.testing.assert_array_equal(numbers, [8, 1])
    np.testing.assert_array_equal(cell, expected_rows)
    np.testing.assert_array_equal(forces, [[1, 2, 3], [8, 9, 10]])

    expected = -abs(np.linalg.det(rows)) * 0.5 * (stress + stress.T)
    np.testing.assert_allclose(
        lmp.virial,
        [expected[0, 0], expected[1, 1], expected[2, 2],
         expected[0, 1], expected[0, 2], expected[1, 2]],
    )


def test_tag_order_cache_is_reused_and_invalidated(monkeypatch):
    calls = 0
    original_sort = np.sort

    def counted_sort(*args, **kwargs):
        nonlocal calls
        calls += 1
        return original_sort(*args, **kwargs)

    monkeypatch.setattr(np, "sort", counted_sort)
    lmp = FakeLammps()
    driver = FixExternal(lmp, RecordingPotential(np.eye(3)), "H He")
    forces = np.zeros((2, 3))
    driver._step(2, lmp.tags, lmp.positions, forces)
    driver._step(2, lmp.tags, lmp.positions, forces)
    assert calls == 0

    lmp.tags = lmp.tags[::-1].copy()
    driver._step(2, lmp.tags, lmp.positions, forces)
    assert calls == 1


@pytest.mark.parametrize("style", ["metal", "real", "electron"])
def test_lammps_unit_conversion(style):
    pot = RecordingPotential(np.eye(3))
    lmp = FakeLammps(units=style)
    driver = FixExternal(lmp, pot, "H He")
    forces = np.zeros((2, 3))
    driver._step(2, lmp.tags, lmp.positions, forces)

    length, energy = unit_factors(style)
    np.testing.assert_allclose(pot.calls[0][0], lmp.positions / length)
    assert lmp.energy == pytest.approx(2.5 * energy)
    np.testing.assert_allclose(
        forces,
        np.array([[1, 2, 3], [2, 3, 4]]) * energy / length,
    )


def test_periodic_box_without_stress_is_refused():
    class Harmonic:
        def __call__(self, positions, _numbers, _cell):
            return 0.5 * float(np.sum(positions**2)), -positions, 0.0

    lmp = FakeLammps()
    driver = FixExternal(lmp, Harmonic(), "H He")
    with pytest.raises(RuntimeError, match="Harmonic lacks analytic stress"):
        driver._step(2, lmp.tags, lmp.positions, np.zeros((2, 3)))


def test_nonperiodic_box_without_stress_sends_zero_virial():
    class Harmonic:
        def __call__(self, positions, _numbers, _cell):
            return 0.5 * float(np.sum(positions**2)), -positions, 0.0

    lmp = FakeLammps(periodic=(0, 0, 0))
    driver = FixExternal(lmp, Harmonic(), "H He")
    driver._step(2, lmp.tags, lmp.positions, np.zeros((2, 3)))
    np.testing.assert_array_equal(lmp.virial, np.zeros(6))


def test_finite_difference_virial_is_refused():
    with pytest.raises(ValueError, match="virial must be 'auto' or 'none'"):
        FixExternal(
            FakeLammps(),
            RecordingPotential(),
            "H He",
            virial="finite-difference",
        )


def test_empty_atom_list_is_refused():
    lmp = FakeLammps(tags=(), types=(), positions=np.zeros((0, 3)))
    driver = FixExternal(lmp, RecordingPotential(), "H He")
    with pytest.raises(RuntimeError, match="atom IDs 1..N"):
        driver._step(0, lmp.tags, lmp.positions, np.zeros((0, 3)))


def test_single_rank_rejects_mismatched_comm():
    class TwoRankComm:
        def Get_size(self):
            return 2

    with pytest.raises(RuntimeError, match="comm has 2 ranks, but LAMMPS runs on 1"):
        FixExternal(FakeLammps(), RecordingPotential(), "H He", comm=TwoRankComm())


class RootComm:
    def __init__(self, parts):
        self.parts = parts
        self.outcome = None
        self.shares = None

    def Get_size(self):
        return len(self.parts)

    def Get_rank(self):
        return 0

    def allreduce(self, value):
        return value + len(self.parts) - 1

    def gather(self, value, root=0):
        assert root == 0
        if isinstance(value, tuple):
            return self.parts
        return [value] + [None] * (len(self.parts) - 1)

    def bcast(self, value, root=0):
        assert root == 0
        self.outcome = value
        return value

    def scatter(self, value, root=0):
        assert root == 0
        self.shares = value
        return value[0]


class CollectiveWorld:
    def __init__(self, size=2):
        self.size = size
        self.cond = threading.Condition()
        self.calls = {}

    def exchange(self, index, rank, kind, value, root=0):
        with self.cond:
            call = self.calls.setdefault(
                index, {"kind": kind, "root": root, "values": {}, "reads": 0}
            )
            assert call["kind"] == kind
            call["values"][rank] = value
            if len(call["values"]) < self.size:
                self.cond.wait_for(
                    lambda: len(call["values"]) == self.size, timeout=3.0
                )
            else:
                self.cond.notify_all()
            assert len(call["values"]) == self.size, f"collective {kind} timed out"
            values = call["values"]
            if kind == "allreduce":
                result = sum(values.values())
            elif kind == "gather":
                result = [values[item] for item in range(self.size)] if rank == root else None
            elif kind == "bcast":
                result = values[root]
            elif kind == "scatter":
                result = values[root][rank]
            else:
                raise AssertionError(kind)
            call["reads"] += 1
            if call["reads"] == self.size:
                del self.calls[index]
            return result


class ThreadComm:
    def __init__(self, world, rank):
        self.world = world
        self.rank = rank
        self.index = 0

    def _exchange(self, kind, value, root=0):
        index, self.index = self.index, self.index + 1
        return self.world.exchange(index, self.rank, kind, value, root)

    def Get_size(self):
        return self.world.size

    def Get_rank(self):
        return self.rank

    def allreduce(self, value):
        return self._exchange("allreduce", value)

    def gather(self, value, root=0):
        return self._exchange("gather", value, root)

    def bcast(self, value, root=0):
        return self._exchange("bcast", value, root)

    def scatter(self, value, root=0):
        return self._exchange("scatter", value, root)


def run_rank(driver, lmp):
    forces = np.zeros((len(lmp.tags), 3))
    driver._step(len(lmp.tags), lmp.tags, lmp.positions, forces)
    return forces


def test_duplicate_ids_are_refused():
    lmp = FakeLammps(tags=(1, 1), types=(1, 1))
    driver = FixExternal(lmp, RecordingPotential(), "H He")
    with pytest.raises(RuntimeError, match="atom IDs 1..N"):
        driver._step(2, lmp.tags, lmp.positions, np.zeros((2, 3)))


def test_rank_zero_raises_collective_error():
    parts = [
        (np.array([1]), np.zeros((1, 3)), np.array([1])),
        (np.array([2]), np.zeros((1, 3)), np.array([2])),
    ]
    comm = RootComm(parts)

    class Boom:
        def __call__(self, *_args):
            raise ValueError("evaluation failed")

    lmp = FakeLammps(
        tags=(1,),
        types=(1,),
        positions=((0.0, 0.0, 0.0),),
        world_size=2,
    )
    driver = FixExternal(lmp, Boom(), "H He", comm=comm)
    with pytest.raises(
        RuntimeError,
        match="rank 0 failed while evaluating the potential: "
        "ValueError: evaluation failed",
    ):
        driver._step(1, lmp.tags, lmp.positions, np.zeros((1, 3)))
    assert comm.outcome == (
        "rank 0 failed while evaluating the potential: "
        "ValueError: evaluation failed"
    )


@pytest.mark.timeout(5)
def test_non_root_rank_runs_collectives_and_receives_forces():
    world = CollectiveWorld()
    lmps = [
        FakeLammps(
            tags=(1,),
            types=(1,),
            positions=((1.0, 0.0, 0.0),),
            world_size=2,
        ),
        FakeLammps(
            tags=(2,),
            types=(2,),
            positions=((2.0, 0.0, 0.0),),
            world_size=2,
        ),
    ]
    potential = RecordingPotential(np.zeros((3, 3)))
    drivers = [
        FixExternal(lmps[rank], potential, "H He", comm=ThreadComm(world, rank))
        for rank in range(2)
    ]
    with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:
        futures = [
            pool.submit(run_rank, drivers[rank], lmps[rank]) for rank in range(2)
        ]
        forces = [future.result(timeout=3) for future in futures]
    np.testing.assert_array_equal(forces[0], [[1, 2, 3]])
    np.testing.assert_array_equal(forces[1], [[2, 3, 4]])


@pytest.mark.timeout(5)
def test_non_root_pre_collective_failure_reaches_every_rank():
    world = CollectiveWorld()
    lmps = [
        FakeLammps(
            tags=(1,),
            types=(1,),
            positions=((1.0, 0.0, 0.0),),
            world_size=2,
        ),
        FakeLammps(
            tags=(2,),
            types=(3,),
            positions=((2.0, 0.0, 0.0),),
            world_size=2,
        ),
    ]
    drivers = [
        FixExternal(
            lmps[rank],
            RecordingPotential(np.zeros((3, 3))),
            "H He",
            comm=ThreadComm(world, rank),
        )
        for rank in range(2)
    ]
    with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:
        futures = [
            pool.submit(run_rank, drivers[rank], lmps[rank]) for rank in range(2)
        ]
        errors = []
        for future in futures:
            with pytest.raises(RuntimeError) as caught:
                future.result(timeout=3)
            errors.append(str(caught.value))
    assert errors == [errors[0], errors[0]]
    assert errors[0].startswith(
        "rank 1 failed while preparing local atoms: IndexError:"
    )


def _without_source_tree(env: dict[str, str]) -> None:
    """Drop the checkout's python/ directory so the installed wheel is imported."""
    source = str(Path(__file__).resolve().parents[2] / "python")
    parts = [
        part
        for part in env.get("PYTHONPATH", "").split(os.pathsep)
        if part and part != source
    ]
    if parts:
        env["PYTHONPATH"] = os.pathsep.join(parts)
    else:
        env.pop("PYTHONPATH", None)


def test_import_rgpot_does_not_import_lammps():
    env = os.environ.copy()
    _without_source_tree(env)
    script = (
        "import sys, rgpot; "
        "assert 'lammps' not in sys.modules, sorted(sys.modules); "
        "assert 'rgpot.lammps' not in sys.modules; "
        "import rgpot.lammps; "
        "assert 'lammps' not in sys.modules, sorted(sys.modules)"
    )
    proc = subprocess.run(
        [sys.executable, "-c", script],
        check=False,
        capture_output=True,
        text=True,
        env=env,
    )
    assert proc.returncode == 0, proc.stderr


def test_rank_zero_gathers_by_id_and_scatters_local_forces():
    rows = box_rows([1.0, 2.0, 3.0], [10.0, 10.5, 12.4], 1.2, 0.9, -0.7)
    parts = [
        (np.array([3, 1]), np.array([[3.0, 0, 0], [1.0, 0, 0]]), np.array([8, 1])),
        (np.array([4, 2]), np.array([[4.0, 0, 0], [2.0, 0, 0]]), np.array([14, 6])),
    ]
    comm = RootComm(parts)
    pot = RecordingPotential(np.zeros((3, 3)))
    lmp = FakeLammps(
        tags=(3, 1),
        types=(1, 2),
        positions=parts[0][1],
        world_size=2,
    )
    driver = FixExternal(lmp, pot, "O H", comm=comm)
    forces = np.zeros((2, 3))
    driver._step(2, lmp.tags, lmp.positions, forces)

    np.testing.assert_array_equal(pot.calls[0][1], [1, 6, 8, 14])
    np.testing.assert_array_equal(comm.shares[0], [[8, 9, 10], [1, 2, 3]])
    np.testing.assert_array_equal(comm.shares[1], [[14, 15, 16], [6, 7, 8]])
    np.testing.assert_array_equal(forces, comm.shares[0])
    np.testing.assert_array_equal(pot.calls[0][2], rows)


def test_callback_failure_stops_run_and_reraises_original_error():
    calls = 0

    class Broken:
        def __call__(self, *_args):
            nonlocal calls
            calls += 1
            raise ValueError("evaluation failed")

    lmp = FakeLammps()
    driver = FixExternal(lmp, Broken(), "H He")
    forces = np.ones((2, 3))
    driver._callback(None, 0, 2, lmp.tags, lmp.positions, forces)
    driver._callback(None, 1, 2, lmp.tags, lmp.positions, forces)
    assert calls == 1
    np.testing.assert_array_equal(forces, 0.0)
    assert lmp.variables["rgpot_failed"] == 1.0
    with pytest.raises(ValueError, match="evaluation failed"):
        driver.run(5)
    assert driver.error is None
    assert lmp.variables["rgpot_failed"] == 0.0


def test_callback_catches_base_exception_until_run_returns():
    class Interrupted:
        def __call__(self, *_args):
            raise KeyboardInterrupt("stopped")

    lmp = FakeLammps()
    driver = FixExternal(lmp, Interrupted(), "H He")
    forces = np.ones((2, 3))
    driver._callback(None, 0, 2, lmp.tags, lmp.positions, forces)
    np.testing.assert_array_equal(forces, 0.0)
    with pytest.raises(KeyboardInterrupt, match="stopped"):
        driver.run(1)


def test_root_evaluation_catches_base_exception_until_run_returns():
    parts = [
        (np.array([1]), np.zeros((1, 3)), np.array([1])),
        (np.array([2]), np.zeros((1, 3)), np.array([2])),
    ]

    class Interrupted:
        def __call__(self, *_args):
            raise KeyboardInterrupt("root stopped")

    lmp = FakeLammps(
        tags=(1,),
        types=(1,),
        positions=((0.0, 0.0, 0.0),),
        world_size=2,
    )
    driver = FixExternal(lmp, Interrupted(), "H He", comm=RootComm(parts))
    forces = np.ones((1, 3))
    driver._callback(None, 0, 1, lmp.tags, lmp.positions, forces)
    np.testing.assert_array_equal(forces, 0.0)
    with pytest.raises(
        RuntimeError,
        match="rank 0 failed while evaluating the potential: "
        "KeyboardInterrupt: root stopped",
    ):
        driver.run(1)


def test_create_false_close_removes_callback_and_prevents_later_run():
    lmp = FakeLammps()
    driver = FixExternal(
        lmp,
        RecordingPotential(np.eye(3)),
        "H He",
        create=False,
    )
    assert "fix rgpot all external pf/callback 1 1" not in lmp.commands
    assert "rgpot" in lmp.callback

    driver.close()
    assert "unfix rgpot_halt" in lmp.commands
    assert "unfix rgpot" in lmp.commands
    assert "rgpot" not in lmp.callback
    forces = np.ones((2, 3))
    for callback in lmp.callback.values():
        callback(None, 0, 2, lmp.tags, lmp.positions, forces)
    np.testing.assert_array_equal(forces, 1.0)
    with pytest.raises(RuntimeError, match="FixExternal is closed"):
        driver.run(1)

    commands = list(lmp.commands)
    driver.close()
    assert lmp.commands == commands


def test_close_preserves_state_and_reraises_unfix_failure():
    lmp = FakeLammps()
    driver = FixExternal(lmp, RecordingPotential(np.eye(3)), "H He")
    lmp.fail_command = "unfix rgpot"
    with pytest.raises(RuntimeError, match="failed command: unfix rgpot"):
        driver.close()
    assert driver._lmp is lmp
    assert "rgpot" in lmp.callback

    lmp.fail_command = None
    driver.close()
    assert lmp.commands.count("unfix rgpot_halt") == 1
    assert "rgpot" not in lmp.callback
    assert driver._lmp is None


def test_constructor_failure_rolls_back_registered_fixes():
    lmp = FakeLammps()
    lmp.fail_command = "fix rgpot_halt all halt 1 v_rgpot_failed > 0.5 error hard message yes"
    with pytest.raises(RuntimeError, match="failed command"):
        FixExternal(lmp, RecordingPotential(np.eye(3)), "H He")
    assert "unfix rgpot" in lmp.commands
    assert "rgpot" not in lmp.callback


FREE_BOX = (0, 0, 0)


class CapsPotential(RecordingPotential):
    def __init__(self, caps):
        super().__init__()
        self._caps = caps

    def caps(self):
        return self._caps


def test_periodic_potential_on_free_box_is_refused():
    lmp = FakeLammps(periodic=FREE_BOX)
    with pytest.raises(ValueError, match="LJPot.*LJClusterPot") as info:
        FixExternal(lmp, rgpot.LJPot(), "Ar Ar")
    assert "allow_periodic_on_free_box" in str(info.value)
    assert lmp.commands == []
    assert lmp.callback == {}


def test_guard_follows_the_periodic_capability_not_the_class():
    assert rgpot.LJPot().caps()["periodic"] is True
    assert rgpot.LJClusterPot().caps()["periodic"] is False
    with pytest.raises(ValueError, match="CapsPotential is a periodic potential"):
        FixExternal(
            FakeLammps(periodic=FREE_BOX), CapsPotential({"periodic": True}), "H He"
        )
    for caps in ({"periodic": False}, {}, None):
        FixExternal(FakeLammps(periodic=FREE_BOX), CapsPotential(caps), "H He")
    FixExternal(FakeLammps(periodic=FREE_BOX), RecordingPotential(), "H He")


def test_guard_leaves_periodic_potentials_on_periodic_boxes_alone():
    FixExternal(FakeLammps(periodic=(1, 1, 1)), rgpot.LJPot(), "Ar Ar")
    for caps in ({"periodic": True}, {}, None):
        FixExternal(FakeLammps(periodic=(1, 1, 1)), CapsPotential(caps), "H He")
    FixExternal(FakeLammps(periodic=(1, 1, 1)), RecordingPotential(), "H He")


def test_image_free_potential_on_periodic_box_is_refused():
    assert rgpot.LJClusterPot().caps()["stress"] is True
    lmp = FakeLammps(periodic=(1, 1, 1))
    with pytest.raises(ValueError, match="LJClusterPot sees no periodic image") as info:
        FixExternal(lmp, rgpot.LJClusterPot(), "Ar Ar")
    assert "virial='none'" in str(info.value)
    assert lmp.commands == []
    assert lmp.callback == {}
    with pytest.raises(ValueError, match="CapsPotential sees no periodic image"):
        FixExternal(
            FakeLammps(periodic=(1, 1, 1)), CapsPotential({"periodic": False}), "H He"
        )


def test_image_free_potential_on_periodic_box_runs_without_virial():
    pot = rgpot.LJClusterPot(cutoff=8.0)
    lmp = FakeLammps(periodic=(1, 1, 1))
    driver = FixExternal(lmp, pot, "Ar Ar", virial="none")
    forces = np.zeros((2, 3))
    driver._step(2, lmp.tags, lmp.positions, forces)

    rows = box_rows([1.0, 2.0, 3.0], [10.0, 10.5, 12.4], 1.2, 0.9, -0.7)
    direct = pot.evaluate(lmp.positions, np.array([18, 18], dtype=np.int32), rows)
    assert lmp.energy == pytest.approx(direct["energy"])
    np.testing.assert_allclose(forces, direct["forces"])
    np.testing.assert_array_equal(lmp.virial, np.zeros(6))


ZBL_COEFFS = ((0.18175, 3.19980), (0.50986, 0.94229), (0.28022, 0.40290), (0.02817, 0.20162))
COULOMB_EV_ANGSTROM = 14.399645


class ZblLike:
    """Two-body screened Coulomb repulsion that reports what ``ZBLPot`` reports.

    An all-zero cell is an open system, as for ``rgpot::ZBLPot``.  Any other
    cell applies the orthogonal minimum image, so a box extent handed to it as a
    cell changes the energy.
    """

    def __init__(self, caps):
        self._caps = caps
        self.cells = []

    def caps(self):
        return self._caps

    def evaluate(self, positions, numbers, cell):
        self.cells.append(np.array(cell, dtype=float))
        energy = 0.0
        forces = np.zeros_like(positions)
        periodic = bool(np.any(cell != 0.0))
        diag = np.diag(cell)
        for i in range(len(positions)):
            for j in range(i + 1, len(positions)):
                d = positions[i] - positions[j]
                if periodic:
                    d = d - diag * np.round(d / diag)
                r = float(np.linalg.norm(d))
                zi, zj = float(numbers[i]), float(numbers[j])
                a = 0.46850 / (zi**0.23 + zj**0.23)
                phi = sum(c * np.exp(-e * r / a) for c, e in ZBL_COEFFS)
                dphi = sum(-c * e / a * np.exp(-e * r / a) for c, e in ZBL_COEFFS)
                k = COULOMB_EV_ANGSTROM * zi * zj
                energy += k * phi / r
                dedr = k * (dphi / r - phi / r**2)
                forces[i] -= dedr * d / r
                forces[j] += dedr * d / r
        return {"energy": energy, "forces": forces, "stress": None}


ZBL_CAPS = {"periodic": True, "cell_optional": True}
ZBL_POSITIONS = ((1.0, 2.0, 3.0), (6.0, 2.0, 3.0))


def test_classification_reads_cell_optional_before_periodic():
    from rgpot.lammps import _boundary_support

    assert _boundary_support(ZblLike(ZBL_CAPS)) == "cell_optional"
    assert _boundary_support(ZblLike({"cell_optional": True})) == "cell_optional"
    assert (
        _boundary_support(ZblLike({"periodic": False, "cell_optional": True}))
        == "cell_optional"
    )
    assert _boundary_support(ZblLike({"periodic": True})) == "periodic"
    assert (
        _boundary_support(ZblLike({"periodic": True, "cell_optional": False}))
        == "periodic"
    )
    assert _boundary_support(ZblLike({"periodic": False})) == "open"
    assert _boundary_support(ZblLike({})) == "unclassified"
    assert _boundary_support(ZblLike(None)) == "unclassified"
    assert _boundary_support(RecordingPotential()) == "unclassified"


def test_bound_kernels_report_cell_optional():
    assert rgpot.D2Pot().caps()["cell_optional"] is True
    assert rgpot.D2CpmdPot().caps()["cell_optional"] is True
    for pot in (rgpot.LJPot(), rgpot.LJClusterPot(), rgpot.MorsePot()):
        assert pot.caps()["cell_optional"] is False


def test_cell_optional_potential_gets_an_open_cell_on_a_free_box():
    pot = ZblLike(ZBL_CAPS)
    lmp = FakeLammps(periodic=FREE_BOX, positions=ZBL_POSITIONS)
    driver = FixExternal(lmp, pot, "H H")
    forces = np.zeros((2, 3))
    driver._step(2, lmp.tags, lmp.positions, forces)

    assert len(pot.cells) == 1
    np.testing.assert_array_equal(pot.cells[0], np.zeros((3, 3)))
    direct = pot.evaluate(
        lmp.positions, np.array([1, 1], dtype=np.int32), np.zeros((3, 3))
    )
    assert lmp.energy == pytest.approx(direct["energy"])
    np.testing.assert_allclose(forces, direct["forces"])
    np.testing.assert_array_equal(lmp.virial, np.zeros(6))

    rows = box_rows([1.0, 2.0, 3.0], [10.0, 10.5, 12.4], 1.2, 0.9, -0.7)
    periodic = pot.evaluate(lmp.positions, np.array([1, 1], dtype=np.int32), rows)
    assert abs(periodic["energy"] - direct["energy"]) > 1e-9


def test_cell_optional_potential_keeps_the_cell_on_a_periodic_box():
    pot = ZblLike(ZBL_CAPS)
    lmp = FakeLammps(periodic=(1, 1, 1), positions=ZBL_POSITIONS)
    driver = FixExternal(lmp, pot, "H H", virial="none")
    driver._step(2, lmp.tags, lmp.positions, np.zeros((2, 3)))
    rows = box_rows([1.0, 2.0, 3.0], [10.0, 10.5, 12.4], 1.2, 0.9, -0.7)
    np.testing.assert_allclose(pot.cells[-1], rows)


def test_open_cell_stays_zero_in_other_unit_styles():
    pot = ZblLike(ZBL_CAPS)
    lmp = FakeLammps(units="real", periodic=FREE_BOX, positions=ZBL_POSITIONS)
    driver = FixExternal(lmp, pot, "H H")
    driver._step(2, lmp.tags, lmp.positions, np.zeros((2, 3)))
    np.testing.assert_array_equal(pot.cells[0], np.zeros((3, 3)))


def test_opt_out_hands_a_cell_optional_potential_the_box_extents():
    pot = ZblLike(ZBL_CAPS)
    lmp = FakeLammps(periodic=FREE_BOX, positions=ZBL_POSITIONS)
    driver = FixExternal(lmp, pot, "H H", allow_periodic_on_free_box=True)
    driver._step(2, lmp.tags, lmp.positions, np.zeros((2, 3)))
    rows = box_rows([1.0, 2.0, 3.0], [10.0, 10.5, 12.4], 1.2, 0.9, -0.7)
    np.testing.assert_allclose(pot.cells[0], rows)


def test_strictly_periodic_potential_on_a_free_box_is_refused_with_the_reason():
    for caps in ({"periodic": True}, {"periodic": True, "cell_optional": False}):
        lmp = FakeLammps(periodic=FREE_BOX, positions=ZBL_POSITIONS)
        with pytest.raises(ValueError) as info:
            FixExternal(lmp, ZblLike(caps), "H H")
        message = str(info.value)
        assert "ZblLike is a periodic potential" in message
        assert "cell_optional" in message
        assert "allow_periodic_on_free_box" in message
        assert lmp.commands == []
        assert lmp.callback == {}


def test_cluster_potential_on_free_box_matches_direct_evaluation():
    pot = rgpot.LJClusterPot(cutoff=8.0)
    lmp = FakeLammps(periodic=FREE_BOX)
    driver = FixExternal(lmp, pot, "Ar Ar")
    forces = np.zeros((2, 3))
    driver._step(2, lmp.tags, lmp.positions, forces)

    rows = box_rows([1.0, 2.0, 3.0], [10.0, 10.5, 12.4], 1.2, 0.9, -0.7)
    direct = pot.evaluate(lmp.positions, np.array([18, 18], dtype=np.int32), rows)
    assert lmp.energy == pytest.approx(direct["energy"])
    np.testing.assert_allclose(forces, direct["forces"])
    np.testing.assert_array_equal(lmp.virial, np.zeros(6))


def test_opt_out_keeps_periodic_potential_on_the_box_extents():
    pot = rgpot.LJPot(psi=2.5, cutoff=8.0)
    lmp = FakeLammps(
        periodic=FREE_BOX, positions=((1.0, 2.0, 3.0), (7.0, 2.0, 3.0))
    )
    driver = FixExternal(lmp, pot, "Ar Ar", allow_periodic_on_free_box=True)
    forces = np.zeros((2, 3))
    driver._step(2, lmp.tags, lmp.positions, forces)

    rows = box_rows([1.0, 2.0, 3.0], [10.0, 10.5, 12.4], 1.2, 0.9, -0.7)
    numbers = np.array([18, 18], dtype=np.int32)
    wrapped = pot.evaluate(lmp.positions, numbers, rows)
    assert lmp.energy == pytest.approx(wrapped["energy"])
    np.testing.assert_allclose(forces, wrapped["forces"])
    cluster = rgpot.LJClusterPot(psi=2.5, cutoff=8.0)
    isolated = cluster.evaluate(lmp.positions, numbers, rows)
    assert abs(lmp.energy - isolated["energy"]) > 1e-3


def test_real_lammps_smoke():
    """Energy, forces, and virial from fix external match a direct LJ evaluation."""
    lammps = pytest.importorskip("lammps")
    positions = np.array([[1.0, 1.0, 1.0], [2.2, 1.0, 1.0]])
    cell = np.diag([20.0, 20.0, 20.0])
    pot = rgpot.LJPot(cutoff=8.0)
    direct = pot.evaluate(
        positions, np.array([1, 1], dtype=np.int32), cell, compute_stress=True
    )
    stress = np.asarray(direct["stress"], dtype=float).reshape(3, 3)
    virial = -abs(float(np.linalg.det(cell))) * stress
    expected = np.array(
        [
            virial[0, 0],
            virial[1, 1],
            virial[2, 2],
            virial[0, 1],
            virial[0, 2],
            virial[1, 2],
        ]
    )
    lmp = lammps.lammps(cmdargs=["-log", "none", "-screen", "none", "-nocite"])
    try:
        lmp.commands_string(
            """
            clear
            units metal
            atom_style atomic
            atom_modify map array sort 0 0
            boundary p p p
            region box block 0 20 0 20 0 20
            create_box 1 box
            create_atoms 1 single 1 1 1
            create_atoms 1 single 2.2 1 1
            mass 1 1
            compute vrg all pressure NULL virial
            """
        )
        with FixExternal(lmp, pot, "H") as driver:
            driver.run(0)
            pe = float(lmp.get_thermo("pe"))
            forces = np.array(lmp.gather_atoms("f", 1, 3), dtype=float).reshape(-1, 3)
            pressure = np.array(lmp.numpy.extract_compute("vrg", 0, 1), dtype=float)
            volume = float(lmp.get_thermo("vol"))
            nktv2p = float(lmp.extract_global("nktv2p"))
            assert driver.evaluations == 1
        assert pe == pytest.approx(direct["energy"])
        np.testing.assert_allclose(forces, direct["forces"], atol=1e-12, rtol=1e-12)
        np.testing.assert_allclose(
            np.asarray(pressure, dtype=float).reshape(-1)[:6] * volume / nktv2p,
            expected,
            atol=1e-12,
            rtol=1e-12,
        )
    finally:
        lmp.close()


FREE_BOX_INPUT = """
    clear
    units metal
    atom_style atomic
    atom_modify map array sort 0 0
    boundary f f f
    region box block 0 6 0 6 0 6
    create_box 1 box
    create_atoms 1 single 1 1 1
    create_atoms 1 single 5.2 1 1
    mass 1 1
"""


def _free_box_run(pot, element="Ar", **keywords):
    lammps = pytest.importorskip("lammps")
    lmp = lammps.lammps(cmdargs=["-log", "none", "-screen", "none", "-nocite"])
    try:
        lmp.commands_string(FREE_BOX_INPUT)
        with FixExternal(lmp, pot, element, **keywords) as driver:
            driver.run(0)
            pe = float(lmp.get_thermo("pe"))
            forces = np.array(lmp.gather_atoms("f", 1, 3), dtype=float).reshape(-1, 3)
        return pe, forces
    finally:
        lmp.close()


def test_real_lammps_free_box_guard():
    pytest.importorskip("lammps")
    positions = np.array([[1.0, 1.0, 1.0], [5.2, 1.0, 1.0]])
    numbers = np.array([18, 18], dtype=np.int32)
    cell = np.diag([6.0, 6.0, 6.0])
    cutoff = 8.0

    cluster = rgpot.LJClusterPot(cutoff=cutoff)
    direct = cluster.evaluate(positions, numbers, cell)
    pe, forces = _free_box_run(cluster)
    assert pe == pytest.approx(direct["energy"])
    np.testing.assert_allclose(forces, direct["forces"], atol=1e-12, rtol=1e-12)

    with pytest.raises(ValueError, match="LJClusterPot"):
        _free_box_run(rgpot.LJPot(cutoff=cutoff))

    periodic = rgpot.LJPot(cutoff=cutoff)
    wrapped = periodic.evaluate(positions, numbers, cell)
    pe, forces = _free_box_run(periodic, allow_periodic_on_free_box=True)
    assert pe == pytest.approx(wrapped["energy"])
    np.testing.assert_allclose(forces, wrapped["forces"], atol=1e-12, rtol=1e-12)
    assert pe != pytest.approx(direct["energy"], abs=1e-3)


def test_real_lammps_cell_optional_potential_on_a_free_box():
    """A cell-optional kernel runs an open cluster on ``boundary f f f``."""
    pytest.importorskip("lammps")
    positions = np.array([[1.0, 1.0, 1.0], [5.2, 1.0, 1.0]])
    numbers = np.array([6, 6], dtype=np.int32)
    pot = rgpot.D2Pot()
    assert pot.caps()["cell_optional"] is True

    open_cluster = pot.evaluate(positions, numbers, np.zeros((3, 3)))
    pe, forces = _free_box_run(pot, element="C")
    assert pe == pytest.approx(open_cluster["energy"])
    np.testing.assert_allclose(forces, open_cluster["forces"], atol=1e-12, rtol=1e-12)

    wrapped = pot.evaluate(positions, numbers, np.diag([6.0, 6.0, 6.0]))
    assert abs(wrapped["energy"] - open_cluster["energy"]) > 1e-6
    pe, forces = _free_box_run(pot, element="C", allow_periodic_on_free_box=True)
    assert pe == pytest.approx(wrapped["energy"])
    np.testing.assert_allclose(forces, wrapped["forces"], atol=1e-12, rtol=1e-12)


def test_real_lammps_cell_optional_potential_on_a_periodic_box():
    lammps = pytest.importorskip("lammps")
    positions = np.array([[1.0, 1.0, 1.0], [5.2, 1.0, 1.0]])
    numbers = np.array([6, 6], dtype=np.int32)
    pot = rgpot.D2Pot()
    cell = np.diag([6.0, 6.0, 6.0])
    direct = pot.evaluate(positions, numbers, cell)
    lmp = lammps.lammps(cmdargs=["-log", "none", "-screen", "none", "-nocite"])
    try:
        lmp.commands_string(FREE_BOX_INPUT.replace("boundary f f f", "boundary p p p"))
        with FixExternal(lmp, pot, "C") as driver:
            driver.run(0)
            pe = float(lmp.get_thermo("pe"))
            forces = np.array(lmp.gather_atoms("f", 1, 3), dtype=float).reshape(-1, 3)
        assert pe == pytest.approx(direct["energy"])
        np.testing.assert_allclose(forces, direct["forces"], atol=1e-12, rtol=1e-12)
    finally:
        lmp.close()


def test_real_lammps_periodic_only_potential_on_a_free_box_is_refused():
    pytest.importorskip("lammps")
    assert rgpot.MorsePot().caps()["cell_optional"] is False
    with pytest.raises(ValueError, match="cell_optional"):
        _free_box_run(rgpot.MorsePot())


def test_real_lammps_two_rank_mpi():
    """Two MPI ranks gather atoms across subdomains, match direct LJ, and raise collective errors."""
    lammps = pytest.importorskip("lammps")
    pytest.importorskip("mpi4py")
    mpirun = shutil.which("mpirun") or shutil.which("mpiexec")
    if mpirun is None:
        pytest.skip("needs mpirun or mpiexec")
    probe = lammps.lammps(cmdargs=["-log", "none", "-screen", "none", "-nocite"])
    try:
        has_mpi = bool(getattr(probe, "has_mpi_support", True))
    finally:
        probe.close()
    if not has_mpi:
        pytest.skip("LAMMPS built without MPI support")

    prefix = [mpirun, "-np", "2"]
    version = subprocess.run(
        [mpirun, "--version"], capture_output=True, text=True, check=False
    )
    if "Open MPI" in version.stdout + version.stderr:
        prefix.append("--oversubscribe")

    env = os.environ.copy()
    _without_source_tree(env)

    script = """
import numpy as np
import pytest
from lammps import lammps
from mpi4py import MPI
import rgpot
from rgpot.lammps import FixExternal

comm = MPI.COMM_WORLD
assert comm.Get_size() == 2

positions = np.array([
    [2.0, 2.0, 2.0],
    [3.5, 2.5, 2.0],
    [12.0, 2.0, 2.0],
    [13.5, 2.5, 2.0],
])
cell = np.array([[20.0, 0.0, 0.0], [1.2, 20.0, 0.0], [-0.6, 0.8, 20.0]])
pot = rgpot.LJPot(u0=0.0104, psi=3.40, cutoff=8.5)
direct = pot.evaluate(positions, np.ones(4, dtype=np.int32), cell)
stress = np.asarray(direct["stress"], dtype=float).reshape(3, 3)
virial = -abs(float(np.linalg.det(cell))) * 0.5 * (stress + stress.T)
expected = np.array([
    virial[0, 0], virial[1, 1], virial[2, 2],
    virial[0, 1], virial[0, 2], virial[1, 2],
])

lmp = lammps(cmdargs=["-log", "none", "-screen", "none", "-nocite"], comm=comm)
try:
    assert int(lmp.extract_setting("world_size")) == 2
    lmp.commands_string('''
        clear
        units metal
        atom_style atomic
        atom_modify map array sort 0 0
        boundary p p p
        processors 2 1 1
        region box prism 0 20 0 20 0 20 1.2 -0.6 0.8
        create_box 1 box
        create_atoms 1 single 2.0 2.0 2.0
        create_atoms 1 single 3.5 2.5 2.0
        create_atoms 1 single 12.0 2.0 2.0
        create_atoms 1 single 13.5 2.5 2.0
        mass 1 39.948
        compute vrg all pressure NULL virial
    ''')
    nlocal = int(lmp.extract_global("nlocal"))
    assert comm.allgather(nlocal) == [2, 2]
    with FixExternal(lmp, pot, "Ar", comm=comm) as driver:
        driver.run(0)
        pe = float(lmp.get_thermo("pe"))
        forces = np.array(lmp.gather_atoms("f", 1, 3), dtype=float).reshape(-1, 3)
        pressure = np.array(lmp.numpy.extract_compute("vrg", 0, 1), dtype=float)
        volume = float(lmp.get_thermo("vol"))
        nktv2p = float(lmp.extract_global("nktv2p"))
        assert driver.evaluations == 1
    assert pe == pytest.approx(direct["energy"])
    np.testing.assert_allclose(forces, direct["forces"], atol=1e-12, rtol=1e-12)
    np.testing.assert_allclose(
        np.asarray(pressure, dtype=float).reshape(-1)[:6] * volume / nktv2p,
        expected,
        atol=1e-12,
        rtol=1e-12,
    )

    class Boom:
        def __call__(self, *_args):
            raise ValueError("boom on root")

    with FixExternal(lmp, Boom(), "Ar", comm=comm) as broken:
        with pytest.raises(
            RuntimeError,
            match="rank 0 failed while evaluating the potential: ValueError: boom on root",
        ):
            broken.run(0)
finally:
    lmp.close()
"""
    proc = subprocess.run(
        [*prefix, sys.executable, "-c", script],
        env=env,
        capture_output=True,
        text=True,
        timeout=60,
        check=False,
    )
    assert proc.returncode == 0, f"{proc.stdout}\n{proc.stderr}"


def test_ids_in_order_reach_the_potential_without_a_permutation():
    pot = RecordingPotential(np.zeros((3, 3)))
    lmp = FakeLammps(tags=(1, 2), types=(2, 1))
    driver = FixExternal(lmp, pot, "O H")
    forces = np.zeros((2, 3))
    driver._step(2, lmp.tags, lmp.positions, forces)

    received, numbers, _ = pot.calls[0]
    np.testing.assert_array_equal(received, lmp.positions)
    np.testing.assert_array_equal(numbers, [1, 8])
    np.testing.assert_array_equal(forces, [[1, 2, 3], [8, 9, 10]])


def test_reversed_ids_are_permuted_both_ways():
    pot = RecordingPotential(np.zeros((3, 3)))
    lmp = FakeLammps(
        tags=(3, 2, 1),
        types=(1, 2, 1),
        positions=((1.0, 0.0, 0.0), (2.0, 0.0, 0.0), (3.0, 0.0, 0.0)),
    )
    driver = FixExternal(lmp, pot, "O H")
    forces = np.zeros((3, 3))
    driver._step(3, lmp.tags, lmp.positions, forces)

    received, numbers, _ = pot.calls[0]
    np.testing.assert_array_equal(received[:, 0], [3.0, 2.0, 1.0])
    np.testing.assert_array_equal(numbers, [8, 1, 8])
    np.testing.assert_array_equal(forces, [[8, 9, 10], [1, 2, 3], [8, 9, 10]])


@pytest.mark.parametrize("tags", [(1, 3), (2, 3), (0, 1)])
def test_ids_that_are_not_one_to_n_are_refused(tags):
    lmp = FakeLammps(tags=tags, types=(1, 1))
    driver = FixExternal(lmp, RecordingPotential(np.zeros((3, 3))), "H He")
    with pytest.raises(RuntimeError, match="atom IDs 1..N"):
        driver._step(2, lmp.tags, lmp.positions, np.zeros((2, 3)))


def test_a_potential_that_edits_its_inputs_leaves_lammps_untouched():
    class Greedy:
        def evaluate(self, positions, numbers, cell):
            positions += 1.0
            numbers += 1
            cell += 1.0
            return {"energy": 0.0, "forces": np.zeros_like(positions), "stress": np.eye(3)}

    lmp = FakeLammps(tags=(1, 2))
    before = lmp.positions.copy()
    driver = FixExternal(lmp, Greedy(), "H He")
    driver._step(2, lmp.tags, lmp.positions, np.zeros((2, 3)))
    np.testing.assert_array_equal(lmp.positions, before)
    box = box_rows([1.0, 2.0, 3.0], [10.0, 10.5, 12.4], 1.2, 0.9, -0.7)
    np.testing.assert_allclose(lmp.virial[:3], -abs(np.linalg.det(box)) * np.ones(3))
