# MIT License
# Copyright 2023--present rgpot developers
"""The example clients beside the schema still talk to a server."""

from __future__ import annotations

import os
import re
import subprocess
import sys
from pathlib import Path
from typing import Any

import numpy as np
import pytest
from ase import Atoms

pytest.importorskip("capnp")

from rgpot.ase import RgpotCalculator

pytestmark = pytest.mark.rpc

_RPC = Path(__file__).resolve().parents[2] / "CppCore" / "rgpot" / "rpc"


def _run(script: str, cwd: Path, *args: str) -> str:
    path = os.pathsep.join([str(_RPC), os.environ.get("PYTHONPATH", "")])
    env = os.environ | {"PYTHONPATH": path, "MPLBACKEND": "agg"}
    done = subprocess.run(
        [sys.executable, str(_RPC / script), *args],
        capture_output=True,
        text=True,
        env=env,
        cwd=cwd,
        timeout=120,
        check=False,
    )
    assert done.returncode == 0, done.stdout + done.stderr
    return done.stdout


def test_pyclient_prints_the_energy_and_forces(
    potserv_factory: Any, tmp_path: Path
) -> None:
    server = potserv_factory("CuH2")
    text = _run("pyclient.py", tmp_path, f"{server.host}:{server.port}")
    atoms = Atoms(
        "Cu2H2",
        positions=[
            [0.63940268750835, 0.90484742551374, 6.97516498544584],
            [3.19652040936288, 0.90417430354811, 6.97547796369474],
            [8.98363230369760, 9.94703496017833, 7.83556854923689],
            [7.64080177576300, 9.94703114803832, 7.83556986121272],
        ],
        cell=[15, 20, 30],
        pbc=True,
    )
    atoms.calc = RgpotCalculator("cuh2")
    energy, forces = (line.split(":", 1)[1] for line in text.splitlines()[-2:])
    assert float(energy) == pytest.approx(atoms.get_potential_energy(), rel=1e-12)
    printed = [float(value) for value in re.findall(r"[-+.\de]+", forces)]
    np.testing.assert_allclose(printed, atoms.get_forces().ravel(), atol=1e-12)


@pytest.mark.parametrize("script", ["py_parclient.py", "py_comp_multiprocess.py"])
def test_the_pool_clients_get_every_energy(
    potserv_factory: Any, tmp_path: Path, script: str
) -> None:
    pytest.importorskip("matplotlib")
    server = potserv_factory("LJ")
    text = _run(script, tmp_path, f"{server.host}:{server.port}")
    assert "RPC Error" not in text, text
    assert text.count("RPC Result") >= 8, text


def test_the_mpi_client_fills_fields_of_a_request() -> None:
    """The MPI client needs mpi4py to run, so its source is read instead."""
    schema = (_RPC / "Potentials.capnp").read_text(encoding="utf-8")
    body = re.search(r"^struct ForceInput \{\n(.*?)^\}", schema, re.M | re.S)
    assert body is not None
    fields = set(re.findall(r"^\s*(\w+)\s*@\d+", body.group(1), re.M))
    source = (_RPC / "py_mpi_comp.py").read_text(encoding="utf-8")
    filled = set(re.findall(r"force_input\.(\w+)\s*=[^=]", source))
    filled |= set(re.findall(r'force_input\.init\("(\w+)"', source))
    assert {"pos", "atmnrs", "box"} <= filled <= fields
