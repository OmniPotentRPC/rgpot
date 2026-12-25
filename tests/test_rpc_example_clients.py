# MIT License
# Copyright 2023--present rgpot developers
"""The example clients beside the schema fill only fields that it has."""

from __future__ import annotations

import re
from pathlib import Path

import pytest

RPC_DIR = Path(__file__).parents[1] / "CppCore/rgpot/rpc"
CLIENTS = ["pyclient", "py_parclient", "py_mpi_comp", "py_comp_multiprocess"]


def _force_input_fields() -> set[str]:
    schema = (RPC_DIR / "Potentials.capnp").read_text(encoding="utf-8")
    body = re.search(r"^struct ForceInput \{\n(.*?)^\}", schema, re.M | re.S)
    assert body is not None
    return set(re.findall(r"^\s*(\w+)\s*@\d+", body.group(1), re.M))


@pytest.mark.parametrize("client", CLIENTS)
def test_client_fills_fields_of_force_input(client: str) -> None:
    source = (RPC_DIR / f"{client}.py").read_text(encoding="utf-8")
    filled = set(re.findall(r"force_input\.(\w+)\s*=[^=]", source))
    filled |= set(re.findall(r'force_input\.init\("(\w+)"', source))
    assert {"pos", "atmnrs", "box"} <= filled
    assert filled <= _force_input_fields()
