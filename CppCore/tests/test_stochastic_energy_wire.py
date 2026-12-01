#!/usr/bin/env python3
# Copyright 2023--present rgpot developers
"""Cross-version wire check for the stochastic energy members.

PotentialResult gained energyUncertainty (@33), energySamples (@34) and
forcesValid (@35), and Capabilities gained energyStochastic (@20). A message
written by a peer that predates them must decode under the current schema
with the defaults (no uncertainty, no samples, forces present, a
deterministic backend), and a message that carries them must decode under
the older definition with every earlier field intact. The older definition
is the whole pre-build-identity Potentials.capnp (CppCore/tests/fixtures).
Usage: test_stochastic_energy_wire.py <root> [<capnp>]
"""

from __future__ import annotations

import re
import shutil
import subprocess
import sys
from pathlib import Path

OLD_RESULT = "(energy = -17.25, forces = [0.5, -0.25, 0.125])"
NEW_RESULT = (
    "(energy = -17.25, energyUncertainty = 0.0125, energySamples = 31, "
    "forcesValid = false)"
)
OLD_CAPS = '(backendName = "rgpot", available = true, operations = [energy, forces])'
NEW_CAPS = '(backendName = "rgpot", available = true, operations = [energy], energyStochastic = true)'


def run(capnp: str, mode: str, schema: Path, struct: str, payload: bytes) -> bytes:
    cmd = [capnp, mode, "--packed", str(schema), struct]
    if mode == "decode":
        cmd.insert(2, "--short")
    return subprocess.run(cmd, input=payload, check=True, stdout=subprocess.PIPE).stdout


def fields(decoded: str) -> dict[str, str]:
    inner = decoded.strip()[1:-1]
    parts = re.split(r",\s*(?=[a-zA-Z]+ = )", inner)
    return dict(p.split(" = ", 1) for p in parts)


def main() -> int:
    root = Path(sys.argv[1])
    capnp = sys.argv[2] if len(sys.argv) > 2 else shutil.which("capnp")
    if capnp is None:
        raise AssertionError("capnp is required")
    new = root / "CppCore" / "rgpot" / "rpc" / "Potentials.capnp"
    old = root / "CppCore" / "tests" / "fixtures" / "Potentials.pre-build-identity.capnp"

    text = new.read_text(encoding="utf-8")
    for pattern in (
        r"energyUncertainty\s+@33\s*:\s*Float64\s*=\s*0;",
        r"energySamples\s+@34\s*:\s*UInt64\s*=\s*0;",
        r"forcesValid\s+@35\s*:\s*Bool\s*=\s*true;",
        r"energyStochastic\s+@20\s*:\s*Bool\s*=\s*false;",
        r"qmcpack\s+@32\s*:\s*QmcpackParams;",
        r"const protocolMinor :UInt16 = 5;",
    ):
        if not re.search(pattern, text):
            raise AssertionError(f"the schema lacks {pattern!r} (append only)")
    old_text = old.read_text(encoding="utf-8")
    for name in ("energyUncertainty", "energySamples", "forcesValid", "energyStochastic"):
        assert name not in old_text, f"the older schema already declares {name}"

    def encode(schema: Path, struct: str, value: str) -> bytes:
        return run(capnp, "encode", schema, struct, value.encode())

    def decode(schema: Path, struct: str, data: bytes) -> dict[str, str]:
        return fields(run(capnp, "decode", schema, struct, data).decode())

    # An older result, read by the current definition: the defaults.
    seen = decode(new, "PotentialResult", encode(old, "PotentialResult", OLD_RESULT))
    assert float(seen["energy"]) == -17.25, seen
    assert seen["forces"] == "[0.5, -0.25, 0.125]", seen
    assert float(seen.get("energyUncertainty", "0")) == 0.0, seen
    assert int(seen.get("energySamples", "0")) == 0, seen
    assert seen.get("forcesValid", "true") == "true", seen

    # A stochastic result, read by the older definition: the energy survives
    # and the forces are an empty list, as the older reader always saw them.
    written = encode(new, "PotentialResult", NEW_RESULT)
    seen = decode(old, "PotentialResult", written)
    assert float(seen["energy"]) == -17.25, seen
    assert "energyUncertainty" not in seen and "forcesValid" not in seen, seen
    assert "forces" not in seen or seen["forces"] == "[]", seen

    # Round trip under the current definition keeps the new members.
    seen = decode(new, "PotentialResult", written)
    assert float(seen["energyUncertainty"]) == 0.0125, seen
    assert int(seen["energySamples"]) == 31, seen
    assert seen["forcesValid"] == "false", seen

    # Capabilities: an older message is a deterministic backend.
    seen = decode(new, "Capabilities", encode(old, "Capabilities", OLD_CAPS))
    assert seen["backendName"] == '"rgpot"', seen
    assert seen.get("energyStochastic", "false") == "false", seen
    written = encode(new, "Capabilities", NEW_CAPS)
    seen = decode(old, "Capabilities", written)
    assert seen["operations"] == "[energy]", seen
    assert "energyStochastic" not in seen, seen
    assert decode(new, "Capabilities", written)["energyStochastic"] == "true"
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
