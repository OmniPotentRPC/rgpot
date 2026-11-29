"""In-process Python surface for the modified embedded-atom potential."""

from __future__ import annotations

import re

import numpy as np
import pytest

import rgpot
from rgpot.ase.calculator import available_kinds

from repo_data import source_file, source_root


_ROOT = source_root()
_MEAM = "CppCore/tests/data/meam"
LIBRARY = source_file(_ROOT, f"{_MEAM}/library.meam")
PARAMETERS = source_file(_ROOT, f"{_MEAM}/Ni.meam")
REFERENCE = source_file(_ROOT, f"{_MEAM}/ni_cubic.ref")

pytestmark = pytest.mark.skipif(
    _ROOT is None,
    reason="rgpot source tree is not available",
)

# Voigt xx yy zz yz xz xy, as the LAMMPS reference and the C++ test.
_VOIGT = ((0, 0), (1, 1), (2, 2), (1, 2), (0, 2), (0, 1))


def ni_reference():
    energy = None
    box = None
    stress = None
    rows = []
    for line in REFERENCE.read_text().splitlines():
        if not line or line.startswith("#"):
            continue
        parts = line.split()
        key = parts[0]
        if key == "box":
            box = np.asarray([float(v) for v in parts[1:]], dtype=np.float64).reshape(3, 3)
        elif key == "energy":
            energy = float(parts[1])
        elif key == "stress":
            stress = np.asarray([float(v) for v in parts[1:]], dtype=np.float64)
        elif key == "atoms":
            continue
        elif key == "elements" or key == "virial":
            continue
        else:
            rows.append([float(v) for v in parts])
    got = np.asarray(rows, dtype=np.float64)
    positions = np.ascontiguousarray(got[:, 1:4])
    forces = np.ascontiguousarray(got[:, 4:7])
    numbers = got[:, 0].astype(np.int32)
    return box, energy, stress, numbers, positions, forces


def test_meam_matches_the_lammps_reference_and_reports_its_config() -> None:
    box, energy, stress, numbers, positions, forces = ni_reference()
    pot = rgpot.MEAMPot(
        str(LIBRARY),
        parameters=str(PARAMETERS),
        elements=["Ni"],
        stress=True,
    )
    assert "meam" in available_kinds()
    assert pot.cutoff > 0.0
    assert pot.config() == {
        "library": str(LIBRARY),
        "parameters": str(PARAMETERS),
        "elements": ["Ni"],
        "atomic_numbers": [],
        "periodic": True,
        "stress": True,
    }
    out = pot.evaluate(positions, numbers, box)
    assert out["energy"] == pytest.approx(energy, abs=1e-8)
    np.testing.assert_allclose(out["forces"], forces, rtol=0.0, atol=1e-8)
    for value, (i, j) in zip(stress, _VOIGT, strict=True):
        assert out["stress"][i, j] == pytest.approx(value, abs=1e-9)
    quiet = rgpot.MEAMPot(str(LIBRARY), str(PARAMETERS), ["Ni"])
    assert quiet.caps()["stress"] is True
    assert quiet.config()["stress"] is False
    assert quiet.evaluate(positions, numbers, box)["stress"] is None
    asked = quiet.evaluate(positions, numbers, box, compute_stress=True)
    for value, (i, j) in zip(stress, _VOIGT, strict=True):
        assert asked["stress"][i, j] == pytest.approx(value, abs=1e-9)
    missing = LIBRARY.parent / "absent.meam"
    with pytest.raises(
        ValueError,
        match="MEAM: cannot open library file " + re.escape(str(missing)),
    ):
        rgpot.MEAMPot(str(missing))
