# MIT License
# Copyright 2023--present rgpot developers

"""SCC rescue flag and switch of the dlopen GFN-xTB frontend.

Needs an engine library: set RGPOT_XTB_ENGINE to libxtb_engine.so.
"""

import os
import subprocess
import sys
import threading

import numpy as np
import pytest

rgpot = pytest.importorskip("rgpot")

ENGINE = os.environ.get("RGPOT_XTB_ENGINE", "")
needs_engine = pytest.mark.skipif(not ENGINE, reason="RGPOT_XTB_ENGINE is not set")

# A dissociated ammonia tetramer whose GFN2 SCC does not converge at 300 K
# in 48 iterations; the same geometry as CppCore/tests/XTBPotTest.cc.
AMMONIA_Z = [7, 1, 1, 1] * 4
AMMONIA_XYZ = np.array(
    [
        [-1.66532428, 0.54889027, -2.03940010],
        [0.11165024, 2.04946110, 1.43904553],
        [-0.42884806, 2.72524649, 0.30972045],
        [1.43338889, 2.19082068, 0.90531718],
        [0.53411760, 1.59058476, -4.48817656],
        [-0.62302497, 2.69900828, -3.26741719],
        [1.34429373, 3.32407404, -1.22950979],
        [-0.35527480, 1.88804157, -4.87298828],
        [1.47996713, 0.55484625, 3.71752121],
        [1.28956128, -0.72444169, 2.95951158],
        [-0.20031872, 0.12475055, 3.35919321],
        [1.70295493, -0.38386526, 4.03334277],
        [-2.71341888, -5.98849237, 1.22333256],
        [-1.72758892, -6.21046903, 1.63826395],
        [-1.69113306, -6.08127583, -0.32892162],
        [-2.20633610, -6.61433582, 0.61469530],
    ],
    dtype=np.float64,
)
WATER_Z = [8, 1, 1]
WATER_XYZ = np.array(
    [[0.0, 0.0, 0.1173], [0.0, 0.7572, -0.4692], [0.0, -0.7572, -0.4692]],
    dtype=np.float64,
)
BOX = np.diag([60.0, 60.0, 60.0])


def make(scc_rescue=True):
    return rgpot.XTBDlopen(
        engine_path=ENGINE,
        accuracy=0.01,
        electronic_temperature=300.0,
        max_iterations=48,
        scc_rescue=scc_rescue,
    )


@needs_engine
def test_rescued_scc_is_flagged():
    pot = make()
    assert pot.reports_eval_flags
    assert pot.scc_rescue
    energy, forces, _ = pot(AMMONIA_XYZ, AMMONIA_Z, BOX)
    assert np.isfinite(energy)
    assert forces.shape == (16, 3)
    assert pot.last_scc_rescued
    assert pot.last_eval_flags & rgpot.EVAL_SCC_RESCUED

    pot(WATER_XYZ, WATER_Z, BOX)
    assert not pot.last_scc_rescued
    assert pot.last_eval_flags == 0


@needs_engine
def test_rescue_off_raises_scc_not_converged():
    pot = make(scc_rescue=False)
    assert not pot.scc_rescue
    with pytest.raises(rgpot.SccNotConverged, match="SCC rescue disabled"):
        pot(AMMONIA_XYZ, AMMONIA_Z, BOX)
    assert pot.last_eval_flags == 0
    energy, _, _ = pot(WATER_XYZ, WATER_Z, BOX)
    assert np.isfinite(energy)

    pot.scc_rescue = True
    pot(AMMONIA_XYZ, AMMONIA_Z, BOX)
    assert pot.last_scc_rescued


@needs_engine
@pytest.mark.parametrize("pbc", [True, (True, False, False)])
def test_the_ase_calculator_refuses_a_periodic_cell(pbc):
    # GFN2-xTB takes the atoms as an open molecule, so a repeated cell would
    # get the energy of the molecule alone.
    ase = pytest.importorskip("ase")
    from rgpot.ase import RgpotCalculator

    assert make().caps()["periodic"] is False
    assert make().caps()["cell_optional"] is False
    assert make().caps()["stress"] is False
    atoms = ase.Atoms(WATER_Z, WATER_XYZ, cell=[4.0, 4.0, 4.0], pbc=pbc)
    atoms.calc = RgpotCalculator(make())
    with pytest.raises(ValueError, match="no periodic boundaries.*TBLiteGFN2"):
        atoms.get_potential_energy()
    atoms.pbc = False
    alone, _, _ = make()(WATER_XYZ, WATER_Z, BOX)
    assert atoms.get_potential_energy() == pytest.approx(alone, abs=1e-6)


@needs_engine
@pytest.mark.parametrize("method", ["GFN-FF", "GFN1-xTB"])
def test_periodic_methods_support_pbc_and_image_invariance(method):
    pot = rgpot.XTBDlopen(engine_path=ENGINE, method=method, accuracy=0.01)
    caps = pot.caps()
    assert caps["stress"] is False
    if method == "GFN-FF":
        assert caps["periodic"] is True
    assert caps["cell_optional"] is caps["periodic"]

    edge = 6.0
    cell = np.diag([edge, edge, edge])
    zero = np.zeros((3, 3), dtype=np.float64)
    pos = np.array(
        [[1.0, 1.0, 1.1177], [1.0, 1.75545, 0.52884], [1.0, 0.24455, 0.52884]],
        dtype=np.float64,
    )
    shifted = pos.copy()
    shifted[2, 0] += edge
    shifted[2, 2] -= edge

    ase = pytest.importorskip("ase")
    from rgpot.ase import RgpotCalculator

    if not caps["periodic"]:
        # xtb >= 6.8.0 removed native periodic GFN1-xTB.
        e_iso, _, _ = pot(pos, WATER_Z, zero)
        e_box, _, _ = pot(pos, WATER_Z, cell)
        assert e_box == pytest.approx(e_iso, abs=1e-6)
        atoms = ase.Atoms(WATER_Z, pos, cell=cell, pbc=True)
        atoms.calc = RgpotCalculator(pot)
        with pytest.raises(ValueError, match="no periodic boundaries.*TBLiteGFN1"):
            atoms.get_potential_energy()
        return

    e_iso, _, _ = pot(pos, WATER_Z, zero)
    e_per, f_per, _ = pot(pos, WATER_Z, cell)
    e_img, f_img, _ = pot(shifted, WATER_Z, cell)
    assert abs(e_per - e_iso) > 1e-4
    assert e_img == pytest.approx(e_per, abs=1e-6)
    assert np.allclose(f_img, f_per, atol=1e-5)

    atoms = ase.Atoms(WATER_Z, pos, cell=cell, pbc=True)
    atoms.calc = RgpotCalculator(pot)
    assert atoms.get_potential_energy() == pytest.approx(e_per, abs=1e-6)

    # pbc=False on a cell_optional periodic method evaluates the isolated
    # molecule directly (all-zero box) rather than a 100 A periodic cell.
    atoms.pbc = False
    assert atoms.get_potential_energy() == pytest.approx(e_iso, abs=1e-6)


def revision_is_valid(revision):
    # A build outside a git checkout without RGPOT_SOURCE_REVISION stamps
    # no revision; engine_revision is then empty.
    return isinstance(revision, str) and (revision == "" or revision.isalnum())


@pytest.mark.parametrize(
    ("revision", "valid"),
    [("", True), ("0123456789ab", True), ("0123 4567", False), (None, False)],
)
def test_revision_rule(revision, valid):
    assert revision_is_valid(revision) is valid


@needs_engine
def test_engine_names_its_revision():
    assert revision_is_valid(make().engine_revision)


def share_one_handle(rounds=20):
    """Two threads call one handle and read its flags and switch."""
    pot = make()
    errors = []

    def work(first):
        try:
            for i in range(rounds):
                if i == 0 and first:
                    pot(AMMONIA_XYZ, AMMONIA_Z, BOX)
                else:
                    pot(WATER_XYZ, WATER_Z, BOX)
                for _ in range(200):
                    _ = (pot.last_eval_flags, pot.last_scc_rescued)
                    pot.scc_rescue = pot.scc_rescue
        except BaseException as err:  # noqa: BLE001
            errors.append(err)

    threads = [threading.Thread(target=work, args=(k == 0,)) for k in range(2)]
    for t in threads:
        t.start()
    for t in threads:
        t.join()
    if errors:
        raise errors[0]


@needs_engine
def test_two_threads_share_one_handle():
    # A thread that waited for the handle while holding the GIL used to
    # deadlock the call that needed the GIL back. A hung interpreter cannot
    # be joined from inside, so the threads run in a child process.
    child = subprocess.run(
        [sys.executable, __file__, "share"],
        capture_output=True,
        text=True,
        timeout=120,
    )
    assert child.returncode == 0, child.stdout + child.stderr


if __name__ == "__main__" and sys.argv[1:] == ["share"]:
    share_one_handle()
