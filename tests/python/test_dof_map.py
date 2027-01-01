# Copyright 2023--present rgpot developers
"""Tests for degrees-of-freedom maps (free, frozen, rigid bodies, variable cell)."""

from __future__ import annotations

import numpy as np
import pytest

import rgpot


def _central_diff(q: np.ndarray, eval_energy, step: float = 1e-6) -> np.ndarray:
    fd = np.zeros_like(q)
    qp = q.copy()
    for k in range(q.size):
        qp[k] = q[k] + step
        ep = eval_energy(qp)
        qp[k] = q[k] - step
        em = eval_energy(qp)
        qp[k] = q[k]
        fd[k] = (ep - em) / (2.0 * step)
    return fd


def test_free_atoms_map_identity_and_caller_parity():
    pot = rgpot.LJPot(u0=0.8, cutoff=6.0, psi=1.1, switch_width=1.0)
    pos = np.array(
        [[0.0, 0.0, 0.0], [1.35, 0.2, -0.1], [0.4, 1.45, 0.35]], dtype=np.float64
    )
    box = np.eye(3, dtype=np.float64) * 20.0
    z = [18, 18, 18]

    e_before, f_before, v_before = pot(pos, z, box)
    dof = rgpot.FreeAtomsMap(3)
    assert dof.n_atoms == 3
    assert dof.n_dof == 9

    q = dof.pack(pos)
    assert np.array_equal(dof.forward(q), pos)
    res = dof.evaluate(pot, q, z, box, compute_stress=True)
    assert res["energy"] == e_before
    assert res["variance"] == v_before
    assert np.array_equal(res["forces"], f_before)
    assert np.array_equal(res["gradient"], -f_before.ravel())
    assert res["stress"].shape == (3, 3)

    e_after, f_after, v_after = pot(pos, z, box)
    assert e_after == e_before
    assert v_after == v_before
    assert np.array_equal(f_after, f_before)


def test_frozen_atoms_map_per_axis_and_per_atom_masks():
    pot = rgpot.LJPot(u0=0.6, cutoff=6.0, psi=1.15, switch_width=1.0)
    pos = np.array(
        [
            [0.1, -0.2, 0.05],
            [1.45, 0.15, -0.2],
            [0.35, 1.5, 0.4],
            [-0.9, 0.85, 1.1],
        ],
        dtype=np.float64,
    )
    box = np.eye(3, dtype=np.float64) * 20.0
    z = [18, 18, 18, 18]
    e_ref, f_ref, _ = pot(pos, z, box)

    # Per-atom per-direction mask (readcon AtomDatum.fixed[3] layout)
    mask = np.array(
        [[True, True, True], [False, True, False], [False, False, True], [True, False, False]],
        dtype=bool,
    )
    dof = rgpot.FrozenAtomsMap(pos, mask)
    assert dof.n_atoms == 4
    assert dof.n_dof == 6
    assert np.array_equal(dof.fixed_mask, mask)
    assert np.array_equal(dof.reference_positions, pos)

    proj = dof.evaluate_projected(pot, pos, z, box)
    assert proj["energy"] == e_ref
    assert proj["gradient"].shape == (4, 3)
    assert np.all(proj["gradient"][mask] == 0.0)
    assert np.array_equal(proj["gradient"][~mask], -f_ref[~mask])

    pf = dof.project_forces(f_ref)
    assert np.all(pf[mask] == 0.0)
    assert np.array_equal(pf[~mask], f_ref[~mask])

    pg = dof.project_gradient(-f_ref)
    assert np.array_equal(pg, proj["gradient"])

    q = dof.pack(pos)
    reduced = dof.evaluate(pot, q, z, box)
    assert reduced["energy"] == e_ref
    fd = _central_diff(q, lambda qv: dof.evaluate(pot, qv, z, box)["energy"])
    assert np.allclose(reduced["gradient"], fd, atol=1e-7, rtol=1e-7)

    # Per-atom 1D mask
    dof_atom = rgpot.FrozenAtomsMap(pos, [True, False, True, False])
    assert dof_atom.n_dof == 6
    proj_atom = dof_atom.evaluate_projected(pot, pos, z, box)
    assert proj_atom["energy"] == e_ref
    assert np.all(proj_atom["gradient"][[0, 2]] == 0.0)
    assert np.array_equal(proj_atom["gradient"][[1, 3]], -f_ref[[1, 3]])


@pytest.mark.parametrize(
    "rotvec",
    [
        np.array([0.0, 0.0, 0.0]),
        np.array([3e-6, -2e-6, 4e-6]),
        np.array([0.7, -1.1, 0.4]),
        np.array([2.1, -1.8, 1.4]),
    ],
)
def test_rigid_triatomic_force_and_torque_vs_central_fd(rotvec):
    pot = rgpot.LJClusterPot(u0=0.5, cutoff=8.0, psi=1.3, switch_width=1.5)
    pos0 = np.array(
        [
            [0.0, 0.0, 0.0],
            [0.96, 0.0, 0.0],
            [-0.24, 0.93, 0.0],
            [2.15, 0.65, 0.45],
            [-0.85, 2.05, -0.75],
        ],
        dtype=np.float64,
    )
    box = np.eye(3, dtype=np.float64) * 30.0
    z = [8, 1, 1, 18, 18]

    masses = np.array([15.999, 1.008, 1.008], dtype=np.float64)
    water, com0 = rgpot.RigidBody.from_positions([0, 1, 2], pos0, masses=masses)
    assert water.atom_indices == [0, 1, 2]
    assert water.local_positions.shape == (3, 3)

    fixed_spectators = np.array([False, False, False, True, True], dtype=bool)
    dof = rgpot.RigidBodiesMap(pos0, [water], fixed_ungrouped=fixed_spectators)
    assert dof.n_atoms == 5
    assert dof.n_bodies == 1
    assert dof.n_free_ungrouped == 0
    assert dof.n_dof == 6

    centre = com0 + np.array([0.15, -0.12, 0.08], dtype=np.float64)
    q = dof.pack(centre.reshape(1, 3), rotvec.reshape(1, 3))
    res = dof.evaluate(pot, q, z, box)

    assert np.linalg.norm(res["body_forces"][0]) > 1e-3
    assert np.linalg.norm(res["body_torques"][0]) > 1e-3

    # Rigid bond lengths are invariant under SO(3) rotation.
    for i, j in ((0, 1), (0, 2), (1, 2)):
        d_ref = np.linalg.norm(pos0[i] - pos0[j])
        d_cur = np.linalg.norm(res["positions"][i] - res["positions"][j])
        assert np.isclose(d_cur, d_ref, atol=1e-13, rtol=0.0)

    fd = _central_diff(q, lambda qv: dof.evaluate(pot, qv, z, box)["energy"])
    assert np.allclose(res["gradient"], fd, atol=1e-7, rtol=1e-7)
    assert np.allclose(res["body_forces"][0], -fd[:3], atol=1e-7, rtol=1e-7)

    # Check spatial torque directly against infinitesimal spatial rotation.
    h = 1e-6
    for axis in range(3):
        omega = np.zeros(3, dtype=np.float64)
        omega[axis] = h
        dr_p = rgpot.RigidBodiesMap.rotation_matrix(omega)
        dr_m = rgpot.RigidBodiesMap.rotation_matrix(-omega)
        p_plus = res["positions"].copy()
        p_minus = res["positions"].copy()
        rel = res["positions"][:3] - centre
        p_plus[:3] = centre + rel @ dr_p.T
        p_minus[:3] = centre + rel @ dr_m.T
        tau_fd = -(pot(p_plus, z, box)[0] - pot(p_minus, z, box)[0]) / (2.0 * h)
        assert np.isclose(res["body_torques"][0, axis], tau_fd, atol=1e-7, rtol=1e-7)

    bf = dof.pullback_body_forces(q, res["forces"])
    assert np.allclose(bf["forces"], res["body_forces"])
    assert np.allclose(bf["torques"], res["body_torques"])
    assert np.allclose(bf["rotvec_gradients"], res["body_rotvec_gradients"])

    # Check rotation_matrix and left_jacobian properties.
    R = rgpot.RigidBodiesMap.rotation_matrix(rotvec)
    assert np.allclose(R.T @ R, np.eye(3), atol=1e-14)
    assert np.isclose(np.linalg.det(R), 1.0, atol=1e-14)
    jl = rgpot.RigidBodiesMap.left_jacobian(rotvec)
    assert np.allclose(-jl.T @ res["body_torques"][0], res["body_rotvec_gradients"][0], atol=1e-13)


@pytest.mark.parametrize(
    "box",
    [
        np.diag([6.2, 5.8, 6.5]),
        np.array([[6.2, 0.7, -0.4], [0.5, 5.9, 0.8], [-0.3, 0.6, 6.4]], dtype=np.float64),
    ],
)
def test_variable_cell_map_vs_central_fd(box):
    pot = rgpot.LJPot(u0=0.5, cutoff=4.5, psi=1.3, switch_width=1.0)
    pos = np.array(
        [[0.4, 0.5, 0.3], [2.3, 1.1, 0.9], [1.0, 3.1, 2.2], [4.1, 3.4, 1.4]],
        dtype=np.float64,
    )
    z = [18, 18, 18, 18]

    dof = rgpot.VariableCellMap(pos, box)
    assert dof.n_atoms == 4
    assert dof.n_free_site_dof == 12
    assert dof.n_free_cell_dof == 9
    assert dof.n_dof == 21

    q = dof.pack(pos, box)
    pos_rt, box_rt = dof.forward(q)
    assert np.allclose(pos_rt, pos, atol=1e-13)
    assert np.allclose(box_rt, box, atol=1e-13)

    res = dof.evaluate(pot, q, z)
    assert res["stress"] is not None
    fd = _central_diff(q, lambda qv: pot(*dof.forward(qv)[:1], z, dof.forward(qv)[1])[0])
    assert np.allclose(res["gradient"], fd, atol=1e-6, rtol=1e-6)


def test_variable_cell_map_masked_and_errors():
    pot = rgpot.LJPot(u0=0.5, cutoff=4.5, psi=1.3, switch_width=1.0)
    box = np.array([[6.0, 0.4, 0.0], [0.0, 5.9, 0.3], [0.2, 0.0, 6.1]], dtype=np.float64)
    pos = np.array(
        [[0.2, 0.3, 0.4], [2.0, 0.8, 1.2], [1.1, 2.7, 2.3], [3.6, 3.2, 0.8]],
        dtype=np.float64,
    )
    z = [18, 18, 18, 18]
    fixed_sites = [[1, 1, 1], [0, 1, 0], [0, 0, 0], [1, 0, 1]]
    fixed_cell = [[0, 1, 1], [1, 0, 1], [1, 1, 0]]

    dof = rgpot.VariableCellMap(pos, box, fixed_sites=fixed_sites, fixed_cell=fixed_cell)
    assert dof.n_free_site_dof == 6
    assert dof.n_free_cell_dof == 3
    assert dof.n_dof == 9

    q = dof.pack(pos, box)
    res = dof.evaluate(pot, q, z)
    fd = _central_diff(q, lambda qv: pot(dof.forward(qv)[0], z, dof.forward(qv)[1])[0])
    assert np.allclose(res["gradient"], fd, atol=1e-6, rtol=1e-6)

    # Singular cell rejected
    singular = np.array([[5.0, 0.0, 0.0], [10.0, 0.0, 0.0], [0.0, 0.0, 5.0]], dtype=np.float64)
    with pytest.raises(ValueError, match="singular"):
        rgpot.VariableCellMap(pos[:1], singular)

    # Potential without stress rejected when cell DoF are active
    mb = rgpot.MullerBrownPot()
    dof_mb = rgpot.VariableCellMap(pos[:1], np.eye(3) * 10.0)
    q_mb = dof_mb.pack(pos[:1], np.eye(3) * 10.0)
    with pytest.raises(RuntimeError, match="Cauchy stress"):
        dof_mb.evaluate(mb, q_mb, [1])

    # Custom Python callable works with FreeAtomsMap and FrozenAtomsMap
    def harmonic(p, types, b):
        return 0.5 * float(np.sum(p * p)), -p.copy(), 0.0

    free = rgpot.FreeAtomsMap(2)
    p2 = np.array([[1.0, -2.0, 0.5], [-0.5, 1.5, -1.0]], dtype=np.float64)
    out = free.evaluate(harmonic, free.pack(p2), [1, 1], np.eye(3) * 10.0)
    assert np.isclose(out["energy"], 0.5 * np.sum(p2 * p2))
    assert np.allclose(out["gradient"], p2.ravel())
