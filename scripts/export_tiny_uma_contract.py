#!/usr/bin/env python3
# Copyright (c) rgpot developers
"""AOTI packages with UmaPot's input contract and no UMA weights.

The graphs are small on purpose. ``precision`` is the sum of coordinates,
so a 1e-7 Angstrom shift changes the energy by 1e-7 when the inputs stay
float64. ``cost`` is a pair of linear layers, used to time float32 against
float64. ``batch`` is the same sum, traced for two systems.

``--meta both`` writes pos_dtype and model_dtype. ``model`` writes only
model_dtype, ``pos`` only pos_dtype, ``none`` writes neither.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

_SCRIPT_DIR = Path(__file__).resolve().parent
if str(_SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(_SCRIPT_DIR))

import torch
import torch.nn as nn

from export_uma_aoti import (  # noqa: E402
    aoti_package,
    apply_export_dtype,
    clear_pt2_execstack,
    export_dynamic,
    export_dynamic_hvp,
    fd_hvp_reference,
    hvp_path_for,
    hvp_runtime_metadata,
    resolve_checkpoint,
    runtime_metadata,
)


class SumEnergy(nn.Module):
    def forward(
        self,
        pos,
        atomic_numbers,
        cell,
        pbc,
        edge_index,
        cell_offsets,
        charge,
        spin,
        batch,
        natoms,
    ):
        return pos.reshape(-1).sum(), -torch.ones_like(pos)


class SumEnergyBatch(nn.Module):
    def forward(
        self,
        pos,
        atomic_numbers,
        cell,
        pbc,
        edge_index,
        cell_offsets,
        charge,
        spin,
        batch,
        natoms,
        nedges,
    ):
        energy = torch.zeros(natoms.shape[0], dtype=pos.dtype, device=pos.device)
        energy = energy.index_add(0, batch.long(), pos.sum(-1))
        return energy, -torch.ones_like(pos)


class GatherEnergy(nn.Module):
    """Energy is the sum of (pos[neighbor] - pos[center]) over edges.

    The value changes when the neighbour list changes, so a static graph
    and a dynamic graph disagree on a stretched geometry.
    """

    def forward(
        self,
        pos,
        atomic_numbers,
        cell,
        pbc,
        edge_index,
        cell_offsets,
        charge,
        spin,
        batch,
        natoms,
    ):
        # Neighbour positions only. A complete graph of n atoms then
        # has energy (n - 1) times the sum of coordinates, so dropping
        # edges changes the energy. The reversed difference cancels.
        src = pos.index_select(0, edge_index[0])
        energy = src.sum()
        forces = torch.zeros_like(pos)
        # The host force is minus the derivative of the energy.
        forces.index_add_(0, edge_index[0], -torch.ones_like(src))
        return energy, forces


class CostEnergy(nn.Module):
    def __init__(self):
        super().__init__()
        self.fc1 = nn.Linear(3, 64)
        self.fc2 = nn.Linear(64, 64)

    def forward(
        self,
        pos,
        atomic_numbers,
        cell,
        pbc,
        edge_index,
        cell_offsets,
        charge,
        spin,
        batch,
        natoms,
    ):
        hidden = torch.relu(self.fc2(torch.relu(self.fc1(pos))))
        return hidden.sum(), -torch.ones_like(pos)


def _pair_energy_of_pos(pos, cell, edge_index, cell_offsets):
    """Smooth nonlinear translation-invariant periodic pairwise energy."""
    p_nbr = pos.index_select(0, edge_index[0])
    p_ctr = pos.index_select(0, edge_index[1])
    shifts = cell_offsets.to(pos.dtype) @ cell.squeeze(0).to(pos.dtype)
    diff = p_nbr - p_ctr + shifts
    r = torch.sqrt((diff * diff).sum(dim=-1) + 1e-12)
    morse = (torch.exp(-1.2 * (r - 1.5)) - 1.0) ** 2
    osc = 0.15 * (r * r) * torch.cos(0.7 * r)
    return 0.5 * (morse + osc).sum()


class PairEnergy(nn.Module):
    """Pairwise energy and exact autograd forces with UmaPot's 10-tensor contract."""

    def forward(
        self,
        pos,
        atomic_numbers,
        cell,
        pbc,
        edge_index,
        cell_offsets,
        charge,
        spin,
        batch,
        natoms,
    ):
        pos_g = pos.clone().requires_grad_(True)
        energy = _pair_energy_of_pos(pos_g, cell, edge_index, cell_offsets)
        (g,) = torch.autograd.grad(energy, pos_g, create_graph=False)
        return energy.detach(), (-g).detach()


class PairHvp(nn.Module):
    """Exact analytic HVP via forward-over-reverse (jvp) or reverse-over-reverse (vjp)."""

    def __init__(self, ad_mode: str = "jvp"):
        super().__init__()
        self.ad_mode = ad_mode

    def forward(
        self,
        pos,
        tangent,
        atomic_numbers,
        cell,
        pbc,
        edge_index,
        cell_offsets,
        charge,
        spin,
        batch,
        natoms,
    ):
        if self.ad_mode == "jvp":
            def _energy_of_pos(p):
                return _pair_energy_of_pos(p, cell, edge_index, cell_offsets)

            _, hv = torch.func.jvp(
                torch.func.grad(_energy_of_pos), (pos,), (tangent,)
            )
            return hv.detach()

        pos_g = pos.clone().requires_grad_(True)
        energy = _pair_energy_of_pos(pos_g, cell, edge_index, cell_offsets)
        (g,) = torch.autograd.grad(energy, pos_g, create_graph=True)
        (hv,) = torch.autograd.grad((g * tangent).sum(), pos_g, create_graph=False)
        return hv.detach()


def _line_geometry(dtype):
    """Three atoms on a line. Every coordinate is exact in float32."""
    pos = torch.tensor(
        [
            [12.5, 12.5, 12.5],
            [12.5, 12.5, 13.5],
            [12.5, 12.5, 11.5],
        ],
        dtype=dtype,
    )
    numbers = torch.tensor([6, 7, 1], dtype=torch.long)
    return pos, numbers


def _single_example(dtype, nedges: int):
    pos, numbers = _line_geometry(dtype)
    n = pos.shape[0]
    cell = torch.eye(3, dtype=dtype).reshape(1, 3, 3) * 25
    pbc = torch.tensor([[True, True, True]])
    # Directed pairs, self excluded. UmaPot's vesin list for this geometry
    # at a 6 Å cutoff has this length (no periodic image is inside 6 Å).
    neighbor = [1, 2, 0, 2, 0, 1]
    center = [0, 0, 1, 1, 2, 2]
    edge_index = torch.tensor([neighbor[:nedges], center[:nedges]], dtype=torch.long)
    offsets = torch.zeros((nedges, 3), dtype=dtype)
    charge = torch.tensor([0], dtype=torch.long)
    spin = torch.tensor([1], dtype=torch.long)
    batch = torch.zeros(n, dtype=torch.long)
    natoms = torch.tensor([n], dtype=torch.long)
    return (
        pos,
        numbers,
        cell,
        pbc,
        edge_index,
        offsets,
        charge,
        spin,
        batch,
        natoms,
    )


def _batch_example(dtype, nedges_each: int):
    one = _single_example(dtype, nedges_each)
    pos, numbers, cell, pbc, edge_index, offsets, charge, spin, batch, natoms = one
    n = pos.shape[0]
    pos = torch.cat((pos, pos), dim=0)
    numbers = torch.cat((numbers, numbers), dim=0)
    cell = torch.cat((cell, cell), dim=0)
    pbc = torch.cat((pbc, pbc), dim=0)
    second = edge_index + n
    edge_index = torch.cat((edge_index, second), dim=1)
    offsets = torch.cat((offsets, offsets), dim=0)
    charge = torch.cat((charge, charge), dim=0)
    spin = torch.cat((spin, spin), dim=0)
    batch = torch.cat((batch, torch.ones(n, dtype=torch.long)), dim=0)
    natoms = torch.cat((natoms, natoms), dim=0)
    nedges = torch.tensor([nedges_each, nedges_each], dtype=torch.long)
    return (
        pos,
        numbers,
        cell,
        pbc,
        edge_index,
        offsets,
        charge,
        spin,
        batch,
        natoms,
        nedges,
    )


def _cost_example(dtype):
    n, nedges = 4, 8
    pos = torch.zeros((n, 3), dtype=dtype)
    pos[:, 0] = torch.arange(n, dtype=dtype) * 2 + 15
    pos[:, 1] = 15
    pos[:, 2] = 15
    numbers = torch.full((n,), 6, dtype=torch.long)
    cell = torch.eye(3, dtype=dtype).reshape(1, 3, 3) * 50
    pbc = torch.tensor([[True, True, True]])
    edge_index = torch.zeros((2, nedges), dtype=torch.long)
    offsets = torch.zeros((nedges, 3), dtype=dtype)
    charge = torch.tensor([0], dtype=torch.long)
    spin = torch.tensor([1], dtype=torch.long)
    batch = torch.zeros(n, dtype=torch.long)
    natoms = torch.tensor([n], dtype=torch.long)
    return (
        pos,
        numbers,
        cell,
        pbc,
        edge_index,
        offsets,
        charge,
        spin,
        batch,
        natoms,
    )


def _apply_meta(meta: dict, mode: str) -> dict:
    if mode == "both":
        return meta
    if mode == "model":
        meta.pop("pos_dtype", None)
    elif mode == "pos":
        meta.pop("model_dtype", None)
    elif mode == "none":
        meta.pop("pos_dtype", None)
        meta.pop("model_dtype", None)
    elif mode == "mismatch":
        # Float32 positions recorded against a float64 graph. UmaPot
        # must refuse this instead of running it.
        meta["pos_dtype"] = "float32"
        meta["model_dtype"] = "float64"
    else:
        raise SystemExit(
            "--meta must be both, model, pos, none or mismatch, not " + mode
        )
    return meta


def _enforce_metadata(path: Path, meta: dict) -> None:
    """Rewrite dtype keys after packaging.

    The packager fills a missing pos_dtype with float32. The fixture
    needs the keys it asked for, including a package that records only
    model_dtype.
    """
    import json
    import zipfile
    from io import BytesIO

    blob = path.read_bytes()
    source = zipfile.ZipFile(BytesIO(blob))
    out = BytesIO()
    with zipfile.ZipFile(out, "w") as dest:
        for info in source.infolist():
            data = source.read(info.filename)
            if info.filename.endswith(".json"):
                # A zero-length member is not valid JSON and the metadata
                # parse throws. An empty object is the same "no keys"
                # contract.
                if not data.strip():
                    data = b"{}"
                try:
                    payload = json.loads(data)
                except json.JSONDecodeError:
                    payload = None
                if isinstance(payload, dict) and (
                    "pos_dtype" in payload or "model_dtype" in payload
                ):
                    payload.pop("pos_dtype", None)
                    payload.pop("model_dtype", None)
                    if "pos_dtype" in meta:
                        payload["pos_dtype"] = meta["pos_dtype"]
                    if "model_dtype" in meta:
                        payload["model_dtype"] = meta["model_dtype"]
                    data = json.dumps(payload).encode()
            dest.writestr(info, data)
    path.write_bytes(out.getvalue())


def export_precision(
    path: Path, dtype_name: str, meta_mode: str, checkpoint=None
) -> None:
    dtype = torch.float64 if dtype_name == "float64" else torch.float32
    example = _single_example(dtype, 6)
    module = apply_export_dtype(SumEnergy().eval(), dtype_name)
    exported = torch.export.export(module, example, strict=False)
    meta = runtime_metadata(
        path,
        6.0,
        300,
        example,
        dtype,
        model_dtype=dtype,
        task_name="omol",
        charge=0,
        spin=1,
        z_set=[1, 6, 7],
        counts={1: 1, 6: 1, 7: 1},
        label="line",
        model="tiny-sum",
        checkpoint=checkpoint,
    )
    meta["nedges_min"] = 6
    meta["nedges_max"] = 6
    meta["export_path"] = "tiny-sum"
    wanted = _apply_meta(meta, meta_mode)
    aoti_package(exported, path, metadata=wanted)
    _enforce_metadata(path, wanted)


def export_provenance(path: Path, dtype_name: str, weights: Path) -> None:
    """The precision line package, built from a stand-in checkpoint file.

    The file is written next to the package and passed as --checkpoint
    would be, so the package records its path and SHA-256.
    """
    weights.parent.mkdir(parents=True, exist_ok=True)
    weights.write_bytes(b"rgpot tiny UMA stand-in checkpoint\n")
    source = resolve_checkpoint(str(weights), "tiny-sum", environ={})
    export_precision(path, dtype_name, "both", checkpoint=source)


def _drop_metadata_keys(path: Path, keys: tuple[str, ...]) -> None:
    import json
    import zipfile
    from io import BytesIO

    blob = path.read_bytes()
    source = zipfile.ZipFile(BytesIO(blob))
    out = BytesIO()
    with zipfile.ZipFile(out, "w") as dest:
        for info in source.infolist():
            data = source.read(info.filename)
            if info.filename.endswith(".json"):
                try:
                    payload = json.loads(data)
                except json.JSONDecodeError:
                    payload = None
                if isinstance(payload, dict):
                    for key in keys:
                        payload.pop(key, None)
                    data = json.dumps(payload).encode()
            dest.writestr(info, data)
    path.write_bytes(out.getvalue())


def export_packed(path: Path, dtype_name: str) -> None:
    """Dynamic disjoint graph: one, two or three systems, no padding.

    ``batch_packed`` tells UmaPot to send the real system count. The
    traced example is two copies of the three-atom line.
    """
    dtype = torch.float64 if dtype_name == "float64" else torch.float32
    example = _batch_example(dtype, 6)
    module = apply_export_dtype(SumEnergyBatch().eval(), dtype_name)
    nsys = torch.export.Dim("nsys", min=1, max=4)
    atoms = torch.export.Dim("atoms", min=3, max=12)
    edges = torch.export.Dim("edges", min=1, max=48)
    exported = torch.export.export(
        module,
        example,
        dynamic_shapes={
            "pos": {0: atoms},
            "atomic_numbers": {0: atoms},
            "cell": {0: nsys},
            "pbc": {0: nsys},
            "edge_index": {1: edges},
            "cell_offsets": {0: edges},
            "charge": {0: nsys},
            "spin": {0: nsys},
            "batch": {0: atoms},
            "natoms": {0: nsys},
            "nedges": {0: nsys},
        },
        strict=False,
    )
    meta = runtime_metadata(
        path,
        6.0,
        300,
        example,
        dtype,
        model_dtype=dtype,
        task_name="omol",
        charge=0,
        spin=1,
        z_set=[1, 6, 7],
        counts={1: 1, 6: 1, 7: 1},
        label="line",
        model="tiny-sum-packed",
        batch_max=4,
        batch_packed=1,
    )
    meta["nedges_min"] = 1
    meta["nedges_max"] = 48
    meta["edge_index_shape"] = "2,nedges"
    meta["export_path"] = "packed-dynamic"
    meta["pos_shape"] = "3,3"
    aoti_package(exported, path, metadata=meta)


def export_batch(path: Path, dtype_name: str, static: bool = False) -> None:
    dtype = torch.float64 if dtype_name == "float64" else torch.float32
    example = _batch_example(dtype, 6)
    module = apply_export_dtype(SumEnergyBatch().eval(), dtype_name)
    nedges_dim = torch.export.Dim("nedges", min=1, max=100000)
    exported = torch.export.export(
        module,
        example,
        dynamic_shapes={
            "pos": None,
            "atomic_numbers": None,
            "cell": None,
            "pbc": None,
            "edge_index": {1: nedges_dim},
            "cell_offsets": {0: nedges_dim},
            "charge": None,
            "spin": None,
            "batch": None,
            "natoms": None,
            "nedges": None,
        },
        strict=False,
    )
    meta = runtime_metadata(
        path,
        6.0,
        300,
        example,
        dtype,
        model_dtype=dtype,
        task_name="omol",
        charge=0,
        spin=1,
        z_set=[1, 6, 7],
        counts={1: 1, 6: 1, 7: 1},
        label="line",
        model="tiny-sum-batch",
        batch_max=2,
    )
    if static:
        exported = torch.export.export(module, example, strict=False)
        meta["nedges_min"] = int(example[4].shape[1])
        meta["nedges_max"] = int(example[4].shape[1])
        meta["edge_index_shape"] = f"2,{int(example[4].shape[1])}"
        meta["export_path"] = "tiny-sum-batch-static"
    else:
        meta["nedges_min"] = 1
        meta["nedges_max"] = 100000
        meta["export_path"] = "tiny-sum-batch"
    aoti_package(exported, path, metadata=meta)


def export_guard(path: Path, dtype_name: str, mode: str) -> None:
    """Packages used to time the edge guard. The kernel is a sum.

    ``single`` and ``batch`` carry a molecular box and a wide edge
    range so several atom counts stay inside the traced window while
    the runtime still requires the complete pair list. ``periodic``
    has no box. The real UMA exporter does not emit the wide range.
    """
    dtype = torch.float64 if dtype_name == "float64" else torch.float32
    molecular = mode != "periodic"
    batch = mode == "batch"
    example = _batch_example(dtype, 6) if batch else _cluster_example(dtype, 4, 12)
    module = apply_export_dtype(
        (SumEnergyBatch() if batch else SumEnergy()).eval(), dtype_name
    )
    natoms_dim = torch.export.Dim("natoms", min=1, max=8192)
    nedges_dim = torch.export.Dim("nedges", min=1, max=40_000_000)
    shapes = {
        "pos": {0: natoms_dim},
        "atomic_numbers": {0: natoms_dim},
        "cell": None,
        "pbc": None,
        "edge_index": {1: nedges_dim},
        "cell_offsets": {0: nedges_dim},
        "charge": None,
        "spin": None,
        "batch": {0: natoms_dim},
        "natoms": None,
    }
    if batch:
        shapes["nedges"] = None
        shapes["cell"] = {0: torch.export.Dim("nsys", min=1, max=8)}
        shapes["pbc"] = {0: torch.export.Dim("nsys2", min=1, max=8)}
        shapes["charge"] = {0: torch.export.Dim("nsys3", min=1, max=8)}
        shapes["spin"] = {0: torch.export.Dim("nsys4", min=1, max=8)}
    exported = torch.export.export(module, example, dynamic_shapes=shapes, strict=False)
    meta = runtime_metadata(
        path,
        80.0 if molecular else 6.0,
        300,
        example,
        dtype,
        model_dtype=dtype,
        task_name="omol",
        charge=0,
        spin=1,
        z_set=None,
        counts=None,
        label="guard",
        model="tiny-guard-" + mode,
        molecular_box=200.0 if molecular else 0.0,
        batch_max=2 if batch else 0,
    )
    meta["max_neighbors"] = 8192 if molecular else 300
    meta["nedges_min"] = 1
    meta["nedges_max"] = 40_000_000
    meta["natoms_min"] = 1
    meta["natoms_max"] = 8192
    meta["edge_index_shape"] = "2,nedges"
    meta["pos_shape"] = "natoms,3"
    meta["molecular"] = molecular
    meta["export_path"] = "tiny-guard-" + mode
    aoti_package(exported, path, metadata=meta)


def export_batch_molecular(path: Path, dtype_name: str) -> None:
    """Two-system sum with a molecular box and a wide edge range.

    The range is what a package looked like before export paths pinned
    the traced count. The runtime must still refuse a system that is
    not the complete pair list.
    """
    dtype = torch.float64 if dtype_name == "float64" else torch.float32
    example = _batch_example(dtype, 6)
    module = apply_export_dtype(SumEnergyBatch().eval(), dtype_name)
    nedges_dim = torch.export.Dim("nedges", min=1, max=100000)
    exported = torch.export.export(
        module,
        example,
        dynamic_shapes={
            "pos": None,
            "atomic_numbers": None,
            "cell": None,
            "pbc": None,
            "edge_index": {1: nedges_dim},
            "cell_offsets": {0: nedges_dim},
            "charge": None,
            "spin": None,
            "batch": None,
            "natoms": None,
            "nedges": None,
        },
        strict=False,
    )
    meta = runtime_metadata(
        path,
        6.0,
        300,
        example,
        dtype,
        model_dtype=dtype,
        task_name="omol",
        charge=0,
        spin=1,
        z_set=[1, 6, 7],
        counts={1: 1, 6: 1, 7: 1},
        label="line",
        model="tiny-sum-batch-molecular",
        molecular_box=80.0,
        batch_max=2,
    )
    meta["nedges_min"] = 1
    meta["nedges_max"] = 100000
    meta["edge_index_shape"] = "2,nedges"
    meta["molecular"] = True
    meta["export_path"] = "tiny-sum-batch-molecular"
    aoti_package(exported, path, metadata=meta)


def _cluster(dtype, n: int):
    pos = torch.zeros((n, 3), dtype=dtype)
    pos[:, 0] = 12.5
    pos[:, 1] = 12.5
    pos[:, 2] = 12.5 + torch.arange(n, dtype=dtype)
    numbers = torch.full((n,), 6, dtype=torch.long)
    return pos, numbers


def _cluster_example(dtype, n: int, nedges: int):
    pos, numbers = _cluster(dtype, n)
    cell = torch.eye(3, dtype=dtype).reshape(1, 3, 3) * 40
    pbc = torch.tensor([[True, True, True]])
    # A complete directed graph, self excluded, truncated to nedges.
    neighbor = []
    center = []
    for c in range(n):
        for nbr in range(n):
            if nbr == c:
                continue
            neighbor.append(nbr)
            center.append(c)
    neighbor = neighbor[:nedges]
    center = center[:nedges]
    edge_index = torch.tensor([neighbor, center], dtype=torch.long)
    offsets = torch.zeros((nedges, 3), dtype=dtype)
    charge = torch.tensor([0], dtype=torch.long)
    spin = torch.tensor([1], dtype=torch.long)
    batch = torch.zeros(n, dtype=torch.long)
    natoms = torch.tensor([n], dtype=torch.long)
    return (
        pos,
        numbers,
        cell,
        pbc,
        edge_index,
        offsets,
        charge,
        spin,
        batch,
        natoms,
    )


def export_gather(path: Path, dtype_name: str, dynamic: bool) -> None:
    """Gather graph. ``dynamic`` traces a symbolic edge count and atom count.

    The static package is eight atoms and 56 edges, the fixed graph that
    a tetrazine export bakes in. The dynamic package accepts other sizes.
    """
    dtype = torch.float64 if dtype_name == "float64" else torch.float32
    if dynamic:
        example = _cluster_example(dtype, 4, 12)
    else:
        example = _cluster_example(dtype, 8, 56)
    module = apply_export_dtype(GatherEnergy().eval(), dtype_name)
    nedges_dim = torch.export.Dim("nedges", min=1, max=4096)
    natoms_dim = torch.export.Dim("natoms", min=1, max=64)
    shapes = None
    if dynamic:
        shapes = {
            "pos": {0: natoms_dim},
            "atomic_numbers": {0: natoms_dim},
            "cell": None,
            "pbc": None,
            "edge_index": {1: nedges_dim},
            "cell_offsets": {0: nedges_dim},
            "charge": None,
            "spin": None,
            "batch": {0: natoms_dim},
            "natoms": None,
        }
    exported = torch.export.export(
        module, example, dynamic_shapes=shapes, strict=False
    )
    meta = runtime_metadata(
        path,
        6.0,
        300,
        example,
        dtype,
        model_dtype=dtype,
        task_name="omol",
        charge=0,
        spin=1,
        z_set=None,
        counts=None,
        label="cluster",
        model="tiny-gather",
    )
    if dynamic:
        meta["nedges_min"] = 1
        meta["nedges_max"] = 4096
        meta["natoms_min"] = 1
        meta["natoms_max"] = 64
        meta["pos_shape"] = "natoms,3"
        meta["edge_index_shape"] = "2,nedges"
        meta["z_max"] = 99
        meta["export_path"] = "tiny-gather-dynamic"
    else:
        meta["natoms"] = 8
        meta["nedges_min"] = 56
        meta["nedges_max"] = 56
        meta["pos_shape"] = "8,3"
        meta["edge_index_shape"] = "2,56"
        meta["export_path"] = "tiny-gather-static"
    aoti_package(exported, path, metadata=meta)
    _enforce_metadata(path, meta)


def export_cost(path: Path, dtype_name: str) -> None:
    dtype = torch.float64 if dtype_name == "float64" else torch.float32
    example = _cost_example(dtype)
    module = apply_export_dtype(CostEnergy().eval(), dtype_name)
    natoms_dim = torch.export.Dim("natoms", min=1, max=4096)
    nedges_dim = torch.export.Dim("nedges", min=1, max=2_000_000)
    exported = torch.export.export(
        module,
        example,
        dynamic_shapes={
            "pos": {0: natoms_dim},
            "atomic_numbers": {0: natoms_dim},
            "cell": None,
            "pbc": None,
            "edge_index": {1: nedges_dim},
            "cell_offsets": {0: nedges_dim},
            "charge": None,
            "spin": None,
            "batch": {0: natoms_dim},
            "natoms": None,
        },
        strict=False,
    )
    meta = runtime_metadata(
        path,
        6.0,
        300,
        example,
        dtype,
        model_dtype=dtype,
        task_name="omol",
        charge=0,
        spin=1,
        z_set=[6],
        counts=None,
        label="lattice",
        model="tiny-cost",
    )
    meta["nedges_min"] = 1
    meta["nedges_max"] = 2_000_000
    meta["export_path"] = "tiny-cost"
    aoti_package(exported, path, metadata=meta)


def export_tetrazine_keyless(path: Path, dtype_name: str) -> None:
    """Eight-atom complete graph with the edge keys removed.

    Cutoff 10 angstrom and a 25 angstrom box match the control packages.
    The compiled graph is still 56 edges. A package from before the edge
    keys were written looks like this.
    """
    dtype = torch.float64 if dtype_name == "float64" else torch.float32
    example = _cluster_example(dtype, 8, 56)
    module = apply_export_dtype(GatherEnergy().eval(), dtype_name)
    exported = torch.export.export(module, example, strict=False)
    meta = runtime_metadata(
        path,
        10.0,
        300,
        example,
        dtype,
        model_dtype=dtype,
        task_name="omol",
        charge=0,
        spin=1,
        z_set=None,
        counts=None,
        label="tetrazine",
        model="tiny-gather-keyless",
        molecular_box=25.0,
    )
    meta["natoms"] = 8
    meta["export_path"] = "make_fx-nonstrict"
    # The control packages omit both keys. Drop them after packaging so
    # the fixture is keyless even if a later packager inserts defaults.
    meta.pop("nedges_min", None)
    meta.pop("nedges_max", None)
    aoti_package(exported, path, metadata=meta)
    _drop_metadata_keys(
        path,
        ("nedges_min", "nedges_max", "edge_index_shape", "pos_shape"),
    )


def export_no_edges(path: Path, dtype_name: str) -> None:
    export_precision(path, dtype_name, "both")
    # ``shapes`` still carries the example edge list. Drop that too, or
    # the package is a fixed-shape export rather than one with no range.
    _drop_metadata_keys(
        path,
        (
            "nedges_min",
            "nedges_max",
            "edge_index_shape",
            "pos_shape",
            "shapes",
        ),
    )


def export_box(path: Path, dtype_name: str) -> None:
    """Line package recorded with a 15 angstrom molecular box."""
    dtype = torch.float64 if dtype_name == "float64" else torch.float32
    example = _single_example(dtype, 6)
    module = apply_export_dtype(SumEnergy().eval(), dtype_name)
    exported = torch.export.export(module, example, strict=False)
    meta = runtime_metadata(
        path,
        6.0,
        300,
        example,
        dtype,
        model_dtype=dtype,
        task_name="omol",
        charge=0,
        spin=1,
        z_set=[1, 6, 7],
        counts={1: 1, 6: 1, 7: 1},
        label="line",
        model="tiny-sum-box",
        molecular_box=15.0,
    )
    meta["nedges_min"] = 6
    meta["nedges_max"] = 6
    meta["export_path"] = "tiny-sum-box"
    aoti_package(exported, path, metadata=meta)


def _pair_trace_example(dtype):
    """Four-atom, 12-edge non-collinear cluster (trace_safe: 4 and 12)."""
    pos = torch.tensor(
        [
            [0.0, 0.0, 0.0],
            [1.4, 0.2, -0.1],
            [0.3, 1.5, 0.4],
            [-0.4, 0.5, 1.6],
        ],
        dtype=dtype,
    )
    numbers = torch.tensor([6, 7, 1, 8], dtype=torch.long)
    cell = torch.eye(3, dtype=dtype).reshape(1, 3, 3) * 20.0
    pbc = torch.tensor([[True, True, True]])
    neighbor = []
    center = []
    for c in range(4):
        for nbr in range(4):
            if nbr != c:
                neighbor.append(nbr)
                center.append(c)
    edge_index = torch.tensor([neighbor, center], dtype=torch.long)
    offsets = torch.zeros((12, 3), dtype=dtype)
    charge = torch.tensor([0], dtype=torch.long)
    spin = torch.tensor([1], dtype=torch.long)
    batch = torch.zeros(4, dtype=torch.long)
    natoms = torch.tensor([4], dtype=torch.long)
    return (
        pos,
        numbers,
        cell,
        pbc,
        edge_index,
        offsets,
        charge,
        spin,
        batch,
        natoms,
    )


def _export_pair_and_hvp(dtype_name: str):
    """Build dynamic PairEnergy and PairHvp exported programs plus metadata."""
    import numpy as np

    dtype = torch.float64 if dtype_name == "float64" else torch.float32
    example = _pair_trace_example(dtype)
    bounds = (2, 64, 1, 4096)

    dynamo_config = getattr(getattr(torch, "_dynamo", None), "config", None)
    if dynamo_config is not None and hasattr(dynamo_config, "trace_autograd_ops"):
        dynamo_config.trace_autograd_ops = True

    energy_mod = apply_export_dtype(PairEnergy().eval(), dtype_name)
    exported_energy, energy_record = export_dynamic(energy_mod, example, bounds)

    tangent = torch.tensor(
        [
            [0.3, -0.4, 0.2],
            [-0.5, 0.1, 0.6],
            [0.2, 0.5, -0.3],
            [0.0, -0.2, -0.5],
        ],
        dtype=dtype,
    )
    example_hvp = (example[0], tangent) + tuple(example[1:])
    exported_hvp = None
    hvp_record = None
    ad_mode = None
    last_exc = None
    for mode in ("jvp", "vjp"):
        try:
            hvp_mod = apply_export_dtype(PairHvp(ad_mode=mode).eval(), dtype_name)
            exported_hvp, hvp_record = export_dynamic_hvp(
                hvp_mod, example_hvp, bounds
            )
            ad_mode = mode
            break
        except Exception as exc:  # noqa: BLE001
            last_exc = exc
    if exported_hvp is None or ad_mode is None:
        raise RuntimeError(f"PairHvp export failed: {last_exc}") from last_exc

    hv_export = (
        exported_hvp.module()(*example_hvp)
        .detach()
        .cpu()
        .to(torch.float64)
        .numpy()
    )
    hv_fd = fd_hvp_reference(energy_mod, example, tangent, h=1e-6)
    max_err = float(np.max(np.abs(hv_export - hv_fd)))
    if max_err > 1e-7:
        raise RuntimeError(
            f"PairHvp ({ad_mode}) disagrees with centered FD: max_err={max_err:.3e}"
        )

    base_meta = runtime_metadata(
        Path("pair-hvp.pt2"),
        6.0,
        300,
        example,
        dtype,
        model_dtype=dtype,
        task_name="omol",
        charge=0,
        spin=1,
        z_set=None,
        counts=None,
        label="pair-hvp",
        model="tiny-pair-hvp",
    )
    base_meta.update(energy_record)
    base_meta["z_max"] = 99
    base_meta["export_path"] = "dynamic"
    base_meta["shapes"] = {
        "pos": ["natoms", 3],
        "atomic_numbers": ["natoms"],
        "cell": [1, 3, 3],
        "pbc": [1, 3],
        "edge_index": [2, "nedges"],
        "cell_offsets": ["nedges", 3],
        "charge": [1],
        "spin": [1],
        "batch": ["natoms"],
        "natoms": [1],
    }

    hvp_meta = hvp_runtime_metadata(base_meta, example_hvp, ad_mode=ad_mode)
    hvp_meta.update(hvp_record)
    return exported_energy, base_meta, exported_hvp, hvp_meta


def export_pair_hvp(path: Path, hvp_path: Path, dtype_name: str) -> None:
    exported_energy, base_meta, exported_hvp, hvp_meta = _export_pair_and_hvp(
        dtype_name
    )
    aoti_package(exported_energy, path, metadata=base_meta)
    aoti_package(exported_hvp, hvp_path, metadata=hvp_meta)


def export_pair_hvp_embedded(path: Path, dtype_name: str) -> None:
    """Single .pt2 archive containing both 'model' and 'hvp' AOTI models."""
    import tempfile
    import zipfile

    exported_energy, base_meta, exported_hvp, hvp_meta = _export_pair_and_hvp(
        dtype_name
    )
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix="rgpot-pair-hvp-") as tmp:
        tmp_dir = Path(tmp)
        model_pt2 = tmp_dir / "model.pt2"
        hvp_pt2 = tmp_dir / "hvp.pt2"
        aoti_package(exported_energy, model_pt2, metadata=base_meta)
        aoti_package(exported_hvp, hvp_pt2, metadata=hvp_meta)

        with zipfile.ZipFile(model_pt2, "r") as z_model, zipfile.ZipFile(
            hvp_pt2, "r"
        ) as z_hvp, zipfile.ZipFile(
            path, "w", compression=zipfile.ZIP_STORED
        ) as z_out:
            model_names = z_model.namelist()
            prefix = ""
            if len(model_names) >= 2:
                p0 = model_names[0].split("/", 1)[0]
                p1 = model_names[1].split("/", 1)[0]
                if p0 and p0 == p1 and p0 != model_names[0]:
                    prefix = p0 + "/"

            written: set[str] = set()
            for info in z_model.infolist():
                out_info = zipfile.ZipInfo(info.filename, date_time=info.date_time)
                out_info.compress_type = zipfile.ZIP_STORED
                z_out.writestr(out_info, z_model.read(info.filename))
                written.add(info.filename)

            hvp_names = z_hvp.namelist()
            hvp_prefix = ""
            if len(hvp_names) >= 2:
                hp0 = hvp_names[0].split("/", 1)[0]
                hp1 = hvp_names[1].split("/", 1)[0]
                if hp0 and hp0 == hp1 and hp0 != hvp_names[0]:
                    hvp_prefix = hp0 + "/"
            src_model_dir = hvp_prefix + "data/aotinductor/model/"
            src_const_dir = hvp_prefix + "data/constants/"
            dst_hvp_dir = prefix + "data/aotinductor/hvp/"

            for info in z_hvp.infolist():
                if info.filename.endswith("/"):
                    continue
                if info.filename.startswith(src_model_dir):
                    target = dst_hvp_dir + info.filename[len(src_model_dir):]
                elif info.filename.startswith(src_const_dir):
                    target = dst_hvp_dir + info.filename.rsplit("/", 1)[-1]
                else:
                    continue
                if target in written:
                    continue
                out_info = zipfile.ZipInfo(target, date_time=info.date_time)
                out_info.compress_type = zipfile.ZIP_STORED
                z_out.writestr(out_info, z_hvp.read(info.filename))
                written.add(target)
    clear_pt2_execstack(path)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--kind",
        choices=(
            "precision",
            "batch",
            "packed",
            "cost",
            "gather",
            "no-edges",
            "box",
            "tetrazine-keyless",
            "batch-molecular",
            "guard-single",
            "guard-batch",
            "guard-periodic",
            "provenance",
            "pair-hvp",
            "pair-hvp-embedded",
        ),
        required=True,
    )
    parser.add_argument(
        "--hvp-out",
        type=Path,
        default=None,
        help="pair-hvp only: where to write the companion HVP .pt2",
    )
    parser.add_argument(
        "--checkpoint-out",
        type=Path,
        default=None,
        help="provenance only: where to write the stand-in checkpoint",
    )
    parser.add_argument(
        "--dynamic",
        action="store_true",
        help="gather only: symbolic atom count and edge count",
    )
    parser.add_argument(
        "--static",
        action="store_true",
        help="batch only: freeze the traced edge count",
    )
    parser.add_argument("--dtype", choices=("float32", "float64"), required=True)
    parser.add_argument(
        "--meta",
        choices=("both", "model", "pos", "none", "mismatch"),
        default="both",
        help="Which dtype keys to embed. precision only.",
    )
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    if args.kind == "precision":
        export_precision(args.out, args.dtype, args.meta)
    elif args.kind == "gather":
        export_gather(args.out, args.dtype, args.dynamic)
    elif args.kind == "packed":
        if args.meta != "both":
            raise SystemExit("packed packages always record both dtype keys")
        export_packed(args.out, args.dtype)
    elif args.kind == "batch":
        if args.meta != "both":
            raise SystemExit("batch packages always record both dtype keys")
        export_batch(args.out, args.dtype, static=args.static)
    elif args.kind == "no-edges":
        export_no_edges(args.out, args.dtype)
    elif args.kind == "box":
        export_box(args.out, args.dtype)
    elif args.kind == "tetrazine-keyless":
        export_tetrazine_keyless(args.out, args.dtype)
    elif args.kind == "batch-molecular":
        export_batch_molecular(args.out, args.dtype)
    elif args.kind == "guard-single":
        export_guard(args.out, args.dtype, "single")
    elif args.kind == "guard-batch":
        export_guard(args.out, args.dtype, "batch")
    elif args.kind == "guard-periodic":
        export_guard(args.out, args.dtype, "periodic")
    elif args.kind == "provenance":
        if args.checkpoint_out is None:
            raise SystemExit("--kind provenance needs --checkpoint-out")
        export_provenance(args.out, args.dtype, args.checkpoint_out)
    elif args.kind == "pair-hvp":
        hvp_out = args.hvp_out or hvp_path_for(args.out)
        export_pair_hvp(args.out, hvp_out, args.dtype)
        print(f"WROTE {hvp_out}")
    elif args.kind == "pair-hvp-embedded":
        export_pair_hvp_embedded(args.out, args.dtype)
    else:
        if args.meta != "both":
            raise SystemExit("cost packages always record both dtype keys")
        export_cost(args.out, args.dtype)
    print(f"WROTE {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
