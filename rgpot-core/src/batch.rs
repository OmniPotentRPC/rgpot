// MIT License
// Copyright 2023--present rgpot developers

//! Ragged heterogeneous geometry packing, LPT load balancing, adaptive
//! per-atom energy reduction, and live multi-walker request coalescing backed
//! by `rgweave` (`rgweave-ir`, `rgweave-plan`, `rgweave-rt`).

use std::sync::OnceLock;

use rgsafemath_core::{ErrorBudget, PrecisionTier, FLAG_ALLOW_EMULATION};
use rgweave_ir::{
    ClusterTopology, DeviceTarget, Placement, RaggedShardBin, ReductionContract, ShardPlan,
};
use rgweave_plan::{
    assign_ragged_bins_lpt, pack_ragged_2d_bfd, BucketQuantizer, RaggedPackItem, RaggedPackLimits,
};
use rgweave_rt::{
    BatchExecutionOutput, BatchTicket, Coalescer, CoalescerConfig, CoalescerMetrics,
    CoalescerRequest, Executor, RtError,
};

use crate::error::RgpotError;

static SHARED_EXECUTOR: OnceLock<Executor> = OnceLock::new();

/// Process-wide shared `rgweave` executor initialized once from live topology probing.
#[must_use]
pub fn shared_executor() -> &'static Executor {
    SHARED_EXECUTOR.get_or_init(Executor::default)
}

/// Default adaptive precision budget for ragged per-atom energy reductions
/// (`F64` fast pass with sparse Stage B escalation to `ReproAcc` only on
/// cancelling atomic clusters).
#[must_use]
pub const fn default_energy_reduction_budget() -> ErrorBudget {
    ErrorBudget {
        max_rel_err: 1e-12,
        max_abs_err: f64::NAN,
        max_ulp: f64::NAN,
        min_tier: PrecisionTier::F64,
        max_tier: PrecisionTier::ReproAcc,
        max_rungs: 4,
        flags: FLAG_ALLOW_EMULATION,
    }
}

/// One atomic structure in a heterogeneous multi-walker evaluation batch.
#[derive(Clone, Debug)]
pub struct HeterogeneousGeometry {
    /// Stable caller identifier (e.g. walker id or NEB image index).
    pub id: u64,
    /// Flat row-major `[n_atoms, 3]` Cartesian coordinates.
    pub positions: Vec<f64>,
    /// Atomic numbers (length `n_atoms`).
    pub atomic_numbers: Vec<i32>,
    /// Row-major `3 x 3` periodic cell matrix (all zeros for free boundary).
    pub box_matrix: [f64; 9],
    /// Estimated neighbor edge count for 2D BFD memory/work packing.
    pub estimated_edges: usize,
}

impl HeterogeneousGeometry {
    /// Number of atoms in this structure.
    #[must_use]
    pub fn n_atoms(&self) -> usize {
        self.atomic_numbers.len()
    }

    /// Validate length consistency and finiteness of positions and cell.
    pub fn validate(&self) -> Result<(), RgpotError> {
        let expected_coords =
            self.atomic_numbers.len().checked_mul(3).ok_or_else(|| {
                RgpotError::Batch("atom count overflows coordinate length".into())
            })?;
        if self.positions.len() != expected_coords {
            return Err(RgpotError::Batch(format!(
                "geometry {} has {} coordinates, expected {} for {} atoms",
                self.id,
                self.positions.len(),
                expected_coords,
                self.atomic_numbers.len()
            )));
        }
        if self.positions.iter().any(|v| !v.is_finite()) {
            return Err(RgpotError::Batch(format!(
                "geometry {} contains non-finite coordinates",
                self.id
            )));
        }
        if self.box_matrix.iter().any(|v| !v.is_finite()) {
            return Err(RgpotError::Batch(format!(
                "geometry {} contains non-finite box_matrix entry",
                self.id
            )));
        }
        Ok(())
    }
}

/// Evaluated potential energy and Cartesian forces (`3 * n_atoms`) for one geometry.
#[derive(Clone, Debug)]
pub struct EnergyForceResult {
    /// Total potential energy.
    pub energy: f64,
    /// Flat Cartesian forces `[n_atoms, 3]`.
    pub forces: Vec<f64>,
}

/// Pack heterogeneous variable-atom-count geometries into 2D Best-Fit Decreasing
/// micro-batch bins obeying `(max_atoms, max_edges, max_scratch_bytes)` with zero
/// dense-padding waste.
pub fn pack_heterogeneous_geometries(
    geoms: &[HeterogeneousGeometry],
    bytes_per_atom: u64,
    limits: RaggedPackLimits,
    quantizer: Option<&BucketQuantizer>,
) -> Result<Vec<RaggedShardBin>, RgpotError> {
    let mut items = Vec::with_capacity(geoms.len());
    for (idx, g) in geoms.iter().enumerate() {
        g.validate()?;
        let atoms = g.n_atoms().max(1);
        let edges = if g.estimated_edges > 0 {
            g.estimated_edges
        } else {
            atoms.saturating_mul(16)
        };
        let scratch_bytes = (atoms as u64)
            .saturating_mul(bytes_per_atom.max(24))
            .saturating_add((edges as u64).saturating_mul(32));
        // Pair potential cost scales roughly linearly with edges (or O(N^2) for uncutoff clusters).
        let predicted_cost_ns = ((atoms as f64) * 60.0 + (edges as f64) * 15.0).max(1.0);
        items.push(RaggedPackItem {
            item_index: idx,
            item_id: g.id,
            atoms,
            edges,
            scratch_bytes,
            predicted_cost_ns,
        });
    }
    pack_ragged_2d_bfd(&items, limits, quantizer)
        .map_err(|e| RgpotError::Batch(format!("rgweave ragged packing failed: {e}")))
}

/// Assign packed heterogeneous geometry bins across compute targets via LPT (`RaggedBalanced`).
pub fn schedule_geometries_lpt(
    bins: Vec<RaggedShardBin>,
    targets: &[DeviceTarget],
    topology: &ClusterTopology,
    tier: PrecisionTier,
) -> Result<ShardPlan, RgpotError> {
    assign_ragged_bins_lpt(
        bins,
        targets,
        topology,
        tier,
        ReductionContract::BitExactRankInvariant,
    )
    .map_err(|e| RgpotError::Batch(format!("rgweave LPT scheduling failed: {e}")))
}

/// Extract LPT-scheduled ragged bins from a [`ShardPlan`].
#[must_use]
pub fn extract_lpt_bins(plan: &ShardPlan) -> &[RaggedShardBin] {
    match &plan.placement {
        Placement::RaggedBalanced { bins } => bins.as_slice(),
        _ => &[],
    }
}

/// Reduce ragged per-atom energy contributions (`per_atom_energies`, partitioned by
/// monotonic `offsets` of length `n_geoms + 1`) into per-structure total energies using
/// `rgweave` adaptive precision (`F64` fast pass with sparse Stage B `ReproAcc` escalation).
pub fn reduce_batch_energies_adaptive(
    per_atom_energies: &[f64],
    offsets: &[u64],
    budget: &ErrorBudget,
) -> Result<BatchExecutionOutput<Vec<f64>>, RgpotError> {
    shared_executor()
        .execute_ragged_sum(per_atom_energies, offsets, budget)
        .map_err(|e| RgpotError::Batch(format!("rgweave ragged energy reduction failed: {e}")))
}

/// Live asynchronous multi-walker force/energy evaluator backed by `rgweave_rt::Coalescer`.
///
/// Coalesces concurrent walker submissions (NEB images, AKMC searches, RPC clients) into
/// precision-compatible ragged batches while collapsing wait time toward zero under
/// sequential single-walker workloads via EWMA inter-arrival adaptation.
pub struct CoalescedEvaluator {
    coalescer: Coalescer<HeterogeneousGeometry, EnergyForceResult>,
}

impl CoalescedEvaluator {
    /// Start a live coalesced potential evaluator with a caller-supplied batch evaluation kernel.
    pub fn start<F>(cfg: CoalescerConfig, batch_fn: F) -> Self
    where
        F: Fn(
                PrecisionTier,
                Vec<HeterogeneousGeometry>,
            ) -> Result<Vec<EnergyForceResult>, RgpotError>
            + Send
            + 'static,
    {
        let coalescer = Coalescer::start(cfg, move |_dag_id, tier, reqs| {
            let geoms: Vec<HeterogeneousGeometry> = reqs.into_iter().map(|r| r.payload).collect();
            batch_fn(tier, geoms).map_err(|e| RtError::KernelFailed(e.to_string()))
        });
        Self { coalescer }
    }

    /// Submit one structure for coalesced evaluation under `budget`, returning a drop-safe
    /// [`BatchTicket`] for its [`EnergyForceResult`].
    pub fn submit(
        &self,
        geom: HeterogeneousGeometry,
        budget: ErrorBudget,
    ) -> Result<BatchTicket<EnergyForceResult>, RgpotError> {
        geom.validate()?;
        let atoms = geom.n_atoms().max(1);
        let req = CoalescerRequest {
            dag_id: 1,
            payload: geom,
            atoms,
            budget,
            priority: 0,
        };
        self.coalescer
            .submit(req)
            .map_err(|e| RgpotError::Batch(format!("coalescer submit failed: {e}")))
    }

    /// Flush all queued requests immediately and wait until dispatched.
    pub fn flush(&self) {
        self.coalescer.flush();
    }

    /// Snapshot live telemetry counters (`submitted`, `completed`, `batches_flushed`, etc.).
    #[must_use]
    pub fn metrics(&self) -> CoalescerMetrics {
        self.coalescer.metrics()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use rgsafemath_core::repro_sum;
    use rgweave_ir::{DlDevice, RankTopo};
    use rgweave_plan::TopologyProbe;
    use std::sync::Arc;

    fn make_geom(id: u64, n_atoms: usize) -> HeterogeneousGeometry {
        let mut positions = Vec::with_capacity(3 * n_atoms);
        for i in 0..n_atoms {
            positions.push((i as f64) * 1.3);
            positions.push(((i % 5) as f64) * 0.7);
            positions.push(((i % 3) as f64) * 0.9);
        }
        HeterogeneousGeometry {
            id,
            positions,
            atomic_numbers: vec![18; n_atoms],
            box_matrix: [0.0; 9],
            estimated_edges: n_atoms * (n_atoms.saturating_sub(1)) / 2,
        }
    }

    #[test]
    fn ragged_geometry_packing_and_lpt_conserve_every_structure() {
        let geoms: Vec<HeterogeneousGeometry> = (0..64u64)
            .map(|i| {
                let n = if i % 16 == 0 {
                    256
                } else {
                    13 + ((i as usize) % 6) * 8
                };
                make_geom(i, n)
            })
            .collect();
        let limits = RaggedPackLimits {
            max_atoms: 512,
            max_edges: 65_536,
            max_scratch_bytes: 32 * 1024 * 1024,
        };
        let quant = BucketQuantizer::default();
        let bins = pack_heterogeneous_geometries(&geoms, 512, limits, Some(&quant))
            .expect("geometry packing should succeed");

        let local = TopologyProbe::detect();
        let base = local.ranks[0].clone();
        let ranks: Vec<RankTopo> = (0..4u32)
            .map(|r| {
                let mut rank = base.clone();
                rank.rank_id = r;
                rank
            })
            .collect();
        let topo = ClusterTopology { ranks };
        let targets: Vec<DeviceTarget> = (0..4u32)
            .map(|rank_id| DeviceTarget {
                rank_id,
                device: DlDevice::CPU,
            })
            .collect();
        let plan = schedule_geometries_lpt(bins, &targets, &topo, PrecisionTier::F64)
            .expect("LPT scheduling should succeed");
        let scheduled = extract_lpt_bins(&plan);

        let mut seen = vec![false; geoms.len()];
        for bin in scheduled {
            assert!(bin.total_atoms <= limits.max_atoms);
            for &idx in &bin.item_indices {
                assert!(!seen[idx], "duplicate geometry {idx}");
                seen[idx] = true;
            }
        }
        assert!(seen.into_iter().all(|s| s));
    }

    #[test]
    fn ragged_energy_reduction_escalates_only_cancelling_clusters() {
        let bad = [2usize, 19, 41, 59];
        let mut values = Vec::new();
        let mut offsets = vec![0u64];
        let mut expected = Vec::new();

        for i in 0..64usize {
            let start = values.len();
            if bad.contains(&i) {
                values.extend_from_slice(&[1.0e16, 1.5, -1.0e16, 0.25, -0.25]);
            } else {
                for a in 0..(12 + (i % 7)) {
                    values.push(-0.15 * ((a + 1) as f64) - 0.01 * (i as f64));
                }
            }
            expected.push(repro_sum(&values[start..]));
            offsets.push(values.len() as u64);
        }

        let out =
            reduce_batch_energies_adaptive(&values, &offsets, &default_energy_reduction_budget())
                .expect("ragged adaptive energy reduction should succeed");

        assert!(out.receipt.all_certified());
        assert_eq!(out.receipt.escalated_item_count(), bad.len());
        for (idx, (&got, &oracle)) in out.values.iter().zip(&expected).enumerate() {
            let rel = (got - oracle).abs() / oracle.abs().max(1.0);
            assert!(
                rel < 1e-12,
                "cluster {idx}: got={got} oracle={oracle} rel={rel}"
            );
        }
    }

    #[test]
    fn coalesced_evaluator_batches_concurrent_walkers() {
        let cfg = CoalescerConfig {
            max_queue_items: 128,
            target_occupancy_items: 8,
            target_occupancy_atoms: 512,
            max_wait_us: 2_000,
            adaptive_wait: true,
            allow_mixed_budget_fastpass: false,
        };
        let eval = Arc::new(CoalescedEvaluator::start(cfg, |_tier, geoms| {
            let mut out = Vec::with_capacity(geoms.len());
            for g in geoms {
                let mut f = vec![0.0_f64; g.positions.len()];
                let e = rgpot_pair::lj_gradient(1.0, 1.0, 0.0, &g.positions, &mut f);
                for v in &mut f {
                    *v = -*v;
                }
                out.push(EnergyForceResult {
                    energy: e,
                    forces: f,
                });
            }
            Ok(out)
        }));

        let mut handles = Vec::new();
        for w in 0..8u64 {
            let ev = Arc::clone(&eval);
            handles.push(std::thread::spawn(move || {
                let mut energies = Vec::new();
                for step in 0..4u64 {
                    let g = make_geom(w * 100 + step, 13 + (w as usize));
                    let ticket = ev
                        .submit(g, default_energy_reduction_budget())
                        .expect("submit should succeed");
                    let res = ticket.wait().expect("wait should succeed");
                    assert!(res.energy.is_finite());
                    energies.push(res.energy);
                }
                energies
            }));
        }
        for h in handles {
            let es = h.join().expect("walker thread panicked");
            assert_eq!(es.len(), 4);
        }
        let m = eval.metrics();
        assert_eq!(m.submitted, 32);
        assert_eq!(m.completed, 32);
        assert!(m.batches_flushed > 0 && m.batches_flushed < 32);
    }
}
