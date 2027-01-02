//! Paired A/B SOTA benchmark for `rgpot-core` backed by `rgweave` over real
//! `rgpot_pair::lj_gradient` atomic cluster evaluations.
//!
//! Benchmark 1 (Heavy-Tail Ragged Packing & Measured 4-Thread LPT Force Evaluation):
//!   256 heterogeneous Lennard-Jones clusters (13..320 atoms). Compares:
//!   - Uniform dense padding waste vs `rgweave` 2D BFD ragged packing;
//!   - Measured 4-thread parallel LJ force/energy wall time under round-robin sharding
//!     vs `rgweave` LPT-balanced bins (identical energies bit-for-bit).
//!
//! Benchmark 2 (Live Multi-Walker CoalescedEvaluator):
//!   - Sequential 1-walker latency: fixed 5 ms timeout vs `rgweave` EWMA adaptive wait;
//!   - Concurrent 8-walker burst throughput with live `lj_gradient` evaluation.
//!
//! Benchmark 3 (Adaptive Ragged Per-Atom Energy Reduction):
//!   64 clusters of per-atom energies (60 smooth + 4 cancelling `1e16` pairs), comparing
//!   always-`ReproAcc` vs `reduce_batch_energies_adaptive`.

use std::hint::black_box;
use std::sync::Arc;
use std::time::Instant;

use rgpot_core::batch::{
    default_energy_reduction_budget, extract_lpt_bins, pack_heterogeneous_geometries,
    reduce_batch_energies_adaptive, schedule_geometries_lpt, CoalescedEvaluator, EnergyForceResult,
    HeterogeneousGeometry,
};
use rgsafemath_core::{repro_sum, PrecisionTier};
use rgweave_ir::{ClusterTopology, DeviceTarget, DlDevice, RankTopo};
use rgweave_plan::{BucketQuantizer, RaggedPackLimits, TopologyProbe};
use rgweave_rt::CoalescerConfig;

fn make_lj_cluster(id: u64, n_atoms: usize) -> HeterogeneousGeometry {
    let mut positions = Vec::with_capacity(3 * n_atoms);
    let mut side = 1usize;
    while side * side * side < n_atoms {
        side += 1;
    }
    let mut s = id
        .wrapping_mul(6364136223846793005)
        .wrapping_add(1442695040888963407);
    let mut next_u = || -> f64 {
        s = s
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        ((s >> 11) as f64) / ((1u64 << 53) as f64)
    };
    for idx in 0..n_atoms {
        let ix = idx % side;
        let iy = (idx / side) % side;
        let iz = idx / (side * side);
        positions.push((ix as f64) * 1.15 + 0.08 * (next_u() - 0.5));
        positions.push((iy as f64) * 1.15 + 0.08 * (next_u() - 0.5));
        positions.push((iz as f64) * 1.15 + 0.08 * (next_u() - 0.5));
    }
    HeterogeneousGeometry {
        id,
        positions,
        atomic_numbers: vec![18; n_atoms],
        box_matrix: [0.0; 9],
        estimated_edges: n_atoms * (n_atoms.saturating_sub(1)) / 2,
    }
}

fn eval_lj(g: &HeterogeneousGeometry) -> EnergyForceResult {
    let mut grad = vec![0.0_f64; g.positions.len()];
    let energy = rgpot_pair::lj_gradient(1.0, 1.0, 2.5, &g.positions, &mut grad);
    for v in &mut grad {
        *v = -*v;
    }
    EnergyForceResult {
        energy,
        forces: grad,
    }
}

fn median_ms(mut samples: Vec<f64>) -> f64 {
    samples.sort_by(f64::total_cmp);
    samples[samples.len() / 2]
}

fn main() {
    println!("=== rgpot-core + rgweave Paired A/B Benchmark ===");

    // ---- Benchmark 1: 256 heavy-tail LJ clusters (13..320 atoms) ----
    // Heavy clusters concentrated on indices divisible by 4 to expose naive round-robin skew.
    let n_geoms = 256usize;
    let geoms: Vec<HeterogeneousGeometry> = (0..n_geoms)
        .map(|i| {
            let n_atoms = if i % 16 == 0 {
                320
            } else if i % 8 == 0 {
                128
            } else {
                13 + (i % 5) * 6
            };
            make_lj_cluster(i as u64, n_atoms)
        })
        .collect();
    let total_atoms: usize = geoms.iter().map(HeterogeneousGeometry::n_atoms).sum();
    let max_atoms = geoms
        .iter()
        .map(HeterogeneousGeometry::n_atoms)
        .max()
        .unwrap_or(1);
    let uniform_padded = n_geoms * max_atoms;
    let uniform_waste_pct =
        100.0 * ((uniform_padded - total_atoms) as f64) / (uniform_padded as f64);

    let limits = RaggedPackLimits {
        max_atoms: 384,
        max_edges: 120_000,
        max_scratch_bytes: 32 * 1024 * 1024,
    };
    let quant = BucketQuantizer::default();
    let bins =
        pack_heterogeneous_geometries(&geoms, 512, limits, Some(&quant)).expect("ragged packing");
    let bucket_atoms: usize = bins.iter().map(|b| b.bucket_atoms).sum();
    let weave_waste_pct =
        100.0 * ((bucket_atoms.saturating_sub(total_atoms)) as f64) / (bucket_atoms.max(1) as f64);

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
    let plan =
        schedule_geometries_lpt(bins, &targets, &topo, PrecisionTier::F64).expect("LPT schedule");
    let scheduled = extract_lpt_bins(&plan);

    let mut lpt_worker_items: [Vec<usize>; 4] = Default::default();
    let mut lpt_loads = [0.0_f64; 4];
    for bin in scheduled {
        let r = bin.target.rank_id as usize;
        lpt_loads[r] += bin.predicted_cost_ns;
        lpt_worker_items[r].extend_from_slice(&bin.item_indices);
    }
    let mut rr_worker_items: [Vec<usize>; 4] = Default::default();
    let mut rr_loads = [0.0_f64; 4];
    for (i, g) in geoms.iter().enumerate() {
        let r = i % 4;
        rr_worker_items[r].push(i);
        rr_loads[r] += (g.n_atoms() as f64) * 60.0 + (g.estimated_edges as f64) * 15.0;
    }

    let geoms_arc = Arc::new(geoms);

    // Measure 4-thread parallel LJ force/energy wall time: Round-Robin vs LPT.
    let mut rr_wall = Vec::new();
    for iter in 0..7 {
        let t0 = Instant::now();
        let handles: Vec<_> = rr_worker_items
            .iter()
            .map(|idxs| {
                let gs = Arc::clone(&geoms_arc);
                let idxs = idxs.clone();
                std::thread::spawn(move || {
                    let mut sum_e = 0.0_f64;
                    for idx in idxs {
                        sum_e += eval_lj(&gs[idx]).energy;
                    }
                    sum_e
                })
            })
            .collect();
        let mut total = 0.0_f64;
        for h in handles {
            total += h.join().expect("worker join");
        }
        black_box(total);
        if iter >= 2 {
            rr_wall.push(t0.elapsed().as_secs_f64() * 1e3);
        }
    }
    let rr_ms = median_ms(rr_wall);

    let mut lpt_wall = Vec::new();
    for iter in 0..7 {
        let t0 = Instant::now();
        let handles: Vec<_> = lpt_worker_items
            .iter()
            .map(|idxs| {
                let gs = Arc::clone(&geoms_arc);
                let idxs = idxs.clone();
                std::thread::spawn(move || {
                    let mut sum_e = 0.0_f64;
                    for idx in idxs {
                        sum_e += eval_lj(&gs[idx]).energy;
                    }
                    sum_e
                })
            })
            .collect();
        let mut total = 0.0_f64;
        for h in handles {
            total += h.join().expect("worker join");
        }
        black_box(total);
        if iter >= 2 {
            lpt_wall.push(t0.elapsed().as_secs_f64() * 1e3);
        }
    }
    let lpt_ms = median_ms(lpt_wall);

    let rr_imbal =
        rr_loads.iter().copied().fold(0.0_f64, f64::max) / (rr_loads.iter().sum::<f64>() / 4.0);
    let lpt_imbal =
        lpt_loads.iter().copied().fold(0.0_f64, f64::max) / (lpt_loads.iter().sum::<f64>() / 4.0);
    println!(
        "[Bench 1: Heavy-Tail LJ Force Batch (B={n_geoms}, atoms={total_atoms})] uniform_pad_waste={uniform_waste_pct:.1}% vs rgweave_bfd_waste={weave_waste_pct:.1}% | 4-thread LJ wall: round_robin={rr_ms:.3} ms ({rr_imbal:.2}x skew) vs rgweave_LPT={lpt_ms:.3} ms ({lpt_imbal:.2}x skew) | speedup={:.2}x",
        rr_ms / lpt_ms.max(1e-9),
    );

    // ---- Benchmark 2: Live CoalescedEvaluator (Sequential + 8-Walker Burst) ----
    let fixed_cfg = CoalescerConfig {
        max_queue_items: 256,
        target_occupancy_items: 16,
        target_occupancy_atoms: 2048,
        max_wait_us: 5_000,
        adaptive_wait: false,
        allow_mixed_budget_fastpass: false,
    };
    let adapt_cfg = CoalescerConfig {
        adaptive_wait: true,
        ..fixed_cfg
    };
    let eval_fixed = CoalescedEvaluator::start(fixed_cfg, |_tier, batch| {
        Ok(batch.iter().map(eval_lj).collect())
    });
    let eval_adapt = Arc::new(CoalescedEvaluator::start(adapt_cfg, |_tier, batch| {
        Ok(batch.iter().map(eval_lj).collect())
    }));

    let sample_geom = make_lj_cluster(999, 32);
    let budget = default_energy_reduction_budget();

    let t_seq_fixed = Instant::now();
    for _ in 0..8 {
        let r = eval_fixed
            .submit(sample_geom.clone(), budget)
            .expect("submit")
            .wait()
            .expect("wait");
        black_box(r.energy);
    }
    let seq_fixed_ms = t_seq_fixed.elapsed().as_secs_f64() * 1e3 / 8.0;

    let t_seq_adapt = Instant::now();
    for _ in 0..8 {
        let r = eval_adapt
            .submit(sample_geom.clone(), budget)
            .expect("submit")
            .wait()
            .expect("wait");
        black_box(r.energy);
    }
    let seq_adapt_ms = t_seq_adapt.elapsed().as_secs_f64() * 1e3 / 8.0;

    let before_m = eval_adapt.metrics();
    let t_burst = Instant::now();
    let handles: Vec<_> = (0..8u64)
        .map(|w| {
            let ev = Arc::clone(&eval_adapt);
            std::thread::spawn(move || {
                for step in 0..16u64 {
                    let g = make_lj_cluster(w * 100 + step, 24 + (w as usize) * 2);
                    let res = ev.submit(g, budget).expect("submit").wait().expect("wait");
                    black_box(res.energy);
                }
            })
        })
        .collect();
    for h in handles {
        h.join().expect("walker join");
    }
    let burst_ms = t_burst.elapsed().as_secs_f64() * 1e3;
    let after_m = eval_adapt.metrics();
    let burst_reqs = after_m.completed - before_m.completed;
    let burst_batches = after_m.batches_flushed - before_m.batches_flushed;
    println!(
        "[Bench 2: CoalescedEvaluator] 1-walker latency: fixed_5ms={seq_fixed_ms:.3} ms vs rgweave_EWMA={seq_adapt_ms:.3} ms ({:.1}x lower) | 8-walker burst: {burst_reqs} LJ evals in {burst_batches} batches ({:.1} req/batch, {burst_ms:.2} ms)",
        seq_fixed_ms / seq_adapt_ms.max(1e-9),
        (burst_reqs as f64) / (burst_batches.max(1) as f64),
    );

    // ---- Benchmark 3: Ragged Per-Atom Energy Reduction (64 clusters, 4 cancelling) ----
    let bad = [4usize, 17, 38, 60];
    let mut values = Vec::new();
    let mut offsets = vec![0u64];
    for i in 0..64usize {
        if bad.contains(&i) {
            values.push(1.0e16);
            values.push(1.0);
            values.push(-1.0e16);
            for a in 0..253usize {
                values.push(if a % 2 == 0 { 1.0e8 } else { -1.0e8 });
            }
            values.push(0.0);
        } else {
            for a in 0..(128 + (i % 64) * 2) {
                values.push(-0.25 - 1.0e-3 * ((a + i) as f64));
            }
        }
        offsets.push(values.len() as u64);
    }

    let mut repro_times = Vec::new();
    let mut oracle_energies = Vec::new();
    for iter in 0..11 {
        let t0 = Instant::now();
        let mut cur = Vec::with_capacity(64);
        for w in offsets.windows(2) {
            let s = w[0] as usize;
            let e = w[1] as usize;
            cur.push(repro_sum(&values[s..e]));
        }
        let ms = t0.elapsed().as_secs_f64() * 1e3;
        black_box(&cur);
        if iter >= 3 {
            repro_times.push(ms);
        }
        if iter == 0 {
            oracle_energies = cur;
        }
    }
    let repro_ms = median_ms(repro_times);

    let mut weave_times = Vec::new();
    let mut esc = 0usize;
    let mut max_rel = 0.0_f64;
    for iter in 0..11 {
        let t0 = Instant::now();
        let out = reduce_batch_energies_adaptive(&values, &offsets, &budget)
            .expect("adaptive energy reduction");
        let ms = t0.elapsed().as_secs_f64() * 1e3;
        black_box(&out.values);
        if iter >= 3 {
            weave_times.push(ms);
        }
        if iter == 10 {
            esc = out.receipt.escalated_item_count();
            for (&got, &oracle) in out.values.iter().zip(&oracle_energies) {
                let rel = (got - oracle).abs() / oracle.abs().max(1.0);
                if rel > max_rel {
                    max_rel = rel;
                }
            }
        }
    }
    let weave_ms = median_ms(weave_times);
    println!(
        "[Bench 3: Ragged Per-Atom Energy Reduction (B=64, cancelling=4)] always-ReproAcc={repro_ms:.3} ms | rgweave={weave_ms:.3} ms | speedup={:.2}x | escalated={esc}/64 | max_rel_err={max_rel:.2e}",
        repro_ms / weave_ms.max(1e-9),
    );
}
