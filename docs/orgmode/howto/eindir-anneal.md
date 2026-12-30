# rgpot Potentials as eindir Objectives (and Minimizing Them with anneal)

## rgpot Potentials as eindir Objectives

This guide shows how an rgpot potential becomes an [eindir](https://github.com/HaoZeke/eindir) objective and how [anneal](https://github.com/HaoZeke/anneal) then minimizes it. The three projects share one contract, eindir's `Objective`. rgpot produces objectives and anneal consumes them, with no direct dependency between the two.

### The shared contract: `eindir_objective_t` and `Objective<f64>`

eindir defines the objective contract twice, with a bridge between the two halves:

- A C ABI struct, `eindir_objective_t` (`#[repr(C)]`): `dim`, bounds `low` and `high`, `eval_fn` and `grad_fn` callbacks over DLPack tensors, and an optional `descriptor`.
- A Rust trait, `Objective<f64>` (plus `Gradient<f64>`).
- `EindirObjectiveWrapper` (in `eindir_core::ffi`), which borrows an `eindir_objective_t` and presents it as a Rust `Objective<f64>`.

Any language that can write the C struct produces an objective. Any Rust code that takes `Objective<f64>` consumes one.

### rgpot side: `rgpot_potential_t` is an `eindir_objective_t`

`rgpot_potential_t` embeds `eindir_objective_t` as its first member, `base`. A `rgpot_potential_t*` cast to `eindir_objective_t*` is therefore valid at the C ABI with no conversion. The embedded `eval_fn` and `grad_fn` call the rgpot force and energy callback directly, so there is one evaluation path. The gradient is the negative of the forces.

``` rust
let pot = unsafe {
    rgpot_potential_new_eindir(
        callback,        // rgpot force/energy callback (LJ, CuH2, NWChem dlopen, ...)
        user_data, free_fn,
        n_atoms, atomic_numbers, box_matrix,
        bounds_low, bounds_high, // n_atoms * 3 values each, or null
    )
};
let objective = pot as *mut eindir_objective_t; // first-member cast
```

`rgpot_potential_new_eindir` copies the atomic numbers, the nine box values and the bounds. A null bound gives -50 or 50 in every dimension. A null `atomic_numbers` gives zeros and a null `box_matrix` gives a zero box. It returns null and sets `rgpot_last_error()` when `n_atoms * 3` overflows, or when a bound is not finite. Free the result with `rgpot_potential_free_eindir` or `rgpot_potential_free`, never with `eindir_objective_free` on the embedded base.

Check the embedded base against the eindir-core of the loaded library before the cast is read as an objective:

``` rust
let stamp = rgpot_eindir_abi_stamp();
assert_eq!(unsafe { rgpot_eindir_abi_compatible(&stamp) }, 1);
```

`rgpot_eindir_abi_compatible` forwards to `eindir_core_abi_compatible` in the eindir-core that rgpot was built with, so the check needs no second link to eindir-core. A null stamp is not compatible and returns 0.

A callback that returns `RGPOT_SUCCESS` must set a non-null f64 CPU forces tensor with exactly `n_atoms * 3` finite elements, and a finite energy. Anything else makes `eindir_objective_eval` and `eindir_objective_grad` return `EINDIR_INVALID_PARAMETER` and set the message read by `rgpot_last_error()`. The same status and a message come back for an input tensor of the wrong shape, dtype or device. A callback that returns any other status makes them return `EINDIR_INTERNAL_ERROR`; rgpot adds no message of its own in that case. On every failure the output value or gradient is left untouched.

Charged-evaluation accounting reads the per-handle counters:

``` c
rgpot_eval_counts_t c;
rgpot_potential_eval_counts(pot, &c);  // c.computed: callback invocations
                                       // c.served: gradients answered from the
                                       //           fused energy+gradient result
rgpot_potential_reset_eval_counts(pot);
```

A gradient is served without a callback when it is requested at the same positions, bit for bit, as the evaluation just before it. `rgpot_potential_eval_counts` returns `RGPOT_INVALID_PARAMETER` when `pot` or the output pointer is null.

rgpot-core depends on eindir-core as a normal Cargo crate (`features = ["capi"]`), not on a prebuilt `libeindir_core.a`. A downstream Rust binary that links rgpot-core and anneal-core (both depending on eindir-core) gets one compilation of eindir-core. That avoids the duplicate symbols and the second Rust runtime a static library would bring.

### anneal side: minimize any `Objective<f64>`

anneal's drivers are generic over `O: eindir_core::Objective<f64>`. Wrap the rgpot objective and hand it to a variant:

``` rust
let wrapper = unsafe { EindirObjectiveWrapper::new(&*objective) }; // impl Objective<f64>
let variant = boltzmann(wrapper, /*t_init*/ 3.0, /*sigma*/ 0.15)?;
let history = run_rs_qmc_variant(variant, /*n_starts*/ 24, /*n_epochs*/ 300, /*steps_per_epoch*/ 200, seed);
// history.best.pos / history.best.val hold the minimizer found by SA.
```

A runnable end-to-end demonstration lives in the anneal repository at `examples/rgpot_minimize.rs` (`cargo run --features capi --example rgpot_minimize`). It builds a 9-dimensional quadratic rgpot potential (three atoms) with bounds `[-5, 5]` in every dimension, wraps it, and anneals it. The example asserts that the best energy is below 0.1, the minimum being 0.

### Dependency shape

``` example
              eindir-core  (Objective<f64>, eindir_objective_t, EindirObjectiveWrapper)
               /        \
    rgpot-core           anneal-core
(rgpot_potential_t        (run_rs_variant<O: Objective>,
 IS-A eindir_objective_t)  boltzmann / fast / gsa / QMC multistart)
               \        /
           demo: examples/rgpot_minimize.rs
```

rgpot-core and anneal-core never depend on each other; eindir-core is the only shared vocabulary. Pin all three to the same eindir-core (and `dlpk`) version so the one shared compilation lines up.
