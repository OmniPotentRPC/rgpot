`rgpot-core` builds on eindir-core 0.11 or 0.12 and dlpk 0.4.1, where it took eindir-core 0.8.1 and dlpk 0.1.5.
Rust code that passes `dlpk` or eindir types to rgpot needs the same versions.
The C header and the layout of `eindir_objective_t` do not change.
RPC peers and engine libraries built with an older rgpot are not affected.
