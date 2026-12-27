Programs built against the C interface of `rgpot-core` 4.0.0 (`rgpot.h`) must be built again for 4.1.0, and `rgpot_abi_compatible` refuses the stamp of the old build.
`rgpot-core` depends on eindir-core 0.8.1.
`rgpot_potential_t` embeds that crate's `eindir_objective_t`, which appends a descriptor pointer, so the handle is larger and the fields after `base` moved.
`RGPOT_ABI_LAYOUT_REVISION` is 2.
`rgpot_eindir_abi_stamp` reports ABI minor 2 and objective layout 3, and a stamp from eindir-core 0.6 is refused.
A bound that is not finite makes `rgpot_potential_new_eindir` return null.
