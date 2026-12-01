The C ABI minor of `rgpot-core` is now 11, in `RGPOT_ABI_VERSION_MINOR`, for the
opt-in stress entry points (`rgpot_potential_calculate_stress`,
`rgpot_potential_set_stress_callback`, `rgpot_potential_supports_stress`, and
`rgpot_stress_out_create`). A caller built against an earlier minor still
matches; a caller built against minor 11 is refused by an older library.
