A force-only call clears `has_stress` and the tensor, with the same energy and forces. `LJPot`, `MorsePot`, `ZBLPot`, `StillingerWeberSi` and `TersoffSiC` used to fill the stress on every call. The Fortran `SWPot` force call did too; its batch call passed a null virial and did not.

The `stress` fields of `SuttonChenConfig`, `EAMTableConfig` and `MEAMConfig` still select the stress when they are set. Each class defaults that flag to false. The names `SuttonChen` and `EAMTable` keep the flag off, so a force-only call skips the virial. The host asks because `caps().stress` is true. The name `MEAM` turns the flag on unless `stress` is 0.

In Python, `evaluate` returns a stress when `compute_stress` is true, and also when `EAMTablePot` or `MEAMPot` was built with `stress` true. `evaluate_per_atom` returns `virials` only when `compute_stress` is true, and `None` on the default call.
