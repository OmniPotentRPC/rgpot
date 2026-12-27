`LJPot` with `tail_correction` applies the correction in a rectangular cell with a negative edge, such as (-6, 0, 0).
The pair sum repeats along such an edge, but the energy and the stress left the correction out without an error.
Cached results of `LJPot` with `tail_correction` are computed again; those without it still match.
