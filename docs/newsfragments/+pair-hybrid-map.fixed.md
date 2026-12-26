`pair_style rgpot` under `pair_style hybrid` leaves out the pairs of types that a later `pair_coeff` gives to another style.
On one rank it counted them as well as the other style did, so the energy and forces were wrong without an error and differed from those on several ranks.
`pair_coeff I J none` between two types of the style, which had no effect, is now an error.
