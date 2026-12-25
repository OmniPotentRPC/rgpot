`pair_style rgpot` follows a neighbour exclusion or a bond that a fix adds during the run on one rank too.
`fix gcmc` and `fix widom` got a wrong energy for the box without an atom, so the number of atoms was wrong without an error, and bonded atoms that `fix deposit` put into an empty box counted as a pair.
