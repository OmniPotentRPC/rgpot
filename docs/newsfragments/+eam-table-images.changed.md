The tabulated EAM potential of `rgpot-core` sums every periodic image inside the cutoff, an atom's own images included, where it used to refuse a cell whose faces are at most twice the cutoff apart.
It searches with a linked-cell list, so the time of a call grows with the number of atoms: 32000 copper atoms take 0.12 s on one thread after a move, and the loop over all pairs took 8.8 s.
`EamTablePotential::with_skin` keeps the pair list until an atom moves by more than half the skin, or the cell or the elements change.
