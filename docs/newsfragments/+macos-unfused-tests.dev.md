EAMCellPotTest and LongRangeTest are compiled with floating-point
contraction off. Apple Clang fuses the plain product sums in those
tests. The triclinic cell-list EAM golden then disagrees with the
unfused kernel, and the long-range stress step sweep loses its
convergence plateau. Library, CLI and crate behaviour are unchanged.
