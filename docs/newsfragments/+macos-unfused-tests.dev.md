CambridgeMorseTest, EAMCellPotTest, EMTPotTest and LongRangeTest are
compiled with floating-point contraction off. Apple Clang fuses the
plain product sums in those tests. The triclinic cell-list EAM golden
then disagrees with the unfused kernel, the EMT and long-range stress
step sweeps lose their convergence plateau, and the Cambridge Morse
reference sum is no longer the unfused one it is compared with bit
for bit. Library, CLI and crate behaviour are unchanged.
