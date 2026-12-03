Potential libraries compile with floating-point contraction off, so
energies and forces match across ISA baselines. GCC's default
contraction emits a fused multiply-add on x86-64-v3 and was moving
the last bits.
