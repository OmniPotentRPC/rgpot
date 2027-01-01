Cambridge Morse returns the same bits in 48 percent less time from C and 32 percent less from Rust than in 4.3.1 on a CPU with AVX2.
That is the sum over all pairs of a cluster in `librgpot` and `rgpot-pair`.
On one x86-64 machine, the energy and the forces of 80 atoms take 24 µs from C in place of 47 µs, and 25 µs from Rust in place of 37 µs.
On a CPU without FMA, C takes about a seventh of the time of 4.3.1 with glibc.
A CPU with FMA but without AVX2, such as some older AMD processors, needs 12 percent more time from C: 65 µs in place of 58 µs.
