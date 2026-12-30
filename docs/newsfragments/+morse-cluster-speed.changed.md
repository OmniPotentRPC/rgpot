Cambridge Morse returns the same bits in 31 to 43 percent less time than in 4.1.1 on a CPU with AVX2.
That is the sum over all pairs of a cluster in `librgpot` and `rgpot-pair`.
On one x86-64 machine, the energy and the forces of 80 atoms take 32 µs from C in place of 47 µs, and 25 µs from Rust in place of 43 µs.
On a CPU without FMA, C takes about a sixth of the time of 4.1.1 with glibc.
A CPU with FMA but without AVX2, such as some older AMD processors, needs a little more time: 59 µs in place of 54 µs from C.
