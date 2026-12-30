Cambridge Morse returns the same bits in 38 to 58 percent less time on a CPU with AVX2.
That is the sum over all pairs of a cluster in `librgpot` and `rgpot-pair`.
On one x86-64 machine, the energy and the forces of 80 atoms took 34 µs in 4.0.0 from C and from Rust.
The rgsafemath exponential of 4.1.0 made that 64 µs from C and 44 µs from Rust.
In a `librgpot` with the Rust core it was 95 µs from C. They take 40 µs from C in both builds and 25 µs from Rust now.
C takes a fifth to a third less time than in 4.1.0 on a CPU without FMA.
A CPU with FMA but without AVX2, such as some older AMD processors, needs more time: 227 µs in place of 94 µs from C.
