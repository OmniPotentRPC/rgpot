On Apple, kept potentials live on a pthread key created when librgpot loads.
Apple runs dynamic pthread-key destructors before C++ thread-local variables,
and linkcell's SIMD path is one of those keys.
A force from a kept potential's destructor during thread exit can still build a
neighbour list.
Both build systems compile that file with contraction off.
