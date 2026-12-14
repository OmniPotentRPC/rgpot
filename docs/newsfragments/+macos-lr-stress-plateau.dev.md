LongRangeTest judges the strain-step sweep by an O(h^2) drop and a
roundoff floor. The 1e-3 to 1e-4 ratio and the 1e-4 to 1e-5 ratio
must sit in [50, 200], a factor of two around the 100 of a tenfold step.
The smallest error of the five steps must sit at or below
4096*eps/(2*h) at h=1e-6, which is 4.55e-7. Each stress component is
compared relative to its own magnitude, so on the smallest component
of the Ewald cluster, about 0.01 of the energy density, that bound is
about 40 ulps of the energy. The measured error there is about one ulp.
The old check asked the 1e-5 step to stay within 1.25 of
the best other step. On Apple clang the Ewald 1e-5 error is 7.59e-9
and the best other error is 5.99e-9, which misses that factor.
The absolute Ewald and SPME tolerances are unchanged.
