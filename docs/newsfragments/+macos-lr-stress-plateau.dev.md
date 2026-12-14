LongRangeTest judges the strain-step sweep by an O(h^2) drop and a
roundoff floor. The 1e-3 to 1e-4 ratio and the 1e-4 to 1e-5 ratio
must sit in [50, 200], a factor of two around the 100 of a tenfold step.
The smallest error must sit at or below 4096 ulps of the energy
magnitude at h=1e-6, divided by 2*h. The strain difference is divided
by 2*h*volume and the stress scale is the energy density, so the
volume cancels and the bound is 4.55e-7. 4096 is a modest count above
the few ulps of one addition, because the Ewald sum and the SPME mesh
are longer. The old check asked the 1e-5 step to stay within 1.25 of
the best other step. On Apple clang the Ewald 1e-5 error is 7.59e-9
and the best other error is 5.99e-9, which misses that factor.
The absolute Ewald and SPME tolerances are unchanged.
