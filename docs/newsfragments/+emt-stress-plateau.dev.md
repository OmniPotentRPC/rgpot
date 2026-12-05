The EMT triclinic stress check treats step 1e-5 as on the plateau when
it is at most 2.0 times the best other step plus a 2e-9 roundoff floor
(1% of the existing 2e-7 absolute bound). The ratio alone chases
cross-platform finite-difference noise: on one macOS CI run the 1e-5
step was 2.12 times the best other step, on Linux (GCC) it is close to
1.7 times. The floor absorbs that noise without weakening the check's
ability to catch an actual stress-formula regression, which would push
the error towards the absolute bound instead. The absolute error
stays under 2e-7.
