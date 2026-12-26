The LJ7 ground-state tutorial records both OpenBLAS walks from the
disordered start.
ASE 3.30 scales each L-BFGS step by the reciprocal of a curvature
product, and NumPy evaluates that product with OpenBLAS.
The kernel OpenBLAS picks on one machine takes 29620 steps to reach
-12.3029, and a 500-step stop ends at -8.432741.
The Haswell kernel takes 639 steps to reach -15.5331, and a 500-step
stop ends at -5.207084.
Dual annealing still reaches -16.505377, with 16995 evaluations on the
kernel OpenBLAS picks and 17014 on Haswell.
