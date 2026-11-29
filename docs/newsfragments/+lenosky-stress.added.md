`LenoskyPot` writes the Cauchy stress of the periodic Lenosky silicon
potential, in eV/Angstrom^3, when the call sets `compute_stress`.
The batch call uses the same request for each system.
A force-only call sets `has_stress` to 0 and zeros the tensor.
