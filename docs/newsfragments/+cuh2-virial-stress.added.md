CuH2Pot publishes the Cauchy stress when a stress is requested.
The tensor is the strain derivative of the copper-hydrogen energy,
in eV per cubic Angstrom. A force-only call leaves the stress unset.
rgpot_cuh2_force_ws keeps its seven-argument signature, and the new
entry rgpot_cuh2_force_strain_ws takes the strain output.
