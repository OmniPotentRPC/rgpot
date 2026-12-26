MD sessions report a state that is not finite as an error.
OpenMM returns a NaN and no error for two atoms on one point, and NVE steps, Langevin steps and `rgpot_md_session_get_state` passed NaN positions and energies on with status 0.
A run of the OpenMM session that fails leaves the state it started from.
