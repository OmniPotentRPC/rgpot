NVE steps of the OpenMM session are velocity Verlet, as documented, and the kinetic energy is that of the velocities the session returns.
OpenMM's leap-frog integrator took the velocities as those half a step before the positions, so a run was off by an amount linear in the time step, was not reversible, and reported a kinetic energy half a step off, also after Langevin steps.
