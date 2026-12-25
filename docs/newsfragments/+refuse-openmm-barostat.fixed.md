The OpenMM session refuses a System that carries a barostat, an `AndersenThermostat` or a `CMMotionRemover`, and names the force to remove.
NVE steps changed the box or the velocities with such a force, and Langevin steps ignored it, both without an error.
OpenMM's `createSystem` adds a `CMMotionRemover` unless it is called with `removeCMMotion=False`.
