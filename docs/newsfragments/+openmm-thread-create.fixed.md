Several threads can make, use and free OpenMM potentials and sessions at the same time.
Each new `rgpot_openmm_potential` loaded the OpenMM plugins again without a lock, which corrupted the heap when two threads did so together and registered every platform once more.
