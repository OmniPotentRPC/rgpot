`rgpot::lr::CoulombPot` with `CoulombMethod::SPME` and `stress = false` has
no data race on its timing record any more.
On eight OpenMP threads, for example, every thread of the mesh wrote the
phase times and the stress flag, and only the first one does now.
Energies and forces were not affected and keep their bits.
