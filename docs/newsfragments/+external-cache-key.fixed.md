The result-cache key of `GromacsPot`, `OpenMMPot`, `LammpsPot`, `CPMDPot`, `NWChemPot`, `SkalaPot`, `CP2KPot`, `MOPACPot`, `ORCACPot`, `QMCPot` and `EnginePot` names the engine library file that loaded, by its path with links resolved, its size and its modification time.
It named only a path, so a stored cache returned the first engine's energies after a link to the engine was re-pointed, after another engine was put at the same path, or after an environment variable or the library search path named another engine.
The keys of `UmaPot`, `MetatomicPot` and of the `uma` and `metatomic` engines name the model file in the same way, and that of `QMCPot` its two template files.
They held only the path, so a new model at the same path gave the old model's energies.
The key of `UmaPot` also holds `cutoff` and `max_neighbors`, which decide the energy when the package names none.
Entries stored under the old keys are not used any more, and these energies are computed again.
`UmaPot` throws when its model file, or the package with its Hessian products, was replaced between its construction and its first use.
