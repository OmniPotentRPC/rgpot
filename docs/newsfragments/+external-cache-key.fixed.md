The result-cache key of `GromacsPot`, `OpenMMPot`, `CPMDPot`, `NWChemPot`, `SkalaPot`, `CP2KPot` and `MOPACPot` names the engine library file that loaded, with links resolved.
It named the path as given, so a stored cache returned the first engine's energies after a link to the engine was re-pointed, or after an environment variable or the library search path named another engine.
Entries stored under the old keys are not used any more, and these energies are computed again.
`LammpsPot` keeps the key of a loaded engine when a link to it moves.
