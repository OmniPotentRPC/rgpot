`potserv` and `rgpot_rpc_server_start` refuse a request that sets a charge or a spin multiplicity for one step.
No backend reads these fields, so a client that asked for a cation got the energy of the configured charge and no error.
Charge 0 and multiplicity 1 are still answered by a potential that has no charge setting, such as `LJ`; `rgpot_potential_set_neutral` declares that for a potential of your own.
`rgpot_rpc_server_start` also refuses an orbital key, as `potserv` does for a backend without keyed orbitals.
