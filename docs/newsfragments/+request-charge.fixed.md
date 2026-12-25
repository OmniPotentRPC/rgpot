`potserv` and `rgpot_rpc_server_start` refuse a request that sets a charge or a spin multiplicity for one step.
No backend reads these fields, so a client that asked for a cation got the energy of the configured charge and no error.
`rgpot_rpc_server_start` also refuses an orbital key, as `potserv` does for a backend without keyed orbitals.
