`rgpot_rpc_server_start` answers in the units that a request names in `lengthUnit` and `energyUnit`.
It ignored them and read every length in Angstrom and answered every energy in eV, so a client that worked in bohr and hartree got the energy, forces, stress and Hessian-vector product of another geometry, with no error.
Every release from 1.2.0 to 3.8.0 has this fault; `potserv` does not.
A unit that the server cannot convert now fails the request.
