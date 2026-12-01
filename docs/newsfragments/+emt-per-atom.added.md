EMTPot reports a per-atom energy and virial when a caller asks for them.
The site energy of each atom is its own Ec + Eas - E0, from its cohesive
and atomic-sphere terms. The virial is the negated per-atom share of the
strain derivative, so the per-atom virials sum to minus the cell volume
times the stress. The default energy, forces and stress are unchanged.
An in-process ASE calculator then implements energies and stresses, and
pair_style rgpot can fill pe/atom and stress/atom.
