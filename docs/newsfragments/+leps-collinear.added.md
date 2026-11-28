LepsPot accepts a collinear LEPS with a well depth, range, equilibrium
distance and Sato parameter on each of the AB, BC and AC bonds, including
the historical preset in eV and Angstrom. evaluateCollinear returns the
energy and the two bond gradients. The C model API adds the matching
constructor, preset filler and two-distance evaluator. The H + H2, H + Cl2
and F + H2 presets are unchanged. A shared librgpot built with
with_rust_core exports 133 rgpot_* symbols, or 140 with rpc: 79 from the
C++ side, including the three collinear entry points, and the public core
names.
