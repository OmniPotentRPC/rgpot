Hosts can build the modified embedded-atom potential by the name MEAM,
from Python as rgpot.MEAMPot, and from C as rgpot_meam_energy_forces.
The class defaults are unchanged.
The name MEAM builds it periodic and with stress on unless stress is 0.
A shared librgpot built with with_rust_core exports 133 rgpot_*
symbols, or 141 with rpc. The same link without this potential
exports 132, or 140 with rpc.
