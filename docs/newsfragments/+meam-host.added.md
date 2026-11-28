Hosts can build the modified embedded-atom potential by the name MEAM,
from Python as rgpot.MEAMPot, and from C as rgpot_meam_energy_forces.
The class defaults are unchanged.
The name MEAM builds it periodic and with the stress on, as SuttonChen
and EAMTable do.
A shared librgpot built with with_rust_core exports 126 rgpot_*
symbols, or 133 with rpc. The same link without this potential
exports 125, or 132 with rpc.
