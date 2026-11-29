Hosts can build the modified embedded-atom potential by the name MEAM,
from Python as rgpot.MEAMPot, and from C as rgpot_meam_energy_forces.
The class defaults are unchanged.
The name MEAM builds it periodic and with the stress on, as SuttonChen
and EAMTable do.
A shared librgpot built with with_rust_core exports 129 rgpot_*
symbols, or 136 with rpc. The same link without this potential
exports 128, or 135 with rpc.
