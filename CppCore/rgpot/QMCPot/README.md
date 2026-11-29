<!-- Copyright 2023--present rgpot developers -->
# QMCPot: QMCPACK through the qmcpackc engine

`QMCPot` is the frontend of the split qmcpackc engine
(https://github.com/OmniPotentRPC/qmcpackc). It opens `libqmcpackc` through
the minimum potential ABI profile (`abi::ProfileLoader`, prefix `qmcpackc`),
hands it `QmcpackParams` as a `PotentialConfig` message and keeps one engine
session. The engine renders the two deck templates, runs QMCPACK, reads the
`scalar.dat` and returns the weighted mean of `LocalEnergy`, its standard
error from Flyvbjerg-Petersen blocking and the effective sample count.
Nothing in rgpot links, loads or parses QMCPACK.

The energy of a geometry is cumulative: a call for the geometry of the call
before it adds sampling to the engine's pool, so the error bar shrinks.

No forces are returned: every entry of `ForceOut::F` is a NaN, and over RPC
the reply has `forcesValid = false`. The caller owns the mapping from a
geometry to its orbital file and names it with an orbital key.

A failed run throws `QMCError` with the engine's message, which ends with the
tail of what QMCPACK wrote. A configuration the engine refuses throws
`std::invalid_argument`.

| File | Role |
| --- | --- |
| `QMCPot.hpp`, `QMCPot.cc` | the `Potential`: library loading, the messages, units |

The library is found through `QMCConfig::engine_path`, `QMCPACKC_LIBRARY`,
`RGPOT_QMCPACKC_ENGINE` or the default names of `libqmcpackc`. The frontend
sends Angstrom and asks for eV.

`CppCore/tests/QMCPotTest.cc` runs it over a stand-in engine;
`-Dqmcpackc_main=enabled` builds the engine pinned in
`subprojects/qmcpackc.wrap` and runs `QMCPotEngineTest` over it.

See `docs/orgmode/howto/qmcpack.org` and the QMCPACK section of
`docs/orgmode/reference/cpp_backends.org`.
