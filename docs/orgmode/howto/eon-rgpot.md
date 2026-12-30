# eOn Potentials Over rgpot

## eOn Potentials Over rgpot

The ****eOn ↔ rgpot**** integration gives eOn access to rgpot's quantum-chemistry backends (****NWChem**** via `nwchemc`, ****CPMD**** e.g. BLYP via `cpmdc`) through two independent roles:

- ****In-process (shipped in eOn):**** eOn's `RgpotPot` (`-Dwith_rgpot=true`) links

rgpot's `NWChemPot` / `CPMDPot` frontends as a Meson subproject and `dlopen=s the engine libraries directly. No sockets, no potserv. Configured through the eOn =[RgpotPot]` INI section (`backend`, `basis`, `theory`, `scf_type`, `functional`, `charge`, `multiplicity`, `engine_library`, …).

- ****Out-of-process RPC (this repo):**** `potserv <port> NWChem|CPMD` serves the

Cap'n Proto `Potential` interface for any client; eOn can also act as an RPC **server** via `eonclient --serve` (`-Dwith_serve=true`).

Engine builds live in `nwchemc` / `cpmdc`; rgpot frontends `dlopen` them at runtime in both roles.

Why the integration is shaped this way is in [The RPC Model](../explanation/rpc-model.md), under eOn over rgpot.

## Landed Work Items

1.  ****eOn potential class**** (eOn tree): `client/potentials/Rgpot/` —

`RgpotPot` (eOn `Potential` subclass) over an opaque `RGPotEngine` TU that isolates rgpot / Cap'n Proto headers from eOn's own `Potential` type.

1.  ****CPMD BLYP example**** (eOn tree): `examples/rgpot_cpmd_blyp/` with the

in-process `[RgpotPot]` configuration.

1.  ****NWChem comparison**** (eOn tree): `scripts/bench_rgpot_vs_socket_forces.sh`

and `scripts/rgpot_nwchem_vs_socket.sh` compare `RgpotPot` against eOn's `SocketNWChem` on a fixed deck class.

1.  ****rgpot ergonomics**** (this repo): typed NWChem/CPMD arms and the metatomic outputs surface in `Potentials.capnp`, the schema ledger tests (Meson suite `schema`), and the in-process CPMD timing harness (`scripts/cpmd_inprocess_vs_subprocess_timing.sh`).

`Potentials.capnp` is rgconf's `potential.capnp` at the commit `CppCore/rgpot/rpc/schema.pin` names.

## Operator Cheatsheet (rgpot side)

`potserv <port> <PotentialType>` selects the backend. Every build accepts `LJ`, `LJCluster`, `Morse`, `ZBL`, `QSC`, `Composite`, `D2`, `D2Cpmd`, `NWChem`, `NWChem:basis[:theory[:xc]]` and `CPMD`. A Fortran build also accepts `CuH2`. The remaining names are present only when that backend was compiled in: `IPI:unix:<path>` and `IPI:tcp:<host>:<port>`; `XTB` (GFN2-xTB), `GFNFF`, `GFN0xTB` and `GFN1xTB`; `TBLite` (the same backend as `TBLiteGFN2`), `TBLiteGFN1` and `TBLiteIPEA1`; `D3` and `D4`; `Metatomic:<model_path>[:<device>]`; `Uma:<model_path>` and `Uma:<model_path>:<task>`, with a task of `omol`, `omat`, `oc20`, `oc22`, `oc25`, `odac` or `omc`; `Skala` and `Skala:<basis>`; and `CP2K`. A missing type prints that list for the binary that is running. The `configure` arms are a separate list, on [PotentialConfig arms](../reference/potential_config.md). The fake engines and `potserv` are built with `-Dwith_rpc=true -Dwith_tests=true`. `tests/test_rpc_e2e_c_abi.py` needs `RGPOT_POTSERV` and one engine variable per backend. Both `pixi run -e rpctest rpctest` and `potctl ci rpc-integ` export them. The two end to end tests run there. Outside those tasks, a run skips when `potserv` or an engine library is absent. It prints the reason.

``` bash
# Real engines (built in OmniPotentRPC/nwchemc and OmniPotentRPC/cpmdc)
NWCHEMC_LIBRARY=/path/to/libnwchemc.so ./bbdir/CppCore/potserv 12345 NWChem
CPMDC_LIBRARY=/path/to/libcpmdc.so   ./bbdir/CppCore/potserv 12346 CPMD

# Fake engines (meson -Dwith_rpc=true -Dwith_tests=true)
export RGPOT_POTSERV=./bbdir/CppCore/potserv
export NWCHEMC_LIBRARY=./bbdir/CppCore/libnwchemc_fake_engine.so
export RGPOT_CPMD_ENGINE=./bbdir/CppCore/libcpmdc_fake_engine.so
pixi run -e rpctest -- python tests/test_rpc_e2e_c_abi.py
```

See `CppCore/rgpot/NWChemPot/README.md`, `CppCore/rgpot/CPMDPot/README.md`, and `docs/orgmode/howto/integration.org`.

## Related

- `docs/orgmode/howto/eindir-anneal.org` — minimizers via embedded eindir

objective in `rgpot-core` (orthogonal to eOn's own optimizers, but shares the potential energy API story).

- eOn user guide pages `rgpot_pot.md` / `rgpot_integration.md` (eOn tree) for

the consumer-side documentation.
