# The RPC Model

## The RPC Model

A client needs an energy and forces for one geometry, from one backend. The backends do not share a configuration language. Lennard-Jones takes a few scalars, CPMD takes a deck, and a metatomic model takes a file path. The wire therefore splits the conversation into three carriers, all defined in one Cap'n Proto schema (`Potentials.capnp`).

### Three carriers

- `ForceInput` carries the geometry for one evaluation: positions, atomic numbers, the cell, and the unit strings the caller wants back. `periodic` names the box rows that the system repeats along, and `Capabilities.openAxes` says whether the server can leave one open. It has fields for a charge and a spin multiplicity of one step, which no backend reads. The charge and the multiplicity belong in the configuration, so both servers refuse a request that sets them. A potential without a charge setting, such as `LJ`, does answer charge 0 and multiplicity 1. The server of the C ABI also refuses an orbital key, which only CPMD, CP2K and QMCPACK behind `potserv` read. It can also carry a request for a neighbour list.
- `PotentialResult` carries the energy and the flat force array for that evaluation. Optional fields, such as a Hessian, a dipole or a stress tensor, are filled in by the backends that compute them. A stress is sent only when the request set `wantStress`. A force-only request never receives one, and the Rust client drops a stress that arrives unasked. The `calculateStress` method is the same request. A request to a server whose backend reports no stress fails with a message instead of returning zeros. So does a request the backend accepts but answers without a stress, such as a singular cell or a cell the kernel cannot differentiate. The C++ and Rust servers fail it with the same message. `Capabilities.periodic` says whether the potential applies periodic boundaries. `unsupported` means it does not, and the ASE calculator refuses a structure that `pbc` repeats along any axis before the request is sent. When a server predates the field, the client reads the missing field as `unknown`, and the calculator keeps its previous stress behaviour. `potserv` writes `supported` or `unsupported` from the potential. The Rust server leaves the field unset, so the client reads it as `unknown`.
- `PotentialConfig` carries backend setup, and only setup. A client sends it through `configure`, then sends a new `ForceInput` for every geometry.

Geometry stays off the configuration message. A change of method does not reshape the coordinates, and a change of coordinates does not repeat the method. The `libcpmdc` C ABI that `CPMDPot` loads uses the same split: a session takes the Cap'n Proto `CPMDParams`, and each step takes a `ForceInput`.

### Resetting the CPMD engine

The `Potential` interface has no session open, close or reset method. The session lives in the `potserv` process, on the `CPMDPot` that process holds.

Restart `potserv` to drop it. Process exit destroys that potential, and the next server starts a new one.

A client can also send `configure` with changed `CPMDParams`. When the engine has the session result ABI, `CPMDPot` keeps the live session only if the engine path and the serialized params are unchanged. Any other params destroy that session and create one from the new message. `configure` with the `none` arm does not do this. An engine on the one-shot ABI has no session to keep, and the new params are pushed through `cpmdc_set_params`.

### One schema, many languages

The schema is the contract. The C++ server, the Python tests, and the Rust core all read it. The Rust crate vendors a copy so a crates.io build still has the schema. The monorepo copy under `CppCore/rgpot/rpc/` is the fallback the build script checks. The Cap'n Proto wire format does not depend on the language, so a Rust client can call a C++ server, and the reverse.

### Units

Inside the library the units are fixed: energy in eV, length in Angstrom, force in eV/Angstrom. A caller that works in Hartree or Bohr names those units on `ForceInput`. `potserv` and the server of the C ABI convert the inbound positions and cell to Angstrom before the potential runs, and convert the energy and forces to the caller's units on the way out. The potentials themselves compute in eV and Angstrom. A Hessian comes back in the caller's energy unit over the square of the caller's length unit.

### Second derivatives

`calculateHessian` returns the dense analytic Hessian, row-major in the atom order of the request, and `calculateHvp` returns its product with one direction. `potserv` serves `calculateHessian` for every potential with an analytic Hessian or an analytic product; from products it builds one column for each coordinate. The operation list of `getCapabilities` names `hessian` and `hessianVector` when the server has them. A server without them refuses the call and never takes differences of forces.

### Message size

One request, and one reply, holds at most 64 MiB, the default of Cap'n Proto. That is about 2.4 million atoms for energy and forces, and 1.3 million for a Hessian-vector product, which also carries a direction. The sender or the receiver refuses a larger message by its size, before it reads the lists. Cap'n Proto applies the same number to what a peer reads from one message, and counts a list again each time its getter is called. The servers and the clients therefore fetch each list once, so that a message that arrives can be read to its end.

### Several clients at once

A `potserv` process answers each connection on a thread of its own and computes several calls at the same time. Each running call has an instance of the potential to itself, so no neighbour list or work array is shared. A client gets the instance it used last while that one is free, which keeps the neighbour list of its system. The answers have the same bits as those of a server that computes one call at a time.

A backend is served this way only when the server states that it may be. The pair potentials, `SWSi`, `ZBL`, `CuH2`, `EAMAl`, `CBE`, the model surfaces, `D2`, `D2Cpmd`, `D3`, `D4` and `Composite` are. The others compute one call at a time, on the main thread:

- `NWChem`, `CPMD`, `CP2K` and `Skala` keep state that belongs to the whole process.
- `XTB`, `TBLite` and their variants start an SCF from the density of the call before, so the order of the calls is part of the answer.
- `GPR`, `Metatomic` and `Uma` hold a model that every further instance would fit or load again.
- `QMCPACK` and `IPI` own files or a socket.

`configure` waits for the calls that run and holds back those that come later. Every client sees the new configuration once the reply is there. A composite with a `CPMD` term computes one call at a time from then on.

`--jobs N` sets how many calls run together, and `--jobs 1` computes them in turn. By default the calls share the hardware threads: with `OMP_NUM_THREADS=2` on eight of them, four calls run at once. The libraries behind `D3` and `D4` take every hardware thread for one call when `OMP_NUM_THREADS` is not set, so these two then compute one call at a time. Set it to 1 for several, and for sums that repeat to the last bit. `potserv_mpi` and `potserv` on Windows compute one call at a time.

### Engines stay outside the server

`NWChemPot` and `CPMDPot` are frontends. They build whenever the RPC stack is on (`-Dwith_rpc=true` or `-Dwith_rpc_client_only=true`). At run time they `dlopen` `libnwchemc` and `libcpmdc` from the split projects. rgpot does not embed those engines. A test build can point the same frontends at the in-tree fake engines. A message that an engine returns with a successful result goes to the standard error of `potserv`, once for each engine and message. `PotentialResult` has no field for it, so a client on another host does not receive it. Method options travel in the matching `PotentialConfig` arm (`nwchem` or `cpmd`). The geometry still arrives on `ForceInput`.

### eOn over rgpot

eOn uses the same split, in process and over RPC; the setup is in [eOn Potentials Over rgpot](../howto/eon-rgpot.md).

- `configure(PotentialConfig)` once per method (NWChemParams / CPMDParams).
- `calculate(ForceInput)` per geometry (positions, atomic numbers, cell, units).
- Units on the wire (`lengthUnit` / `energyUnit`); eOn's `RgpotPot` converts

Hartree → eV and Hartree/bohr → eV/Å at the boundary.

- Engines are optional at build time: CI uses fake `libnwchemc` / `libcpmdc`;

production sets `NWCHEMC_LIBRARY` / `CPMDC_LIBRARY` (or aliases).

### Where the layers sit

The schema is what a client sees. Under it, a Rust core owns the public types and the C ABI, and hand-written C++ wrappers give move-only handles over that ABI. The C++ potentials stay in `CppCore` and register back into the core through a callback. One `potserv` process hosts one backend, named by the selector it starts with. A selector behind a meson option, such as `Skala`, only exists in a `potserv` built with that option.

<figure>
<img src="../../orgmode/explanation/figures/rpc_layers.svg" />
<figcaption>Clients talk Cap'n Proto RPC to one potserv process, which hosts the backend its selector names. eOn's RgpotPot links the same engine frontends in process, without potserv. Source: <code class="verbatim">figures/rpc_layers.dot</code>.</figcaption>
</figure>

The layers, the error conventions and the capability check are explained in [Architecture](architecture.md). The status codes and entry points are listed in [C ABI of rgpot-core](../reference/c_abi.md), and the directory layout in [Architecture reference](../reference/architecture.md).
