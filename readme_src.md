## rgpot

![](https://raw.githubusercontent.com/OmniPotentRPC/rgpot/refs/heads/main/branding/logo/rgpot_logo.webp)

[![](https://codecov.io/gh/OmniPotentRPC/rgpot/graph/badge.svg)](https://app.codecov.io/gh/OmniPotentRPC/rgpot)

`rgpot` is a potential-energy library and Cap'n Proto RPC server for atomistic simulation codes. Documentation: [rgpot.rgoswami.me](https://rgpot.rgoswami.me). The direct in-process interface and Cap'n Proto RPC are the default paths. An optional, non-default [MDI compatibility frontend](docs/mdi.md) serves the same generic potential abstraction to drivers such as LAMMPS `fix mdi/qm`; enable it explicitly with Cargo feature `mdi` or Meson `-Dwith_mdi=true`. It gives clients one geometry carrier, one result carrier, and one extensible backend-configuration carrier:

- `ForceInput`: positions, atomic numbers, box, and unit strings
- `PotentialResult`: energy, a flat force array, and optional outputs such as the Hessian or the stress
- `PotentialConfig`: backend setup, with arms such as `none`, `nwchem`, and `cpmd`

XC response kernels (`rgpot::XcKernel`, meson `-Dwith_xckernel=true`) are in-process only. They are not a `Potential`, and there is no `PotentialConfig.xckernel` arm: the operands are AO collocation arrays and named Libxc arrays, not `ForceInput`. See `docs/xckernel.org`. `pylibxc` is not on PyPI (`pylibxc2` there is an unrelated stub); the pixi `xckernel` environment (`pixi install -e xckernel`, linux-64 only) takes `libxc` and `pylibxc` from conda-forge.

`D3Pot` and `D4Pot` (meson `-Dwith_dftd3` / `-Dwith_dftd4`) are in-process `Potential` summands: construct them and evaluate `ForceInput` to energy and forces, plus stress for periodic `D4Pot`. The schema has `PotentialConfig.d3` @12 and `PotentialConfig.d4` @13 arms. Nothing applies `d3` yet: the `potserv` `D3` backend runs the default configuration and `configure()` refuses `d3` by name on every `potserv` backend. On a build with dftd4, `potserv <port> D4` starts with the default `D4Config` and `configure()` applies `PotentialConfig.d4` to rebuild its `D4Pot` from `D4Params` (including `periodic` for a 3D lattice and stress); `d4` is also a builtin composite term, and other `potserv` backends refuse the `d4` arm by name. A DFT host sums XcKernel + VV10 + D4 itself; dispersion is not folded into the XC kernel.

`ExprPot` (meson `-Dwith_expr=true`) compiles a Lepton energy string over named child `Potential` objects. The parser is vendored OpenMM Lepton (`third_party/lepton`); there is no pixi muparser feature. The schema carries `PotentialConfig.expr` @16, but `potserv` does not apply it and refuses it by name.

In-process `LJPot` vs pyeonclient `Matter` on the same LJ fixture is `scripts/time_lj_rgpot_vs_pyeonclient.py` (on a host listed in `RGPOT_REGEN_HOSTS`). On workstation-a (2026-09-04, 1e6 calls) A (`LJPot::operator()`) was 31-33 ns/call and B (in-process pyeonclient `Matter.forces`, not potserv) was 687 to 791 ns/call. `XcKernel` is not a `Potential` and is not part of that race. See `docs/orgmode/howto/exprpot.org`.

From Python, `rgpot.ase.RgpotCalculator` is an ASE calculator over any bound potential: `atoms.calc = RgpotCalculator("lj", u0=0.0104, psi=3.4, cutoff=8.5)`. See `docs/orgmode/howto/ase.org`.

The public wire schema lives in `CppCore/rgpot/rpc/Potentials.capnp` and is shared by the C++ server, Python integration tests, and the Rust core crate. That file is rgconf's `potential.capnp` at the commit `CppCore/rgpot/rpc/schema.pin` names, byte for byte, with the `common.capnp` it imports beside it; the build compiles and installs both as they are. Native rgpot units are eV and Angstrom. RPC clients may request compatible units through `ForceInput.lengthUnit` and `ForceInput.energyUnit`.

EAM, Lennard-Jones, Sutton-Chen, Stillinger-Weber, Tersoff, Morse and ZBL take candidate pairs from one neighbour layer, `rgpot::nlist::Neighbours`. It keeps a stored Verlet list or walks the cells without storing pairs. With `OMP_NUM_THREADS` unset, empty or below 1, the layer runs on one thread in the serial pair order. A fixed thread count repeats bit for bit. See `docs/neighbour_layer.org`.

### Python (PyPI)

`.github/workflows/wheels.yml` builds the wheels with cibuildwheel for Linux x86<sub>64</sub> and aarch64 (manylinux) and for macOS 15. CPython 3.12 and newer share one nanobind **abi3** wheel. CPython 3.10 and 3.11 get version-specific wheels, and free-threaded CPython 3.14 gets its own wheel. `requires-python` is `>=3.10`.

``` bash
pip install rgpot
# Metatomic path (engine libs resolve from these packages at runtime):
pip install 'rgpot[metatomic]'
# or: pip install torch metatomic-torch metatensor-torch metatensor-core vesin
```

The wheel build turns on ExprPot (vendored Lepton), D3Pot, D4Pot, XcKernel and the Fortran-backed potentials (`[tool.meson-python.args]` in `pyproject.toml`). `s-dftd3` / `dftd4` are built into the wheel; no conda install is required at `pip install` time. Lennard-Jones needs only `numpy`. Metatomic loads its engine library with **dlopen**:

- `rgpot.default_metatomic_engine_path()` looks in `rgpot/lib/torch-X.Y/` for the installed `torch` X.Y first (`librgpot_metatomic_engine.so`, then `libmetatomic_engine.so`), then in the other `torch-*` directories, then next to the package
- the CI wheel build installs one engine, built against the torch that the isolated build installs (`torch>=2.7` in the build requirements)
- `scripts/rgpot_pack_multi_abi_engines.sh` builds engines for torch 2.7 through 2.13 (`RGPOT_TORCH_MAJORS` overrides the list) and adds them to a wheel under `rgpot/lib/torch-X.Y/`
- torch 2.6 and older are not supported

``` python
import numpy as np
import rgpot

print(rgpot.__version__)
print(rgpot.has_expr, rgpot.has_dftd3, rgpot.has_dftd4, rgpot.has_xckernel, rgpot.has_ipi)
print(rgpot.available_metatomic_engine_abis())

positions = np.array([[0.0, 0.0, 0.0], [1.1, 0.0, 0.0]])
atom_types = [0, 0]
box = np.diag([15.0, 20.0, 30.0])
energy, forces, variance = rgpot.LJPot()(positions, atom_types, box)
```

`ExprPot` takes a Lepton string and a dict that maps each name in it to a child kind (`'lj'`, `'morse'`, `'d3'`, `'d4'`):

``` python
import numpy as np
import rgpot

positions = np.array([[0.0, 0.0, 0.0], [1.1, 0.0, 0.0]])
box = np.diag([15.0, 20.0, 30.0])
pot = rgpot.ExprPot("0.5*lj + morse", {"lj": "lj", "morse": "morse"})
energy, forces, variance = pot(positions, [0, 0], box)
```

`rgpot.D3Pot()` needs `rgpot.has_dftd3`. `rgpot.evaluate_metatomic(positions, atom_types, box, model_path="model.pt")` needs a Metatomic engine. See <https://pypi.org/project/rgpot/> .

### Build And Test

Meson is the primary build path. Use the `rpctest` environment when running the RPC integration scripts because they need pycapnp.

``` bash
pixi shell -e rpctest
meson setup bbdir -Dwith_tests=true -Dwith_rpc=true --buildtype=debug
meson compile -C bbdir
meson test -C bbdir --print-errorlogs
python tests/rpc_integ.py --server-bin ./bbdir/CppCore/potserv
```

CMake is supported as well. CMake's `RGPOT_WITH_CACHE` defaults to `ON` and needs RocksDB, unlike Meson's `with_cache=false`, so turn it off unless RocksDB is installed (the pixi `devbld` environment has it). `docs/orgmode/reference/build_options.org` lists every option.

``` bash
cmake -B build-cmake \
  -DRGPOT_BUILD_TESTS=ON \
  -DRGPOT_BUILD_EXAMPLES=ON \
  -DRGPOT_WITH_RPC=ON \
  -DRGPOT_WITH_CACHE=OFF
cmake --build build-cmake
ctest --test-dir build-cmake --output-on-failure
```

For client-only consumers that only need the Cap'n Proto schema and generated RPC client types (`RGPOT_RPC_CLIENT_ONLY` turns the cache off):

``` bash
cmake -B build_client \
  -DRGPOT_RPC_CLIENT_ONLY=ON \
  -DRGPOT_BUILD_TESTS=ON
cmake --build build_client
ctest --test-dir build_client --output-on-failure
```

### Backends

| Backend | Server selector | Build / runtime notes |
|----|----|----|
| `LJPot` | `LJ` | Built-in 12-6 Lennard-Jones reference potential |
| `LJClusterPot`, `MorsePot`, `ZBLPot` | `LJCluster`, `Morse`, `ZBL` | Built-in; `LJCluster` has free boundaries |
| `CuH2Pot` | `CuH2` | Fortran-backed Cu-H EAM potential; needs `-Dwith_fortran_pots` (`auto`) |
| `XTBPot` | `XTB`, `GFNFF`, `GFN0xTB`, `GFN1xTB` | Enable with `-Dwith_xtb=true`; use pixi env `xtbbld` or `tbbld`. `potserv` uses the linked `XTBPot`; `XTBDlopen` loads `libxtb_engine.so` (see `docs/xtb_backends.org`) |
| `TBLitePot` | `TBLite` (or `TBLiteGFN2`), `TBLiteGFN1`, `TBLiteIPEA1` | Enable with `-Dwith_tblite=true`; use pixi env `tblitebld` or `tbbld` |
| `D3Pot` | `D3` | In-process Potential summand. Enable with `-Dwith_dftd3=true`; use pixi env `dftd3` or `dftd`. BJ/zero damping, functional key, explicit ATM flag. `PotentialConfig.d3` is not applied; every `potserv` backend refuses it. Goldens: `meson test --suite dftd` |
| `D4Pot` | `D4` | In-process Potential summand. Enable with `-Dwith_dftd4=true`; use pixi env `dftd4` or `dftd`. Functional key, charge, explicit ATM/many-body flag. `PotentialConfig.d4` configures `potserv <port> D4` and a `d4` composite term, including the periodic box. Goldens: `meson test --suite dftd` |
| `ExprPot` | in-process | Enable with `-Dwith_expr=true`. Vendored OpenMM Lepton (no pixi muparser). Named `Potential` children; construct-time fail-closed names. `potserv` refuses `PotentialConfig.expr`. |
| `MetatomicPot` | `Metatomic:<model_path>[:<device>]` | Enable with `-Dwith_metatomic=true`; use pixi env `metatomicbld`. Pip engines: torch 2.7+ |
| `UmaPot` | `Uma:<model.pt2>[:<task>]` | Built with `-Dwith_metatomic=true`. UMA / OMol AOTInductor `.pt2`; `<task>` is one of `omol`, `omat`, `oc20`, `oc22`, `oc25`, `odac`, `omc`. One package per composition, charge and spin. See `CppCore/rgpot/UmaPot/README.md`. |
| `NWChemPot` | `NWChem[:basis[:theory[:xc]]]` | Frontend always builds; load `libnwchemc` from the split `nwchemc` project at runtime |
| `CPMDPot` | `CPMD` | Frontend always builds; load `libcpmdc` from the split `cpmdc` project at runtime |
| `CP2KPot` | `CP2K` | Enable with `-Dwith_cp2k=enabled` (needs `with_rpc` and pkg-config `libcp2k`) |
| `SkalaPot` | `Skala`, `Skala:<basis>` | Skala XC on NWChem DFT via `libnwchemc`. Enable with `-Dwith_skala=true` (needs `with_rpc`) |
| `MOPACPot` | none | Not a `potserv` backend. Frontend always builds; load `libmopacc` from the split [mopacc](https://github.com/OmniPotentRPC/mopacc) project at runtime (OpenMOPAC). Packed params. Default model AM1. |
| `GPRPot` | `GPR`, `GPR:<model_path>` | Gaussian-process surrogate. Frontend always builds; load `libgpridge` from the [gpridge](https://github.com/TheochemUI/gpridge) project at runtime. Serves a trained model file, or fits a training archive, and returns the variance of the energy. `PotentialConfig.gpr` sets every option. |
| `IPIPot` | `IPI:unix:<path>`, `IPI:tcp:<host>:<port>` | POSIX socket server for an i-PI force driver. `-Dwith_ipi=auto` (off on Windows). See `docs/orgmode/howto/ipi.org`. |

Copyable construct-and-evaluate (meson `-Dwith_expr=true`). `PotentialHandle::from_impl` / `rgpot_potential_new_eindir` wraps that one `ExprPot` as one eindir objective for rgmin, rgsaddle, and anneal.

``` cpp
#include "rgpot/ExprPot/ExprPot.hpp"
#include "rgpot/LennardJones/LJPot.hpp"
#include "rgpot/Morse/MorsePot.hpp"
#include "rgpot/types/AtomMatrix.hpp"

#include <array>
#include <memory>
#include <vector>

int main() {
  std::vector<rgpot::ExprPot::Term> terms;
  terms.emplace_back("lj", std::make_unique<rgpot::LJPot>());
  terms.emplace_back("morse", std::make_unique<rgpot::MorsePot>());
  rgpot::ExprPot pot("0.5*lj + morse", std::move(terms));

  rgpot::types::AtomMatrix positions{{1.0, 2.0, 3.0}, {1.5, 2.5, 3.5}};
  std::vector<int> atomTypes{0, 0};
  std::array<std::array<double, 3>, 3> box{{
      {15.0, 0.0, 0.0},
      {0.0, 20.0, 0.0},
      {0.0, 0.0, 30.0},
  }};
  auto [energy, forces, variance] = pot(positions, atomTypes, box);
  (void)forces;
  (void)variance;
  (void)energy;
}
```

When the build also has `-Dwith_dftd3=true`, swap the Morse child for `D3Pot` and the string `"0.5*lj + d3"`.

Example server commands (`IPI:unix:rgpot` binds the socket `ipi_rgpot` in the system temporary directory):

``` bash
./bbdir/CppCore/potserv 12345 LJ
./bbdir/CppCore/potserv 12345 IPI:unix:rgpot
./bbdir/CppCore/potserv 12345 Metatomic:CppCore/tests/data/lj38/lennard-jones.pt
CPMDC_LIBRARY=/path/to/libcpmdc.so ./bbdir/CppCore/potserv 12345 CPMD
NWCHEMC_LIBRARY=/path/to/libnwchemc.so ./bbdir/CppCore/potserv 12345 NWChem
```

### CPMD And NWChem Configuration

CPMD and NWChem do not use ad hoc rgpot config files. They use the `PotentialConfig` union over RPC:

- `PotentialConfig.cpmd` carries `CPMDParams` for `CPMDPot`
- `PotentialConfig.nwchem` carries `NWChemParams` for `NWChemPot`
- geometry still arrives through `ForceInput` on every `calculate()` call

For CPMD, `tests/cpmd_params.py` contains pycapnp helpers for building `CPMDParams` and `PotentialConfig.cpmd` messages. The helper covers scalar fields, raw `inputBlocks`, and every structured `CPMDInputSection` arm. See `CppCore/rgpot/CPMDPot/README.md` for the engine lookup order and schema field mapping.

The CPMD runtime path is:

1.  Build `libcpmdc.so` in the split `cpmdc` repository (or use the in-tree `libcpmdc_fake_engine.so` from a `-Dwith_tests=true` build for CI).
2.  Start `potserv <port> CPMD` with `CPMDC_LIBRARY`, `RGPOT_CPMDC_ENGINE`, or `RGPOT_CPMD_ENGINE` pointing at that shared library.
3.  Send `configure(PotentialConfig.cpmd)` once for method setup.
4.  Send `ForceInput` on each `calculate()` call for geometry and requested output units.

For NWChem, `tests/nwchem_params.py` builds `NWChemParams` / `PotentialConfig.nwchem`. The engine lookup order is `enginePath` on the params, then `NWCHEMC_LIBRARY`, `RGPOT_NWCHEMC_ENGINE`, `RGPOT_NWCHEM_ENGINE`, then `libnwchemc.so` on the loader path. See `CppCore/rgpot/NWChemPot/README.md`. The NWChem runtime path mirrors CPMD:

1.  Build `libnwchemc.so` in the split `nwchemc` repository (or `libnwchemc_fake_engine.so` from a tests build).
2.  Start `potserv <port> NWChem` with the library env vars above.
3.  `configure(PotentialConfig.nwchem)` once, then `calculate(ForceInput)`.

`potctl ci bridge-stress` starts `potserv` with a potential name, runs the client-only `ctest` suite against it, then stops the server.

### Developer Tasks

Hooks use [prek](https://prek.j178.dev) through `prek.toml`. `prek` is not a pixi dependency; install it first. Common commands:

``` bash
pixi r prek-install
pixi r prek
pixi r rust-test
pixi r -e rpctest python tests/test_cpmd_params.py
pixi r -e rpctest python tests/test_nwchem_params.py
pixi r -e rpctest python tests/test_rpc_integ_cpmd.py
pixi r -e rpctest python tests/test_rpc_integ_nwchem.py
# Full RPC + C ABI E2E (point env at built fake engines + potserv)
export RGPOT_POTSERV=/path/to/bbdir/CppCore/potserv
export NWCHEMC_LIBRARY=/path/to/bbdir/CppCore/libnwchemc_fake_engine.so
export RGPOT_CPMD_ENGINE=/path/to/bbdir/CppCore/libcpmdc_fake_engine.so
pixi r -e rpctest python tests/test_rpc_e2e_c_abi.py
pixi r -e rpctest python tests/rpc_integ.py \
  --server-bin ./bbdir/CppCore/potserv \
  --nwchem-smoke \
  --cpmd-smoke
```

The root README is generated from `readme_src.org`. Project documentation sources live under `docs/orgmode/`.

### Contact

Ask questions, report bugs and suggest features on the [issue tracker](https://github.com/OmniPotentRPC/rgpot/issues). Report security vulnerabilities privately, following [SECURITY.md](https://github.com/OmniPotentRPC/rgpot/blob/main/SECURITY.md). Do not open a public issue for them. The development setup is on the [contributing pages](https://rgpot.rgoswami.me/contributing/index.html). Every contributor follows the [Code of Conduct](https://github.com/OmniPotentRPC/rgpot/blob/main/CODE_OF_CONDUCT.md).

## License

MIT, with backend-specific notes: some potentials are adapted from eOn under BSD-3-Clause terms. The unit expression parser in `CppCore/rgpot/units.cc` is derived from metatomic-torch (BSD-3-Clause, metatensor developers). The test tables `CppCore/tests/data/eam_table/Cu_u3.eam` and `CuNi.eam.alloy` are copied unchanged from LAMMPS `potentials/` at tag `stable_22Jul2025_update4` and are GPL-2.0 (LAMMPS). Their copyright notice is in `CppCore/tests/data/eam_table/NOTICE`, and the GPL-2.0 text is in `CppCore/tests/data/eam_table/COPYING`. The reader sources stay MIT. `CppCore/tests/data/lammps_parity/SiC.tersoff` is copied unchanged from LAMMPS `potentials/SiC.tersoff` at tag `stable_30Sep2026_update1`. `si_edip_si.txt` holds the silicon numbers of `potentials/Si.edip` at that tag, and `lammps_version.txt` holds the two macros from `src/version.h` at that tag. Those three files are GPL-2.0 (LAMMPS). Their copyright notice is in `CppCore/tests/data/lammps_parity/NOTICE`, and the GPL-2.0 text is in `CppCore/tests/data/lammps_parity/COPYING`. The reader sources stay MIT.
