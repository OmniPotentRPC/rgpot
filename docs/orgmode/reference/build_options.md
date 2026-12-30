# Build options

## Build options

Meson is the primary build. CMake declares fewer options than Meson. Both tables list every option the build files declare. `docs/doccheck.py facts` fails when a row disagrees with `meson_options.txt` or `CMakeLists.txt`.

### Meson

Pass an option to `meson setup` as `-D<option>=<value>`. A `feature` option takes `enabled`, `disabled` or `auto`.

| Option | Type | Default | Description |
|----|----|----|----|
| `with_tests` | boolean | `false` | Build and register the C++ tests (`meson test`). |
| `with_examples` | boolean | `false` | Build the examples. Unless `with_rpc_client_only` is set, this requires fmt and uses Eigen3 when it is found. |
| `with_xtensor` | boolean | `false` | Link xtensor and xtensor-blas and define `WITH_XTENSOR`. |
| `with_eigen` | boolean | `false` | Link Eigen3. A missing Eigen3 is an error only when this option is true. |
| `with_rpc` | boolean | `false` | Build the Cap'n Proto RPC stack and the `potserv` server. |
| `with_rpc_client_only` | boolean | `false` | Build only the RPC client and the dlopen frontends. Implies the RPC stack; disables the server and the cache. |
| `with_mdi` | boolean | `false` | Build the optional `rgpot-mdi` compatibility frontend over `rgpot_potential_t`. Needs `with_rust_core=true` and the official MDI Library at runtime. |
| `with_cache` | boolean | `false` | Link RocksDB and xxhash and build `PotentialCache`. |
| `pure_lib` | boolean | `true` | When false, link fmt and define `NOT_PURE_LIB`. |
| `use_openmp` | boolean | `true` | Compile the OpenMP regions of the cell walk and the potentials. Off builds every target serially, with no OpenMP flag or runtime on `librgpot` or its consumers. |
| `with_rust_core` | boolean | `false` | Build `rgpot-core` with cargo and link `librgpot_core.a`. The cargo features `rpc`, `mdi` and `cache` follow `with_rpc`, `with_mdi` and `with_cache`. The C header is the checked-in `rgpot-core/include/rgpot.h`; cbindgen does not run. |
| `neighbour_libs` | feature | `auto` | Install the `linkcell` and `minimage` libraries that `librgpot` loads at run time beside it. Each is the file `RGPOT_LINKCELL_LIBRARY` or `RGPOT_MINIMAGE_LIBRARY` names, or is built with cargo at the commit in `third_party/<name>/PIN`. `auto` warns when neither works; `enabled` makes that an error. `disabled` installs neither, for a package that takes the two libraries from elsewhere. |
| `team_min_atoms` | integer | `8192` | Minimum atom count for opening an OpenMP team in a call without a threshold of its own, such as a neighbour-list build or `EMTPot`. Each classical potential keeps its own counts as `kTeamFrom`. |
| `with_cp2k` | feature | `disabled` | CP2KPot, the potserv CP2K backend and libcp2kc<sub>rgpot</sub>.so against libcp2k (pkg-config libcp2k); needs with<sub>rpc</sub> |
| `with_potlibc` | feature | `disabled` | Build `libpotlibc_engine.so` against the potlibc C API. |
| `with_mpi` | feature | `disabled` | Build `librgpot_mpi`, which `librgpot` loads with `dlopen` so calculator groups can split and share across ranks. `librgpot` itself never links MPI. |
| `with_xtb` | boolean | `false` | Link xtb (`dependency('xtb')`) and build `XTBPot`. |
| `with_dxtb` | boolean | `false` | Build `libdxtb_engine` with a persistent dxtb 0.4.0 Python worker. Needs `with_rpc`. |
| `dxtb_python` | string | `python3` | Python executable used to validate and test `with_dxtb`; it must provide dxtb 0.4.0, Torch and tad-libcint 0.1.2 or newer. Runtime may override it with `RGPOT_DXTB_PYTHON` or `BuiltinParams.library`; the worker checks the same versions in that Python when it starts. |
| `with_xckernel` | boolean | `false` | Build the in-process libxckernel XC kernel (`XcKernel`, generated C ABI; not a Potential). |
| `with_dftd3` | boolean | `false` | Link s-dftd3 (installed, or the s-dftd3 wrap built static) and build `D3Pot`. Needs a Fortran compiler. |
| `with_dftd4` | boolean | `false` | Link dftd4 (installed, or the dftd4 wrap built static) and build `D4Pot`. Needs a Fortran compiler. |
| `lapack` | combo | `auto` | LAPACK vendor for the dftd4 wrap and the nested multicharge wrap. Choices: `auto`, `mkl`, `mkl-rt`, `openblas`, `netlib`, `custom`. |
| `gfortran_runtime` | combo | `auto` | How a C or C++ link names the gfortran runtime. The compiler file is used only when gfortran prints an absolute path. Otherwise `auto` falls back to the linker name and the toolchain search path resolves it. `compiler-file` is that gfortran probe only and errors when the absolute path is missing. Other Fortran compilers use find<sub>library</sub>. `linker-name` passes `-lgfortran` for a driver that already searches the compiler library directory. |
| `with_expr` | boolean | `false` | Compile the vendored OpenMM Lepton (`third_party/lepton`) and build `ExprPot`. |
| `with_tblite` | boolean | `false` | Link tblite and build `TBLitePot`. |
| `with_metatomic` | boolean | `false` | Build the Metatomic potential and engine against torch and metatomic. |
| `with_uma` | boolean | `false` | Build the UMA potential (`UmaPot`) and engine plugin against torch alone, without the metatensor and metatomic packages. Torch is a Python package or a libtorch tree named by `RGPOT_TORCH_ROOT` (`lib`, `include` and a `build-version` file), and without `with_metatomic` the plugin records that library directory as its run path. `with_metatomic` builds the plugin too. The plugin needs `with_rpc`. Neither `UmaPot` nor the plugin is built when `with_python` is true. |
| `with_skala` | boolean | `false` | Build `SkalaPot`, Skala XC through NWChemPot and `libnwchemc`. Needs `with_rpc` or `with_rpc_client_only`. |
| `with_python` | boolean | `false` | Build the pip-installable Python package (`rgpot._core`). |
| `with_fortran_pots` | feature | `auto` | Fortran 2018 kernels in `CppCore/rgpot/fortran` (CuH2, EDIP, LenoskySi, EAMAl, FeHe, WaterH, SWSi and the Tersoff silicon gather). `auto` builds them when a Fortran compiler is found. Independent of the RPC options. |
| `with_highway` | feature | `auto` | Google Highway runtime ISA dispatch for the `rgpot::simd` LJ, Morse, EAM and orthorhombic-fold kernels; the shipped potentials do not call them (see [SIMD](../explanation/simd.md)). `auto` uses libhwy \>= 1.2, or the `highway` wrap when its source tree is already unpacked under `subprojects/`; `enabled` also downloads it. `disabled` keeps the scalar kernels. |
| `with_ipi` | feature | `auto` | i-PI socket server Potential (IPIPot), driver client (IPIDriver) and rgpot-ipi-driver (POSIX sockets). auto is on except on Windows. |
| `with_water` | boolean | `false` | Flexible TIP4P, SPC/E and TIP4P-Pt kernels. Defaults false, matching the eOn with<sub>water</sub> option. |
| `with_eam_table` | boolean | `false` | EAM and Finnis-Sinclair potentials read from LAMMPS funcfl, setfl and eam/fs tables. |
| `with_orca` | boolean | `false` | ORCAPot: ORCA energy and gradient through the orca executable run as a child process (POSIX). The executable is found at run time. |
| `orcac_main` | feature | `disabled` | Tests: build liborcac from the archive in `subprojects/orcac.wrap` and run the orca arm of `makePotential` against it (`PotentialFactoryTest`, `OrcacMainExports`). |
| `qmcpackc_main` | feature | `disabled` | Tests: build libqmcpackc from the archive in `subprojects/qmcpackc.wrap` and run `QMCPot` against it and the stand-in qmcpack executable of the engine (`QMCPotEngineTest`). |
| `with_cbe` | feature | `disabled` | Link `potlibc` and build the CBE (CH5 2008) H + CH4 frontend. potlibc must provide `potlibc_gradient_jet`. |
| `with_lammps` | feature | `auto` | LAMMPS pair<sub>style</sub> rgpot and the lj/cut comparison. Needs the lammps Python module. pair<sub>style</sub> rgpot also needs lammps<sub>src</sub>. |
| `lammps_src` | string | `(empty)` | LAMMPS src directory that contains pair.h, matching the liblammps that will load the plugin. |
| `lammps_exe` | string | `(empty)` | lmp built from lammps<sub>src</sub>. When set, the LAMMPS test also runs pair<sub>style</sub> rgpot. |
| `with_gromacs` | feature | `auto` | GROMACS mdrun -plumed using the RGPOT collective variable. |
| `with_gromacs_dropin` | feature | `disabled` | librgpot<sub>gromacs</sub>, the libcp2k API that GROMACS built with `-DGMX_CP2K=ON` links, so mdrun takes QM/MM energies and forces from any rgpot potential. |
| `gromacs_dropin_gmx` | string | `(empty)` | gmx of a double-precision GROMACS linked against librgpot<sub>gromacs</sub>. Empty looks for gmx<sub>d</sub> on PATH and skips the mdrun tests without it. |
| `with_openmm` | feature | `auto` | OpenMM shifted Lennard-Jones comparison. |
| `with_nblib` | feature | `auto` | GROMACS nblib MD session engine. |
| `nblib_prefix` | string | `(empty)` | Prefix of GROMACS built with the installed nblib API. |
| `nblib_source` | string | `(empty)` | GROMACS source tree of nblib<sub>prefix</sub>, for the TPR session. |
| `nblib_build` | string | `(empty)` | GROMACS build tree of nblib<sub>prefix</sub>, for the TPR session. |
| `with_plumed` | feature | `auto` | PLUMED RGPOT collective variable. |
| `with_long_range` | boolean | `false` | Build the Ewald, PME, dispersion and NLH summands (`CppCore/rgpot/LongRange`). |
| `with_cuda` | boolean | `false` | Compile the long-range CUDA path with nvcc and link cudart. Used only with `with_long_range`. |

Potential libraries are compiled with floating-point contraction off. GCC and Clang take `-ffp-contract=off` when the compiler accepts it. MSVC takes `/fp:precise`. From Visual Studio 2022 on, that mode does not contract by default. Earlier cl defaults `/fp:precise` to `fp_contract(on)` and can contract. The probe does not handle that compiler, where `#pragma fp_contract(off)` or `/fp:strict` turns contraction off. clang-cl takes `/fp:precise` followed by `/clang:-ffp-contract=off`. On clang-cl, `/fp:precise` maps to contraction on, and a driver `-ffp-contract=off` is ignored in either order. `/fp:strict` also turns contraction off and enables strict exceptions, so it is not used. Fortran takes `-ffp-contract=off` when the Fortran compiler accepts it. rgpot<sub>dep</sub>, the installed pkg-config cflags, and the engine adapters take the C and C++ flag. Inline arithmetic in the headers they compile stays unfused. The installed CMake interface passes that flag for C and C++. It passes the Fortran flag only when the Fortran compiler accepted it. Energies and forces then match across ISA baselines. On `x86-64-v3`, GCC's default contraction emits a fused multiply-add. That moves the last bits.

### CMake

Pass a Boolean option as `-DNAME=ON` or `-DNAME=OFF` to `cmake`.

| Option | Type | Default | Description |
|----|----|----|----|
| `RGPOT_RPC_CLIENT_ONLY` | BOOL | OFF | Build only the RPC client bridge. Uses C++17, forces xtensor, Eigen, the cache and the examples off, and forces `RGPOT_PURE_LIB` on. |
| `RGPOT_WITH_RPC` | BOOL | OFF (ON when `RGPOT_RPC_CLIENT_ONLY` is ON) | Build with Cap'n Proto RPC support. |
| `RGPOT_WITH_XTENSOR` | BOOL | OFF | Build with xtensor support. |
| `RGPOT_WITH_EIGEN` | BOOL | OFF | Build with Eigen3 support. |
| `RGPOT_PURE_LIB` | BOOL | ON | When OFF, link fmt. |
| `RGPOT_WITH_CACHE` | BOOL | ON | Build `PotentialCache` against RocksDB. Unlike Meson, the CMake default is ON, so a CMake build without RocksDB needs `-DRGPOT_WITH_CACHE=OFF`. |
| `RGPOT_BUILD_EXAMPLES` | BOOL | ON when rgpot is the top-level project, else OFF | Build the examples. |
| `RGPOT_WITH_HIGHWAY` | BOOL | ON | Google Highway runtime ISA dispatch. |
| `RGPOT_WITH_IPI` | BOOL | ON (OFF on Windows) | i-PI socket server potential and driver client. Enabling it on Windows is a configure error. |
| `RGPOT_WITH_EAM_TABLE` | BOOL | OFF | EAM and Finnis-Sinclair potentials read from LAMMPS tables. |
| `RGPOT_WITH_ORCA` | BOOL | OFF | `ORCAPot`, as Meson's `with_orca`. Enabling it on Windows is a configure error. |
| `RGPOT_WITH_CBE` | BOOL | OFF | Link `potlibc` and build the CBE (CH5 2008) H + CH4 frontend. potlibc must provide `potlibc_gradient_jet`. |
| `RGPOT_WITH_MDI` | BOOL | OFF | Build the optional `rgpot-mdi` compatibility frontend, as Meson's `with_mdi`. It builds `rgpot-core` with cargo and the Cargo feature `mdi`, which Meson does through `with_rust_core`, and needs the official MDI Library at runtime. `rgpot-mdi` and `rgpot-eval` are not built on Windows or with `RGPOT_RPC_CLIENT_ONLY`. The test `mdi_concrete_potentials` runs when python can import `mdi`. |
| `RGPOT_NEIGHBOUR_LIBS` | BOOL | ON | Install the `linkcell` and `minimage` libraries beside `librgpot`, as Meson's `neighbour_libs=auto`. OFF installs neither. |
| `RGPOT_BUILD_TESTS` | BOOL | ON when rgpot is the top-level project, else OFF | Build the tests. |
| `RGPOT_WITH_CP2K` | BOOL | OFF | `CP2KPot`, the `potserv` CP2K backend and `libcp2kc_rgpot` against libcp2k. |
