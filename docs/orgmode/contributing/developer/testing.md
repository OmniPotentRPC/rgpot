# Testing

## Testing

### C/C++ Tests

``` bash
meson setup bbdir -Dwith_tests=true -Dwith_rpc=true --buildtype=debug
meson compile -C bbdir
meson test -C bbdir --print-errorlogs
```

The `pixi` environments supply all build and test tools. In a manual toolchain outside `pixi`, the top-level Meson configure tests need `ninja`, `pkg-config`, `cmake`, the Python `venv` module, and a Fortran compiler (`gfortran` or `flang`) for `fortran_sw_module_order`. `eigen_subproject_fallback` also needs network access or a populated `subprojects/packagecache` from `meson subprojects download eigen`.

`cmake` works as well. CMake's `RGPOT_WITH_CACHE` defaults to `ON` and needs RocksDB, unlike Meson's `with_cache=false`, so the command below turns it off. [Build options](../../reference/build_options.md) lists every Meson and CMake option.

``` bash
cmake -B build-cmake \
  -DRGPOT_BUILD_TESTS=ON \
  -DRGPOT_BUILD_EXAMPLES=ON \
  -DRGPOT_WITH_RPC=ON \
  -DRGPOT_WITH_CACHE=OFF
cmake --build build-cmake
ctest --test-dir build-cmake --output-on-failure
```

Both register the same tests, except those only meson can run.

#### One test list for meson and CMake

`CppCore/tests/registry.txt` lists every test, one per line: its name, the features that gate it, its kind, and its timeout, suite, working directory, environment and flags. Meson reads the file in `CppCore/meson.build`. CMake reads it in `cmake/RgpotTestRegistry.cmake`. `CppCore/tests/tests.cmake` uses that module to register the tests. A test only meson can run, because it needs an engine, an external program or a meson-only option, keeps its line with the reason CMake leaves it out. The comments at the top of the file give the format and each feature.

A unit test, a Fortran program, a neighbour example, a Python script, or a rerun of a test under other options needs nothing but its line, since both build systems register those kinds in a loop. A custom test is registered by hand in each build system, beside its fixtures, and CMake stops the configuration when it registers a test whose gate does not hold.

Each build has a `test_list_parity` test, which runs `CppCore/tests/check_test_registry.py` against the configured build. It fails when a registered test has no line, when a test whose gate holds is missing, and when a test's options differ from its line. `tools/check_test_parity.sh` configures the plain, the RPC and cache, and the client-only builds with both build systems, without building them. It runs both checks, then compares the features each build system found and the tests each registered. It then passes both `compile_commands.json` files to `tools/check_fp_parity.py`, which fails when a source both build systems compile gets different contraction or fast-math flags from each. It also runs `tools/check_halfshell_fp_contract.py` on each file. That fails unless every source of the `rgpot_halfshell` archive, `Neighbours.cc` among them, is compiled with the contraction-off flag exactly once. The contraction-off flag is `-ffp-contract=off`, or `/clang:-ffp-contract=off` on clang-cl. cl.exe takes `/fp:precise` or `/fp:strict` instead. `/fp:precise` on clang-cl maps to contraction on, so that spelling does not count there, and a compile must still carry the flag exactly once. Both builds omitting the flag compares equal in the parity check and still emits a fused multiply-add. The `test_parity` CI job runs it, and `ci_gate` waits on that job. The `test_parity` job also runs `tests/test_halfshell_fp_contract.py`.

``` bash
python3 CppCore/tests/check_test_registry.py lint
pixi run -e mpibld bash tools/check_test_parity.sh
```

#### Floating-point contraction

`MorsePotTest`, `FastNlistTest`, `ReducedPairTest`, `EAMCellVerletTest`, `StreamParityTest`, `NeighbourLayerTest` and `TersoffSiCTest` compare kernels bit for bit with plain products and sums. The kernels are built with contraction off. `EAMCellVerletTest` calls `rgpot::eam::exp`, the cell-list kernel's exponential, in the direct pair loop. The C library's `exp` can differ from that by one ulp, and the compare is against the kernel. `EamExpEq` checks that exponential on its own: a digest of its result bits, its error against long double, and its distance from the C library's `exp`. The registry gives these tests `fp_contract=off`, so both build systems compile them with `-ffp-contract=off` too, neither side fuses, and the compare stays exact. EMTPotTest builds its triclinic strain maps and the cell volume in the test source. The registry gives that test `fp_contract=off`, so those products stay unfused, the same as the EMT library. EAMCellPotTest builds its triclinic cell rows in the test source. The registry gives that test `fp_contract=off`, so those products stay unfused, the same as the EAM library. A new test of that kind takes the same option. Outside it, the test can pass on x86-64, where the baseline has no fused multiply-add, and miss by an ulp on macOS arm64. To exercise contraction on x86-64, build with Clang at the default debug buildtype. GCC does not fuse at `-O0`, and an optimized build folds the Morse test expressions to constants. LongRangeTest prints the strain-step sweep for diagnosis. Each step's relative error is printed next to the `STRESS_ERROR` line, then the two coarse ratios and the roundoff bound. The 1e-3 to 1e-4 ratio and the 1e-4 to 1e-5 ratio must sit in \[50, 200\]. That window is a factor of two around 100, the square of a tenfold step. The smallest error of the five steps must sit under the roundoff bound, 4.55e-7. The absolute Ewald and SPME tolerances are unchanged.

``` bash
CXX=clang++ meson setup bbfast -Dwith_tests=true \
  -Dcpp_args='-ffp-contract=fast -mfma'
meson compile -C bbfast
meson test -C bbfast --print-errorlogs
```

#### OpenMP teams

The OpenMP runtime may start fewer threads than a region asks for: under `OMP_THREAD_LIMIT`, inside another parallel region, or with dynamic teams. Every region in the library therefore opens in `CppCore/rgpot/Slices.hpp`. A caller cuts its work into slices before the region and keeps one buffer per slice. `forEachSlice` and `forEachSlicePhase` run each slice once on the threads that start, several to a thread on a short team, and the caller adds the buffers in slice order, so the slice count fixes the bits and the team only the speed. A potential takes its slice count from `teamSize(n, from, team)`, which is one below the atoms the `kTeamFrom` of its class asks of the thread count. The one-argument `teamSize(std::size_t)` overload is deprecated and remains exported as a compatibility wrapper forwarding to `teamSize(n, rgpot::kTeamMinAtoms, {})`. From `kTeamMinAtoms`, the least of those counts, it adds its sums atom by atom in index order on any thread count, so neither the slice count nor the team changes its bits. Ranks that wait for each other use `onFullTeam`, which runs them only when each has its own thread; otherwise it returns false and the caller does the same work through `forEachSlice`. No other library file names a thread number or a team size. The test suite fails when an OpenMP pragma, a runtime call, the OpenMP header or the OpenMP macro appears anywhere else in the library sources. That check is `CppCore/tests/test_openmp_confined.py`.

`ThreadTeamTest` requires the one-thread bits from every threaded potential at 1, 2, 3 and 8 threads and under `rgpot::TeamCap` short teams, dynamic teams and nested regions, one atom below and at each atom count in each potential's `kTeamFrom`, and on a system above `rgpot::kTeamMinAtoms` atoms, whose neighbour build opens a team too. Through `rgpot::teamsOpened` it checks that a call opens a region in the potential's own sums exactly when it has at least the atoms `kTeamFrom` asks of its thread count. Neighbour tables must keep the bits of the full team under the same teams. The test suite runs it again under `OMP_THREAD_LIMIT=1` and `OMP_THREAD_LIMIT=2`, and the `thread_limit` CI job runs the whole suite at both limits:

``` bash
OMP_THREAD_LIMIT=1 meson test -C bbdir --print-errorlogs
OMP_THREAD_LIMIT=2 meson test -C bbdir --print-errorlogs
```

`NeighbourLayerTest` folds every pair of a large skewed cell on four threads. On MSVC that fold is the software fused multiply-add, and the walk needs the cores those threads ask for. The registry gives the test `serial`, so it does not run beside the other long OpenMP tests.

`BatchSpreadTest` requires the one-thread bits from a batch of 16 configurations of 4 atoms, for `StillingerWeberSi`, `TersoffSiC` and `LJPot`, at 1, 2 and 4 threads. The two and four thread calls each open one team. A batch that contains `rgpot::kTeamMinAtoms` atoms opens none. Systems between a class floor and `rgpot::kTeamMinAtoms`, for `LJPot` and `StillingerWeberSi`, match serial single evaluations in energy and force bits at 4 threads with `OMP_MAX_ACTIVE_LEVELS` of 1 and of 2. The batch opens one region per system, the same count as those evaluations, so a spread worker does not walk each pair from both atoms.

`TersoffZblBuildTest` requires those bits from Tersoff and ZBL at 1, 2, 4 and 8 threads, below and above `rgpot::kTeamMinAtoms`, on a fresh list, a Verlet reuse and a rebuild.

Under ThreadSanitizer, neither an uninstrumented `libgomp` nor a stock `libomp` annotates OpenMP barriers, so both report false races across sequential regions; an Archer-enabled `libomp` built with ThreadSanitizer support is needed instead of adding suppressions. Under AddressSanitizer and LeakSanitizer, `libomp` retains a known 128-byte process-lifetime allocation in `___kmp_allocate_align`. The OpenMP test binaries compile the suppression from `CppCore/tests/lsan_libomp.hpp`, so only that runtime allocation is suppressed and leak checks remain active for library and test code. The suppression matches function names, so the frames must be symbolized. Under pixi, Ubuntu's `llvm-symbolizer` can fail to start against the pixi library path, which leaves libomp frames as bare `libomp.so` offsets and the 128 bytes unsuppressed. Set `ASAN_SYMBOLIZER_PATH` to `tools/lsan/llvm-symbolizer`, which runs the system symbolizer with `LD_LIBRARY_PATH` cleared. `tools/check_lsan_libomp.sh` uses it by default, leaks 137 bytes from `main` and 53 bytes from inside an OpenMP region on purpose, and fails unless LeakSanitizer reports those two and no libomp allocation.

### Rust Tests

`rust-test-all` enables every feature of `rgpot-core` (`schema`, `profile`, `rpc`, `cache`, `gen-header`). `gen-header` makes the build rewrite `rgpot-core/include/rgpot.h`. A build rewrites the header without failing, so the `rust_tests` job also runs `tools/check_header_drift.sh`, which fails when the rewrite differs from the committed header.

``` bash
pixi r rust-test          # default features only
pixi r rust-test-all      # all features
```

Or directly:

``` bash
cargo nextest run --manifest-path rgpot-core/Cargo.toml
cargo test --doc --manifest-path rgpot-core/Cargo.toml  # doc tests
```

The MDI round trip needs an MDI Library and the Python `mdi` package, so it is ignored by default. The `rust_tests` job runs it on Linux:

``` bash
uv run --no-project --python 3.12 --with pymdi==1.4.40 \
  cargo nextest run -p rgpot-core --all-features \
  --run-ignored only -E 'test(=mdi_tcp_round_trip)'
```

### RPC Integration Tests

The `rpctest` environment includes Python bindings via `pycapnp`. `tests/rpc_integ.py` starts `potserv` with the `CuH2` backend, so the build needs the Fortran potentials (`with_fortran_pots`, `auto` by default).

``` bash
pixi shell -e rpctest
python tests/rpc_integ.py --server-bin ./bbdir/CppCore/potserv
python tests/rpc_integ.py \
  --server-bin ./bbdir/CppCore/potserv \
  --nwchem-smoke \
  --cpmd-smoke
python tests/test_cpmd_params.py
python tests/test_rpc_integ_cpmd.py
```

### NWChem suite (`--suite nwchem`)

The frontend and stub ABI tests build when `with_tests=true` and `with_rpc=true`. `meson test` points `RGPOT_NWCHEM_ENGINE` at the in-tree `libnwchemc_fake_engine.so`. Cases that need a real NWChem SCF `SKIP` unless `NWCHEMC_LIBRARY` or `RGPOT_NWCHEMC_ENGINE` names a real `libnwchemc`. The message ABI test uses a fake `nwchemc_*` shared library and verifies rgpot passes serialized `NWChemParams` bytes through the `dlopen` boundary.

``` bash
meson setup bbdir -Dwith_tests=true -Dwith_rpc=true
meson compile -C bbdir
meson test -C bbdir --suite nwchem --print-errorlogs
```

See `CppCore/rgpot/NWChemPot/README.md`; the engine (`libnwchemc`) is built by the split [nwchemc](https://github.com/OmniPotentRPC/nwchemc) project, not by rgpot.

### CPMD suite (`--suite cpmd`)

The frontend and stub ABI tests build when `with_tests=true` and `with_rpc=true`. The CPMD frontend loads a split `libcpmdc` engine at runtime via `CPMDC_LIBRARY`, `RGPOT_CPMDC_ENGINE`, or `RGPOT_CPMD_ENGINE`. Configure-only Python smokes use `PotentialConfig.cpmd` and do not require a live engine.

``` bash
meson setup bbdir -Dwith_tests=true -Dwith_rpc=true
meson compile -C bbdir
meson test -C bbdir --suite cpmd --print-errorlogs
pixi run -e rpctest python tests/rpc_integ.py --server-bin ./bbdir/CppCore/potserv --cpmd-smoke
```

See `CppCore/rgpot/CPMDPot/README.md`; the engine (`libcpmdc`) is built by the split [cpmdc](https://github.com/OmniPotentRPC/cpmdc) project, not by rgpot.

### Link and runtime checks

`.lychee.toml` skips the ORCA DOIs `10.1002/wcms.1606`, `10.1002/wcms.70019`, `10.1002/wcms.81` and `10.1063/5.0004608`. `doi.org` redirects each one to a Wiley or AIP page, and that page answers a non-browser client with 403. The Wine leftover check in `ci/gha/test_wine_wrapper.py` matches program names. A harness command that merely contains the letters `ping` is not a leftover. The suite runs once, on the first signal prologue. `tests/python/test_ase_contract.py` and `tests/python/test_qsc.py` ask the per-atom call for stress. On CPython 3.14 the parallel run can abort on a data race inside `clear_gen_frame` at `Python/ceval.c` line 1953, the write `frame->previous = NULL`, against `PyFrame_GetBack`, which reads that pointer. Both sides are CPython. `.github/workflows/py-tsan.yml` appends `race_top:clear_gen_frame` when the interpreter is 3.14. `race_top` matches a race whose top frame is that function. The suppression names `clear_gen_frame` only, so a race whose top frame is in rgpot is still reported. `tests/python/test_ase_orca_box.py` expects the padded open-box side. The ThreadSanitizer pytest step in `.github/workflows/py-tsan.yml` runs the exit trap that was already set after it removes its temporary directory. `ci/gha/wine_wrapper.sh` unloads `winedbg`, so a Wine page fault ends the test instead of holding it until the timeout. The lazy-connection check in `CppCore/tests/BridgeStressTest.cc` uses a closed loopback port.
