# Audit/reference mirror of orchestrator build/rust/bridge jobs (not exported as live workflow).
# Live: .github/workflows/ci-orchestrator.yml
let S = import "lib/steps.ncl" in
let P = S.pins in

let meson_build_test =
  S.run_pixi m%"
  %{S.darwin_env_prelude}
  meson setup bbdir \
    ${POTCTL_MESON_EXTRA:-} \
    ${POTCTL_MESON_ARGS:-} \
    -Dwith_tests=True \
    -Dwith_examples=False \
    -Dwith_xtensor=False \
    -Dwith_eigen=False \
    -Dwith_long_range=True \
    -Dwith_rpc=${{ matrix.rpc }} \
    -Dwith_cache=${{ matrix.cache }} \
    -Dpure_lib=False
  meson compile -C bbdir
  meson test -C bbdir --print-errorlogs
  ccache -s
"%
  & {
    name = "Build & Test (Meson)",
    "if" = "${{ matrix.sys == 'meson' }}",
  }
in

let cmake_build_test =
  S.run_pixi m%"
  CMAKE_EXTRA=""
  %{S.darwin_env_prelude}
  if [ "${{ runner.os }}" = "macOS" ]; then
    CMAKE_EXTRA="-DCMAKE_C_COMPILER=/usr/bin/clang -DCMAKE_CXX_COMPILER=/usr/bin/clang++ -DCMAKE_OSX_SYSROOT=${SDKROOT}"
    if [ -n "${CONDA_PREFIX:-}" ]; then
      CMAKE_EXTRA="${CMAKE_EXTRA} -DCMAKE_PREFIX_PATH=${CONDA_PREFIX} -DCMAKE_BUILD_RPATH=${CONDA_PREFIX}/lib -DCMAKE_INSTALL_RPATH=${CONDA_PREFIX}/lib"
    fi
    if [ -n "${FC:-}" ]; then
      CMAKE_EXTRA="${CMAKE_EXTRA} -DCMAKE_Fortran_COMPILER=${FC}"
    fi
  fi
  cmake -S . -B build \
    -DCMAKE_CXX_COMPILER_LAUNCHER=ccache \
    -DCMAKE_C_COMPILER_LAUNCHER=ccache \
    -DCMAKE_BUILD_TYPE=Release \
    -DRGPOT_BUILD_TESTS=True \
    -DRGPOT_BUILD_EXAMPLES=False \
    -DRGPOT_WITH_XTENSOR=OFF \
    -DRGPOT_WITH_EIGEN=OFF \
    -DRGPOT_WITH_RPC=${{ matrix.rpc }} \
    -DRGPOT_WITH_CACHE=${{ matrix.cache }} \
    -DRGPOT_PURE_LIB=OFF \
    $CMAKE_EXTRA
  cmake --build build --parallel "${CMAKE_BUILD_PARALLEL_LEVEL:-$(getconf _NPROCESSORS_ONLN)}"
  ctest --test-dir build --output-on-failure
  ccache -s
"%
  & {
    name = "Build & Test (CMake)",
    "if" = "${{ matrix.sys == 'cmake' }}",
  }
in

let rpc_integration =
  S.run_pixi m%"
  pixi r -e rpctest \
  python tests/rpc_integ.py --server-bin ${{ matrix.sys == 'meson' && 'bbdir/CppCore/potserv' || 'build/potserv' }}
"%
  & {
    name = "RPC Integration Test",
    "if" = "${{ matrix.rpc == 'true' && matrix.sys == 'meson' && matrix.os == 'ubuntu-latest' }}",
  }
in

let static_umbrella_rpc =
  S.run_pixi m%"
  meson setup bbdir-static-rpc \
    --default-library=static \
    -Dwith_rpc=true \
    -Dwith_tests=true
  meson compile -C bbdir-static-rpc
  meson test -C bbdir-static-rpc CxxSoversion --print-errorlogs
"%
  & {
    name = "Static umbrella with RPC plugins",
    "if" = "${{ matrix.rpc == 'true' && matrix.cache == 'false' && matrix.sys == 'meson' && matrix.os == 'ubuntu-latest' }}",
  }
in

let windows_meson_build_test =
  S.run_bash m%"
  set -euo pipefail
  # MSVC lib.exe must win over flang's llvm-ar (see win-flang-msvc.ini).
  export AR=lib
  pixi run -e devbld meson setup bbdir \
    --buildtype=release \
    --native-file %{P.win_flang_msvc_native_file} \
    -Dwith_tests=true \
    -Dwith_examples=false \
    -Dwith_xtensor=false \
    -Dwith_eigen=true \
    -Dwith_rpc=true \
    -Dwith_fortran_pots=enabled \
    -Dwith_cache=false \
    -Dpure_lib=false
  pixi run -e devbld meson compile -C bbdir
  pixi run -e devbld meson test -C bbdir --print-errorlogs
"%
  & { name = "Build & Test (Meson / MSVC + Flang kernels)" }
in

let mingw_options = m%"
    --buildtype=release \
    -Dwith_tests=true \
    -Dwith_examples=false \
    -Dwith_xtensor=false \
    -Dwith_eigen=true \
    -Dwith_rpc=false \
    -Dwith_fortran_pots=enabled \
    -Dwith_cache=false \
    -Dpure_lib=false
"%
in

let mingw_wine_install =
  S.run_bash m%"
  set -euo pipefail
  sudo apt-get update
  sudo apt-get install -y --no-install-recommends \
    g++-mingw-w64-x86-64-posix gfortran-mingw-w64-x86-64-posix \
    wine wine64 cmake ninja-build pipx
  pipx install 'meson>=1.5.2,<2'
  echo "$HOME/.local/bin" >> "$GITHUB_PATH"
  rustup target add x86_64-pc-windows-gnu
"%
  & { name = "Install mingw-w64, wine and the Rust windows-gnu target" }
in

# The script reads the cross file %{P.mingw64_wine_cross_file}.
let mingw_wine_build_test =
  S.run_bash m%"
  ci/gha/mingw_wine_build.sh build-mingw \
    %{mingw_options}
"%
  & { name = "Build and test (tests under wine)" }
in

let msys2_build_test = {
  name = "Build and test",
  shell = "msys2 {0}",
  run = m%"
    set -euo pipefail
    meson setup bbdir \
      %{mingw_options}
    meson compile -C bbdir
    meson test -C bbdir --print-errorlogs
  "%,
}
in

let nodownload_export =
  S.run_bash m%"
  set -euo pipefail
  rm -rf /tmp/rgpot-src
  mkdir -p /tmp/rgpot-src
  git archive HEAD | tar -x -C /tmp/rgpot-src
  # A conda-forge source build sees exactly this: tracked files, no .git, no
  # checked-out wrap subprojects.
  test ! -e /tmp/rgpot-src/.git
"%
  & { name = "Export tracked tree (git archive, no .git)" }
in

let nodownload_build_test =
  S.run_pixi m%"
  cd /tmp/rgpot-src
  meson setup bb \
    --wrap-mode=nodownload \
    -Dwith_tests=true \
    -Dwith_examples=false \
    -Dwith_xtensor=false \
    -Dwith_eigen=false \
    -Dwith_rpc=false \
    -Dwith_cache=false \
    -Dpure_lib=true
  meson compile -C bb
  meson test -C bb --print-errorlogs
"%
  & { name = "Configure + build + test with --wrap-mode=nodownload" }
in

let rust_core_msrv_build_test =
  S.run_pixi m%"
  msrv=$(sed -n 's/^rust-version = "\(.*\)"$/\1/p' Cargo.toml)
  export PATH="${CARGO_HOME:-$HOME/.cargo}/bin:${PATH}"
  rustup toolchain install "${msrv}" --profile minimal
  export RUSTUP_TOOLCHAIN="${msrv}"
  rustc -V | grep -F "rustc ${msrv}."
  uv run --no-project --with pytest pytest -q tests/test_build_rust_core.py
  meson setup bbdir \
    -Dwith_tests=true \
    -Dwith_eam_table=true \
    -Dwith_long_range=true \
    -Dwith_rust_core=true \
    -Dwith_examples=false \
    -Dwith_xtensor=false \
    -Dwith_eigen=false \
    -Dwith_rpc=false \
    -Dwith_cache=false \
    -Dwith_long_range=true \
    -Dpure_lib=true
  meson compile -C bbdir
  meson test -C bbdir --print-errorlogs
"%
  & { name = "Build and test rgpot-core at the workspace rust-version" }
in

let thread_limit_build =
  S.run_pixi m%"
  meson setup bbdir \
    -Dwith_tests=true \
    -Dwith_rust_core=true \
    -Dwith_examples=false \
    -Dwith_xtensor=false \
    -Dwith_eigen=false \
    -Dwith_rpc=false \
    -Dwith_cache=false \
    -Dwith_long_range=true
  meson compile -C bbdir
"%
  & { name = "Build", id = "build" }
in

let thread_limit_test = fun limit =>
  S.run_pixi "meson test -C bbdir --print-errorlogs --logbase limit%{limit}"
  & {
    name = "Test with OMP_THREAD_LIMIT=%{limit}",
    "if" = "${{ !cancelled() && steps.build.outcome == 'success' }}",
    env = { OMP_THREAD_LIMIT = limit },
  }
in

let test_parity_check =
  S.run_pixi_env "mpibld" "bash tools/check_test_parity.sh"
  & { name = "Configure meson and CMake and compare their tests" }
in

let halfshell_fp_pytest =
  S.run_pixi_env "mpibld" "uv run --no-project --with pytest pytest -q tests/test_halfshell_fp_contract.py"
  & { name = "Halfshell contraction checker" }
in

{
  name = "Build Matrix",
  on = S.on_main_pr,
  concurrency = S.concurrency_cancel,
  # build_and_test: no in-tree NWChem; dlopens libnwchemc. Frontend + stub always compile.
  # Suite nwchem energy/grad needs external libnwchemc; stub probe always runs.
  jobs = {
    "ci-tools" = S.job_ci_tools_os_matrix [P.ubuntu, P.macos],
    build_and_test = {
      needs = ["ci-tools"],
      name = "${{ matrix.sys }} / ${{ matrix.os }} [RPC:${{ matrix.rpc }} CACHE:${{ matrix.cache }}]",
      "runs-on" = "${{ matrix.os }}",
      "timeout-minutes" = 30,
      # macOS without the cache builds rgpot-core too, so rgpot_so_exports
      # checks the Mach-O export set.
      env =
        S.ccache_env
        & {
          POTCTL_MESON_ARGS = "${{ matrix.os == 'macos-latest' && matrix.cache == 'false' && '-Dwith_rust_core=true' || '' }}",
        },
      strategy = {
        "fail-fast" = false,
        matrix = {
          os = [P.ubuntu, P.macos],
          sys = ["meson", "cmake"],
          rpc = ["true", "false"],
          cache = ["true", "false"],
        },
      },
      steps =
        [S.checkout_full, S.linkcell_runtime, S.ensure_potctl, S.setup_pixi "devbld rpctest" "devbld", S.ccache_step_matrix_sys]
        @ [meson_build_test, cmake_build_test, rpc_integration, static_umbrella_rpc],
    },
    # Single explicit Windows leg, deliberately NOT folded into the
    # os x sys x rpc x cache matrix above (that would take 16 legs to 24).
    # meson only, MSVC + Flang kernels + Cap'n Proto RPC (WIN32_LEAN_AND_MEAN).
    # Native file forces ar=lib so link.exe accepts flang COFF objects.
    build_windows_meson = {
      name = "meson / windows-2022 [MSVC flang RPC:true CACHE:false]",
      "runs-on" = P.windows,
      "timeout-minutes" = 25,
      steps = [
        S.checkout_minimal,
        S.linkcell_runtime,
        # No activate-environment: vs2022_win-64/vswhere rewrite PATH and
        # setup-pixi refuses non-append activation. Use `pixi run -e devbld`.
        # environments is space-separated (comma forms one invalid name).
        S.setup_pixi "devbld" false,
        S.activate_msvc,
        windows_meson_build_test,
      ],
    },
    # Cross build from Ubuntu with the tests under wine, then a native MSYS2
    # UCRT64 build. Both use GNU ld for librgpot.dll. The cross build links
    # mingw-w64's own fma, which is not fused, and UCRT64 the one of the UCRT.
    build_mingw_wine = {
      name = "meson / ubuntu-24.04 mingw-w64 cross [tests under wine]",
      "runs-on" = P.ubuntu_mingw,
      steps = [S.checkout_minimal, mingw_wine_install, S.linkcell_runtime_for "x86_64-pc-windows-gnu", mingw_wine_build_test],
    },
    build_msys2_ucrt64 = {
      name = "meson / windows-latest MSYS2 UCRT64",
      "runs-on" = P.windows_msys2,
      steps = [
        # The image sets core.autocrlf=true; the .sh tests need LF endings.
        {
          name = "Keep LF line endings",
          shell = "pwsh",
          run = "git config --global core.autocrlf false",
        },
        S.checkout_minimal,
        S.linkcell_runtime,
        {
          uses = P.setup_msys2,
          with = {
            # MSYS2 has no gfortran and no Eigen for MINGW64.
            msystem = "UCRT64",
            update = true,
            install = "git",
            # gcc lists libgomp as optional. -fopenmp still asks ld for
            # -lgomp. The openmp package is LLVM's runtime and does not
            # provide that library.
            # gcc also lists libquadmath as optional. gcc-libs depends on
            # that runtime, and gcc-fortran is already requested here.
            # The static archive itself ships in the gcc package.
            pacboy = "gcc:p gcc-fortran:p gcc-libs:p libgomp:p meson:p ninja:p cmake:p pkgconf:p catch:p eigen3:p rust:p python:p",
          },
        },
        msys2_build_test,
      ],
    },
    # Offline rehearsal for the conda-forge source build: configure, build and
    # test the `git archive` tree with --wrap-mode=nodownload, so the default
    # feature set is proven to need no wrap subproject.
    #
    # Scope: the Fortran pot kernels are in-tree (CppCore/rgpot/fortran), so
    # this job builds them from the archived tree with no wrap involved. The
    # wraps stay unexercised by construction:
    # eigen (with_eigen), xxhash (with_cache), fmt (pure_lib).
    nodownload_rehearsal = {
      name = "offline tarball build (nodownload / ubuntu)",
      "runs-on" = P.ubuntu,
      "timeout-minutes" = 25,
      steps = [
        S.checkout_minimal,
        S.linkcell_runtime,
        S.setup_pixi_default "default",
        nodownload_export,
        nodownload_build_test,
      ],
    },
    # with_rust_core is on, so the rgpot-core archive is built and linked,
    # and the rust core tests run. The build uses rustup's toolchain for the
    # workspace rust-version, not pixi's newer rust.
    build_rust_core_msrv = {
      name = "meson / ubuntu [rust core at MSRV]",
      "runs-on" = P.ubuntu,
      "timeout-minutes" = 25,
      steps = [
        S.checkout_minimal,
        S.linkcell_runtime,
        S.setup_pixi "devbld" "devbld",
        rust_core_msrv_build_test,
      ],
    },
    # Under OMP_THREAD_LIMIT every region gets fewer threads than it asks
    # for. One build, then the suite at a limit of one and of two.
    # with_rust_core is on, so the rgpot-core archive links too.
    thread_limit = {
      name = "meson / ubuntu [OMP_THREAD_LIMIT 1, 2]",
      "runs-on" = P.ubuntu,
      "timeout-minutes" = 30,
      steps = [
        S.checkout_minimal,
        S.linkcell_runtime,
        S.setup_pixi "devbld" "devbld",
        thread_limit_build,
        thread_limit_test "1",
        thread_limit_test "2",
      ],
    },
    # Both build systems configured, not built, for the plain, RPC and
    # cache, and client-only bridge configurations: each one's
    # test_list_parity checks its tests against CppCore/tests/registry.txt,
    # and the two lists must match. mpibld adds the MPI tests.
    # The parity self-check runs first and needs only Python.
    # The pytest covers the contraction-flag spellings before that configure.
    test_parity = {
      name = "meson / cmake [test registry parity]",
      "runs-on" = P.ubuntu,
      "timeout-minutes" = 10,
      steps = [
        S.checkout_minimal,
        {
          name = "Floating-point parity self-check",
          run = "python3 tools/check_fp_parity.py --self-check",
        },
        S.setup_pixi "mpibld" "mpibld",
        halfshell_fp_pytest,
        test_parity_check,
      ],
    },
    rust_tests = {
      needs = ["ci-tools"],
      name = "Rust Core Tests (${{ matrix.os }})",
      "runs-on" = "${{ matrix.os }}",
      "timeout-minutes" = 10,
      strategy = {
        "fail-fast" = false,
        matrix = { os = [P.ubuntu, P.macos] },
      },
      steps = [
        S.checkout_full,
        S.ensure_potctl,
        S.setup_pixi "devbld" "devbld",
        {
          name = "Install cargo-nextest",
          uses = P.install_action,
          with = { tool = "cargo-nextest" },
        },
        { name = "potctl unit tests", run = "cargo test --locked -p potctl" },
        S.run_pixi m%"
          cargo nextest run --locked -p rgpot-core
          cargo nextest run --locked -p rgpot-core --all-features
        "%
        & { name = "Run Rust tests (nextest)" },
        # The test is ignored without the Python mdi package. Python 3.12 has a
        # prebuilt wheel of it.
        S.run_pixi m%"
          uv run --no-project --python 3.12 --with pymdi==1.4.40 \
            cargo nextest run --locked -p rgpot-core --all-features \
            --run-ignored only -E 'test(=mdi_tcp_round_trip)'
        "%
        & {
          name = "Run the MDI round trip against the MDI Library",
          "if" = "runner.os == 'Linux'",
        },
        S.run_pixi m%"
          cargo test --locked --doc -p rgpot-core
        "%
        & { name = "Run Rust doc-tests" },
        # C's char is unsigned on ARM Linux, so code that takes it for i8 fails
        # to compile only there. The pixi Rust has no ARM target, rustup's does.
        S.run_pixi m%"
          export PATH="${CARGO_HOME:-$HOME/.cargo}/bin:${PATH}"
          rustup target add aarch64-unknown-linux-gnu
          cargo check --locked -p rgpot-core --all-features --all-targets \
            --target aarch64-unknown-linux-gnu
        "%
        & {
          name = "Check that rgpot-core compiles for ARM Linux",
          "if" = "runner.os == 'Linux'",
        },
        S.run_pixi "bash tools/check_header_drift.sh"
        & { name = "Check rgpot.h is what cbindgen generates" },
        {
          name = "rgpot-pair contraction stays off",
          "if" = "runner.os == 'Linux' && runner.arch == 'X64'",
          run = "bash ci/check-pair-fp-contract.sh",
        },
      ],
    },
    client_bridge_stress = {
      needs = ["ci-tools"],
      name = "Client Bridge Stress Test (Linux)",
      "runs-on" = P.ubuntu,
      "timeout-minutes" = 15,
      env = {
        CCACHE_DIR = "${{ github.workspace }}/.ccache",
        CCACHE_COMPILERCHECK = "content",
      },
      steps = [
        S.checkout_full,
        S.linkcell_runtime,
        S.ensure_potctl,
        S.setup_pixi "devbld rpctest" "devbld",
        S.ccache_step_matrix_sys,
        S.run_pixi m%"
          echo "--- Building Server (Heavy) ---"
          meson setup bbdir_server \
                -Dwith_rpc=true \
                -Dwith_tests=false \
                -Dwith_examples=false
          meson compile -C bbdir_server
        "%,
        S.run_pixi m%"
          echo "--- Building Client Bridge (Light) ---"
          cmake -S . -B build_client \
                -DCMAKE_CXX_COMPILER_LAUNCHER=ccache \
                -DCMAKE_C_COMPILER_LAUNCHER=ccache \
                -DCMAKE_BUILD_TYPE=Release \
                -DRGPOT_RPC_CLIENT_ONLY=ON \
                -DRGPOT_BUILD_TESTS=ON
          cmake --build build_client --parallel "${CMAKE_BUILD_PARALLEL_LEVEL:-$(getconf _NPROCESSORS_ONLN)}"
        "%,
        S.run_pixi m%"
          echo "--- Starting Server ---"
          ./bbdir_server/CppCore/potserv 12345 LJ &
          SERVER_PID=$!
          sleep 2
          echo "--- Running Client Stress Tests ---"
          ctest --test-dir build_client --output-on-failure
          echo "--- Teardown ---"
          kill $SERVER_PID
        "%,
      ],
    },
  },
}
