_fs = import('fs')
_rev_env = run_command(
    'sh',
    '-c',
    'printf %s "$RGPOT_SOURCE_REVISION"',
    check: false,
).stdout().strip()
_build_revision = _rev_env
_git = find_program('git', required: false)
if _build_revision == '' and _git.found()
    _rev_git = run_command(
        _git,
        '-C',
        meson.project_source_root(),
        'rev-parse',
        '--short=12',
        'HEAD',
        check: false,
    )
    if _rev_git.returncode() == 0
        _build_revision = _rev_git.stdout().strip()
    endif
endif
_build_identity_args = [
    '-DRGPOT_BUILD_VERSION="@0@"'.format(meson.project_version()),
    '-DRGPOT_BUILD_REVISION="@0@"'.format(_build_revision),
]
if _fs.read('rgpot/rpc/Potentials.capnp').contains('buildVersion')
    _build_identity_args += ['-DRGPOT_SCHEMA_HAS_BUILD_IDENTITY']
endif
_args += _build_identity_args

# tests/registry.txt lists every test with the features that enable it;
# cmake/RgpotTestRegistry.cmake reads the same file. The unit, fortran,
# nlist, py and rerun entries this build enables land in _rt_tests and are
# registered in loops below. _rt_kw holds each entry's test() options. The
# custom entries' gates are checked by test_list_parity, which also takes
# the features only known later (see the end of meson.build).
_rt_atoms = {
    'tests': get_option('with_tests'),
    'examples': get_option('with_examples'),
    'core': not get_option('with_rpc_client_only'),
    'client': get_option('with_rpc_client_only'),
    'rpc': rpc_enabled,
    'fortran': has_fortran,
    'cache': get_option('with_cache'),
    'ipi': has_ipi and not get_option('with_rpc_client_only'),
    'eam_table': has_eam_table,
    'orca': has_orca,
    'eigen': has_eigen,
    'xtensor': has_xtensor,
    'posix': host_system != 'windows',
    'linux': host_system == 'linux',
    'python': find_program('python3', required: false).found(),
    'water': has_water,
    'tblite': has_tblite,
    'dxtb': has_dxtb,
    'dftd3': has_dftd3,
    'dftd4': has_dftd4,
    'long_range': has_long_range,
    'metatomic': has_metatomic,
    'uma': has_uma,
    'rust_core': get_option('with_rust_core'),
    'mdi': mdi_enabled,
    'pymdi': has_pymdi,
}
# Flipped only in the block that registers rgpot_so_exports. The registry
# feature of the same name is this value.
rgpot_registers_so_exports = false
_rt_tests = []
_rt_kw = {}
_tsan_supp = meson.project_source_root() / 'CppCore' / 'tests' / 'tsan.supp'
_sanitize = get_option('b_sanitize')
_timeout_scale = 1
if 'thread' in _sanitize
    _timeout_scale = 8
elif _sanitize != 'none'
    _timeout_scale = 3
endif
_tsan_options = run_command(
    'sh',
    '-c',
    'printf %s "$TSAN_OPTIONS"',
    check: false,
).stdout()
if _tsan_options != ''
    _tsan_options += ':'
endif
_tsan_options += 'suppressions=' + _tsan_supp
foreach _line : _fs.read('tests/registry.txt').split('\n')
    _line = _line.strip()
    if _line == '' or _line.startswith('#') or _line.startswith('@')
        continue
    endif
    _fields = _line.split('|')
    _name = _fields[0].strip()
    _words = _fields[2].strip().split()
    _kind = _words[0]
    _positional = []
    _unfused = false
    _workdir = _kind == 'unit' ? '.' : ''
    _env = {}
    _kw = {}
    _first = true
    foreach _word : _words
        if _first
            _first = false
        elif _word.startswith('timeout=')
            _kw += {'timeout': _word.substring(8).to_int() * _timeout_scale}
        elif _word.startswith('suite=')
            _kw += {'suite': _word.substring(6)}
        elif _word.startswith('workdir=')
            _workdir = _word.substring(8)
        elif _word.startswith('env=')
            _pair = _word.substring(4).split('=')
            _env += {_pair[0]: _pair[1]}
        elif _word == 'serial'
            _kw += {'is_parallel': false}
        elif _word == 'coverage_serial'
            # Ordinary builds stay parallel. Instrumentation is what makes
            # these registrations saturate one another's cores.
            _kw += {'is_parallel': not get_option('b_coverage')}
        elif _word == 'should_fail'
            _kw += {'should_fail': true}
        elif _word == 'fp_contract=off'
            _unfused = true
        else
            _positional += [_word]
        endif
    endforeach
    if _workdir == '.'
        _kw += {'workdir': meson.project_source_root()}
    elif _workdir != ''
        _kw += {'workdir': meson.project_source_root() / _workdir}
    endif
    if 'thread' in _sanitize and _kind != 'custom'
        _env += {'TSAN_OPTIONS': _tsan_options}
    endif
    if _env.keys().length() > 0
        _kw += {'env': _env}
    endif
    _rt_kw += {_name: _kw}
    if _kind != 'custom'
        _on = true
        foreach _clause : _fields[1].strip().split()
            _any = false
            foreach _atom : _clause.split(',')
                _any = _any or _rt_atoms[_atom]
            endforeach
            _on = _on and _any
        endforeach
        if _on
            _rt_tests += [[_name, _kind, _positional, _unfused]]
        endif
    endif
endforeach

if get_option('with_cache') and not get_option('with_rpc_client_only')
    rocksdb_dep = dependency('rocksdb')
    _deps += rocksdb_dep
    _deps += subproject('xxhash', default_options: ['cli=false']).get_variable(
        'xxhash_dep',
    )
    _args += ['-DRGPOT_HAS_CACHE=TRUE']
    _rgpot_srcs += files('rgpot/PotentialCache.cc')
endif

# RGPOT_API (rgpot/rgpot_api.h) exports the C ABI from code built with
# RGPOT_BUILDING: the library archives and the tests that link them.
# A consumer gets these arguments without it, and imports from the DLL.
rgpot_api_args = []
if get_option('default_library') == 'static'
    rgpot_api_args += ['-DRGPOT_STATIC']
endif
rgpot_consumer_args = _args + rgpot_api_args
_args += ['-DRGPOT_BUILDING']

# ELF soversion of librgpot. The single assignment is kCxxSoversion in
# rgpot/abi/CxxLayout.hpp, next to the C++ layout stamp. A layout edit
# that bumps the constant moves every build system's SONAME with it.
_cxx_layout_hpp = _fs.read('rgpot/abi/CxxLayout.hpp')
_cxx_so_parts = _cxx_layout_hpp.split('kCxxSoversion = ')
if _cxx_so_parts.length() != 2
    error(
        'CxxLayout.hpp must contain exactly one "kCxxSoversion = " assignment',
    )
endif
rgpot_cxx_soversion = _cxx_so_parts[1].split(';')[0].strip()

# Calculator groups split MPI_COMM_WORLD and broadcast results between
# groups. librgpot itself never links MPI: the MPI side is librgpot_mpi,
# which CalculatorGroup.cc loads with dlopen when a host asks for groups
# (calculator_mpi_abi.h). Without it a process is one group of one rank.
_mpi_dep = dependency('mpi', language: 'cpp', required: get_option('with_mpi'))
_dl_dep = meson.get_compiler('cpp').find_library('dl', required: false)
_deps += _dl_dep
_rgpot_srcs += files('rgpot/CalculatorGroup.cc', 'rgpot/KeptExit.cc')
rgpot_mpi_lib = disabler()
rgpot_mpi_dep = disabler()
if _mpi_dep.found()
    rgpot_mpi_lib = shared_library(
        'rgpot_mpi',
        files('rgpot/CalculatorGroupMpi.cc'),
        dependencies: [_mpi_dep],
        include_directories: include_directories('.'),
        gnu_symbol_visibility: 'hidden',
        version: meson.project_version(),
        # Own SONAME. RGPOT_MPI_ABI_VERSION is still 1, and 3.4.0 did not
        # ship this library, so librgpot_mpi.so.3 does not name two layouts.
        # The loader opens RGPOT_MPI_LIBRARY_NAME, which is that filename.
        soversion: '3',
        install: not meson.is_subproject(),
    )
    # Hosts never need to link this: librgpot finds it next to itself.
    # Tests and hosts that want it loaded up front link it.
    rgpot_mpi_dep = declare_dependency(
        link_with: rgpot_mpi_lib,
        dependencies: [_mpi_dep],
        compile_args: ['-DRGPOT_HAS_MPI'],
    )
endif
_rgpot_srcs += files('rgpot/PotHelpers.cc')
_rgpot_srcs += files('rgpot/units.cc')
_rgpot_srcs += files('rgpot/SumPot/SumPot.cc')
_rgpot_srcs += files('rgpot/D2Pot/D2CpmdPot.cc', 'rgpot/D2Pot/D2Pot.cc')
_rgpot_srcs += files('rgpot/abi/CxxLayout.cc')
_rgpot_srcs += files('rgpot/detail/EngineNote.cc')
_rgpot_srcs += files('rgpot/simd/dispatch.cc', 'rgpot/simd/scalar_kernels.cc')
if have_highway
    _rgpot_srcs += files('rgpot/simd/hwy_kernels.cc')
endif
# Product-sums in MinimumImage go through rgpot::simd::mul_add. Contraction
# stays off so a multiply that is not written as mul_add is not fused, and
# the folded bits match on scalar, SSE, AVX2, AVX-512 and NEON.
# exact_fma_hw is a separate object: the ISA variants below recompile
# MinimumImage.cpp with -mno-fma and still need this hardware definition.
# exp.cc is compiled once, here: the fixed-sequence exp bits must not depend
# on contraction, and ExpFixedEq links this archive alone.
# clang-cl maps /fp:precise to -ffp-contract=on.
# Meson's ClangClCompiler.has_arguments adds -Werror=unknown-argument
# (Meson 1.10 and 1.12), so the probe drops the bare flag and
# clang-cl got only /fp:precise, which leaves cc1 at -ffp-contract=on.
# /clang:-ffp-contract=off is placed after /fp:precise. It is one driver
# argument, and cc1 then sees -ffp-contract=off without the strict
# exceptions of /fp:strict. checked: 'require' fails configure when
# clang-cl rejects the override. MSVC from Visual Studio 2022 on does
# not contract under /fp:precise by default. Earlier cl defaults
# /fp:precise to fp_contract(on) and can contract. The probe does not
# handle that compiler, where #pragma fp_contract(off) or /fp:strict
# turns contraction off. GCC and Clang take -ffp-contract=off.
if cppc.get_id() == 'clang-cl'
    _fp_contract_off = cppc.get_supported_arguments(
        ['/fp:precise', '/clang:-ffp-contract=off'],
        checked: 'require',
    )
else
    _fp_contract_off = cppc.get_supported_arguments(
        ['-ffp-contract=off', '/fp:precise'],
    )
endif
# C kernels use the C compiler's probe. A flag the C driver rejects is
# dropped, the same way the C++ probe drops a flag g++ rejects.
if cc.get_id() == 'clang-cl'
    _fp_contract_off_c = cc.get_supported_arguments(
        ['/fp:precise', '/clang:-ffp-contract=off'],
        checked: 'require',
    )
else
    _fp_contract_off_c = cc.get_supported_arguments(
        ['-ffp-contract=off', '/fp:precise'],
    )
endif
# rgpot_consumer_args is captured above, before this probe exists.
# Consumers compile rgpot headers in their own translation units. The
# cutoff shifts in LJPot and MorsePot are products in those headers, and
# they stay unfused, the same as the potential libraries. A dependency's
# compile_args are handed to every language. The Fortran kernels probe
# -ffp-contract=off on the Fortran compiler and pass that themselves.
rgpot_consumer_args += _fp_contract_off
_c99_args = cc.get_supported_arguments(['-std=gnu99'])
# Lets GCC if-convert the exp clamps and use sqrtpd: neither flag changes a
# computed value (no errno from sqrt, no FP traps assumed), and the vector
# loops then run the scalar body's operations lane by lane. GCC's -O2 cost
# model (very-cheap) refuses loops that need an epilogue, so the dynamic
# model is asked for here too.
_vector_loops = cppc.get_supported_arguments(
    [
        '-fno-trapping-math',
        '-fno-math-errno',
        '-ftree-vectorize',
        '-fvect-cost-model=dynamic',
    ],
)
# target("fma"), target("avx2") and target_clones emit ifunc resolvers.
# ThreadSanitizer instruments the resolver, which then calls
# __tsan_func_entry through the PLT while RTLD_NOW is still binding it,
# and the extension segfaults on load. These units keep the resolvers
# (the bits match the baseline), so the instrumentation stays off them.
# clones.hpp drops target_clones only when the unit itself is instrumented.
_no_tsan_ifunc = []
if 'thread' in get_option('b_sanitize')
    _no_tsan_ifunc = ['-fno-sanitize=thread']
endif
rgpot_exact_fma = static_library(
    'rgpot_exact_fma',
    files('rgpot/simd/exact_fma_hw.cc', 'rgpot/simd/exp.cc'),
    include_directories: _incdirs,
    cpp_args: _args + _fp_contract_off + _vector_loops + _no_tsan_ifunc,
    pic: true,
    install: false,
)
rgpot_minimage = static_library(
    'rgpot_minimage',
    files('rgpot/nlist/MinimumImage.cpp'),
    include_directories: _incdirs,
    cpp_args: _args + _fp_contract_off + _no_tsan_ifunc,
    pic: true,
    install: false,
)
# threadsRequested, teamsOpened, teamSize, teamFor and countTeam live in
# Slices.cc. Keeping the object inside rgpot_halfshell satisfies
# --no-undefined links that take halfshell without rgpot_core, while
# rgpot_core links rgpot_halfshell instead of compiling a second copy.
#
# Every OpenMP target takes rgpot_openmp_deps. A static library hands the
# link arguments of its dependencies to whatever links it, so a static
# librgpot would put -fopenmp on every consumer's link line. Outside a
# shared build the targets therefore compile with the OpenMP flag and link
# the runtime library by name, which is what the compiler driver adds to a
# link that carries the flag.
#
# The runtime is the one the driver selects, not one picked from a list: Clang
# links libomp, or libgomp under -fopenmp=libgomp, and objects compiled for
# one do not link against the other. The driver's own link line names the
# library (-lomp, -lgomp, -liomp5) and the directories it searches for it, so
# the library comes from there and has to define that runtime's entry point.
# When it cannot be found and checked, the targets keep the OpenMP flag, and
# configure says so.
#
# use_openmp=false never looks for OpenMP: rgpot_openmp is a dependency that
# was not found, so every target above and below compiles without the
# OpenMP flag, the _OPENMP regions of Slices.hpp run serially, and neither
# librgpot nor a consumer of rgpot_dep gets the flag or the runtime.
#
# Classic MSVC's /openmp flag links vcomp, which has no
# omp_set_max_active_levels. When the toolchain prefix already has
# conda-forge's redistributable libomp.dll, compile with /openmp:llvm and
# link that import library. The search never walks a Visual Studio tree:
# libomp140 is not redistributable. Without that prefix runtime the
# targets keep /openmp. /NODEFAULTLIB is not a link argument of the static
# archives: flang treats a / flag as a source file. C++ links add it
# themselves so the embedded defaultlib cannot select vcomp or another
# libomp.lib.
_prefix_libomp = false
_prefix_libomp_lib = ''
_msvc_nodefault = []
if get_option('use_openmp') and cppc.get_id() == 'msvc' and host_machine.system() == 'windows'
    _py = find_program('python3', 'python', required: false)
    if _py.found()
        _probe = run_command(
            _py,
            files('../cmake/msvc_prefix_libomp.py'),
            check: false,
        )
        if _probe.returncode() == 0
            _prefix_libomp_lib = _probe.stdout().strip()
        endif
    endif
    if _prefix_libomp_lib != '' and cppc.has_argument('/openmp:llvm')
        _prefix_libomp = true
        rgpot_openmp = declare_dependency(
            compile_args: ['/openmp:llvm'],
            # A path, not /openmp:llvm. link.exe rejects that flag, and
            # flang would treat it as a source file.
            link_args: [_prefix_libomp_lib],
        )
        _msvc_nodefault = [
            declare_dependency(
                link_args: [
                    '/NODEFAULTLIB:vcomp',
                    '/NODEFAULTLIB:vcompd',
                    '/NODEFAULTLIB:libomp',
                ],
            ),
        ]
        message(
            'rgpot: MSVC OpenMP runtime is prefix libomp @0@'.format(
                _prefix_libomp_lib,
            ),
        )
    endif
endif
if get_option('use_openmp') and not _prefix_libomp
    rgpot_openmp = dependency('openmp', language: 'cpp', required: false)
    if cppc.get_id() == 'msvc' and rgpot_openmp.found()
        message('rgpot: MSVC OpenMP runtime is vcomp (/openmp)')
    endif
elif not get_option('use_openmp')
    rgpot_openmp = dependency('', required: false)
endif
rgpot_openmp_deps = []
rgpot_openmp_runtime_deps = []
if rgpot_openmp.found()
    rgpot_openmp_deps = [rgpot_openmp]
    if _prefix_libomp and get_option('default_library') != 'shared'
        rgpot_openmp_runtime_deps = [
            declare_dependency(link_args: [_prefix_libomp_lib]),
        ] + _msvc_nodefault
        rgpot_openmp_deps = [
            rgpot_openmp.partial_dependency(
                compile_args: true,
                includes: true,
            ),
            declare_dependency(link_args: [_prefix_libomp_lib]),
        ]
    elif get_option('default_library') != 'shared' and cppc.get_argument_syntax() != 'msvc'
        _omp_tokens = []
        _omp_flag = cppc.first_supported_argument(
            ['-fopenmp', '-qopenmp', '-openmp'],
        )
        if _omp_flag.length() > 0
            _omp_probe = run_command(
                cppc.cmd_array(),
                _omp_flag,
                '-###',
                '-x',
                'c++',
                files('rgpot/Slices.cc'),
                '-o',
                'rgpot_openmp_probe',
                check: false,
            )
            if _omp_probe.returncode() == 0
                _omp_tokens = (
                    _omp_probe.stdout() + ' ' + _omp_probe.stderr()
                ).split()
            endif
        endif
        _omp_entry_points = {
            'omp': '__kmpc_fork_call',
            'iomp5': '__kmpc_fork_call',
            'gomp': 'GOMP_parallel',
        }
        _omp_name = ''
        _omp_dirs = []
        foreach _tok : _omp_tokens
            _arg = _tok.strip('"\'')
            if _arg.startswith('-L') and _arg != '-L'
                _omp_dirs += [_arg.substring(2)]
            elif _arg.startswith('-l') and _omp_name == ''
                if _omp_entry_points.has_key(_arg.substring(2))
                    _omp_name = _arg.substring(2)
                endif
            endif
        endforeach
        _omp_lib = []
        if _omp_name != ''
            _omp_found = cppc.find_library(
                _omp_name,
                dirs: _omp_dirs,
                required: false,
            )
            _omp_entry = _omp_entry_points[_omp_name]
            if _omp_found.found() and cppc.links(
                'extern "C" int @0@(void); int main() { void *volatile p = (void *)&@0@; return p == 0; }'.format(
                    _omp_entry,
                ),
                dependencies: _omp_found,
                name: 'OpenMP runtime lib@0@ defines @1@'.format(
                    _omp_name,
                    _omp_entry,
                ),
            )
                _omp_lib = [_omp_found]
            endif
        endif
        if _omp_lib.length() > 0
            rgpot_openmp_runtime_deps = _omp_lib
            rgpot_openmp_deps = [
                rgpot_openmp.partial_dependency(
                    compile_args: true,
                    includes: true,
                ),
            ] + _omp_lib
        else
            rgpot_openmp_runtime_deps = [
                rgpot_openmp.partial_dependency(link_args: true),
            ]
            message(
                'OpenMP runtime of @0@ not found or not usable: a static librgpot links consumers with the OpenMP flag'.format(
                    cppc.get_id(),
                ),
            )
        endif
    endif
endif
rgpot_slices = static_library(
    'rgpot_slices',
    files('rgpot/Slices.cc'),
    include_directories: _incdirs,
    cpp_args: _args + _fp_contract_off,
    dependencies: rgpot_openmp_deps,
    pic: true,
    install: false,
)
# The neighbour search reads its candidate pairs from linkcell, which
# librgpot loads at run time (rgpot/nlist/Linkcell.hpp). The build needs
# the declarations only: no linkcell library and no Rust toolchain. The
# header is linkcell's include/linkcell.h at the commit
# third_party/linkcell/PIN names.
linkcell_headers_dep = declare_dependency(
    include_directories: include_directories('../third_party/linkcell'),
)
# The minimum-image wraps (rgpot/nlist/Minimage.hpp) take minimage the
# same way: its include/minimage.h at the commit third_party/minimage/PIN
# names, and the library at run time.
minimage_headers_dep = declare_dependency(
    include_directories: include_directories('../third_party/minimage'),
)
# GPRPot calls gpridge through its C interface: the header gpridge_c.h at
# the commit third_party/gpridge/PIN names, and the library at run time.
gpridge_headers_dep = declare_dependency(
    include_directories: include_directories('../third_party/gpridge'),
)
# Where the install puts librgpot, or its DLL, and the two libraries it
# loads. A program that holds the loader itself (potserv, or a consumer of
# a static librgpot) sits in another directory and looks here last.
_rgpot_runtime_dir = get_option(host_system == 'windows' ? 'bindir' : 'libdir')
_rgpot_loader_args = []
if not meson.is_subproject()
    _rgpot_loader_args = [
        '-DRGPOT_INSTALL_LIBDIR="@0@/"'.format(
            get_option('prefix') / _rgpot_runtime_dir,
        ),
    ]
endif
# Same contraction flag as the other numerical libraries. Plain _args
# leaves these sources free to fuse, and GCC at -O3 -march=x86-64-v3
# then emits vfmadd from NeighbourList.cc and Neighbours.cc.
rgpot_halfshell = static_library(
    'rgpot_halfshell',
    files(
        'rgpot/nlist/LinkcellClient.cc',
        'rgpot/nlist/MinimageClient.cc',
        'rgpot/nlist/MinimageWrap.cc',
        'rgpot/nlist/NeighbourList.cc',
        'rgpot/nlist/Neighbours.cc',
    ),
    include_directories: _incdirs,
    cpp_args: _args + _fp_contract_off + _rgpot_loader_args,
    dependencies: rgpot_openmp_deps + [
        linkcell_headers_dep,
        minimage_headers_dep,
        _dl_dep,
    ],
    link_whole: [rgpot_slices],
    link_with: [rgpot_minimage, rgpot_exact_fma],
    pic: true,
    install: false,
)

# Cap'n Proto schema + NWChem/CPMD frontends need libcapnp (ptlrpc). Only pull
# them in when RPC is on (server or client-only); lean -Dwith_rpc=false builds
# (xtb/tblite/metatomic CI) must not require pkg-config 'capnp-rpc'.
_rpc_stack = rpc_enabled or get_option('with_rpc_client_only')
# The vendored schema: rgconf's potential.capnp and the common.capnp it
# imports, compiled, installed and served as they are (see rgpot/rpc/schema.pin).
rgpot_schema_files = files(
    'rgpot/rpc/Potentials.capnp',
    'rgpot/rpc/common.capnp',
)
rgpot_schema = rgpot_schema_files[0]
_metatomic_build_rpath = ''
if _rpc_stack
    subdir('rgpot/rpc')
    # Potential frontends, not the RPC bridge. Contraction stays off so
    # energies match across ISA baselines. rgpot_consumer_args carries the
    # same flag for engines and installed consumers.
    _args_before_pots = _args
    _args += _fp_contract_off
    # The frontends call showEngineMessage. A client-only build has no core
    # archive to take it from, so each of its frontends carries it.
    _engine_note_srcs = []
    if get_option('with_rpc_client_only')
        _engine_note_srcs += files('rgpot/detail/EngineNote.cc')
    endif
    subdir('rgpot/NWChemPot')  # 'nwchempot' frontend + no-op ABI stub
    subdir('rgpot/CPMDPot')  # 'cpmdpot' frontend + no-op ABI stub
    if has_cp2k
        subdir('rgpot/CP2KPot')
    endif
    _args = _args_before_pots
endif

# Wine loads libgomp as a DLL. Its destructor runs from
# DLL_PROCESS_DETACH, after ExitProcess has ended every other thread.
# A team shrink has already told the extra threads to detach and
# return, and one of them can still be holding the winpthreads
# thread-list mutex. In-process wine test executables link libgomp.a
# instead, and mingw_omp_join.cc joins those threads before main
# returns. An executable that loads a DLL which imports libgomp-1.dll
# does not take this dependency: a second runtime would not see
# pthread_detach inside that DLL. Native builds and the other cross
# files leave the property unset, so the dependency is empty.
mingw_omp_join_dep = declare_dependency()
if meson.get_external_property('rgpot_join_omp_before_exit', false)
    _omp_join = static_library(
        'mingw_omp_join',
        files('tests/mingw_omp_join.cc'),
        include_directories: _incdirs + ['.'],
        cpp_args: ['-fopenmp'],
        install: false,
    )
    # One -Wl group. The driver lifts a bare -lgomp out of the
    # static switch and the spec adds another after it, which
    # pulls libgomp-1.dll back in. The threads that library
    # creates never see the wraps below.
    mingw_omp_join_dep = declare_dependency(
        link_whole: _omp_join,
        link_args: [
            '-Wl,--wrap=main,--wrap=pthread_create,--wrap=pthread_detach,-Bstatic,-lgomp,-Bdynamic',
        ],
    )
endif

# ------------------------ Main library
if not get_option('with_rpc_client_only')
    # The two libraries librgpot loads, when the build has them. The
    # loader tests depend on the copies, so a test rebuild creates them.
    _beside_copies = []
    # RGPOT_WITH_HIGHWAY stays on this archive. The installed dependency
    # does not pass it on, so a consumer's own Highway headers are untouched.
    # Product-sums in the simd sources are explicit. Contraction stays off
    # in this archive so a multiply that is not written as mul_add is not fused.
    _deps += dependency('threads')
    _deps_sans_openmp = _deps
    _deps += rgpot_openmp_deps
    _rgpot_srcs += files(
        'rgpot/plugin/PluginBridge.cc',
        'rgpot/plugin/PluginRegistry.cc',
        'rgpot/plugin/builtins/lj_plugin.cpp',
    )
    _core_args = _args + _fp_contract_off
    if have_highway
        _core_args += ['-DRGPOT_WITH_HIGHWAY']
    endif
    _core_deps = _deps
    if have_highway
        _core_deps += highway_dep
    endif
    rgpot_core = static_library(
        'rgpot_core',
        sources: _rgpot_srcs,
        dependencies: _core_deps,
        cpp_args: _core_args,
        include_directories: _incdirs,
        link_whole: [rgpot_minimage, rgpot_exact_fma],
        link_with: [rgpot_halfshell],
        pic: true,
        install: false,
    )

    # Snapshot before the core link-dep: the umbrella library link_wholes
    # rgpot_core explicitly and must not also pull it through link_with.
    _deps_sans_core = _deps
    _deps += declare_dependency(link_with: rgpot_core)

    # Implemented rgpotentials. Contraction off for every library in this
    # block, including potential_factory. Restored before the umbrella
    # and the tests. The generic engines add the flag back, because they
    # construct the inline cutoff shifts.
    _args_before_pots = _args
    _args += _fp_contract_off
    # The short-cell image units of the pair kernels. An unoptimised build
    # compiles them at optimisation 3, because a debug server still runs
    # the bridge stress test. Every other optimisation level is kept.
    _images_override = []
    if get_option('optimization') in ['0', 'g']
        _images_override = ['optimization=3']
    endif
    subdir('rgpot/LennardJones')  # 'lennard_jones': LJPot + LJClusterPot
    rgpotentials = [lennard_jones, rgpot_halfshell]

    subdir('rgpot/Morse')  # 'morse'
    rgpotentials += [morse]

    subdir('rgpot/Models')
    rgpotentials += [model_pots]

    if has_cbe
        subdir('rgpot/CBEPot')
        rgpotentials += [cbe_pot]
    endif

    subdir('rgpot/Gupta')  # 'gupta'
    rgpotentials += [gupta]

    subdir('rgpot/StillingerWeber')  # 'sw_si': 1985 Stillinger-Weber silicon
    rgpotentials += [sw_si]

    subdir('rgpot/Tersoff')  # 'tersoff_sic': 1989 Tersoff Si-C
    rgpotentials += [tersoff_sic]

    subdir('rgpot/MEAM')  # 'meam': Baskes MEAM and Lee-Baskes 2NN MEAM
    rgpotentials += [meam]

    if has_orca
        subdir('rgpot/ORCAPot')  # 'orca_pot': child-process ORCA frontend
        rgpotentials += [orca_pot]
    endif

    subdir('rgpot/EMT')  # 'asap_emt'
    rgpotentials += [asap_emt]

    subdir('rgpot/EAM')  # 'eam_cell'
    rgpotentials += [eam_cell]

    if has_eam_table
        subdir('rgpot/EAMTable')  # 'eam_table'
        rgpotentials += [eam_table]
    endif

    if has_water
        subdir('rgpot/Water')  # 'water_pots'
        rgpotentials += [water_pots]
    endif

    subdir('rgpot/ZBL')  # 'zbl'
    rgpotentials += [zbl]

    subdir('rgpot/Buckingham')  # 'buckingham'
    rgpotentials += [buckingham]

    subdir('rgpot/Born')  # 'born'
    rgpotentials += [born]

    subdir('rgpot/Mie')  # 'mie'
    rgpotentials += [mie]

    if has_ipi
        subdir('rgpot/IPIPot')  # 'ipi'
        rgpotentials += [ipi]
    endif

    # Sutton-Chen. Own directory so a Stillinger-Weber or Tersoff
    # series can land beside it.
    subdir('rgpot/SuttonChen')  # 'sutton_chen'
    rgpotentials += [sutton_chen]

    subdir('rgpot/QSC')  # 'qsc'
    rgpotentials += [qsc]

    # Unshifted cluster pairs. Separate from LJCluster, which is shifted.
    subdir('rgpot/ReducedPair')  # 'reduced_pair'
    rgpotentials += [reduced_pair]

    # Pure dlopen consumer of split mopacc (no Cap'n Proto, no OpenMOPAC embed).
    subdir('rgpot/MOPACPot')  # 'mopacpot'
    rgpotentials += [mopacpot]

    # Pure dlopen consumer of the split orcac shim (liborcac).
    subdir('rgpot/ORCACPot')  # 'orcacpot'
    rgpotentials += [orcacpot]

    # Pure dlopen consumer of libgpridge.
    subdir('rgpot/GPRPot')  # 'gprpot'
    rgpotentials += [gprpot]

    subdir('rgpot/ExternalPot')  # lammps / gromacs / openmm constructors
    rgpotentials += [external_pot]

    subdir('rgpot/CuH2')  # 'cuh2': slab-geometry helpers
    rgpotentials += [cuh2]

    # On Darwin these hold the private-external kernel object and the C++
    # faces. Elsewhere they stay empty and the archives are link_wholed.
    _fortran_private = []
    _fortran_pot_objects = []
    if has_fortran
        subdir('rgpot/fortran')  # Fortran 2018 pot kernels + C entry points
        if host_system == 'darwin'
            # gfortran leaves bind(c) procedures at default visibility, and
            # ld64 rejects exclude-libs. Partial-link the kernel archives
            # into this object. The export check reads the static archive,
            # so an export list on the final link would not change it.
            # ld -r turns private externals into local symbols unless
            # -keep_private_externs is passed; FortranPots.cc calls the
            # bind(c) names from another object and needs them to stay
            # private external. One -arch, taken from the host cpu. A
            # universal binary is a second build, not a second -arch here.
            # libvesin_fortran.a is not an input: vesin_f_dep is unused,
            # and no kernel source uses the vesin module. The C vesin
            # objects enter through vesin_dep. exclude-libs names the
            # Fortran archive on ELF in case that changes.
            if (
                meson.is_cross_build()
                or host_machine.cpu_family() != build_machine.cpu_family()
            )
                error(
                    'Darwin Fortran private link does not support cross or universal builds (' + 'host cpu ' + host_machine.cpu_family() + ', build cpu ' + build_machine.cpu_family() + ')',
                )
            endif
            _darwin_arch = {'x86_64': 'x86_64', 'aarch64': 'arm64'}.get(
                host_machine.cpu_family(),
                '',
            )
            if _darwin_arch == ''
                error(
                    'Darwin Fortran private link has no -arch for cpu ' + host_machine.cpu_family(),
                )
            endif
            _fortran_private = [
                custom_target(
                    'rgpot_fortran_private',
                    input: [fortran_kernels, rgpot_sw_lib, rgpot_sw_capi_lib],
                    output: 'rgpot_fortran_private.o',
                    command: [
                        find_program('python3'),
                        meson.project_source_root() / 'scripts' / 'darwin_fortran_private_object.py',
                        '--arch',
                        _darwin_arch,
                        '--cc',
                        cppc.cmd_array(),
                        '--',
                        '@OUTPUT@',
                        '@INPUT@',
                    ],
                ),
            ]
            _fortran_pot_objects = [
                fortran_pots.extract_all_objects(recursive: false),
            ]
            _fortran_hide_args = []
        else
            rgpotentials += [fortran_pots, fortran_kernels]
            # The kernel archive's symbols (module symbols and the bind(c)
            # entries) stay local to librgpot: only the C++ faces above are
            # part of the library's interface.
            # vesin's Fortran interface is an implementation detail of the
            # kernels and is hidden with them.
            _fortran_hide_args = cppc.get_supported_link_arguments(
                [
                    '-Wl,--exclude-libs,librgpot_fortran_kernels.a',
                    '-Wl,--exclude-libs,librgpot_sw_lib.a',
                    '-Wl,--exclude-libs,librgpot_sw_capi_lib.a',
                    '-Wl,--exclude-libs,libvesin_fortran.a',
                ],
            )
        endif
    endif

    # XTBDlopen frontend always (no libxtb). Linked pot + engine when has_xtb.
    subdir('rgpot/XTBPot')
    _linkto += [xtb_dlopen]
    if has_xtb
        rgpotentials += [xtbpot]
    endif

    if has_dxtb
        subdir('rgpot/DxtbPot')
    endif

    if has_xckernel
        subdir('rgpot/XcKernel')  # in-process XcKernel, not a Potential
        rgpotentials += [xckernel]
    endif

    if has_tblite
        subdir('rgpot/TBLitePot')  # 'tblitepot'
        rgpotentials += [tblitepot]
    endif

    if has_dftd3
        subdir('rgpot/D3Pot')  # 'd3pot'
        rgpotentials += [d3pot]
    endif

    if has_dftd4
        subdir('rgpot/D4Pot')  # 'd4pot'
        rgpotentials += [d4pot]
    endif

    if has_long_range
        subdir('rgpot/LongRange')  # 'lr_phys'
        rgpotentials += [lr_phys]
    endif

    if has_expr
        subdir('rgpot/ExprPot')  # 'exprpot'
        rgpotentials += [exprpot]
    endif

    # MetatomicDlopen frontend always (no torch). Engine/fat pot when has_metatomic.
    subdir('rgpot/MetatomicPot')
    if has_metatomic
        _metatomic_build_rpath = _engine_build_rpath
    endif
    _linkto += [metatomic_dlopen]
    # Fat MetatomicPot NEEDs torch. Folding it into the umbrella makes
    # `import rgpot` (LJ / dlopen) require libtorch — the pip contract is
    # numpy-only until `rgpot[metatomic]`. The wheel still *builds* the
    # engine plugin (has_metatomic); it is dlopen'd, not linked.
    if has_metatomic and not get_option('with_python')
        rgpotentials += [metatomicpot]
    endif
    if has_uma and not get_option('with_python')
        subdir('rgpot/UmaPot')
        rgpotentials += [uma]
    endif

    if _rpc_stack
        rgpotentials += [nwchempot]
        rgpotentials += [cpmdpot]
        if has_qmc
            # Pure dlopen consumer of the split qmcpackc engine.
            subdir('rgpot/QMCPot')  # 'qmc_pot'
            rgpotentials += [qmc_pot]
        endif
        if has_cp2k
            rgpotentials += [cp2kpot]
        endif
        if has_skala
            subdir('rgpot/SkalaPot')
            rgpotentials += [skala]
        endif
    endif

    # makePotential: one entry point from a PotentialConfig to a potential.
    # It reads the generated schema, so it ships with the RPC stack, and
    # builds the engine-library arms through EnginePot.
    if _rpc_stack
        potential_factory = static_library(
            'potential_factory',
            files('rgpot/EnginePot/EnginePot.cc', 'rgpot/PotentialFactory.cc'),
            dependencies: _deps + [ptlrpc_hdr_dep, external_pot_dl],
            cpp_args: _args,
            include_directories: _incdirs,
            pic: true,
            install: false,
        )
        rgpotentials += [potential_factory]
    endif
    _args = _args_before_pots

    _linkto += rgpotentials

    # Create the umbrella library: every pot and the core ship inside one
    # versioned SONAME. link_whole keeps all symbols even where nothing in
    # librgpot itself references them (consumers do).
    # The Fortran runtime enters here, once, rather than through the
    # convenience archives.
    rgpot_deps = _deps_sans_core + fortran_rt_deps + _msvc_nodefault
    _rpc_whole = []
    if _rpc_stack
        # link_whole, not link_with: the RPC entry points are called by
        # consumers rather than by librgpot itself.
        rgpot_deps += [ptlrpc_hdr_dep]
        _rpc_whole += [ptlrpc]
    endif
    _rgpot_link_args = []
    if has_fortran
        _rgpot_link_args += _fortran_hide_args
    endif
    # The bundled dispersion libraries stay local too: another copy in the same
    # process, such as tblite's, exports the same module symbols.
    # ld64 rejects exclude-libs, so a Darwin build still exports them.
    _dftd_hide_args = []
    if has_dftd3 or has_dftd4
        foreach _dftd_lib : [
            's-dftd3',
            'dftd4',
            'multicharge',
            'mctc-lib',
            'toml-f',
            'jonquil',
        ]
            _dftd_hide_args += cppc.get_supported_link_arguments(
                '-Wl,--exclude-libs,lib@0@.a'.format(_dftd_lib),
            )
        endforeach
    endif
    _rgpot_link_args += _dftd_hide_args
    # The Rust archive's public object (meson.build). The archive is on the
    # link line of the other targets only, through rgpot_core_deps;
    # rgpot_so_exports fails if the umbrella has a member of it.
    _rgpot_core_obj = rgpot_core_public_obj
    _rgpot_srcs = []
    _rgpot_cpp_args = _args
    if host_system == 'windows'
        # MSVC omits the import library when a DLL exports no symbols.
        _rgpot_srcs += files('rgpot/win_export.cc')
        _rgpot_cpp_args += [
            '-DMESON_PROJECT_VERSION="@0@"'.format(meson.project_version()),
        ]
    endif
    # A loadable plugin cannot embed a static umbrella: that would give it a
    # private Neighbours generation counter. Every build of the umbrella also
    # builds the engines/ plugins, so a static build also builds a shared
    # umbrella for them, while normal consumers continue to link the
    # requested static library.
    _needs_plugin_umbrella = (
        get_option('default_library') == 'static'
        and host_system != 'windows'
    )
    if _needs_plugin_umbrella
        _rgpot_both = both_libraries(
            'rgpot',
            _rgpot_srcs + _rgpot_core_obj + _fortran_private,
            objects: _fortran_pot_objects,
            dependencies: rgpot_deps,
            cpp_args: _rgpot_cpp_args,
            link_args: _rgpot_link_args,
            build_rpath: _metatomic_build_rpath,
            include_directories: _incdirs,
            link_whole: [rgpot_core] + _linkto + _rpc_whole,
            version: meson.project_version(),
            soversion: rgpot_cxx_soversion,
            install: not meson.is_subproject(),
        )
        rgpot = _rgpot_both.get_static_lib()
        rgpot_plugin_umbrella = _rgpot_both.get_shared_lib()
    else
        rgpot = library(
            'rgpot',
            _rgpot_srcs + _rgpot_core_obj + _fortran_private,
            objects: _fortran_pot_objects,
            dependencies: rgpot_deps,
            cpp_args: _rgpot_cpp_args,
            link_args: _rgpot_link_args,
            build_rpath: _metatomic_build_rpath,
            include_directories: _incdirs,
            link_whole: [rgpot_core] + _linkto + _rpc_whole,
            version: meson.project_version(),
            soversion: rgpot_cxx_soversion,
            install: not meson.is_subproject(),
        )
        rgpot_plugin_umbrella = rgpot
    endif

    # Outside the link_whole above, where the names of the private object
    # would be there twice. The programs that link the archives need them.
    if has_fortran and host_system == 'darwin'
        _linkto += [fortran_pots, fortran_kernels]
    endif

    # The loaders open liblinkcell and libminimage from the directory of
    # the librgpot that was loaded, so each library is put there in the
    # build tree and in the prefix. The library is the file its variable
    # names. With no variable, neighbour_libs decides whether the commit
    # third_party/<name>/PIN names is built with cargo. python/ copies the
    # same targets into the wheel.
    _beside_py = find_program('python3', required: true)
    _beside_scripts = meson.project_source_root() / 'scripts'
    _beside_opt = get_option('neighbour_libs')
    _beside_libs = [
        ['RGPOT_LINKCELL_LIBRARY', 'linkcell'],
        ['RGPOT_MINIMAGE_LIBRARY', 'minimage'],
    ]
    foreach _beside : _beside_libs
        _beside_env = _beside[0]
        _beside_stem = _beside[1]
        if host_system == 'windows'
            _beside_name = _beside_stem + '.dll'
        elif host_system == 'darwin'
            _beside_name = 'lib' + _beside_stem + '.dylib'
        else
            _beside_name = 'lib' + _beside_stem + '.so'
        endif
        # The linkcell and minimage build scripts prefix the library
        # with Z: only when uname -s is Linux and the target matches
        # *windows*. That windows-target match is necessary for the
        # prefix and not sufficient: uname -s must also be Linux. Wine
        # maps Z: to the POSIX root by default, and files() resolves
        # the path on the machine running Meson. host_library_path.py
        # rewrites a path only when native_windows is false, the path
        # is longer than two characters, and the path starts with Z:
        # or z:. native_windows defaults to os.name == nt. An MSYS2
        # MSYS Python reports posix on Windows, so the rewrite would
        # run there too, though there / is the MSYS2 root and not the
        # Z: drive. When os.name is nt the path is left alone.
        _beside_probe = run_command(
            _beside_py,
            _beside_scripts / 'host_library_path.py',
            _beside_env,
            check: false,
        )
        if _beside_probe.returncode() != 0
            error(
                'reading ' + _beside_env + ' failed: ' + _beside_probe.stderr(),
            )
        endif
        _beside_path = _beside_probe.stdout().strip()
        _beside_input = []
        _beside_command = []
        if _beside_path != ''
            # The library is an input, so a change to it renews the copy.
            _beside_input = files(_beside_path)
            _beside_command = [
                _beside_py,
                '-c',
                'import shutil, sys; shutil.copyfile(sys.argv[1], sys.argv[2])',
                '@INPUT@',
                '@OUTPUT@',
            ]
        elif not _beside_opt.disabled()
            _beside_work = meson.current_build_dir() / 'neighbour-libs'
            if meson.is_subproject()
                _beside_why = 'rgpot is a subproject'
            elif get_option('wrap_mode') == 'nodownload'
                _beside_why = 'wrap_mode is nodownload'
            elif meson.is_cross_build() and rust_target == ''
                _beside_why = 'the cross file names no rust_target'
            else
                _beside_ready = run_command(
                    _beside_py,
                    _beside_scripts / 'neighbour_libs.py',
                    'prepare',
                    _beside_stem,
                    _beside_work,
                    rust_target,
                    check: false,
                )
                _beside_why = _beside_ready.stdout().strip()
                if _beside_ready.returncode() != 0 and _beside_why == ''
                    _beside_why = _beside_ready.stderr().strip()
                endif
            endif
            if _beside_why == ''
                message(_beside_name + ': built with cargo at the pinned commit')
                _beside_input = files(
                    '../third_party' / _beside_stem / 'PIN',
                    '../ci/gha/build-' + _beside_stem + '.sh',
                    '../scripts/neighbour_libs.py',
                )
                _beside_command = [
                    _beside_py,
                    _beside_scripts / 'neighbour_libs.py',
                    'build',
                    _beside_stem,
                    _beside_work,
                    '@OUTPUT@',
                    rust_target,
                ]
            elif _beside_opt.enabled()
                error('cannot build ' + _beside_name + ': ' + _beside_why)
            elif not meson.is_subproject()
                warning(
                    _beside_name + ' is not installed: ' + _beside_why + '. A periodic potential stops with an error until ' + _beside_env + ' names the library.',
                )
            endif
        endif
        if _beside_command.length() > 0
            # The wheel leaves this installed copy out (pyproject.toml) and
            # takes the one python/meson.build installs.
            _beside_copies += [
                custom_target(
                    'rgpot_beside_' + _beside_stem,
                    input: _beside_input,
                    output: _beside_name,
                    command: _beside_command,
                    depends: rgpot,
                    build_by_default: true,
                    console: _beside_path == '',
                    install: not meson.is_subproject() and not _beside_opt.disabled(),
                    install_dir: _rgpot_runtime_dir,
                    install_mode: 'rwxr-xr-x',
                    install_tag: 'runtime',
                ),
            ]
        endif
    endforeach

    if get_option('with_tests') and get_option('with_rust_core')
        stress_reject_c_test = executable(
            'stress_reject_c_test',
            meson.project_source_root() / 'rgpot-core/tests/c/stress_reject.c',
            meson.project_source_root() / 'rgpot-core/tests/c/stress_reject_lj.cc',
            include_directories: _incdirs,
            link_with: rgpot,
            # A static librgpot leaves the C ABI of the crate to the archive.
            dependencies: (
                get_option('default_library') == 'static' ? rgpot_core_deps : []
            ) + rgpot_deps,
        )
        test(
            'StressRejectCTest',
            stress_reject_c_test,
            suite: 'stress',
            timeout: 30,
        )
    endif

    # The rgpot_* exports of the umbrella: 80 from the C++ side (two
    # Muller-Brown entry points, three collinear LEPS entry points, 22 MD
    # session entry points, rgpot_lammpc_potential, rgpot_minimage_wrap,
    # rgpot_minimage_nearest and rgpot_meam_energy_forces among them), plus
    # the public C ABI of rgpot-core when the public object above is linked:
    # 134 in all, 142 with rpc. No other name of the Rust archive is exported.
    if (
        get_option('with_rust_core')
        and host_machine.system() in ['linux', 'darwin']
    )
        # scripts/ lives at the repository root. This file is in
        # CppCore, so a bare scripts/ path would miss the files.
        _so_export_args = [
            meson.project_source_root() / 'scripts' / 'check_rgpot_exports.py',
            rgpot.full_path(),
            rgpot_rust_target[0].full_path(),
        ]
        if _rgpot_core_obj.length() > 0
            _so_export_args += ['--public']
        endif
        _so_export_args += [
            meson.project_source_root() / 'scripts' / 'abi_core_baseline.txt',
        ]
        if rpc_enabled
            _so_export_args += [
                meson.project_source_root() / 'scripts' / 'abi_core_rpc_baseline.txt',
            ]
        endif
        rgpot_registers_so_exports = true
        test(
            'rgpot_so_exports',
            find_program('python3'),
            args: _so_export_args,
            depends: [rgpot, rgpot_rust_target],
            timeout: 30,
        )
    endif

    if has_fortran
        # Plugin anneal dlopens this as RGPOT_CUH2_LIBRARY. Link the shared
        # umbrella instead of embedding the neighbour implementation again,
        # so every process uses one Neighbours generation counter.
        _cuh2_exports = {}
        if host_system == 'windows' and cppc.get_argument_syntax() == 'msvc' and get_option(
            'default_library',
        ) != 'static'
            _cuh2_exports = {'vs_module_defs': 'rgpot/fortran/rgpot_cuh2.def'}
        elif host_system == 'darwin'
            # The names of the Windows .def file, as in the CMake build.
            _cuh2_names = []
            foreach _name : _fs.read('rgpot/fortran/rgpot_cuh2.def').split()
                if _name.startswith('rgpot_')
                    _cuh2_names += '-Wl,-exported_symbol,_' + _name
                endif
            endforeach
            _cuh2_exports = {'link_args': _cuh2_names}
        endif
        rgpot_cuh2 = shared_library(
            'rgpot_cuh2',
            rgpot_cuh2_sources,
            link_with: rgpot_plugin_umbrella,
            # C++ is the link language so Meson does not add the Fortran
            # runtime. fortran_rt_deps is the same search the umbrella uses
            # for _gfortran_* and the flang equivalents.
            link_language: 'cpp',
            dependencies: _fortran_nlist_omp_link + fortran_rt_deps,
            fortran_args: _cuh2_plugin_args,
            install: not meson.is_subproject(),
            install_rpath: _rgpot_lib_rpath,
            gnu_symbol_visibility: 'default',
            kwargs: _cuh2_exports,
        )
    endif

    # Generic rgpot_engine_* plugins (engine_c_abi.h) for the backends that
    # have no tensor runtime: one shared table over PotentialBase
    # (rgpot/engine/EngineTable.cc) and a small backend file each. The UMA,
    # Metatomic and XTB engines add the same table to their own libraries.
    if _rpc_stack and host_system != 'windows'
        _engine_common = [
            engine_abi_stamp_source,
            files('rgpot/engine/EngineTable.cc'),
        ]
        # EngineTable.cc is the ABI adapter. ClassicalEngine.cc constructs
        # LJPot and MorsePot, whose cutoff shifts are inline and stay
        # unfused. The test engine_stub compiles EngineTable.cc with the
        # same flag so the two build systems agree.
        _engine_args = _args + _fp_contract_off + [
            '-DRGPOT_ENGINE_BUILD',
            '-DRGPOT_ENGINE_PROJECT_VERSION="@0@"'.format(
                meson.project_version(),
            ),
        ]
        # Fortran water-H calls rgpot_minimage_wrap and rgpot_minimage_nearest,
        # which librgpot exports.
        _engine_deps = _deps_sans_core + [
            capnp_rpc_dep,
            ptlrpc_dep,
        ] + fortran_rt_deps
        _classical_whole = [lennard_jones, morse, zbl, qsc, model_pots]
        if has_cbe
            _classical_whole += [cbe_pot]
        endif
        if has_water
            _classical_whole += [water_pots]
        endif
        if has_fortran
            if host_system == 'darwin'
                # The kernel definitions already sit in rgpot as private
                # externals. link_whole of the raw archives would define
                # the same names again. The C++ faces are objects so their
                # static registration is not dropped from a static rgpot.
                _classical_whole += [cuh2]
            else
                _classical_whole += [cuh2, fortran_pots, fortran_kernels]
            endif
        endif
        classical_engine = shared_library(
            'classical_engine',
            [_engine_common, files('rgpot/engine/ClassicalEngine.cc')] + _fortran_private,
            objects: _fortran_pot_objects,
            dependencies: _engine_deps,
            link_with: [rgpot_plugin_umbrella],
            link_whole: _classical_whole,
            cpp_args: _engine_args,
            include_directories: _incdirs,
            gnu_symbol_visibility: 'default',
            install: not meson.is_subproject(),
            install_rpath: _rgpot_lib_rpath,
        )
        _composite_whole = [lennard_jones, morse, zbl, cpmdpot]
        if has_dftd4
            _composite_whole += [d4pot]
        endif
        composite_engine = shared_library(
            'composite_engine',
            [_engine_common, files('rgpot/engine/CompositeEngine.cc')],
            dependencies: _engine_deps + [cpmd_dl_dep],
            link_with: [rgpot_plugin_umbrella],
            link_whole: _composite_whole,
            cpp_args: _engine_args,
            link_args: _dftd_hide_args,
            include_directories: _incdirs,
            gnu_symbol_visibility: 'default',
            install: not meson.is_subproject(),
            install_rpath: _rgpot_lib_rpath,
        )
        mopac_engine = shared_library(
            'mopac_engine',
            [_engine_common, files('rgpot/engine/MopacEngine.cc')],
            dependencies: _engine_deps + [mopac_dl_dep],
            link_with: [rgpot_plugin_umbrella],
            link_whole: [mopacpot],
            cpp_args: _engine_args,
            include_directories: _incdirs,
            gnu_symbol_visibility: 'default',
            install: not meson.is_subproject(),
            install_rpath: _rgpot_lib_rpath,
        )
        nwchem_engine = shared_library(
            'nwchem_engine',
            [_engine_common, files('rgpot/engine/NWChemEngine.cc')],
            dependencies: _engine_deps + [nwchem_dl_dep],
            link_with: [rgpot_plugin_umbrella],
            link_whole: [nwchempot],
            cpp_args: _engine_args,
            include_directories: _incdirs,
            gnu_symbol_visibility: 'default',
            install: not meson.is_subproject(),
            install_rpath: _rgpot_lib_rpath,
            # NWChem keeps MPI and Fortran runtime state; a dlclose of the engine
            # must not unmap it.
            link_args: meson.get_compiler('cpp').get_supported_link_arguments(
                ['-Wl,-z,nodelete'],
            ),
        )
        _cpmd_dl = dependency('dl', required: false)
        if not _cpmd_dl.found()
            _cpmd_dl = meson.get_compiler('cpp').find_library(
                'dl',
                required: false,
            )
        endif
        cpmd_engine = shared_library(
            'cpmd_engine',
            [_engine_common, files('rgpot/engine/CpmdEngine.cc')],
            dependencies: _engine_deps + [_cpmd_dl],
            link_with: [rgpot],
            link_whole: [cpmdpot],
            cpp_args: _engine_args,
            include_directories: _incdirs,
            gnu_symbol_visibility: 'default',
            install: not meson.is_subproject(),
        )
        gpr_model_engine = shared_library(
            'gpr_model_engine',
            [_engine_common, files('rgpot/engine/GprModelEngine.cc')],
            dependencies: _engine_deps + [mopac_dl_dep],
            link_with: [rgpot],
            link_whole: [gprpot],
            cpp_args: _engine_args,
            include_directories: _incdirs,
            gnu_symbol_visibility: 'default',
            install: not meson.is_subproject(),
            install_rpath: _rgpot_lib_rpath,
        )
        if has_skala
            skala_engine = shared_library(
                'skala_engine',
                [_engine_common, files('rgpot/engine/SkalaEngine.cc')],
                dependencies: _engine_deps + [nwchem_dl_dep],
                link_with: [rgpot_plugin_umbrella],
                link_whole: [nwchempot, skala],
                cpp_args: _engine_args,
                include_directories: _incdirs,
                gnu_symbol_visibility: 'default',
                install: not meson.is_subproject(),
                install_rpath: _rgpot_lib_rpath,
                # NWChem keeps MPI and Fortran runtime state; a dlclose of the
                # engine must not unmap it.
                link_args: meson.get_compiler('cpp').get_supported_link_arguments(
                    ['-Wl,-z,nodelete'],
                ),
            )
        endif
    endif

    # Subproject consumers (eOn's wrap fallback) take the umbrella through
    # this variable; pkg-config consumers get the same surface from
    # rgpot.pc.
    _rgpot_consumer_deps = rgpot_core_deps + _deps_sans_core + fortran_rt_deps
    if _rpc_stack
        _rgpot_consumer_deps += [ptlrpc_hdr_dep]
    endif
    # rgpot_dep hands the OpenMP dependency on, so its consumer compiles
    # and links with the OpenMP flag. rgpot_dep_no_openmp does not. librgpot
    # keeps its teams: they open in its own objects, and the templates in
    # Slices.hpp run serially in a translation unit without _OPENMP. A
    # shared librgpot records the runtime as NEEDED. A static one carries
    # the runtime by name in rgpot_openmp_deps.
    _rgpot_openmp_consumer = rgpot_openmp.found() ? [rgpot_openmp] + _msvc_nodefault : []
    rgpot_dep = declare_dependency(
        link_with: rgpot,
        dependencies: _rgpot_consumer_deps + _rgpot_openmp_consumer,
        include_directories: _incdirs,
        compile_args: rgpot_consumer_args,
    )
    # The same list built from the dependencies taken before OpenMP joined
    # _deps, so nothing has to be told apart by name afterwards. A static
    # librgpot still needs the runtime library on the consumer's link line.
    _rgpot_consumer_deps_no_openmp = rgpot_core_deps + _deps_sans_openmp + fortran_rt_deps + rgpot_openmp_runtime_deps
    if _rpc_stack
        _rgpot_consumer_deps_no_openmp += [ptlrpc_hdr_dep]
    endif
    rgpot_dep_no_openmp = declare_dependency(
        link_with: rgpot,
        dependencies: _rgpot_consumer_deps_no_openmp,
        include_directories: _incdirs,
        compile_args: rgpot_consumer_args,
    )

    # The Fortran kernels must stay invisible outside librgpot: an
    # exported legacy name is how two potentials used to bind to the same
    # symbol.
    if has_fortran and host_system == 'linux' and get_option('with_tests')
        test(
            'FortranSymbolAudit',
            find_program('../scripts/audit_fortran_symbols.sh'),
            args: [rgpot.full_path()],
            depends: [rgpot],
        )
        # A procedure-local static is shared by every thread, so two
        # instances failing at once would share it.
        test(
            'FortranStaticAudit',
            find_program('../scripts/audit_fortran_statics.sh'),
            args: [fortran_kernels, rgpot_sw_lib, rgpot_sw_capi_lib],
        )
    endif
    # librgpot must not pull libmpi into a host: the MPI side is dlopen'd.
    if get_option('with_tests') and host_system == 'linux'
        test(
            'CoreLinksNoMpi',
            find_program('../scripts/check_no_mpi_needed.sh'),
            args: [rgpot.full_path()],
            depends: [rgpot],
        )
    endif
    # nm/readelf ELF dump; same host gate as FortranSymbolAudit.
    if get_option('with_tests') and host_system != 'windows'
        test(
            'ExprLeptonSymbols',
            find_program('../scripts/check_lepton_symbols.sh'),
            args: [rgpot.full_path(), has_expr ? 'present' : 'absent'],
            depends: [rgpot],
            kwargs: _rt_kw['ExprLeptonSymbols'],
        )
    endif
endif

# librgpot and its archives are declared: what follows links the Rust core.
_deps = rgpot_core_deps + _deps

# Client-only (eOn with_rgpot): thin dlopen frontends without fat link deps.
# XTB always; metatomic only when torch/metatomic are available to build the
# engine, whose optional libmetatomic_engine.so holds torch.
if get_option('with_rpc_client_only')
    _args_before_pots = _args
    _args += _fp_contract_off
    subdir('rgpot/XTBPot')
    _linkto += [xtb_dlopen]
    if has_metatomic
        subdir('rgpot/MetatomicPot')
        _metatomic_build_rpath = _engine_build_rpath
    endif
    _args = _args_before_pots
endif

# ------------------------ Server
if rpc_enabled and not get_option('with_rpc_client_only')
    server = executable(
        'potserv',
        ['rgpot/rpc/server.cpp'],
        link_with: [ptlrpc, _linkto],
        dependencies: _deps + [
            capnp_rpc_dep,
            ptlrpc_hdr_dep,
        ] + _mta_engine_deps + fortran_rt_deps,
        cpp_args: _args,
        build_rpath: _metatomic_build_rpath,
        include_directories: _incdirs,
        link_language: 'cpp',
        install: not meson.is_subproject(),
    )
    if _mpi_dep.found()
        mpi_server = executable(
            'potserv_mpi',
            ['rgpot/rpc/server.cpp'],
            link_with: [ptlrpc, _linkto],
            dependencies: _deps + [
                capnp_rpc_dep,
                ptlrpc_hdr_dep,
                _mpi_dep,
            ] + _mta_engine_deps + fortran_rt_deps,
            cpp_args: _args + ['-DRGPOT_POTSERV_MPI'],
            build_rpath: _metatomic_build_rpath,
            include_directories: _incdirs,
            link_language: 'cpp',
            install: not meson.is_subproject(),
        )
        nwchem_mpi_force_host = executable(
            'nwchem_mpi_force_host',
            ['tools/nwchem_mpi_force_host.cc'],
            link_with: [ptlrpc, _linkto],
            dependencies: _deps + [ptlrpc_hdr_dep, _mpi_dep] + fortran_rt_deps,
            cpp_args: _args,
            build_rpath: _metatomic_build_rpath,
            include_directories: _incdirs,
            install: not meson.is_subproject(),
        )
    endif
endif

# ------------------------ Examples
# Each example only builds when its required dependencies are present.

if get_option('with_examples') and not get_option('with_rpc_client_only')
    example_array = []
    if has_fortran
        example_array += [
            ['CallCuH2Pot', 'cuh2_call', 'call_cuh2.cc', ''],
        ]
    endif
    if has_eigen
        example_array += [
            ['EigenCallLJPot', 'ljpot_call_eig', 'eigen_call_ljpot.cc', ''],
        ]
        if has_fortran
            example_array += [
                ['EigenCallCuH2Pot', 'cuh2_call_eig', 'eigen_call_cuh2.cc', ''],
            ]
        endif
    endif
    if has_xtensor and has_fortran
        example_array += [
            ['XtCallCuH2Pot', 'cuh2_call_xt', 'xt_call_cuh2.cc', ''],
        ]
    endif
    if has_expr
        example_array += [
            ['CallExprPot', 'exprpot_call', 'call_exprpot.cc', ''],
        ]
    endif
    # Not a meson test: scripts/time_lj_rgpot_vs_pyeonclient.py drives this.
    executable(
        'time_lj_force',
        sources: ['examples/time_lj_force.cc'],
        dependencies: _deps + fortran_rt_deps,
        link_with: _linkto,
        cpp_args: _args,
    )
    # Not a meson test: scripts/bench_pair_scaling.sh drives this.
    executable(
        'time_pair_scaling',
        sources: ['examples/time_pair_scaling.cc'],
        dependencies: _deps + fortran_rt_deps,
        link_with: _linkto,
        cpp_args: _args,
    )
    executable(
        'time_sutton_chen',
        sources: ['examples/time_sutton_chen.cc'],
        dependencies: _deps + fortran_rt_deps,
        link_with: _linkto,
        cpp_args: _args,
    )
    executable(
        'time_reduced_lj',
        sources: ['examples/time_reduced_lj.cc'],
        dependencies: _deps + fortran_rt_deps,
        link_with: _linkto,
        cpp_args: _args + _fp_contract_off,
    )
    executable(
        'relax_sutton_chen',
        sources: ['examples/relax_sutton_chen.cc'],
        dependencies: _deps + fortran_rt_deps,
        link_with: _linkto,
        cpp_args: _args,
    )
    if rpc_enabled
        # Not a meson test: needs a running potserv (see the file header).
        executable(
            'time_rpc_call',
            sources: ['examples/time_rpc_call.cc'],
            link_with: [pot_bridge],
            include_directories: _incdirs,
            cpp_args: _args,
        )
    endif
    if _mpi_dep.found()
        # Not a meson test: run under mpirun (see the file header).
        executable(
            'time_calculator_share',
            sources: ['examples/time_calculator_share.cc'],
            dependencies: _deps + [rgpot_mpi_dep] + fortran_rt_deps,
            link_with: _linkto,
            cpp_args: _args,
        )
    endif
    foreach example : example_array
        test(
            example.get(0),
            executable(
                example.get(1),
                sources: ['examples/' + example.get(2)],
                dependencies: _deps + fortran_rt_deps,
                link_with: _linkto,
                cpp_args: _args,
                build_rpath: _metatomic_build_rpath,
            ),
            kwargs: _rt_kw[example.get(0)],
        )
    endforeach
endif

# ------------------------ Tests

if get_option('with_tests')
    test(
        'AotiPublicationTest',
        executable(
            'aoti_publication_test',
            'tests/AotiPublicationTest.cc',
            include_directories: ['.'],
            dependencies: dependency('threads'),
            override_options: ['cpp_std=c++20'],
        ),
    )
    test(
        'AotiPublicationStressTest',
        executable(
            'aoti_publication_stress_test',
            'tests/AotiPublicationStressTest.cc',
            include_directories: ['.'],
            dependencies: dependency('threads'),
            override_options: ['cpp_std=c++20'],
        ),
        kwargs: _rt_kw['AotiPublicationStressTest'],
    )
    test(
        'MolecularFrameTest',
        executable(
            'molecular_frame_test',
            'tests/MolecularFrameTest.cc',
            include_directories: ['.'],
            override_options: ['cpp_std=c++20'],
        ),
    )
    test_deps = _deps + fortran_rt_deps + _msvc_nodefault
    if has_metatomic
        test_deps += _mta_engine_deps
    endif
    catch2_dep = dependency(
        'Catch2',
        method: 'cmake',
        modules: ['Catch2::Catch2WithMain'],
    )
    # Binary Catch2 packages can omit the C++17 string_view specialization.
    if cppc.get_argument_syntax() == 'msvc' and not cppc.links(
        files('../cmake/catch2_string_view.cpp')[0],
        dependencies: catch2_dep,
        name: 'Catch2 string_view formatter',
    )
        catch2_dep = declare_dependency(
            dependencies: catch2_dep,
            compile_args: ['-DCATCH_CONFIG_NO_CPP17_STRING_VIEW'],
        )
    endif
    test_deps += catch2_dep
    test(
        'AotiUnpackTest',
        executable(
            'aoti_unpack_test',
            'tests/AotiUnpackTest.cc',
            include_directories: ['.'],
            dependencies: [catch2_dep, dependency('threads')],
            override_options: ['cpp_std=c++20'],
        ),
        workdir: meson.current_build_dir(),
    )
    test_args = _args
    test_args += ['-DRGPOTTEST']
    # Committed CBE bit goldens are the doubles of x86-64 glibc libm.
    # Other hosts keep the tolerance checks and skip the bit comparison.
    if host_machine.system() == 'linux' and host_machine.cpu_family() == 'x86_64'
        if cc.has_header('features.h')
            _cbe_glibc = cc.get_define(
                '__GLIBC__',
                prefix: '#include <features.h>',
            )
            if _cbe_glibc != ''
                test_args += ['-DRGPOT_CBE_BIT_EXACT_HOST']
            endif
        endif
    endif
    if _mpi_dep.found()
        # Tests expect librgpot_mpi next to them (it builds in this
        # directory), whether or not they link MPI themselves.
        test_args += ['-DRGPOT_HAS_MPI']
    endif
    # This static library compiles the declaration with
    # _GLIBCXX_NOTHROW undefined, so the noexcept fallback is built.
    # libstdc++ defines that macro from <exception>. This unit
    # undefines it. MSVC does not build the heap path.
    if cppc.get_id() != 'msvc'
        static_library(
            'thread_local_nothrow_check',
            'tests/ThreadLocalNothrow.cc',
            include_directories: _incdirs + ['.'],
            cpp_args: test_args,
            install: false,
        )
    endif
    # Meson copies the dependency list at the executable() call, so this
    # has to precede tests/plugin or those tests never see the join.
    test_deps += mingw_omp_join_dep
    if not get_option('with_rpc_client_only')
        subdir('tests/plugin')
    endif
    # Client-only builds skip rgpot_core; UnitsTest still needs units.cc.
    if get_option('with_rpc_client_only')
        units_for_tests = static_library(
            'units_for_tests',
            sources: ['rgpot/units.cc'],
            include_directories: _incdirs,
            cpp_args: _args,
            install: false,
        )
        test_deps += declare_dependency(link_with: units_for_tests)
    endif
    if has_expr and not get_option('with_rpc_client_only')
        test(
            'ExprPotTest',
            executable(
                'expr_pot_test',
                sources: ['tests/ExprPotTest.cc'],
                dependencies: test_deps,
                include_directories: _incdirs + ['.'],
                cpp_args: test_args,
                link_with: _linkto,
                link_language: 'cpp',
            ),
            workdir: meson.source_root(),
            suite: 'expr',
        )
        test(
            'ExprGoldens',
            executable(
                'expr_golden_test',
                sources: ['tests/ExprGoldenTest.cc'],
                dependencies: test_deps,
                include_directories: _incdirs + ['.'],
                cpp_args: test_args,
                link_with: _linkto,
                link_language: 'cpp',
            ),
            workdir: meson.source_root(),
            suite: 'expr',
        )
        executable(
            'dump_expr_goldens',
            sources: ['tests/dump_expr_goldens.cc'],
            dependencies: test_deps,
            include_directories: _incdirs + ['.'],
            cpp_args: test_args,
            link_with: _linkto,
            link_language: 'cpp',
            install: false,
        )
        if get_option('with_rust_core')
            test(
                'ExprEindirTest',
                executable(
                    'expr_eindir_test',
                    sources: ['tests/ExprEindirTest.cc'],
                    dependencies: test_deps,
                    include_directories: _incdirs + ['.'],
                    cpp_args: test_args,
                    link_with: _linkto,
                    link_language: 'cpp',
                ),
                workdir: meson.source_root(),
                suite: 'expr',
            )
        endif
    endif
    if has_metatomic
        executable(
            'uma_ase_parity',
            sources: ['tests/uma_ase_parity.cc'],
            dependencies: test_deps,
            include_directories: _incdirs + ['.'],
            cpp_args: test_args,
            link_with: _linkto,
            link_language: 'cpp',
        )
        if _rpc_stack
            uma_engine_env = environment()
            uma_engine_env.set('RGPOT_UMA_ENGINE', uma_engine.full_path())
            uma_engine_test = executable(
                'uma_engine_test',
                sources: ['tests/UmaEngineTest.cc'],
                dependencies: test_deps + [capnp_rpc_dep, ptlrpc_dep],
                include_directories: _incdirs + ['.'],
                cpp_args: test_args,
                link_with: _linkto,
                link_language: 'cpp',
                build_rpath: _metatomic_build_rpath,
            )
        endif
        if _rpc_stack
            executable(
                'uma_engine_bench',
                sources: ['tests/uma_engine_bench.cc'],
                dependencies: test_deps + [capnp_rpc_dep, ptlrpc_dep],
                include_directories: _incdirs + ['.'],
                cpp_args: test_args,
                link_with: _linkto,
                link_language: 'cpp',
            )
        endif
        _uma_py = find_program('python3', required: true)
        _uma_export = meson.project_source_root() / 'scripts' / 'export_tiny_uma_contract.py'
        _uma_fix_pkgs = []
        _uma_fix_env = environment()
        _uma_cache_dir = meson.current_build_dir() / 'uma-cache'
        _uma_fix_env.set('RGPOT_CACHE_DIR', _uma_cache_dir)
        foreach _spec : [
            ['float64', 'both', 'UMA_FLOAT64_PT2', 'line-float64.pt2'],
            ['float32', 'both', 'UMA_FLOAT32_PT2', 'line-float32.pt2'],
            ['float64', 'model', 'UMA_FLOAT64_MODEL_ONLY_PT2', 'line-model.pt2'],
            ['float32', 'none', 'UMA_FLOAT32_NOMETA_PT2', 'line-nometa.pt2'],
            [
                'float64',
                'mismatch',
                'UMA_DTYPE_MISMATCH_PT2',
                'line-mismatch.pt2',
            ],
        ]
            _pkg = custom_target(
                'uma-' + _spec[2],
                output: _spec[3],
                command: [
                    _uma_py,
                    _uma_export,
                    '--kind',
                    'precision',
                    '--dtype',
                    _spec[0],
                    '--meta',
                    _spec[1],
                    '--out',
                    '@OUTPUT@',
                ],
                build_by_default: false,
            )
            _uma_fix_pkgs += [_pkg]
            _uma_fix_env.set(_spec[2], _pkg.full_path())
            if _spec[2] == 'UMA_FLOAT64_PT2'
                _uma_float64 = _pkg
            endif
        endforeach
        _uma_batch = custom_target(
            'uma-line-batch',
            output: 'line-float64-batch.pt2',
            command: [
                _uma_py,
                _uma_export,
                '--kind',
                'batch',
                '--dtype',
                'float64',
                '--out',
                '@OUTPUT@',
            ],
            build_by_default: false,
        )
        _uma_fix_pkgs += [_uma_batch]
        _uma_fix_env.set('UMA_FLOAT64_BATCH_PT2', _uma_batch.full_path())
        _uma_packed = custom_target(
            'uma-line-packed',
            output: 'line-float64-packed.pt2',
            command: [
                _uma_py,
                _uma_export,
                '--kind',
                'packed',
                '--dtype',
                'float64',
                '--out',
                '@OUTPUT@',
            ],
            build_by_default: false,
        )
        _uma_fix_pkgs += [_uma_packed]
        _uma_fix_env.set('UMA_PACKED_PT2', _uma_packed.full_path())
        _uma_gather_static = custom_target(
            'uma-gather-static',
            output: 'gather-static.pt2',
            command: [
                _uma_py,
                _uma_export,
                '--kind',
                'gather',
                '--dtype',
                'float64',
                '--out',
                '@OUTPUT@',
            ],
            build_by_default: false,
        )
        _uma_gather_dynamic = custom_target(
            'uma-gather-dynamic',
            output: 'gather-dynamic.pt2',
            command: [
                _uma_py,
                _uma_export,
                '--kind',
                'gather',
                '--dtype',
                'float64',
                '--dynamic',
                '--out',
                '@OUTPUT@',
            ],
            build_by_default: false,
        )
        _uma_fix_pkgs += [_uma_gather_static, _uma_gather_dynamic]
        _uma_fix_env.set('UMA_GATHER_STATIC_PT2', _uma_gather_static.full_path())
        _uma_fix_env.set(
            'UMA_GATHER_DYNAMIC_PT2',
            _uma_gather_dynamic.full_path(),
        )
        _uma_no_edges = custom_target(
            'uma-no-edges',
            output: 'line-no-edges.pt2',
            command: [
                _uma_py,
                _uma_export,
                '--kind',
                'no-edges',
                '--dtype',
                'float64',
                '--out',
                '@OUTPUT@',
            ],
            build_by_default: false,
        )
        _uma_box = custom_target(
            'uma-molecular-box',
            output: 'line-box.pt2',
            command: [
                _uma_py,
                _uma_export,
                '--kind',
                'box',
                '--dtype',
                'float64',
                '--out',
                '@OUTPUT@',
            ],
            build_by_default: false,
        )
        _uma_batch_static = custom_target(
            'uma-batch-static',
            output: 'line-batch-static.pt2',
            command: [
                _uma_py,
                _uma_export,
                '--kind',
                'batch',
                '--dtype',
                'float64',
                '--static',
                '--out',
                '@OUTPUT@',
            ],
            build_by_default: false,
        )
        _uma_fix_pkgs += [_uma_no_edges, _uma_box, _uma_batch_static]
        _uma_fix_env.set('UMA_NO_EDGES_PT2', _uma_no_edges.full_path())
        _uma_fix_env.set('UMA_MOLECULAR_BOX_PT2', _uma_box.full_path())
        _uma_fix_env.set('UMA_BATCH_STATIC_PT2', _uma_batch_static.full_path())
        _uma_tetrazine_keyless = custom_target(
            'uma-tetrazine-keyless',
            output: 'tetrazine-keyless.pt2',
            command: [
                _uma_py,
                _uma_export,
                '--kind',
                'tetrazine-keyless',
                '--dtype',
                'float64',
                '--out',
                '@OUTPUT@',
            ],
            build_by_default: false,
        )
        _uma_fix_pkgs += [_uma_tetrazine_keyless]
        _uma_fix_env.set(
            'UMA_TETRAZINE_KEYLESS_PT2',
            _uma_tetrazine_keyless.full_path(),
        )
        _uma_batch_molecular = custom_target(
            'uma-batch-molecular',
            output: 'line-batch-molecular.pt2',
            command: [
                _uma_py,
                _uma_export,
                '--kind',
                'batch-molecular',
                '--dtype',
                'float64',
                '--out',
                '@OUTPUT@',
            ],
            build_by_default: false,
        )
        _uma_fix_pkgs += [_uma_batch_molecular]
        _uma_fix_env.set(
            'UMA_BATCH_MOLECULAR_PT2',
            _uma_batch_molecular.full_path(),
        )
        _uma_pair_hvp = custom_target(
            'uma-pair-hvp',
            output: ['pair-hvp.pt2', 'pair-hvp.hvp.pt2'],
            command: [
                _uma_py,
                _uma_export,
                '--kind',
                'pair-hvp',
                '--dtype',
                'float64',
                '--out',
                '@OUTPUT0@',
                '--hvp-out',
                '@OUTPUT1@',
            ],
            build_by_default: false,
        )
        _uma_pair_hvp_embedded = custom_target(
            'uma-pair-hvp-embedded',
            output: 'pair-hvp-embedded.pt2',
            command: [
                _uma_py,
                _uma_export,
                '--kind',
                'pair-hvp-embedded',
                '--dtype',
                'float64',
                '--out',
                '@OUTPUT@',
            ],
            build_by_default: false,
        )
        _uma_fix_pkgs += [_uma_pair_hvp, _uma_pair_hvp_embedded]
        _uma_fix_env.set('UMA_PAIR_HVP_PT2', _uma_pair_hvp[0].full_path())
        _uma_fix_env.set(
            'UMA_PAIR_HVP_SIDECAR_PT2',
            _uma_pair_hvp[1].full_path(),
        )
        _uma_fix_env.set(
            'UMA_PAIR_HVP_EMBEDDED_PT2',
            _uma_pair_hvp_embedded.full_path(),
        )
        test(
            'UmaGraphSizeTest',
            executable(
                'uma_graph_size_test',
                sources: ['tests/UmaGraphSizeTest.cc'],
                dependencies: test_deps,
                include_directories: _incdirs + ['.'],
                cpp_args: test_args,
                link_with: _linkto,
                link_language: 'cpp',
                build_rpath: _metatomic_build_rpath,
            ),
            env: _uma_fix_env,
            depends: _uma_fix_pkgs,
            workdir: meson.source_root(),
        )
        test(
            'UmaExportBounds',
            _uma_py,
            args: [
                meson.project_source_root() / 'tests' / 'test_uma_export_bounds.py',
            ],
            workdir: meson.source_root(),
        )
        if _rpc_stack
            uma_engine_env.set('RGPOT_CACHE_DIR', _uma_cache_dir)
            uma_engine_env.set('UMA_FLOAT64_PT2', _uma_float64.full_path())
            uma_engine_env.set('UMA_PAIR_HVP_PT2', _uma_pair_hvp[0].full_path())
            uma_engine_env.set(
                'UMA_PAIR_HVP_SIDECAR_PT2',
                _uma_pair_hvp[1].full_path(),
            )
            uma_engine_env.set(
                'UMA_PAIR_HVP_EMBEDDED_PT2',
                _uma_pair_hvp_embedded.full_path(),
            )
            test(
                'UmaEngineTest',
                uma_engine_test,
                env: uma_engine_env,
                depends: [
                    uma_engine,
                    _uma_float64,
                    _uma_pair_hvp,
                    _uma_pair_hvp_embedded,
                ],
                workdir: meson.source_root(),
            )
            _uma_harness_env = environment()
            _uma_harness_env.prepend('LD_LIBRARY_PATH', _torch_libdir)
            _uma_harness_env.set('RGPOT_CACHE_DIR', _uma_cache_dir)
            test(
                'UmaEngineHarness',
                _uma_py,
                args: [
                    meson.project_source_root() / 'scripts' / 'uma_engine.py',
                    uma_engine.full_path(),
                    _uma_gather_static.full_path(),
                    meson.project_source_root() / 'CppCore' / 'rgpot' / 'rpc' / 'Potentials.capnp',
                ],
                depends: [_uma_gather_static, uma_engine],
                env: _uma_harness_env,
                workdir: meson.source_root(),
            )
            test(
                'UmaOffReference',
                _uma_py,
                args: [
                    meson.project_source_root() / 'scripts' / 'uma_off_reference.py',
                    '--tap',
                    uma_engine.full_path(),
                    'uma-off-reference-package-absent.pt2',
                    meson.project_source_root() / 'CppCore' / 'rgpot' / 'rpc' / 'Potentials.capnp',
                ],
                protocol: 'tap',
                depends: [uma_engine],
                env: _uma_harness_env,
                workdir: meson.source_root(),
            )
        endif
        # Not parallel: it asserts the system temporary directory gains no entry.
        test(
            'UmaCacheDirTest',
            executable(
                'uma_cache_dir_test',
                sources: ['tests/UmaCacheDirTest.cc'],
                dependencies: test_deps,
                include_directories: _incdirs + ['.'],
                cpp_args: test_args,
                link_with: _linkto,
                link_language: 'cpp',
                build_rpath: _metatomic_build_rpath,
            ),
            env: _uma_fix_env,
            depends: _uma_fix_pkgs,
            workdir: meson.current_build_dir(),
            is_parallel: false,
        )
        test(
            'UmaFloat64Test',
            executable(
                'uma_float64_test',
                sources: ['tests/UmaFloat64Test.cc'],
                dependencies: test_deps,
                include_directories: _incdirs + ['.'],
                cpp_args: test_args,
                link_with: _linkto,
                link_language: 'cpp',
                build_rpath: _metatomic_build_rpath,
            ),
            env: _uma_fix_env,
            depends: _uma_fix_pkgs,
            workdir: meson.source_root(),
        )
        _uma_provenance = custom_target(
            'uma-provenance',
            output: ['line-provenance.pt2', 'line-provenance-weights.pt'],
            command: [
                _uma_py,
                _uma_export,
                '--kind',
                'provenance',
                '--dtype',
                'float64',
                '--out',
                '@OUTPUT0@',
                '--checkpoint-out',
                '@OUTPUT1@',
            ],
            build_by_default: false,
        )
        _uma_fix_env.set('UMA_PROVENANCE_PT2', _uma_provenance[0].full_path())
        _uma_fix_env.set(
            'UMA_PROVENANCE_WEIGHTS',
            _uma_provenance[1].full_path(),
        )
        test(
            'UmaProvenanceTest',
            executable(
                'uma_provenance_test',
                sources: ['tests/UmaProvenanceTest.cc'],
                dependencies: test_deps,
                include_directories: _incdirs + ['.'],
                cpp_args: test_args,
                link_with: _linkto,
                link_language: 'cpp',
                build_rpath: _metatomic_build_rpath,
            ),
            env: _uma_fix_env,
            depends: _uma_fix_pkgs + [_uma_provenance],
            workdir: meson.source_root(),
        )
        if _rpc_stack
            _uma_engine_provenance_env = environment()
            _uma_engine_provenance_env.prepend('LD_LIBRARY_PATH', _torch_libdir)
            _uma_engine_provenance_env.set(
                'RGPOT_UMA_ENGINE',
                uma_engine.full_path(),
            )
            _uma_engine_provenance_env.set('RGPOT_CACHE_DIR', _uma_cache_dir)
            _uma_engine_provenance_env.set(
                'UMA_PROVENANCE_PT2',
                _uma_provenance[0].full_path(),
            )
            _uma_engine_provenance_env.set(
                'UMA_PROVENANCE_WEIGHTS',
                _uma_provenance[1].full_path(),
            )
            test(
                'UmaEngineProvenance',
                uma_engine_test,
                args: ['[provenance]'],
                env: _uma_engine_provenance_env,
                depends: [uma_engine, _uma_provenance],
                workdir: meson.source_root(),
            )
        endif
    endif
    # NWChem/CPMD frontend tests (need ptlrpc + frontends from _rpc_stack)
    if _rpc_stack and not get_option('with_rpc_client_only')
        nwchemc_fake_engine = shared_library(
            'nwchemc_fake_engine',
            sources: ['tests/nwchemc_fake_engine.c'],
            include_directories: include_directories('rgpot/NWChemPot'),
            install: false,
        )
        nwchemc_lifetime_engine = shared_library(
            'nwchemc_lifetime_engine',
            sources: ['tests/nwchemc_lifetime_engine.cc'],
            include_directories: _incdirs,
            install: false,
        )
        nwchem_lifetime_test = executable(
            'nwchem_lifetime_test',
            sources: ['tests/NWChemPotLifetimeTest.cc'],
            dependencies: test_deps + [ptlrpc_dep],
            include_directories: _incdirs + ['.'],
            cpp_args: test_args,
            link_with: _linkto,
            link_language: 'cpp',
            build_rpath: _metatomic_build_rpath,
        )
        foreach lifetime_mode : ['ordinary', 'probe']
            test(
                'NWChemPotLifetime-' + lifetime_mode,
                find_program('python3'),
                args: [
                    meson.current_source_dir() / 'tests/test_nwchem_lifetime.py',
                    nwchem_lifetime_test.full_path(),
                    nwchemc_lifetime_engine.full_path(),
                    lifetime_mode,
                ],
                depends: [nwchem_lifetime_test, nwchemc_lifetime_engine],
                kwargs: _rt_kw['NWChemPotLifetime-' + lifetime_mode],
            )
        endforeach
        nwchemc_fake_env = environment()
        nwchemc_fake_env.set(
            'RGPOT_NWCHEM_ENGINE',
            nwchemc_fake_engine.full_path(),
        )
        test(
            'NWChemPotTest',
            executable(
                'nwchem_pot_test',
                sources: ['tests/NWChemPotTest.cc'],
                dependencies: test_deps + [ptlrpc_dep],
                include_directories: _incdirs + ['.'],
                cpp_args: test_args,
                link_with: _linkto,
                link_language: 'cpp',
                build_rpath: _metatomic_build_rpath,
            ),
            env: nwchemc_fake_env,
            depends: nwchemc_fake_engine,
            kwargs: _rt_kw['NWChemPotTest'],
        )
        if has_skala
            test(
                'SkalaPotTest',
                executable(
                    'skala_pot_test',
                    sources: ['tests/SkalaPotTest.cc'],
                    dependencies: test_deps + [ptlrpc_dep],
                    include_directories: _incdirs + ['.'],
                    cpp_args: test_args,
                    link_with: _linkto,
                    link_language: 'cpp',
                ),
                env: nwchemc_fake_env,
                depends: nwchemc_fake_engine,
                workdir: meson.source_root(),
                suite: 'skala',
            )
        endif
        test(
            'NWChemPotMessageAbiTest',
            executable(
                'nwchem_pot_message_abi_test',
                sources: ['tests/NWChemPotMessageAbiTest.cc'],
                dependencies: test_deps + [ptlrpc_dep],
                include_directories: _incdirs + ['.'],
                cpp_args: test_args,
                link_with: _linkto,
                link_language: 'cpp',
                build_rpath: _metatomic_build_rpath,
            ),
            env: nwchemc_fake_env,
            depends: nwchemc_fake_engine,
            kwargs: _rt_kw['NWChemPotMessageAbiTest'],
        )
        test(
            'test_nwchem_abi',
            executable(
                'test_nwchem_abi',
                sources: ['tests/test_nwchem_abi_main.c'],
                dependencies: [nwchem_abi_stub_dep],
                include_directories: include_directories('rgpot/NWChemPot'),
            ),
            kwargs: _rt_kw['test_nwchem_abi'],
        )
        cpmdc_fake_engine = shared_library(
            'cpmdc_fake_engine',
            sources: ['tests/cpmdc_fake_engine.cc'],
            cpp_args: _build_identity_args,
            dependencies: [ptlrpc_dep],
            include_directories: _incdirs + ['.'] + include_directories(
                'rgpot/CPMDPot',
            ),
            install: false,
        )
        cpmdc_fake_env = environment()
        cpmdc_fake_env.set('RGPOT_CPMD_ENGINE', cpmdc_fake_engine.full_path())
        frontend_consumer_env = environment()
        frontend_consumer_env.set(
            'RGPOT_NWCHEM_ENGINE',
            nwchemc_fake_engine.full_path(),
        )
        frontend_consumer_env.set(
            'RGPOT_CPMD_ENGINE',
            cpmdc_fake_engine.full_path(),
        )
        test(
            'FrontendConsumerTest',
            executable(
                'frontend_consumer_test',
                sources: ['tests/FrontendConsumerTest.cc'],
                dependencies: [rgpot_dep],
                link_language: 'cpp',
                build_rpath: _metatomic_build_rpath,
            ),
            env: frontend_consumer_env,
            depends: [nwchemc_fake_engine, cpmdc_fake_engine],
            kwargs: _rt_kw['FrontendConsumerTest'],
        )
        cpmdc_gradient_engine = shared_library(
            'cpmdc_gradient_engine',
            sources: ['tests/cpmdc_gradient_engine.cc'],
            include_directories: _incdirs + ['.'] + include_directories(
                'rgpot/CPMDPot',
            ),
            install: false,
        )
        cpmdc_gradient_env = environment()
        cpmdc_gradient_env.set(
            'RGPOT_CPMD_ENGINE',
            cpmdc_gradient_engine.full_path(),
        )
        test(
            'CPMDPotGradientStressTest',
            executable(
                'cpmd_pot_gradient_stress_test',
                sources: ['tests/CPMDPotGradientStressTest.cc'],
                dependencies: test_deps + [ptlrpc_dep],
                include_directories: _incdirs + ['.'],
                cpp_args: test_args,
                link_with: _linkto,
                link_language: 'cpp',
                build_rpath: _metatomic_build_rpath,
            ),
            env: cpmdc_gradient_env,
            depends: cpmdc_gradient_engine,
            kwargs: _rt_kw['CPMDPotGradientStressTest'],
        )
        test(
            'CompositeCpmdDispersionTest',
            executable(
                'composite_cpmd_dispersion_test',
                sources: ['tests/CompositeCpmdDispersionTest.cc'],
                dependencies: test_deps + [ptlrpc_dep],
                include_directories: _incdirs + ['.'],
                cpp_args: test_args,
                link_with: _linkto,
                link_language: 'cpp',
                build_rpath: _metatomic_build_rpath,
            ),
            env: cpmdc_gradient_env,
            depends: cpmdc_gradient_engine,
            kwargs: _rt_kw['CompositeCpmdDispersionTest'],
        )
        test(
            'CPMDPotMessageAbiTest',
            executable(
                'cpmd_pot_message_abi_test',
                sources: ['tests/CPMDPotMessageAbiTest.cc'],
                dependencies: test_deps + [ptlrpc_dep],
                include_directories: _incdirs + ['.'],
                cpp_args: test_args,
                link_with: _linkto,
                link_language: 'cpp',
                build_rpath: _metatomic_build_rpath,
            ),
            env: cpmdc_fake_env,
            depends: cpmdc_fake_engine,
            kwargs: _rt_kw['CPMDPotMessageAbiTest'],
        )
        # name is the generation the fake reports; see the gate sources.
        cpmdc_gate_env = environment()
        cpmdc_gate_libs = []
        nwchemc_gate_env = environment()
        nwchemc_gate_libs = []
        foreach mode : ['MATCH', 'MISMATCH', 'ABSENT']
            cpmdc_gate_lib = shared_library(
                'cpmdc_gate_' + mode.to_lower(),
                sources: ['tests/cpmdc_abi_gate_engine.c'],
                include_directories: include_directories('rgpot/CPMDPot'),
                c_args: ['-DGATE_ABI_' + mode],
                install: false,
            )
            cpmdc_gate_libs += cpmdc_gate_lib
            cpmdc_gate_env.set(
                'RGPOT_CPMDC_GATE_' + mode,
                cpmdc_gate_lib.full_path(),
            )
            nwchemc_gate_lib = shared_library(
                'nwchemc_gate_' + mode.to_lower(),
                sources: ['tests/nwchemc_abi_gate_engine.c'],
                include_directories: include_directories('rgpot/NWChemPot'),
                c_args: ['-DGATE_ABI_' + mode],
                install: false,
            )
            nwchemc_gate_libs += nwchemc_gate_lib
            nwchemc_gate_env.set(
                'RGPOT_NWCHEMC_GATE_' + mode,
                nwchemc_gate_lib.full_path(),
            )
        endforeach
        test(
            'CPMDAbiGateTest',
            executable(
                'cpmd_abi_gate_test',
                sources: ['tests/CPMDAbiGateTest.cc'],
                dependencies: test_deps + [ptlrpc_dep],
                include_directories: _incdirs + ['.'],
                cpp_args: test_args,
                link_with: _linkto,
                link_language: 'cpp',
                build_rpath: _metatomic_build_rpath,
            ),
            env: cpmdc_gate_env,
            depends: cpmdc_gate_libs,
            kwargs: _rt_kw['CPMDAbiGateTest'],
        )
        test(
            'NWChemAbiGateTest',
            executable(
                'nwchem_abi_gate_test',
                sources: ['tests/NWChemAbiGateTest.cc'],
                dependencies: test_deps + [ptlrpc_dep],
                include_directories: _incdirs + ['.'],
                cpp_args: test_args,
                link_with: _linkto,
                link_language: 'cpp',
                build_rpath: _metatomic_build_rpath,
            ),
            env: nwchemc_gate_env,
            depends: nwchemc_gate_libs,
            kwargs: _rt_kw['NWChemAbiGateTest'],
        )
        if has_cp2k
            cp2kc_fake_engine = shared_library(
                'cp2kc_fake_engine',
                sources: ['tests/cp2kc_fake_engine.cc'],
                include_directories: _incdirs + ['.'],
                install: false,
            )
            cp2kc_fake_env = environment()
            cp2kc_fake_env.set(
                'RGPOT_CP2K_ENGINE',
                cp2kc_fake_engine.full_path(),
            )
            cp2kc_fake_env.set('CP2KC_LIBRARY', cp2kc_fake_engine.full_path())
            test(
                'CP2KPotFakeEngineTest',
                executable(
                    'cp2k_pot_fake_engine_test',
                    sources: ['tests/CP2KPotFakeEngineTest.cc'],
                    dependencies: test_deps + [ptlrpc_dep],
                    include_directories: _incdirs + ['.'],
                    cpp_args: test_args,
                    link_with: _linkto,
                    link_language: 'cpp',
                    build_rpath: _metatomic_build_rpath,
                ),
                env: cp2kc_fake_env,
                depends: cp2kc_fake_engine,
                kwargs: _rt_kw['CP2KPotFakeEngineTest'],
            )
            test(
                'CP2KDeckTest',
                executable(
                    'cp2k_deck_test',
                    sources: ['tests/CP2KDeckTest.cc'],
                    dependencies: test_deps + [ptlrpc_dep],
                    include_directories: _incdirs + ['.'],
                    cpp_args: test_args,
                    link_with: _linkto,
                    link_language: 'cpp',
                    build_rpath: _metatomic_build_rpath,
                ),
                kwargs: _rt_kw['CP2KDeckTest'],
            )
        endif
        mpiexec = find_program('mpirun', 'mpiexec', required: false)
        if has_cp2k
            cp2k_smoke_env = environment()
            cp2k_smoke_env.set('RGPOT_CP2K_ENGINE', cp2kc_shim.full_path())
            cp2k_smoke_env.set('OMP_NUM_THREADS', '2')
            _cp2k_prefix = cp2k_lib_dep.get_variable(
                pkgconfig: 'prefix',
                default_value: '',
            )
            if _cp2k_prefix != ''
                cp2k_smoke_env.set(
                    'CP2K_DATA_DIR',
                    _cp2k_prefix / 'share' / 'cp2k' / 'data',
                )
            endif
            cp2k_smoke = executable(
                'cp2k_pot_smoke_test',
                sources: ['tests/CP2KPotSmokeTest.cc'],
                dependencies: test_deps + [ptlrpc_dep],
                include_directories: _incdirs + ['.'],
                cpp_args: test_args,
                link_with: _linkto,
                link_language: 'cpp',
                build_rpath: _metatomic_build_rpath,
            )
            test(
                'CP2KPotSmokeTest',
                cp2k_smoke,
                env: cp2k_smoke_env,
                depends: cp2kc_shim,
                kwargs: _rt_kw['CP2KPotSmokeTest'],
            )
            if mpiexec.found()
                _cp2k_mpi_args = ['-n', '2']
                _mpiexec_version = run_command(
                    mpiexec,
                    '--version',
                    check: false,
                ).stdout()
                if _mpiexec_version.contains('Open MPI') or _mpiexec_version.contains(
                    'OpenRTE',
                )
                    _cp2k_mpi_args = ['--oversubscribe'] + _cp2k_mpi_args
                endif
                test(
                    'CP2KPotSmokeMpi',
                    mpiexec,
                    # Every rank runs the test cases in declaration order:
                    # their CP2K calls are collectives.
                    args: _cp2k_mpi_args + [
                        cp2k_smoke.full_path(),
                        '--order',
                        'decl',
                    ],
                    env: cp2k_smoke_env,
                    depends: [cp2kc_shim, cp2k_smoke],
                    kwargs: _rt_kw['CP2KPotSmokeMpi'],
                )
            endif
        endif
        if _mpi_dep.found() and mpiexec.found()
            mpi_host_contract = executable(
                'mpi_host_contract',
                'tests/MpiHostContractTest.cc',
                dependencies: [_mpi_dep],
                include_directories: _incdirs,
            )
            collective_engine = shared_library(
                'collective_engine',
                'tests/nwchemc_collective_engine.cc',
                dependencies: [ptlrpc_dep, _mpi_dep],
                include_directories: _incdirs,
                install: false,
            )
            mpi_rpc_client = executable(
                'mpi_rpc_contract_client',
                'tests/MpiRpcContractClient.cc',
                dependencies: _deps + [ptlrpc_dep],
                include_directories: _incdirs,
                link_with: _linkto,
                cpp_args: test_args,
                build_rpath: _metatomic_build_rpath,
            )
            mpi_host_script = meson.current_source_dir() / 'tests/test_mpi_hosts.py'
            foreach mode : ['owned', 'borrowed']
                test(
                    'MpiHost-' + mode,
                    find_program('python3'),
                    args: [
                        mpi_host_script,
                        mode,
                        mpiexec.full_path(),
                        mpi_host_contract.full_path(),
                    ],
                    depends: mpi_host_contract,
                    kwargs: _rt_kw['MpiHost-' + mode],
                )
            endforeach
            test(
                'NWChemMpiForceHost',
                find_program('python3'),
                args: [
                    mpi_host_script,
                    'force',
                    mpiexec.full_path(),
                    nwchem_mpi_force_host.full_path(),
                    collective_engine.full_path(),
                ],
                depends: [nwchem_mpi_force_host, collective_engine],
                kwargs: _rt_kw['NWChemMpiForceHost'],
            )
            foreach backend : ['NWChem', 'CPMD'] + (has_cp2k ? ['CP2K'] : [])
                foreach layout : ['serial', 'mpi']
                    rpc_server = layout == 'mpi' ? mpi_server : server
                    test(
                        'CollectiveRPC-' + backend + '-' + layout,
                        find_program('python3'),
                        args: [
                            mpi_host_script,
                            'rpc',
                            mpiexec.full_path(),
                            rpc_server.full_path(),
                            mpi_rpc_client.full_path(),
                            collective_engine.full_path(),
                            backend,
                            layout,
                        ],
                        depends: [rpc_server, mpi_rpc_client, collective_engine],
                        kwargs: _rt_kw['CollectiveRPC-' + backend + '-' + layout],
                    )
                endforeach
            endforeach
            rank_exception = executable(
                'rank_exception_abort',
                sources: ['tests/RankExceptionAbort.cc'],
                dependencies: test_deps + [ptlrpc_dep, rgpot_mpi_dep],
                include_directories: _incdirs + ['.'],
                cpp_args: test_args,
                link_with: _linkto,
                link_language: 'cpp',
                build_rpath: _metatomic_build_rpath,
            )
            rank_exception_sh = find_program(
                meson.current_source_dir() / 'tests/rank_exception_abort.sh',
            )
            test(
                'RankExceptionAbort',
                rank_exception_sh,
                args: [rank_exception.full_path(), 'abort'],
                env: cpmdc_fake_env,
                depends: [cpmdc_fake_engine, rank_exception],
                kwargs: _rt_kw['RankExceptionAbort'],
            )
            test(
                'CalculatorUnevenBatch',
                rank_exception_sh,
                args: [rank_exception.full_path(), 'uneven'],
                env: cpmdc_fake_env,
                depends: [cpmdc_fake_engine, rank_exception],
                kwargs: _rt_kw['CalculatorUnevenBatch'],
            )
            test(
                'RankExceptionFinalizeOwner',
                rank_exception_sh,
                args: [rank_exception.full_path(), 'finalize-owner'],
                env: cpmdc_fake_env,
                depends: [rank_exception],
                kwargs: _rt_kw['RankExceptionFinalizeOwner'],
            )
            test(
                'RankExceptionFinalizeGuest',
                rank_exception_sh,
                args: [rank_exception.full_path(), 'finalize-guest'],
                env: cpmdc_fake_env,
                depends: [rank_exception],
                kwargs: _rt_kw['RankExceptionFinalizeGuest'],
            )
            test(
                'ShareBroadcastMismatch',
                rank_exception_sh,
                args: [rank_exception.full_path(), 'share-bad'],
                env: cpmdc_fake_env,
                depends: [rank_exception],
                kwargs: _rt_kw['ShareBroadcastMismatch'],
            )
            test(
                'ShareBroadcastMatch',
                rank_exception_sh,
                args: [rank_exception.full_path(), 'share-ok'],
                env: cpmdc_fake_env,
                depends: [rank_exception],
                kwargs: _rt_kw['ShareBroadcastMatch'],
            )
            refused_split = executable(
                'refused_split',
                sources: ['tests/RefusedSplit.cc'],
                dependencies: test_deps + [ptlrpc_dep, rgpot_mpi_dep],
                include_directories: _incdirs + ['.'],
                cpp_args: test_args,
                link_with: _linkto,
                link_language: 'cpp',
                build_rpath: _metatomic_build_rpath,
            )
            refused_split_sh = find_program(
                meson.current_source_dir() / 'tests/refused_split.sh',
            )
            test(
                'RefusedSplit',
                refused_split_sh,
                args: [refused_split.full_path()],
                depends: [refused_split],
                kwargs: _rt_kw['RefusedSplit'],
            )
            cpmdc_adopt_engine = shared_library(
                'cpmdc_adopt_engine',
                sources: ['tests/cpmdc_adopt_engine.cc'],
                dependencies: [_mpi_dep],
                include_directories: _incdirs + ['.'] + include_directories(
                    'rgpot/CPMDPot',
                ),
                install: false,
            )
            mpi_split_profile = shared_library(
                'mpi_split_profile',
                sources: ['tests/mpi_split_profile.c'],
                dependencies: [dependency('mpi', language: 'c')],
                install: false,
            )
            adopt_comm = executable(
                'adopt_comm',
                sources: ['tests/AdoptComm.cc'],
                dependencies: test_deps + [ptlrpc_dep, rgpot_mpi_dep, _dl_dep],
                include_directories: _incdirs + ['.'],
                cpp_args: test_args,
                link_with: _linkto,
                link_language: 'cpp',
                build_rpath: _metatomic_build_rpath,
            )
            adopt_comm_sh = find_program(
                meson.current_source_dir() / 'tests/adopt_comm.sh',
            )
            adopt_cases = [
                ['AdoptCommMissing', 'missing', cpmdc_gradient_engine],
                ['AdoptCommSplit', 'split', cpmdc_adopt_engine],
                ['AdoptCommRefusedHook', 'refused-hook', cpmdc_adopt_engine],
                ['AdoptCommProbe', 'probe', cpmdc_adopt_engine],
                ['AdoptCommInstanceFirst', 'instance-first', cpmdc_adopt_engine],
                ['AdoptCommBoundStatic', 'bound-static', cpmdc_adopt_engine],
                ['AdoptCommBoundInstance', 'bound-instance', cpmdc_adopt_engine],
                ['AdoptCommRefusedForce', 'refused-force', cpmdc_adopt_engine],
            ]
            if has_cp2k
                cp2kc_adopt_engine = shared_library(
                    'cp2kc_adopt_engine',
                    sources: ['tests/cp2kc_adopt_engine.cc'],
                    dependencies: [_mpi_dep],
                    include_directories: _incdirs + ['.'],
                    install: false,
                )
                adopt_cases += [
                    ['AdoptCommCP2K', 'cp2k-split', cp2kc_adopt_engine],
                ]
            endif
            foreach entry : adopt_cases
                test(
                    entry[0],
                    adopt_comm_sh,
                    args: [
                        entry[1],
                        adopt_comm.full_path(),
                        entry[2].full_path(),
                        mpi_split_profile.full_path(),
                    ],
                    depends: [adopt_comm, entry[2], mpi_split_profile],
                    kwargs: _rt_kw[entry[0]],
                )
            endforeach
            if get_option('with_cache')
                collective_cache = executable(
                    'collective_cache_test',
                    sources: ['tests/CollectiveCacheTest.cc'],
                    dependencies: test_deps + [rgpot_mpi_dep],
                    include_directories: _incdirs + ['.'],
                    cpp_args: test_args,
                    link_with: _linkto,
                    link_language: 'cpp',
                    build_rpath: _metatomic_build_rpath,
                )
                test(
                    'CollectiveCache',
                    find_program(
                        meson.current_source_dir() / 'tests/collective_cache.sh',
                    ),
                    args: [collective_cache.full_path()],
                    depends: [collective_cache],
                    kwargs: _rt_kw['CollectiveCache'],
                )
            endif
        endif
        test(
            'ProfileLoaderTest',
            executable(
                'profile_loader_test',
                sources: ['tests/ProfileLoaderTest.cc'],
                dependencies: test_deps + [ptlrpc_dep],
                include_directories: _incdirs + ['.'],
                cpp_args: test_args,
                link_with: _linkto,
                link_language: 'cpp',
                build_rpath: _metatomic_build_rpath,
            ),
            env: cpmdc_fake_env,
            depends: cpmdc_fake_engine,
            kwargs: _rt_kw['ProfileLoaderTest'],
        )
        lammpc_fake_variants = {
            'lammpc_fake_engine': [],
            'lammpc_fake_engine_nostress': ['-DLAMMPC_FAKE_NO_STRESS'],
            'lammpc_fake_engine_protocol2': ['-DLAMMPC_FAKE_PROTOCOL_MAJOR=2'],
        }
        lammpc_fake_libs = {}
        lammpc_fake_targets = []
        foreach _name, _defs : lammpc_fake_variants
            lammpc_fake_libs += {
                _name: shared_library(
                    _name,
                    sources: ['tests/lammpc_fake_engine.cc'],
                    cpp_args: _build_identity_args + _defs,
                    dependencies: [ptlrpc_dep],
                    include_directories: _incdirs + ['.'],
                    install: false,
                ),
            }
            lammpc_fake_targets += lammpc_fake_libs[_name]
        endforeach
        lammps_legacy_engines = {}
        foreach _name : ['lammps_legacy_engine_a', 'lammps_legacy_engine_b']
            lammps_legacy_engines += {
                _name: shared_library(
                    _name,
                    sources: ['tests/external_refcount_engine.c'],
                    include_directories: _incdirs,
                    c_args: ['-DRGPOT_ENGINE_BUILD'],
                    install: false,
                ),
            }
            lammpc_fake_targets += lammps_legacy_engines[_name]
        endforeach
        lammpc_fake_env = environment()
        lammpc_fake_env.set(
            'RGPOT_LAMMPS_LEGACY_ENGINE_A',
            lammps_legacy_engines['lammps_legacy_engine_a'].full_path(),
        )
        lammpc_fake_env.set(
            'RGPOT_LAMMPS_LEGACY_ENGINE_B',
            lammps_legacy_engines['lammps_legacy_engine_b'].full_path(),
        )
        lammpc_fake_env.set(
            'RGPOT_LAMMPC_ENGINE',
            lammpc_fake_libs['lammpc_fake_engine'].full_path(),
        )
        lammpc_fake_env.set(
            'RGPOT_LAMMPC_NOSTRESS_ENGINE',
            lammpc_fake_libs['lammpc_fake_engine_nostress'].full_path(),
        )
        lammpc_fake_env.set(
            'RGPOT_LAMMPC_PROTOCOL2_ENGINE',
            lammpc_fake_libs['lammpc_fake_engine_protocol2'].full_path(),
        )
        test(
            'LammpcPotTest',
            executable(
                'lammpc_pot_test',
                sources: ['tests/LammpcPotTest.cc'],
                dependencies: test_deps + [ptlrpc_dep],
                include_directories: _incdirs + ['.'],
                cpp_args: test_args,
                link_with: _linkto,
                link_language: 'cpp',
                build_rpath: _metatomic_build_rpath,
            ),
            env: lammpc_fake_env,
            depends: lammpc_fake_targets,
            kwargs: _rt_kw['LammpcPotTest'],
        )
        test(
            'test_cpmd_abi',
            executable(
                'test_cpmd_abi',
                sources: ['tests/test_cpmd_abi_main.c'],
                dependencies: [cpmd_abi_stub_dep],
                include_directories: include_directories('rgpot/CPMDPot'),
            ),
            kwargs: _rt_kw['test_cpmd_abi'],
        )
        test(
            'RPCSchemaSync',
            find_program('python3'),
            args: [
                meson.current_source_dir() / 'tests/test_rpc_schema_sync.py',
                meson.source_root(),
                capnp.full_path(),
                meson.project_build_root(),
            ],
            depends: gen_rpc,
            kwargs: _rt_kw['RPCSchemaSync'],
        )
    endif
    if rpc_enabled
        test_deps += dependency('capnp-rpc')
        test_deps += ptlrpc_dep
        if get_option('with_rpc_client_only')
            test_deps += pot_bridge_dep
        endif
    endif
    if not get_option('with_rpc_client_only')
        mopacc_fake_engine = shared_library(
            'mopacc_fake_engine',
            sources: ['tests/mopacc_fake_engine.c'],
            include_directories: include_directories('rgpot/MOPACPot'),
            install: false,
        )
        mopacc_fake_env = environment()
        mopacc_fake_env.set(
            'RGPOT_MOPACC_ENGINE',
            mopacc_fake_engine.full_path(),
        )
        # The case cannot empty the variable itself: the MSVC runtime has no
        # setenv, and _putenv_s removes a variable given an empty value.
        mopacc_empty_env = environment(
            {
                'RGPOT_MOPACC_ENGINE': mopacc_fake_engine.full_path(),
                'MOPACC_LIBRARY': '',
            },
        )
        mopac_pot_test = executable(
            'mopac_pot_test',
            sources: ['tests/MOPACPotTest.cc'],
            dependencies: test_deps,
            include_directories: _incdirs + ['.'],
            cpp_args: test_args,
            link_with: _linkto,
            link_language: 'cpp',
        )
        test(
            'MOPACPotTest',
            mopac_pot_test,
            env: mopacc_fake_env,
            depends: mopacc_fake_engine,
            kwargs: _rt_kw['MOPACPotTest'],
        )
        test(
            'MOPACPotEmptyVariable',
            mopac_pot_test,
            args: ['[empty-variable]'],
            env: mopacc_empty_env,
            depends: mopacc_fake_engine,
            kwargs: _rt_kw['MOPACPotEmptyVariable'],
        )
        if rpc_enabled
            # The same engines with another energy, for a link that moves to
            # them.
            _second = ['-DFAKE_ENERGY_H=2.5']
            nwchemc_second_engine = shared_library(
                'nwchemc_second_engine',
                sources: ['tests/nwchemc_fake_engine.c'],
                c_args: _second,
                include_directories: include_directories('rgpot/NWChemPot'),
                install: false,
            )
            mopacc_second_engine = shared_library(
                'mopacc_second_engine',
                sources: ['tests/mopacc_fake_engine.c'],
                c_args: _second,
                include_directories: include_directories('rgpot/MOPACPot'),
                install: false,
            )
            cpmdc_second_engine = shared_library(
                'cpmdc_second_engine',
                sources: ['tests/cpmdc_fake_engine.cc'],
                cpp_args: _build_identity_args + ['-DFAKE_ENERGY_H=7.5'],
                dependencies: [ptlrpc_dep],
                include_directories: _incdirs + ['.'] + include_directories(
                    'rgpot/CPMDPot',
                ),
                install: false,
            )
            test(
                'EngineRelinkTest',
                executable(
                    'engine_relink_test',
                    sources: ['tests/EngineRelinkTest.cc'],
                    dependencies: test_deps + [ptlrpc_dep],
                    include_directories: _incdirs + ['.'],
                    cpp_args: test_args,
                    link_with: _linkto,
                    link_language: 'cpp',
                    build_rpath: _metatomic_build_rpath,
                ),
                env: {
                    'RELINK_CPMD_FIRST': cpmdc_fake_engine.full_path(),
                    'RELINK_CPMD_SECOND': cpmdc_second_engine.full_path(),
                    'RELINK_NWCHEM_FIRST': nwchemc_fake_engine.full_path(),
                    'RELINK_NWCHEM_SECOND': nwchemc_second_engine.full_path(),
                    'RELINK_MOPAC_FIRST': mopacc_fake_engine.full_path(),
                    'RELINK_MOPAC_SECOND': mopacc_second_engine.full_path(),
                },
                depends: [
                    cpmdc_fake_engine,
                    cpmdc_second_engine,
                    nwchemc_fake_engine,
                    nwchemc_second_engine,
                    mopacc_fake_engine,
                    mopacc_second_engine,
                ],
                kwargs: _rt_kw['EngineRelinkTest'],
            )
        endif
        mopacc_upstream_stub = shared_library(
            'mopacc_upstream_stub',
            sources: ['tests/mopacc_upstream_stub.c'],
            install: false,
        )
        mopacc_upstream_env = environment(
            {'RGPOT_MOPACC_ENGINE': mopacc_upstream_stub.full_path()},
        )
        mopac_upstream_abi_test = executable(
            'mopac_upstream_abi_test',
            sources: ['tests/MOPACUpstreamAbiTest.cc'],
            dependencies: test_deps,
            include_directories: _incdirs + ['.'],
            cpp_args: test_args,
            link_with: _linkto,
            link_language: 'cpp',
        )
        test(
            'MOPACUpstreamAbiTest',
            mopac_upstream_abi_test,
            env: mopacc_upstream_env,
            depends: mopacc_upstream_stub,
            kwargs: _rt_kw['MOPACUpstreamAbiTest'],
        )
        mopacc_gate_env = environment()
        mopacc_gate_libs = []
        # name, c abi, lib abi, new layout, result size, params size,
        # set_params status; see tests/mopacc_abi_gate_engine.c.
        foreach gate : [
            ['ABI1', '1', '1', '0', '0', '0', '0'],
            ['NO_C_ABI', '0', '2', '1', '1', '1', '0'],
            ['C_ABI1', '1', '2', '1', '1', '1', '0'],
            ['ABI3', '3', '3', '1', '1', '1', '0'],
            ['ABI2_NO_LIB_ABI', '2', '0', '1', '1', '1', '0'],
            ['ABI2_LIB_ABI1', '2', '1', '1', '1', '1', '0'],
            ['ABI2_LIB_ABI3', '2', '3', '1', '1', '1', '0'],
            ['ABI2_OLD_LAYOUT', '2', '2', '0', '1', '1', '0'],
            ['ABI2_NO_RESULT_SIZE', '2', '2', '1', '0', '1', '0'],
            ['ABI2_BAD_RESULT_SIZE', '2', '2', '1', '2', '1', '0'],
            ['ABI2_NO_PARAMS_SIZE', '2', '2', '1', '1', '0', '0'],
            ['ABI2_BAD_PARAMS_SIZE', '2', '2', '1', '1', '2', '0'],
            ['ABI2_SET_PARAMS_FAILS', '2', '2', '1', '1', '1', '7'],
            ['ABI2_OK', '2', '2', '1', '1', '1', '0'],
        ]
            gate_lib = shared_library(
                'mopacc_gate_' + gate[0].to_lower(),
                sources: ['tests/mopacc_abi_gate_engine.c'],
                c_args: [
                    '-DGATE_C_ABI=' + gate[1],
                    '-DGATE_LIB_ABI=' + gate[2],
                    '-DGATE_NEW_LAYOUT=' + gate[3],
                    '-DGATE_RESULT_SIZE=' + gate[4],
                    '-DGATE_PARAMS_SIZE=' + gate[5],
                    '-DGATE_SET_PARAMS_STATUS=' + gate[6],
                ],
                install: false,
            )
            mopacc_gate_libs += gate_lib
            mopacc_gate_env.set(
                'RGPOT_MOPACC_GATE_' + gate[0],
                gate_lib.full_path(),
            )
        endforeach
        mopac_abi_gate_test = executable(
            'mopac_abi_gate_test',
            sources: ['tests/MOPACAbiGateTest.cc'],
            dependencies: test_deps,
            include_directories: _incdirs + ['.'],
            cpp_args: test_args,
            link_with: _linkto,
            link_language: 'cpp',
        )
        test(
            'MOPACAbiGateTest',
            mopac_abi_gate_test,
            env: mopacc_gate_env,
            depends: mopacc_gate_libs,
            kwargs: _rt_kw['MOPACAbiGateTest'],
        )
        test(
            'test_mopac_abi',
            executable(
                'test_mopac_abi',
                sources: ['tests/test_mopac_abi_main.c'],
                dependencies: [mopac_abi_stub_dep],
                include_directories: include_directories('rgpot/MOPACPot'),
            ),
            kwargs: _rt_kw['test_mopac_abi'],
        )
        # GPRPot over a stand-in for libgpridge, and over gpridge itself where
        # GPRIDGE_LIBRARY or the dynamic linker names one. One thread keeps
        # the sums of two fits in the same order.
        if host_system != 'windows'
            gpridge_fake_paths = {}
            gpridge_fakes = []
            foreach variant, defines : {
                '': [],
                '_MAJOR2': [
                    '-DGPRIDGE_FAKE_ABI_MAJOR=2',
                    '-DGPRIDGE_FAKE_ABI_MINOR=0',
                ],
                '_MINOR12': ['-DGPRIDGE_FAKE_ABI_MINOR=12'],
                '_LACKING': ['-DGPRIDGE_FAKE_LACKS_ACTION'],
                '_OTHER': ['-DGPRIDGE_FAKE_EMPTY'],
            }
                gpridge_fake = shared_library(
                    'gpridge_fake' + variant.to_lower(),
                    sources: ['tests/gpridge_fake_library.cc'],
                    dependencies: gpridge_headers_dep,
                    cpp_args: defines,
                    install: false,
                )
                gpridge_fakes += gpridge_fake
                gpridge_fake_paths += {
                    'RGPOT_GPRIDGE_FAKE' + variant: gpridge_fake.full_path(),
                }
            endforeach
            gpridge_fake_env = environment(
                gpridge_fake_paths + {
                    'OMP_NUM_THREADS': '1',
                    'OPENBLAS_NUM_THREADS': '1',
                },
            )
            test(
                'GPRPotTest',
                executable(
                    'gpr_pot_test',
                    sources: [
                        'tests/GPRPotTest.cc',
                        'tests/GPRPotGpridgeTest.cc',
                    ],
                    dependencies: test_deps + [gpridge_headers_dep],
                    include_directories: _incdirs + ['.'],
                    cpp_args: test_args,
                    link_with: _linkto,
                    link_language: 'cpp',
                ),
                env: gpridge_fake_env,
                depends: gpridge_fakes,
                kwargs: _rt_kw['GPRPotTest'],
            )
        endif
    endif

    # asv loads this shared library and times one force call per method.
    # Built with the tests because it links the same pot archives.
    # Client-only builds never define rgpot_core or the pot archives.
    if has_fortran and not get_option('with_rpc_client_only')
        asv_fastpath = shared_library(
            'asv_fastpath',
            sources: [files('../benchmarks/asv_fastpath.cc')],
            dependencies: rgpot_deps,
            include_directories: _incdirs,
            link_with: [
                rgpot_core,
                lennard_jones,
                morse,
                fortran_kernels,
                rgpot_halfshell,
                rgpot_minimage,
                rgpot_exact_fma,
            ],
            cpp_args: [
                '-DRGPOT_ASV_DATA="@0@"'.format(
                    meson.project_source_root() / 'benchmarks' / 'data',
                ),
            ] + _mingw_string_args,
            install: false,
        )
    endif

    calculator_group_test_exe = disabler()
    _rt_exes = {}
    foreach _rt : _rt_tests
        if _rt[1] != 'unit'
            continue
        endif
        # The fused-scan oracles are plain multiplies and adds, the same
        # form as the cluster kernel. Apple
        # Clang fuses those products unless contraction is off, and the
        # sums then miss by an ulp. ReducedPair.cc is built unfused, and
        # its test compares exactly against the same expressions.
        case_args = test_args
        if _rt[3]
            case_args += _fp_contract_off
        endif
        # The calculator-group symbol check opens librgpot.so when meson
        # builds one, and otherwise looks the symbols up in the test
        # binary, which then has to export them.
        if _rt[0] == 'CalculatorGroupTest'
            if get_option('default_library') == 'static'
                _export_dynamic = true
            else
                _export_dynamic = false
                case_args += [
                    '-DRGPOT_TEST_SHARED_LIBRARY',
                    '-DRGPOT_TEST_SHARED_LIBRARY_PATH="@0@"'.format(
                        rgpot.full_path(),
                    ),
                ]
            endif
        else
            _export_dynamic = false
        endif
        # The guard is a second unit, compiled without the force-included
        # string header. It references starts_with and ends_with. This
        # unit's header emits them. Dropping the header, or the
        # instantiations, leaves the guard undefined.
        _test_objects = []
        if (
            _rt[0] == 'Cxx20StringTest'
            and host_system == 'windows'
            and cppc.get_id() == 'gcc'
        )
            case_args += ['-O2']
            _test_objects += custom_target(
                'cxx20_string_guard',
                input: files('tests/Cxx20StringGuard.cc'),
                output: 'cxx20_string_guard.o',
                command: [
                    cppc.cmd_array()[-1],
                    '-std=c++20',
                    '-O0',
                    '-fno-inline',
                    '-c',
                    '@INPUT@',
                    '-o',
                    '@OUTPUT@',
                ],
            )
        endif
        if _rt[0] == 'ModelPotsTest'
            # This test links the model C API archive directly. On Windows its
            # declarations must not name DLL import thunks.
            case_args += ['-DRGPOT_MODEL_BUILD']
        endif
        if _rt[0] == 'LinkcellLoaderTest' or _rt[0] == 'MinimageLoaderTest'
            case_args += _rgpot_loader_args
        endif
        if _rt[0] == 'MdProjectedLangevinTest' and get_option('b_coverage')
            # b_coverage defines RGPOT_COVERAGE, so trajectory() in the
            # test cuts the free-energy case to a quarter of its steps.
            # The checks stay the same. The registry entry for this
            # test states its timeout and how that timeout is scaled.
            case_args += ['-DRGPOT_COVERAGE']
        endif
        _test_exe = executable(
            _rt[2][0],
            sources: ['tests/' + _rt[2][1]],
            objects: _test_objects,
            dependencies: test_deps,
            include_directories: _incdirs + ['.'],
            cpp_args: case_args,
            link_with: _linkto,
            link_language: 'cpp',
            build_rpath: _metatomic_build_rpath,
            export_dynamic: _export_dynamic,
        )
        _case_depends = []
        _case_kw = _rt_kw[_rt[0]]
        if _rt[0] == 'CalculatorGroupTest'
            _case_depends += [rgpot]
        endif
        if _rt[0] == 'LinkcellLoaderTest' or _rt[0] == 'MinimageLoaderTest'
            _case_depends += _beside_copies
        endif
        if _rt[0].startswith('Potserv') or _rt[0] == 'RpcClientBatchTest'
            _case_depends += [server]
            _case_env = _case_kw.get('env', {}) + {
                'RGPOT_POTSERV': server.full_path(),
            }
            _case_kw += {'env': _case_env}
        endif
        if _case_depends.length() > 0
            test(
                _rt[0],
                _test_exe,
                args: _rt[2].slice(2, _rt[2].length()),
                depends: _case_depends,
                kwargs: _case_kw,
            )
        else
            test(
                _rt[0],
                _test_exe,
                args: _rt[2].slice(2, _rt[2].length()),
                kwargs: _case_kw,
            )
        endif
        _rt_exes += {_rt[0]: _test_exe}
        if _rt[0] == 'CalculatorGroupTest'
            calculator_group_test_exe = _test_exe
        endif
    endforeach
    foreach _rt : _rt_tests
        if _rt[1] == 'rerun'
            if (
                _rt[0] == 'LinkcellLoaderMissing'
                or _rt[0] == 'MinimageLoaderMissing'
            )
                test(
                    _rt[0],
                    _rt_exes[_rt[2][0]],
                    args: _rt[2].slice(1, _rt[2].length()),
                    depends: _beside_copies,
                    kwargs: _rt_kw[_rt[0]],
                )
            else
                test(
                    _rt[0],
                    _rt_exes[_rt[2][0]],
                    args: _rt[2].slice(1, _rt[2].length()),
                    kwargs: _rt_kw[_rt[0]],
                )
            endif
        endif
    endforeach
    _nlist_link = [
        rgpot_halfshell,
        rgpot_minimage,
        rgpot_exact_fma,
    ]
    if not get_option('with_rpc_client_only')
        _nlist_link += [rgpot_core]
    endif
    foreach _rt : _rt_tests
        if _rt[1] == 'nlist'
            test(
                _rt[0],
                executable(
                    _rt[2][0],
                    sources: ['examples/' + _rt[2][1]],
                    include_directories: _incdirs + ['.'],
                    c_args: _args,
                    cpp_args: _args,
                    dependencies: [mingw_omp_join_dep],
                    link_with: _nlist_link,
                    link_language: 'cpp',
                ),
                kwargs: _rt_kw[_rt[0]],
            )
        endif
    endforeach
    # socketpair, fork and waitpid. Windows has no POSIX process pair.
    if _rpc_stack and host_machine.system() != 'windows'
        _capnp_dep = dependency('capnp')
        _capnpc_dep = dependency('capnpc')
        test(
            'nlist_stream',
            executable(
                'nlist_stream',
                sources: ['examples/nlist_stream.cc'],
                include_directories: _incdirs + ['.'],
                cpp_args: _args,
                dependencies: [_capnp_dep, _capnpc_dep],
                link_with: _nlist_link,
            ),
            args: [rgpot_schema.full_path()],
            kwargs: _rt_kw['nlist_stream'],
        )
        _capnp_tool = find_program('capnp', required: false)
        if _capnp_tool.found()
            test(
                'nlist_capnp_roundtrip',
                find_program('python3', 'python'),
                args: [
                    meson.current_source_dir() / 'tests' / 'test_nlist_capnp.py',
                    meson.project_source_root(),
                    _capnp_tool.full_path(),
                    rgpot_schema.full_path(),
                ],
                kwargs: _rt_kw['nlist_capnp_roundtrip'],
            )
        endif
    endif
    _rustc = find_program('rustc', required: false)
    if _rustc.found()
        _nlist_rust_args = [
            meson.current_source_dir() / 'examples' / 'nlist_rust_test.sh',
            meson.project_source_root(),
            meson.current_build_dir(),
        ]
        if _cxx_rt_flag != ''
            _nlist_rust_args += [_cxx_rt_flag]
        endif
        if _sanitize != 'none'
            _nlist_rust_args += ['-fsanitize=' + _sanitize]
        endif
        _nlist_rust_cc = cc.cmd_array()
        _nlist_rust_cxx = cppc.cmd_array()
        _nlist_rust_env = {
            'CC': _nlist_rust_cc[_nlist_rust_cc.length() - 1],
            'CXX': _nlist_rust_cxx[_nlist_rust_cxx.length() - 1],
            'RUSTC': _rustc.full_path(),
        }
        if 'thread' in _sanitize
            _nlist_rust_env += {'TSAN_OPTIONS': _tsan_options}
        endif
        if rust_target != ''
            _nlist_rust_env += {
                'RGPOT_RUST_TARGET': rust_target,
                'CXX': rust_linker,
            }
        endif
        if exe_wrapper_args.length() > 0
            _nlist_rust_env += {
                'RGPOT_EXE_WRAPPER': exe_wrapper_args[0].full_path(),
            }
        endif
        test(
            'nlist_rust',
            find_program('sh'),
            args: _nlist_rust_args,
            env: _nlist_rust_env,
            depends: _nlist_link,
        )
    endif
    if not get_option('with_rpc_client_only')
        # Same fold, compiled once per instruction set. The driver checks
        # the CPU and prints skip when the binary cannot run here.
        # Contraction is the probe above. A literal -ffp-contract=off
        # on the hash driver is ignored by clang-cl, and
        # get_supported_arguments drops that spelling.
        _isa_specs = [
            [
                'scalar',
                _fp_contract_off + [
                    '-fno-tree-vectorize',
                    '-mno-avx',
                    '-mno-fma',
                ],
            ],
            ['sse2', _fp_contract_off + ['-msse2', '-mno-avx', '-mno-fma']],
            ['avx2', _fp_contract_off + ['-mavx2', '-mfma']],
            ['avx512', _fp_contract_off + ['-mavx512f']],
            ['neon', _fp_contract_off],
        ]
        _isa_exes = []
        foreach spec : _isa_specs
            _isa_args = cppc.get_supported_arguments(spec[1])
            if spec[0] == 'neon' and host_machine.cpu_family() == 'x86_64'
                continue
            endif
            if spec[0] != 'neon' and host_machine.cpu_family() != 'x86_64'
                continue
            endif
            if spec[0] != 'neon' and _isa_args.length() < spec[1].length()
                continue
            endif
            _isa_lib = static_library(
                'minimage_' + spec[0],
                files('rgpot/nlist/MinimumImage.cpp'),
                include_directories: _incdirs,
                cpp_args: _args + _isa_args + _no_tsan_ifunc,
                pic: true,
                install: false,
            )
            _isa_exes += executable(
                'minimage_hash_' + spec[0],
                sources: ['tests/minimage_isa_hash_main.cc'],
                include_directories: _incdirs + ['.'],
                cpp_args: _fp_contract_off + [
                    '-DRGPOT_MINIMAGE_ISA_' + spec[0].to_upper(),
                ],
                link_whole: [_isa_lib, rgpot_exact_fma],
                install: false,
            )
        endforeach
        executable(
            'minimage_bench',
            sources: ['tests/MinImageBench.cc'],
            include_directories: _incdirs + ['.'],
            cpp_args: test_args,
            dependencies: test_deps,
            link_with: _linkto,
            link_language: 'cpp',
            install: false,
        )
        if _isa_exes.length() > 0
            test(
                'MinImageIsaVariants',
                find_program(
                    meson.project_source_root() / 'ci/gha/check_minimage_isa.sh',
                ),
                args: [
                    'd6f5cbaa04ac49e6f02ee64c10eb83d44d951756556924dcc17966453dcd8b11',
                ] + exe_wrapper_args + ['--'] + _isa_exes,
            )
        endif
        test(
            'ExactFmaEq',
            executable(
                'exact_fma_eq',
                sources: ['tests/exact_fma_eq.cc'],
                include_directories: _incdirs,
                cpp_args: _args + _fp_contract_off,
                # exp.cc's pair loops call MinimumImage::fold.
                link_whole: [rgpot_exact_fma, rgpot_minimage],
                install: false,
            ),
        )
        test(
            'ExpFixedEq',
            executable(
                'exp_fixed_eq',
                sources: ['tests/exp_fixed_eq.cc'],
                include_directories: _incdirs,
                cpp_args: _args + _fp_contract_off,
                link_whole: [rgpot_exact_fma, rgpot_minimage],
                install: false,
            ),
        )
        test(
            'EamExpEq',
            executable(
                'eam_exp_eq',
                sources: ['tests/eam_exp_eq.cc'],
                include_directories: _incdirs,
                cpp_args: _args + _fp_contract_off,
                link_whole: [rgpot_exact_fma, rgpot_minimage],
                install: false,
            ),
        )
        test(
            'FmaPathEq',
            executable(
                'fma_path_eq',
                sources: ['tests/fma_path_eq.cc'],
                include_directories: _incdirs + ['.'],
                cpp_args: test_args + _fp_contract_off,
                dependencies: test_deps,
                link_with: _linkto,
                link_language: 'cpp',
                install: false,
            ),
        )
        layout_fixture = shared_library(
            'rgpot_layout_fixture',
            sources: ['tests/layout_fixture.cc'],
            include_directories: _incdirs + ['.'],
            dependencies: has_fmt ? [fmt_dep] : [],
            cpp_args: test_args,
            link_with: rgpot,
            gnu_symbol_visibility: 'hidden',
            install: false,
        )
        _layout_env = {'RGPOT_LAYOUT_FIXTURE': layout_fixture.full_path()}
        if get_option('default_library') != 'static'
            _layout_env += {'RGPOT_SHARED_LIBRARY': '1'}
        endif
        # Links librgpot, which imports libgomp-1.dll. A static libgomp
        # in this executable would be a second runtime, and --wrap
        # cannot see pthread_detach inside that DLL.
        test(
            'CxxLayoutTest',
            executable(
                'cxx_layout_test',
                sources: ['tests/CxxLayoutTest.cc'],
                dependencies: [catch2_dep, _dl_dep] + (has_fmt ? [fmt_dep] : []),
                include_directories: _incdirs + ['.'],
                cpp_args: test_args,
                link_with: rgpot,
                link_language: 'cpp',
            ),
            env: _layout_env,
            depends: [layout_fixture],
            kwargs: _rt_kw['CxxLayoutTest'],
        )
        simd_env = executable(
            'simd_env',
            sources: ['tests/simd_env.cc'],
            dependencies: _deps + fortran_rt_deps,
            include_directories: _incdirs + ['.'],
            cpp_args: _args,
            link_with: _linkto,
            link_language: 'cpp',
        )
        test(
            'simd-env-scalar',
            simd_env,
            args: ['known', 'scalar'],
            kwargs: _rt_kw['simd-env-scalar'],
        )
        test(
            'simd-env-unknown',
            simd_env,
            args: ['unknown'],
            kwargs: _rt_kw['simd-env-unknown'],
        )
        test(
            'simd-env-rvv',
            simd_env,
            args: ['known', 'rvv'],
            kwargs: _rt_kw['simd-env-rvv'],
        )
        test(
            'simd-env-avx2',
            simd_env,
            args: ['known', 'avx2'],
            kwargs: _rt_kw['simd-env-avx2'],
        )
        if host_system != 'windows'
            # The generic engine table over a stand-in backend: no rpc stack,
            # no torch.
            engine_stub = shared_library(
                'engine_stub',
                [
                    'tests/engine_stub.cc',
                    'rgpot/engine/EngineTable.cc',
                    engine_abi_stamp_source,
                ],
                include_directories: _incdirs + ['.'],
                cpp_args: test_args + _fp_contract_off + [
                    '-DRGPOT_ENGINE_BUILD',
                    '-DRGPOT_ENGINE_PROJECT_VERSION="@0@"'.format(
                        meson.project_version(),
                    ),
                ],
                dependencies: test_deps,
                install: false,
            )
            engine_stub_env = environment()
            engine_stub_env.set('RGPOT_ENGINE_STUB', engine_stub.full_path())
            engine_stub_env.set(
                'RGPOT_ENGINE_STUB_MODEL',
                meson.current_build_dir() / 'engine_stub_model.bin',
            )
            test(
                'EngineAdapterTest',
                executable(
                    'engine_adapter_test',
                    sources: ['tests/EngineAdapterTest.cc'],
                    dependencies: test_deps,
                    include_directories: _incdirs + ['.'],
                    cpp_args: test_args,
                    link_language: 'cpp',
                ),
                env: engine_stub_env,
                depends: [engine_stub],
                kwargs: _rt_kw['EngineAdapterTest'],
            )
        endif
        relink_engines = []
        foreach _energy : ['1.0', '2.0']
            relink_engines += shared_library(
                'external_relink_engine_' + _energy.split('.')[0],
                sources: ['tests/external_relink_engine.c'],
                include_directories: _incdirs,
                c_args: ['-DRGPOT_ENGINE_BUILD', '-DRELINK_ENERGY=' + _energy],
                install: false,
            )
        endforeach
        relink_env = environment()
        relink_env.set(
            'RGPOT_RELINK_ENGINE_FIRST',
            relink_engines[0].full_path(),
        )
        relink_env.set(
            'RGPOT_RELINK_ENGINE_SECOND',
            relink_engines[1].full_path(),
        )
        test(
            'ExternalPotRelinkTest',
            executable(
                'external_pot_relink_test',
                sources: ['tests/ExternalPotRelinkTest.cc'],
                dependencies: test_deps,
                include_directories: _incdirs + ['.'],
                cpp_args: test_args,
                link_with: _linkto,
                link_language: 'cpp',
            ),
            env: relink_env,
            depends: relink_engines,
            kwargs: _rt_kw['ExternalPotRelinkTest'],
        )
        if host_system == 'linux'
            external_refcount_engine = shared_library(
                'external_refcount_engine',
                sources: ['tests/external_refcount_engine.c'],
                include_directories: _incdirs,
                c_args: ['-DRGPOT_ENGINE_BUILD'],
                install: false,
            )
            external_refcount_empty = shared_library(
                'external_refcount_empty',
                sources: ['tests/external_refcount_empty.c'],
                install: false,
            )
            test(
                'external_engine_refcount',
                executable(
                    'external_engine_refcount',
                    sources: ['tests/external_engine_refcount.cpp'],
                    dependencies: [rgpot_dep],
                    include_directories: _incdirs + ['.'],
                    cpp_args: test_args,
                    link_language: 'cpp',
                ),
                args: [
                    external_refcount_engine.full_path(),
                    external_refcount_empty.full_path(),
                ],
                depends: [external_refcount_engine, external_refcount_empty],
                kwargs: _rt_kw['external_engine_refcount'],
            )
            external_reentrant_engine = shared_library(
                'external_reentrant_engine',
                sources: ['tests/external_reentrant_engine.c'],
                dependencies: [_dl_dep],
                include_directories: _incdirs,
                c_args: ['-DRGPOT_ENGINE_BUILD'],
                install: false,
            )
            test(
                'external_constructor_reentry',
                executable(
                    'external_constructor_reentry',
                    sources: ['tests/external_constructor_reentry.cpp'],
                    dependencies: [rgpot_dep],
                    include_directories: _incdirs + ['.'],
                    cpp_args: test_args,
                    export_dynamic: true,
                    link_language: 'cpp',
                ),
                args: [
                    external_reentrant_engine.full_path(),
                    external_refcount_engine.full_path(),
                ],
                depends: [
                    external_reentrant_engine,
                    external_refcount_engine,
                ],
                kwargs: _rt_kw['external_constructor_reentry'],
            )
            test(
                'external_close_unlocked',
                executable(
                    'external_close_unlocked',
                    sources: ['tests/external_close_unlocked.cpp'],
                    dependencies: [rgpot_dep, dependency('threads')],
                    include_directories: _incdirs + ['.'],
                    cpp_args: test_args,
                    export_dynamic: true,
                    link_language: 'cpp',
                ),
                args: [external_refcount_engine.full_path()],
                depends: [external_refcount_engine],
                kwargs: _rt_kw['external_close_unlocked'],
            )
        endif
        if _rpc_stack and host_system != 'windows'
            engine_table_env = environment()
            engine_table_expect = [
                'CLASSICAL',
                'COMPOSITE',
                'MOPAC',
                'NWCHEM',
                'CPMD',
                'GPR_MODEL',
            ]
            engine_table_depends = [
                classical_engine,
                composite_engine,
                mopac_engine,
                nwchem_engine,
                cpmd_engine,
                cpmdc_fake_engine,
                mopacc_fake_engine,
                gpr_model_engine,
            ] + gpridge_fakes
            engine_table_env.set(
                'RGPOT_ENGINE_CLASSICAL',
                classical_engine.full_path(),
            )
            engine_table_env.set(
                'RGPOT_ENGINE_COMPOSITE',
                composite_engine.full_path(),
            )
            engine_table_env.set('RGPOT_ENGINE_MOPAC', mopac_engine.full_path())
            if get_option('default_library') != 'static'
                engine_table_env.set('RGPOT_LIBRGPOT', rgpot.full_path())
                engine_table_depends += [rgpot]
            endif
            engine_table_env.set(
                'RGPOT_MOPACC_ENGINE',
                mopacc_fake_engine.full_path(),
            )
            engine_table_env.set(
                'RGPOT_ENGINE_NWCHEM',
                nwchem_engine.full_path(),
            )
            engine_table_env.set(
                'RGPOT_ENGINE_CPMD',
                cpmd_engine.full_path(),
            )
            engine_table_env.set(
                'RGPOT_CPMD_ENGINE',
                cpmdc_fake_engine.full_path(),
            )
            engine_table_env.set(
                'RGPOT_ENGINE_GPR_MODEL',
                gpr_model_engine.full_path(),
            )
            foreach _name, _path : gpridge_fake_paths
                engine_table_env.set(_name, _path)
            endforeach
            if has_skala
                engine_table_expect += ['SKALA']
                engine_table_depends += [skala_engine]
                engine_table_env.set(
                    'RGPOT_ENGINE_SKALA',
                    skala_engine.full_path(),
                )
            endif
            if has_xtb
                engine_table_expect += ['XTB']
                engine_table_depends += [xtb_engine]
                engine_table_env.set('RGPOT_ENGINE_XTB', xtb_engine.full_path())
                # As for XTBtest: spinning OpenMP threads slow each rescued
                # SCC case about tenfold, past the default test timeout.
                engine_table_env.set('OMP_NUM_THREADS', '1')
            endif
            if has_dxtb
                engine_table_expect += ['DXTB']
                engine_table_depends += [dxtb_engine]
                engine_table_env.set(
                    'RGPOT_ENGINE_DXTB',
                    dxtb_engine.full_path(),
                )
                engine_table_env.set(
                    'RGPOT_DXTB_PYTHON',
                    dxtb_python.full_path(),
                )
            endif
            if has_metatomic
                engine_table_expect += ['METATOMIC']
                engine_table_depends += [metatomic_engine]
                engine_table_env.set(
                    'RGPOT_ENGINE_METATOMIC',
                    metatomic_engine.full_path(),
                )
                # Models with no weights that read the charge, the spin,
                # both or neither; the last reads both without declaring
                # them.
                _mta_export = meson.project_source_root() / 'scripts' / 'export_tiny_metatomic_model.py'
                foreach _spec : [
                    [
                        ['--inputs=charge,spin_multiplicity'],
                        'MTA_CHARGE_SPIN_PT',
                        'mta-charge-spin.pt',
                    ],
                    [['--inputs=charge'], 'MTA_CHARGE_PT', 'mta-charge.pt'],
                    [['--inputs=spin'], 'MTA_SPIN_PT', 'mta-spin.pt'],
                    [['--inputs='], 'MTA_PLAIN_PT', 'mta-plain.pt'],
                    [
                        ['--inputs=charge,spin_multiplicity', '--undeclared'],
                        'MTA_UNDECLARED_PT',
                        'mta-undeclared.pt',
                    ],
                ]
                    _model = custom_target(
                        'mta-' + _spec[1],
                        output: _spec[2],
                        command: [_uma_py, _mta_export] + _spec[0] + [
                            '--out',
                            '@OUTPUT@',
                        ],
                        build_by_default: false,
                    )
                    engine_table_depends += [_model]
                    engine_table_env.set(_spec[1], _model.full_path())
                endforeach
            endif
            engine_table_env.set(
                'RGPOT_ENGINE_EXPECT',
                ','.join(engine_table_expect),
            )
            test(
                'EngineTableTest',
                executable(
                    'engine_table_test',
                    sources: ['tests/EngineTableTest.cc'],
                    dependencies: test_deps + [capnp_rpc_dep, ptlrpc_dep],
                    include_directories: _incdirs + ['.'],
                    cpp_args: test_args,
                    link_with: _linkto,
                    link_language: 'cpp',
                    build_rpath: _metatomic_build_rpath,
                ),
                env: engine_table_env,
                depends: engine_table_depends,
                workdir: meson.source_root(),
            )
            # makePotential over the classical engine (plugin arm), a
            # stand-in for the released liborcac, and a stand-in that still
            # exports the older struct calls.
            orcac_fake_engine = shared_library(
                'orcac_fake_engine',
                sources: ['tests/orcac_fake_engine.c'],
                include_directories: _incdirs,
                gnu_symbol_visibility: 'hidden',
                install: false,
            )
            orcac_legacy_engine = shared_library(
                'orcac_legacy_engine',
                sources: ['tests/orcac_legacy_engine.c'],
                include_directories: _incdirs,
                gnu_symbol_visibility: 'hidden',
                install: false,
            )
            potential_factory_env = environment()
            potential_factory_env.set(
                'RGPOT_FACTORY_CLASSICAL_ENGINE',
                classical_engine.full_path(),
            )
            potential_factory_env.set(
                'RGPOT_FACTORY_ORCAC_FAKE',
                orcac_fake_engine.full_path(),
            )
            potential_factory_env.set(
                'RGPOT_FACTORY_ORCAC_LEGACY',
                orcac_legacy_engine.full_path(),
            )
            potential_factory_depends = [
                classical_engine,
                orcac_fake_engine,
                orcac_legacy_engine,
            ]
            _orcac_exports = [
                files('../scripts/check_engine_exports.py'),
                files('tests/orcac_abi1_exports.txt'),
            ]
            _orcac_exports_py = find_program('python3', required: false)
            if _orcac_exports_py.found()
                test(
                    'OrcacFakeExports',
                    _orcac_exports_py,
                    args: [
                        _orcac_exports[0],
                        orcac_fake_engine,
                        _orcac_exports[1],
                    ],
                    kwargs: _rt_kw['OrcacFakeExports'],
                )
            endif
            # -Dorcac_main=enabled builds liborcac from the archive in
            # subprojects/orcac.wrap and runs the orca arm against it and
            # that tree's tests/data/fake_orca.sh replay.
            # schema_sync fetches a second archive only to compare the
            # schema; the library builds without it.
            _orcac_main = subproject(
                'orcac',
                required: get_option('orcac_main'),
                default_options: ['with_tests=false', 'schema_sync=disabled'],
            )
            if _orcac_main.found()
                _orcac_wrap = _fs.read('../subprojects/orcac.wrap')
                _orcac_tree = _orcac_wrap.split('directory = ')[1].split('\n')[0].strip()
                _liborcac_main = _orcac_main.get_variable('liborcac')
                potential_factory_env.set(
                    'RGPOT_FACTORY_ORCAC_REAL',
                    _liborcac_main.full_path(),
                )
                potential_factory_env.set(
                    'RGPOT_FACTORY_ORCAC_DATA',
                    meson.global_source_root() / 'subprojects' / _orcac_tree / 'tests' / 'data',
                )
                potential_factory_depends += [_liborcac_main]
                if _orcac_exports_py.found()
                    test(
                        'OrcacMainExports',
                        _orcac_exports_py,
                        args: [
                            _orcac_exports[0],
                            _liborcac_main,
                            _orcac_exports[1],
                        ],
                        kwargs: _rt_kw['OrcacMainExports'],
                    )
                endif
            endif
            test(
                'PotentialFactoryTest',
                executable(
                    'potential_factory_test',
                    sources: ['tests/PotentialFactoryTest.cc'],
                    dependencies: test_deps + [
                        capnp_rpc_dep,
                        ptlrpc_dep,
                        _dl_dep,
                    ],
                    include_directories: _incdirs + ['.'],
                    cpp_args: test_args,
                    link_with: _linkto,
                    link_language: 'cpp',
                    build_rpath: _metatomic_build_rpath,
                ),
                env: potential_factory_env,
                depends: potential_factory_depends,
                kwargs: _rt_kw['PotentialFactoryTest'],
            )
            # EnginePot over an engine that learns from its calls.
            learning_engine_fake = shared_library(
                'learning_engine_fake',
                sources: ['tests/learning_engine_fake.c'],
                include_directories: _incdirs,
                c_args: ['-DRGPOT_ENGINE_BUILD'],
                install: false,
            )
            test(
                'LearningEngineTest',
                executable(
                    'learning_engine_test',
                    sources: ['tests/LearningEngineTest.cc'],
                    dependencies: test_deps + [_dl_dep],
                    include_directories: _incdirs + ['.'],
                    cpp_args: test_args,
                    link_with: _linkto,
                    link_language: 'cpp',
                    build_rpath: _metatomic_build_rpath,
                ),
                env: {
                    'RGPOT_LEARNING_ENGINE': learning_engine_fake.full_path(),
                },
                depends: [learning_engine_fake],
                kwargs: _rt_kw['LearningEngineTest'],
            )
            # The gpr arm of a PotentialConfig over the stand-in of GPRPotTest.
            test(
                'GprArmTest',
                executable(
                    'gpr_arm_test',
                    sources: ['tests/GprArmTest.cc'],
                    dependencies: test_deps + [capnp_rpc_dep, ptlrpc_dep],
                    include_directories: _incdirs + ['.'],
                    cpp_args: test_args,
                    link_with: _linkto,
                    link_language: 'cpp',
                    build_rpath: _metatomic_build_rpath,
                ),
                env: gpridge_fake_env,
                depends: gpridge_fakes,
                kwargs: _rt_kw['GprArmTest'],
            )
            # The same arm through the RPC server.
            potserv_gpr_env = gpridge_fake_env
            potserv_gpr_env.set('RGPOT_POTSERV', server.full_path())
            test(
                'PotservGprTest',
                executable(
                    'potserv_gpr_test',
                    sources: ['tests/PotservGprTest.cc'],
                    dependencies: test_deps + [capnp_rpc_dep, ptlrpc_dep],
                    include_directories: _incdirs + ['.'],
                    cpp_args: test_args,
                    link_with: _linkto,
                    link_language: 'cpp',
                    build_rpath: _metatomic_build_rpath,
                ),
                env: potserv_gpr_env,
                depends: gpridge_fakes + [server],
                kwargs: _rt_kw['PotservGprTest'],
            )
            # The message of an engine at a client of potserv.
            test(
                'PotservEngineMessageTest',
                executable(
                    'potserv_engine_message_test',
                    sources: ['tests/PotservEngineMessageTest.cc'],
                    dependencies: test_deps + [
                        capnp_rpc_dep,
                        ptlrpc_dep,
                        pot_bridge_dep,
                    ],
                    include_directories: _incdirs + ['.'],
                    cpp_args: test_args,
                    link_with: _linkto,
                    link_language: 'cpp',
                    build_rpath: _metatomic_build_rpath,
                ),
                env: environment(
                    {
                        'RGPOT_NWCHEM_ENGINE': nwchemc_fake_engine.full_path(),
                        'RGPOT_POTSERV': server.full_path(),
                    },
                ),
                depends: [nwchemc_fake_engine, server],
                kwargs: _rt_kw['PotservEngineMessageTest'],
            )
            if has_qmc
                # QMCPot over a stand-in libqmcpackc: the thirteen profile
                # symbols with the engine's session semantics, no QMCPACK.
                qmcpackc_fake_engine = shared_library(
                    'qmcpackc_fake_engine',
                    sources: ['tests/qmcpackc_fake_engine.cc'],
                    cpp_args: _build_identity_args,
                    dependencies: [ptlrpc_dep],
                    include_directories: _incdirs + ['.'],
                    install: false,
                )
                qmcpackc_fake_env = environment()
                qmcpackc_fake_env.set(
                    'RGPOT_QMCPACKC_ENGINE',
                    qmcpackc_fake_engine.full_path(),
                )
                test(
                    'QMCPotTest',
                    executable(
                        'qmc_pot_test',
                        sources: ['tests/QMCPotTest.cc'],
                        dependencies: test_deps + [ptlrpc_dep],
                        include_directories: _incdirs + ['.'],
                        cpp_args: test_args,
                        link_with: _linkto,
                        link_language: 'cpp',
                        build_rpath: _metatomic_build_rpath,
                    ),
                    env: qmcpackc_fake_env,
                    depends: qmcpackc_fake_engine,
                    kwargs: _rt_kw['QMCPotTest'],
                )
                # What every frontend does with a message on a successful
                # result. QMCPot is the last of them to get its stand-in.
                engine_note_env = environment(
                    {
                        'RGPOT_NOTE_MOPACC': mopacc_fake_engine.full_path(),
                        'RGPOT_NWCHEM_ENGINE': nwchemc_fake_engine.full_path(),
                        'RGPOT_NOTE_CPMDC': cpmdc_fake_engine.full_path(),
                        'RGPOT_NOTE_CPMDC_GRADIENT': cpmdc_gradient_engine.full_path(),
                        'RGPOT_ORCAC_ENGINE': orcac_fake_engine.full_path(),
                        'RGPOT_LAMMPC_ENGINE': lammpc_fake_libs['lammpc_fake_engine'].full_path(),
                        'RGPOT_QMCPACKC_ENGINE': qmcpackc_fake_engine.full_path(),
                    },
                )
                test(
                    'EngineNoteTest',
                    executable(
                        'engine_note_test',
                        sources: ['tests/EngineNoteTest.cc'],
                        dependencies: test_deps + [ptlrpc_dep],
                        include_directories: _incdirs + ['.'],
                        cpp_args: test_args,
                        link_with: _linkto,
                        link_language: 'cpp',
                        build_rpath: _metatomic_build_rpath,
                    ),
                    env: engine_note_env,
                    depends: [
                        mopacc_fake_engine,
                        nwchemc_fake_engine,
                        cpmdc_fake_engine,
                        cpmdc_gradient_engine,
                        orcac_fake_engine,
                        lammpc_fake_libs['lammpc_fake_engine'],
                        qmcpackc_fake_engine,
                    ],
                    kwargs: _rt_kw['EngineNoteTest'],
                )
                # -Dqmcpackc_main=enabled builds libqmcpackc from the archive
                # of subprojects/qmcpackc.wrap and runs QMCPot over it, with
                # the engine's own stand-in for the qmcpack executable and
                # its helium templates.
                _qmcpackc_main = subproject(
                    'qmcpackc',
                    required: get_option('qmcpackc_main'),
                    default_options: [
                        'with_tests=false',
                        'with_examples=false',
                        'schema_sync=disabled',
                    ],
                )
                _qmcpackc_py = find_program('python3', required: false)
                if _qmcpackc_main.found() and _qmcpackc_py.found()
                    _qmcpackc_wrap = _fs.read('../subprojects/qmcpackc.wrap')
                    _qmcpackc_tree = _qmcpackc_wrap.split('directory = ')[1].split(
                        '\n',
                    )[0].strip()
                    _libqmcpackc_main = _qmcpackc_main.get_variable(
                        'libqmcpackc',
                    )
                    qmcpackc_main_env = environment()
                    qmcpackc_main_env.set(
                        'RGPOT_QMCPACKC_REAL',
                        _libqmcpackc_main.full_path(),
                    )
                    qmcpackc_main_env.set(
                        'RGPOT_QMCPACKC_TREE',
                        meson.global_source_root() / 'subprojects' / _qmcpackc_tree,
                    )
                    qmcpackc_main_env.set(
                        'RGPOT_QMCPACKC_PYTHON',
                        _qmcpackc_py.full_path(),
                    )
                    test(
                        'QMCPotEngineTest',
                        executable(
                            'qmc_pot_engine_test',
                            sources: ['tests/QMCPotEngineTest.cc'],
                            dependencies: test_deps + [ptlrpc_dep],
                            include_directories: _incdirs + ['.'],
                            cpp_args: test_args,
                            link_with: _linkto,
                            link_language: 'cpp',
                            build_rpath: _metatomic_build_rpath,
                        ),
                        env: qmcpackc_main_env,
                        depends: _libqmcpackc_main,
                        kwargs: _rt_kw['QMCPotEngineTest'],
                    )
                endif
            endif
        endif
        if has_dxtb
            dxtb_test_env = environment()
            dxtb_test_env.set(
                'RGPOT_ENGINE_DXTB',
                dxtb_engine.full_path(),
            )
            dxtb_test_env.set(
                'RGPOT_DXTB_PYTHON',
                dxtb_python.full_path(),
            )
            dxtb_test_depends = [dxtb_engine]
            if has_xtb
                dxtb_test_env.set(
                    'RGPOT_ENGINE_XTB',
                    xtb_engine.full_path(),
                )
                dxtb_test_depends += [xtb_engine]
            endif
            test(
                'DxtbEngineTest',
                dxtb_python,
                args: ['-m', 'pytest', '-s', files('tests/test_dxtb_engine.py')],
                env: dxtb_test_env,
                depends: dxtb_test_depends,
                kwargs: _rt_kw['DxtbEngineTest'],
            )
        endif
        python3_prog = find_program('python3', required: false)
        if python3_prog.found()
            cxx_layout_stamp = executable(
                'print_cxx_layout_stamp',
                sources: ['tests/print_cxx_layout_stamp.cc'],
                include_directories: _incdirs + ['.'],
                dependencies: has_fmt ? [fmt_dep] : [],
                cpp_args: _args,
                link_language: 'cpp',
            )
            # engines/meson.build registers CxxSoversion once it has added
            # its own plugins to these lists.
            cxx_soversion_prog = python3_prog
            cxx_soversion_args = [
                files('tests/check_cxx_soversion.py'),
                rgpot_cxx_soversion,
                rgpot_plugin_umbrella.full_path(),
                cxx_layout_stamp.full_path(),
            ]
            cxx_soversion_depends = [rgpot_plugin_umbrella, cxx_layout_stamp]
            if has_fortran and host_system != 'windows'
                cxx_soversion_args += [rgpot_cuh2.full_path()]
                cxx_soversion_depends += [rgpot_cuh2]
            endif
            if _rpc_stack and host_system != 'windows'
                cxx_soversion_args += [
                    classical_engine.full_path(),
                    composite_engine.full_path(),
                    mopac_engine.full_path(),
                    nwchem_engine.full_path(),
                    gpr_model_engine.full_path(),
                ]
                cxx_soversion_depends += [
                    classical_engine,
                    composite_engine,
                    mopac_engine,
                    nwchem_engine,
                    gpr_model_engine,
                ]
                if has_skala
                    cxx_soversion_args += [skala_engine.full_path()]
                    cxx_soversion_depends += [skala_engine]
                endif
            endif
        endif
    endif
    if _mpi_dep.found() and not is_disabler(calculator_group_test_exe)
        _calc_mpiexec = find_program('mpirun', 'mpiexec', required: false)
        if _calc_mpiexec.found()
            calculator_group_mpi_sh = find_program(
                meson.current_source_dir() / 'tests/calculator_group_mpi.sh',
            )
            test(
                'CalculatorGroupShare',
                calculator_group_mpi_sh,
                args: [calculator_group_test_exe.full_path(), 'share'],
                depends: [calculator_group_test_exe],
                kwargs: _rt_kw['CalculatorGroupShare'],
            )
            test(
                'CalculatorGroupBadOwner',
                calculator_group_mpi_sh,
                args: [calculator_group_test_exe.full_path(), 'bad-owner'],
                depends: [calculator_group_test_exe],
                kwargs: _rt_kw['CalculatorGroupBadOwner'],
            )
        endif
    endif

    if has_dftd3 or has_dftd4
        test(
            'DftdGoldens',
            executable(
                'dftd_golden_test',
                sources: ['tests/DftdGoldenTest.cc'],
                dependencies: test_deps,
                include_directories: _incdirs + ['.'],
                cpp_args: test_args,
                link_with: _linkto,
                link_language: 'cpp',
            ),
            workdir: meson.source_root(),
            suite: 'dftd',
        )
        executable(
            'dump_dftd_goldens',
            sources: ['tests/dump_dftd_goldens.cc'],
            dependencies: test_deps,
            include_directories: _incdirs + ['.'],
            cpp_args: test_args,
            link_with: _linkto,
            link_language: 'cpp',
            install: false,
        )
    endif

    if has_xckernel
        test(
            'XcKernelGoldens',
            executable(
                'xckernel_test',
                sources: ['tests/XcKernelTest.cc'],
                dependencies: test_deps,
                include_directories: _incdirs + ['.'],
                cpp_args: test_args,
                link_with: _linkto,
                link_language: 'cpp',
            ),
            workdir: meson.source_root(),
            suite: 'xckernel',
        )
        executable(
            'xckernel_bench',
            sources: ['tests/xckernel_bench.cc'],
            dependencies: test_deps,
            include_directories: _incdirs + ['.'],
            cpp_args: test_args,
            link_with: _linkto,
            link_language: 'cpp',
            install: false,
        )
        executable(
            'dump_xckernel_goldens',
            sources: ['tests/dump_xckernel_goldens.cc'],
            dependencies: test_deps,
            include_directories: _incdirs + ['.'],
            cpp_args: test_args,
            link_with: _linkto,
            link_language: 'cpp',
            install: false,
        )
    endif

    if has_xtb
        xtb_test_env = environment()
        xtb_test_env.set('RGPOT_XTB_ENGINE', xtb_engine.full_path())
        # Tells XTBDlopenTest to require that the bare soname resolves, so a
        # broken loader path cannot skip the module-load regression.
        xtb_test_env.set('RGPOT_XTB_EXPECT_BARE_SONAME', '1')
        # OpenMP threads spin while waiting. Beside other tests they slow a
        # hot cluster SCC by more than a hundredfold.
        xtb_test_env.set('OMP_NUM_THREADS', '1')
        # xtb before 6.8.0 reads the parameters of GFN0 from a file and looks
        # for it in XTBPATH, which the conda package does not set.
        if xtb_dep.version().version_compare('<6.8')
            xtb_test_env.set(
                'XTBPATH',
                xtb_dep.get_variable('prefix') / 'share' / 'xtb',
            )
        endif
        # Glibc and dyld snapshot the loader path at exec. setenv inside a
        # Catch process does not make the bare soname visible, so the test
        # environment (and the binary rpath below) publish xtb_engine_dir
        # before XTBDlopenTest starts.
        if host_system == 'windows'
            xtb_test_env.prepend('PATH', xtb_engine_dir, separator: ';')
        elif host_system == 'darwin'
            xtb_test_env.prepend('DYLD_LIBRARY_PATH', xtb_engine_dir)
            xtb_test_env.prepend('DYLD_FALLBACK_LIBRARY_PATH', xtb_engine_dir)
        else
            xtb_test_env.prepend('LD_LIBRARY_PATH', xtb_engine_dir)
        endif
        _xtb_test_rpath = xtb_engine_dir
        if _metatomic_build_rpath != ''
            _xtb_test_rpath = ':'.join([_metatomic_build_rpath, xtb_engine_dir])
        endif
        test(
            'XTBtest',
            executable(
                'xtb_test',
                sources: ['tests/XTBPotTest.cc'],
                dependencies: test_deps,
                include_directories: _incdirs + ['.'],
                cpp_args: test_args,
                link_with: _linkto,
                link_language: 'cpp',
                build_rpath: _xtb_test_rpath,
            ),
            env: xtb_test_env,
            depends: [xtb_engine],
            workdir: meson.source_root(),
            suite: 'xtb',
            # Hot Si13 frames whose SCC runs out its iterations, twice.
            timeout: 120,
        )
        # On its own, because GFN0 changes an old xtb for the whole process.
        xtb_after_gfn0_test = executable(
            'xtb_after_gfn0_test',
            sources: ['tests/XTBAfterGfn0Test.cc'],
            dependencies: test_deps,
            include_directories: _incdirs + ['.'],
            cpp_args: test_args,
            link_with: _linkto,
            link_language: 'cpp',
            build_rpath: _xtb_test_rpath,
        )
        test(
            'XTBAfterGfn0Test',
            xtb_after_gfn0_test,
            args: ['[loaded]'],
            env: xtb_test_env,
            depends: [xtb_engine],
            workdir: meson.source_root(),
            suite: 'xtb',
        )
        test(
            'XTBWithoutGfn0FileTest',
            xtb_after_gfn0_test,
            args: ['[no_file]'],
            env: {
                'OMP_NUM_THREADS': '1',
                'XTBPATH': meson.current_build_dir() / 'no-xtb-parameters',
            },
            workdir: meson.source_root(),
            suite: 'xtb',
        )
        if get_option('with_rust_core')
            test(
                'FusedXtbTest',
                executable(
                    'fused_xtb_test',
                    sources: ['tests/FusedXtbTest.cc'],
                    dependencies: test_deps,
                    include_directories: _incdirs + ['.'],
                    cpp_args: test_args,
                    link_with: _linkto,
                    link_language: 'cpp',
                    build_rpath: _xtb_test_rpath,
                ),
                env: xtb_test_env,
                depends: [xtb_engine],
                workdir: meson.source_root(),
                suite: 'xtb',
                timeout: 120,
            )
        endif
        test(
            'XTBDlopenTest',
            executable(
                'xtb_dlopen_test',
                sources: ['tests/XTBDlopenTest.cc'],
                dependencies: test_deps,
                include_directories: _incdirs + ['.'],
                cpp_args: test_args,
                link_with: _linkto,
                link_language: 'cpp',
                build_rpath: _xtb_test_rpath,
            ),
            env: xtb_test_env,
            depends: [xtb_engine],
            kwargs: _rt_kw['XTBDlopenTest'],
        )
        # Timing microbench: linked vs dlopen (same process OK for xTB).
        xtb_backend_bench = executable(
            'xtb_backend_bench',
            sources: ['tests/xtb_backend_bench.cc'],
            dependencies: test_deps,
            include_directories: _incdirs + ['.'],
            cpp_args: test_args,
            link_with: _linkto,
            link_language: 'cpp',
            build_rpath: _metatomic_build_rpath,
            install: false,
        )
        # Warm versus cold GFN2 single points on (H2O)16 and (H2O)20.
        # Not a default test: the timed run is serial, under hostname bench.
        xtb_warm_bench = executable(
            'xtb_warm_bench',
            sources: ['tests/xtb_warm_bench.cc'],
            dependencies: test_deps,
            include_directories: _incdirs + ['.'],
            cpp_args: test_args,
            link_with: _linkto,
            link_language: 'cpp',
            build_rpath: _metatomic_build_rpath,
            install: false,
        )
    else
        if not get_option('with_rpc_client_only')
            # The dlopen frontend is in librgpot whether or not with_xtb
            # built an engine. Without an engine directory the bare-soname
            # checks skip themselves.
            test(
                'XTBDlopenTest',
                executable(
                    'xtb_dlopen_test',
                    sources: ['tests/XTBDlopenTest.cc'],
                    dependencies: test_deps,
                    include_directories: _incdirs + ['.'],
                    cpp_args: test_args,
                    link_with: _linkto,
                    link_language: 'cpp',
                    build_rpath: _metatomic_build_rpath,
                ),
                kwargs: _rt_kw['XTBDlopenTest'],
            )
        endif
    endif

    if has_xtb or not get_option('with_rpc_client_only')
        xtb_fail_engine = shared_library(
            'xtb_fail_engine',
            sources: ['tests/xtb_fail_engine.cc'],
            include_directories: _incdirs + ['.'],
            cpp_args: test_args + ['-DRGPOT_XTB_ENGINE_BUILD'],
        )
        xtb_fail_env = environment()
        xtb_fail_env.set('RGPOT_XTB_FAIL_ENGINE', xtb_fail_engine.full_path())
        test(
            'XTBDlopenFailTest',
            executable(
                'xtb_dlopen_fail_test',
                sources: ['tests/XTBDlopenFailTest.cc'],
                dependencies: test_deps,
                include_directories: _incdirs + ['.'],
                cpp_args: test_args,
                link_with: _linkto,
                link_language: 'cpp',
                build_rpath: _metatomic_build_rpath,
            ),
            env: xtb_fail_env,
            depends: xtb_fail_engine,
            suite: 'xtb',
        )
    endif

    # Pot microbenchmarks. Own binary, outside the default suite: the cases
    # carry the hidden Catch2 tag pair "[.][benchmark]" and only run when the
    # tag is requested, which `meson test --benchmark` does through args.
    # LJPot lives in rgpot_core, absent from client-only builds.
    if not get_option('with_rpc_client_only')
        pot_bench_args = test_args
        if has_fortran
            pot_bench_args += ['-DRGPOT_BENCH_CUH2']
        endif
        pot_bench = executable(
            'pot_bench',
            sources: ['tests/PotBench.cc'],
            dependencies: test_deps,
            include_directories: _incdirs + ['.'],
            cpp_args: pot_bench_args,
            link_with: _linkto,
            link_language: 'cpp',
            build_rpath: _metatomic_build_rpath,
            install: false,
        )
        benchmark(
            'pot_bench',
            pot_bench,
            args: ['[benchmark]'],
            workdir: meson.source_root(),
            timeout: 300,
        )
        sw_si_bench = executable(
            'sw_si_bench',
            sources: ['tests/sw_si_bench.cc'],
            dependencies: test_deps,
            include_directories: _incdirs + ['.'],
            cpp_args: test_args,
            link_with: _linkto,
            link_language: 'cpp',
            build_rpath: _metatomic_build_rpath,
            install: false,
        )
        benchmark(
            'sw_si_bench',
            sw_si_bench,
            workdir: meson.source_root(),
            timeout: 120,
        )
        tersoff_sic_bench = executable(
            'tersoff_sic_bench',
            sources: ['tests/tersoff_sic_bench.cc'],
            dependencies: test_deps,
            include_directories: _incdirs + ['.'],
            cpp_args: test_args,
            link_with: _linkto,
            link_language: 'cpp',
            build_rpath: _metatomic_build_rpath,
            install: false,
        )
        benchmark(
            'tersoff_sic_bench',
            tersoff_sic_bench,
            workdir: meson.source_root(),
            timeout: 120,
        )
        eam_cell_bench = executable(
            'eam_cell_bench',
            sources: ['tests/eam_cell_bench.cc'],
            dependencies: test_deps,
            include_directories: _incdirs + ['.'],
            cpp_args: test_args,
            link_with: _linkto,
            link_language: 'cpp',
            build_rpath: _metatomic_build_rpath,
            install: false,
        )
        benchmark(
            'eam_cell_bench',
            eam_cell_bench,
            workdir: meson.source_root(),
            timeout: 300,
        )
        classical_scaling_bench = executable(
            'classical_scaling_bench',
            sources: ['tests/classical_scaling_bench.cc'],
            dependencies: test_deps,
            include_directories: _incdirs + ['.'],
            cpp_args: test_args,
            link_with: _linkto,
            link_language: 'cpp',
            build_rpath: _metatomic_build_rpath,
            install: false,
        )
        benchmark(
            'classical_scaling_bench',
            classical_scaling_bench,
            workdir: meson.source_root(),
            timeout: 0,
        )
        sc_call_bench = executable(
            'sc_call_bench',
            sources: ['tests/sc_call_bench.cc'],
            dependencies: test_deps,
            include_directories: _incdirs + ['.'],
            cpp_args: test_args,
            link_with: _linkto,
            link_language: 'cpp',
            build_rpath: _metatomic_build_rpath,
            install: false,
        )
        benchmark(
            'sc_call_bench',
            sc_call_bench,
            workdir: meson.source_root(),
            timeout: 0,
        )
        pair_loop_bench = executable(
            'pair_loop_bench',
            sources: ['tests/pair_loop_bench.cc'],
            dependencies: test_deps,
            include_directories: _incdirs + ['.'],
            cpp_args: test_args,
            link_with: _linkto,
            link_language: 'cpp',
            build_rpath: _metatomic_build_rpath,
            install: false,
        )
        benchmark('pair_loop_bench', pair_loop_bench, timeout: 0)
        meam_stress_bench = executable(
            'meam_stress_bench',
            sources: ['tests/meam_stress_bench.cc'],
            dependencies: test_deps,
            include_directories: _incdirs + ['.'],
            cpp_args: test_args,
            link_with: _linkto,
            link_language: 'cpp',
            build_rpath: _metatomic_build_rpath,
            install: false,
        )
        benchmark(
            'meam_stress_bench',
            meam_stress_bench,
            args: [
                'CppCore/tests/data/meam/library.meam',
                'CppCore/tests/data/meam/Ni.meam',
                'Ni',
                'CppCore/tests/data/meam/ni_cubic.ref',
                '2',
            ],
            workdir: meson.source_root(),
            timeout: 120,
        )
        if find_program('python3', required: false).found()
            _meam_err_args = [
                meson.current_source_dir() / 'tests/check_meam_stress_bench.py',
                meam_stress_bench.full_path(),
            ]
            # Python is the test program, so meson does not prefix wine.
            if exe_wrapper_args.length() > 0
                _meam_err_args += ['--exe-wrapper'] + exe_wrapper_args
            endif
            test(
                'meam_stress_bench_errors',
                find_program('python3'),
                args: _meam_err_args,
                kwargs: _rt_kw['meam_stress_bench_errors'],
            )
        endif
        # Links the static archives even when the umbrella is shared.
        # On _WIN32, RGPOT_STATIC makes RGPOT_API empty, so the call
        # names the plain symbol those archives define. Elsewhere
        # RGPOT_API is the visibility attribute.
        meam_c_entry = executable(
            'meam_c_entry',
            sources: ['tests/meam_c_entry.c'],
            include_directories: _incdirs + ['.'],
            c_args: ['-DRGPOT_STATIC'],
            dependencies: [mingw_omp_join_dep],
            link_with: _linkto,
            link_language: 'cpp',
            build_rpath: _metatomic_build_rpath,
            install: false,
        )
        test('meam_c_entry', meam_c_entry)
        hessian_bench = executable(
            'hessian_bench',
            sources: ['tests/hessian_bench.cc'],
            dependencies: test_deps,
            include_directories: _incdirs + ['.'],
            cpp_args: test_args,
            link_with: _linkto,
            link_language: 'cpp',
            build_rpath: _metatomic_build_rpath,
            install: false,
        )
        benchmark(
            'hessian_bench',
            hessian_bench,
            workdir: meson.source_root(),
            timeout: 0,
        )
        thread_count_bench = executable(
            'thread_count_bench',
            sources: ['tests/thread_count_bench.cc'],
            dependencies: test_deps,
            include_directories: _incdirs + ['.'],
            cpp_args: test_args,
            link_with: _linkto,
            link_language: 'cpp',
            build_rpath: _metatomic_build_rpath,
            install: false,
        )
        benchmark(
            'thread_count_bench',
            thread_count_bench,
            workdir: meson.source_root(),
            timeout: 0,
        )
        morse_omp_bench = executable(
            'morse_omp_bench',
            sources: ['tests/morse_omp_bench.cc'],
            dependencies: test_deps,
            include_directories: _incdirs + ['.'],
            cpp_args: test_args,
            link_with: _linkto,
            link_language: 'cpp',
            build_rpath: _metatomic_build_rpath,
            install: false,
        )
        benchmark(
            'morse_omp_bench',
            morse_omp_bench,
            workdir: meson.project_source_root(),
            timeout: 0,
        )
        # tools/lr_physics drives these. The bench pins workers with
        # sched_setaffinity, which only Linux has.
        if has_long_range and host_machine.system() == 'linux'
            foreach _lr : ['lr_phys_bench', 'lr_sets', 'lr_d4_periodic']
                set_variable(
                    _lr,
                    executable(
                        _lr,
                        sources: ['tests/' + _lr + '.cc'],
                        dependencies: test_deps,
                        include_directories: _incdirs + ['.'],
                        cpp_args: test_args,
                        link_with: _linkto,
                        link_language: 'cpp',
                        build_rpath: _metatomic_build_rpath,
                        install: false,
                    ),
                )
            endforeach
            benchmark(
                'lr_phys_bench',
                lr_phys_bench,
                args: ['6'],
                env: {'LR_LOG': meson.current_build_dir() / 'lr_phys_bench.log'},
                timeout: 0,
            )
        endif
        # One child process per row, via fork and waitpid, and the peak
        # resident set is read from /proc. Windows has neither.
        if host_machine.system() != 'windows'
            stream_scale_bench = executable(
                'stream_scale_bench',
                sources: ['tests/stream_scale_bench.cc'],
                dependencies: test_deps,
                include_directories: _incdirs + ['.'],
                cpp_args: test_args,
                link_with: _linkto,
                link_language: 'cpp',
                build_rpath: _metatomic_build_rpath,
                install: false,
            )
            benchmark(
                'stream_scale_bench',
                stream_scale_bench,
                workdir: meson.source_root(),
                timeout: 0,
            )
        endif
        tersoff_held_bench = executable(
            'tersoff_held_bench',
            sources: ['tests/tersoff_held_bench.cc'],
            dependencies: test_deps,
            include_directories: _incdirs + ['.'],
            cpp_args: test_args,
            link_with: _linkto,
            link_language: 'cpp',
            build_rpath: _metatomic_build_rpath,
            install: false,
        )
        benchmark(
            'tersoff_held_bench',
            tersoff_held_bench,
            args: ['--runs', '3', '--calls', '50'],
            workdir: meson.source_root(),
            timeout: 300,
        )
    endif
endif

# ------------------------ Install / pkg-config for eOn and other consumers
# eOn prefers dependency('rgpot') over subproject wrap. Packaging profile
# matching eOn wrap defaults (no torch/xtb at link time; engines dlopen):
#   -Dwith_rpc_client_only=true -Dpure_lib=true
#   -Dwith_tests=false -Dwith_examples=false
#   -Dwith_xtb=false -Dwith_metatomic=false
# XTBDlopen frontend still builds; set RGPOT_XTB_ENGINE for libxtb_engine.so.
# See docs/eon_pkgconfig.org.
if not meson.is_subproject()
    install_headers('../include/rgpot/plugin.h', subdir: 'rgpot')
    # Headers: #include "rgpot/NWChemPot/..." with -I${prefix}/include
    # install_subdir matches exclude_files against each file's path
    # relative to rgpot/. A glob is not such a path, so '*.cc' drops
    # nothing. Pass the path of every file that is not a .h or .hpp
    # literally: sources, build files, tables, notes. The rpc/*.capnp
    # schema files are among them because rpc/meson.build installs them
    # next to the generated headers. units_table.hpp stays out because
    # only units.cc and its test read it.
    _install_py = find_program('python3', required: false)
    if not _install_py.found()
        error('installing headers needs python3 to list the other files')
    endif
    _install_others = run_command(
        _install_py,
        meson.current_source_dir() / 'tests' / 'check_installed_sources.py',
        '--list',
        meson.current_source_dir() / 'rgpot',
        check: true,
    ).stdout().strip().split(
        '\n',
    )
    _install_exclude = ['units_table.hpp']
    foreach _rel : _install_others
        if _rel != ''
            _install_exclude += [_rel]
        endif
    endforeach
    install_subdir(
        'rgpot',
        install_dir: get_option('includedir'),
        exclude_directories: [
            '__pycache__',
            'rpc/local',
            'rpc/__pycache__',
            'ExternalPot/detail',
            'GPRPot/detail',
            'nlist/detail',
            'Morse/detail',
            'SuttonChen/detail',
        ],
        exclude_files: _install_exclude,
    )

    # The .pc always ships: consumers discover whatever this build enabled
    # through the RGPOT_HAS_* cflags rather than by the file's absence.
    _pc_libs = []
    _pc_requires = []
    _pc_cflags = []
    if not get_option('with_rpc_client_only')
        _pc_libs += [rgpot]
        _pc_cflags += ['-DRGPOT_HAS_POTLIB=TRUE']
        if has_fortran
            _pc_cflags += ['-DRGPOT_HAS_FORTRAN_POTS=TRUE']
        endif
        if has_ipi
            _pc_cflags += ['-DRGPOT_HAS_IPI=TRUE']
        endif
        if has_water
            _pc_cflags += ['-DRGPOT_HAS_WATER=TRUE']
        endif
        if has_eam_table
            _pc_cflags += ['-DRGPOT_HAS_EAM_TABLE=TRUE']
        endif
        if has_orca
            _pc_cflags += ['-DRGPOT_HAS_ORCA=TRUE']
        endif
        if has_qmc
            _pc_cflags += ['-DRGPOT_HAS_QMC=TRUE']
        endif
        if has_metatomic
            _pc_cflags += ['-DRGPOT_HAS_METATOMIC_POT=TRUE']
            _pc_cflags += ['-DRGPOT_HAS_UMA=TRUE']
        endif
        if has_xtb
            _pc_cflags += ['-DRGPOT_HAS_XTB_POT=TRUE']
        endif
        if has_tblite
            _pc_cflags += ['-DRGPOT_HAS_TBLITE_POT=TRUE']
        endif
        if has_dftd3
            _pc_cflags += ['-DRGPOT_HAS_DFTD3_POT=TRUE']
        endif
        if has_dftd4
            _pc_cflags += ['-DRGPOT_HAS_DFTD4_POT=TRUE']
        endif
        if has_cp2k
            _pc_cflags += ['-DRGPOT_HAS_CP2K=TRUE']
        endif
        if has_expr
            _pc_cflags += ['-DRGPOT_HAS_EXPR=TRUE']
        endif
        if has_skala
            _pc_cflags += ['-DRGPOT_HAS_SKALA=TRUE']
        endif
        if get_option('with_cache')
            # PotentialCache.hpp includes rocksdb/db.h.
            _pc_cflags += ['-DRGPOT_HAS_CACHE=TRUE']
            _pc_requires += ['rocksdb']
        endif
    endif
    if _rpc_stack
        # Umbrella builds keep these symbols inside librgpot. The archives
        # are not installed, so they cannot appear on the link line.
        # Client-only builds have no umbrella; the archives are the product.
        if get_option('with_rpc_client_only')
            _pc_libs += [nwchempot, cpmdpot]
        endif
        _pc_requires += ['capnp-rpc']
        _pc_cflags += [
            '-DRGPOT_HAS_NWCHEM_FRONTEND=TRUE',
            '-DRGPOT_HAS_CPMD_FRONTEND=TRUE',
        ]
    endif
    # The C ABI of the Rust core: rgpot.h, the C++ handles over it, and the
    # DLPack header it includes, which stays out of the way of a DLPack
    # package in the same prefix.
    _pc_subdirs = ['.']
    if get_option('with_rust_core')
        install_headers('../rgpot-core/include/rgpot.h')
        install_headers(
            '../rgpot-core/include/dlpack/dlpack.h',
            subdir: 'rgpot/vendor/dlpack',
        )
        install_headers(
            '../include/rgpot/PotentialHandle.hpp',
            '../include/rgpot/c_api.hpp',
            '../include/rgpot/eindir_abi.hpp',
            '../include/rgpot/errors.hpp',
            '../include/rgpot/rgpot.hpp',
            '../include/rgpot/rpc_client.hpp',
            '../include/rgpot/types.hpp',
            subdir: 'rgpot',
        )
        _pc_subdirs += ['rgpot/vendor']
        _pc_cflags += ['-DRGPOT_HAS_RUST_CORE']
        if rpc_enabled
            _pc_cflags += ['-DRGPOT_HAS_RPC=TRUE', '-DRGPOT_HAS_SCHEMA=TRUE']
        endif
        if rgpot_core_archive_installed
            # After librgpot and before the libraries both need.
            _pc_libs += ['-lrgpot_core']
        endif
    endif
    if (
        get_option('default_library') == 'static'
        or get_option('with_rpc_client_only')
    )
        _pc_cflags += ['-DRGPOT_STATIC']
    endif
    # Installed pkg-config consumers compile the same headers as rgpot_dep.
    _pc_cflags += _fp_contract_off

    pkg = import('pkgconfig')
    pkg.generate(
        name: 'rgpot',
        description: 'rgpot potentials (librgpot umbrella) + QM frontends',
        url: 'https://github.com/OmniPotentRPC/rgpot',
        version: meson.project_version(),
        libraries: _pc_libs,
        requires: _pc_requires,
        subdirs: _pc_subdirs,
        extra_cflags: _pc_cflags,
        filebase: 'rgpot',
    )
    if _mpi_dep.found()
        # The MPI side of the calculator groups. librgpot loads it with
        # dlopen; linking it is for hosts that want MPI mapped up front.
        pkg.generate(
            rgpot_mpi_lib,
            name: 'rgpot-mpi',
            description: 'rgpot calculator groups over MPI (dlopen side of librgpot)',
            url: 'https://github.com/OmniPotentRPC/rgpot',
            version: meson.project_version(),
            subdirs: ['.'],
            extra_cflags: ['-DRGPOT_HAS_MPI'],
            filebase: 'rgpot-mpi',
        )
    endif
endif

if _mpi_dep.found()
    # Subproject consumers: dependency('rgpot-mpi') resolves to this build.
    meson.override_dependency('rgpot-mpi', rgpot_mpi_dep)
endif
