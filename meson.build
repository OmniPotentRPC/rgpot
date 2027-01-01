project(
    'rgpot',
    'cpp',
    # [[[cog import rgpot_version as v; cog.outl(f"    version: '{v.VERSION}',")]]]
    version: '4.3.1',
    # [[[end]]]
    # array.slice(), used for registry command arguments.
    meson_version: '>=1.10',
    default_options: ['warning_level=2', 'cpp_std=c++20'],
)
# IMPORTANT!! warning_level=3 passes -fimplicit-none
# Many of the older Fortran codes need implicit typing

host_system = host_machine.system()

# Run paths of the installed programs and libraries that link librgpot.
# They are relative, so a staged or moved prefix keeps working. ELF only:
# Meson writes full install names on Darwin, and Windows has no run path.
_rgpot_bin_rpath = ''
_rgpot_lib_rpath = ''
if host_system not in ['darwin', 'windows', 'cygwin']
    _rgpot_bin_rpath = '$ORIGIN' / import('fs').relative_to(
        get_option('prefix') / get_option('libdir'),
        get_option('prefix') / get_option('bindir'),
    )
    _rgpot_lib_rpath = '$ORIGIN'
endif

# A test whose command is python3 gets no exe_wrapper from meson, so a
# script that runs a cross-built program puts this in front of it.
exe_wrapper_args = []
if meson.is_cross_build()
    _exe_wrapper = find_program('exe_wrapper', required: false)
    if _exe_wrapper.found()
        exe_wrapper_args = [_exe_wrapper]
    endif
endif

# Add C++ compiler options
_cppc_early = meson.get_compiler('cpp')
if _cppc_early.get_id() == 'msvc' or _cppc_early.get_id() == 'clang-cl'
    # WIN32_LEAN_AND_MEAN / NOMINMAX: keep windows.h from defining COM
    # symbols (e.g. IPrintDialogServices) that break Cap'n Proto templates
    # under MSVC when any TU mixes windows.h with capnp headers.
    cpp_args = [
        '/W3',
        '/DWIN32_LEAN_AND_MEAN',
        '/DNOMINMAX',
    ]
else
    cpp_args = ['-Wall', '-Wextra', '-Wpedantic']
endif
_args = [cpp_args]  # Extra arguments
_deps = []  # Dependencies
_linkto = []  # All the sub-libraries (potentials)
_incdirs = []  # All the includes
_rgpot_srcs = []
_args += ['-DRGPOT_TEAM_MIN_ATOMS=' + get_option('team_min_atoms').to_string()]

# Add conditionals
if host_system == 'darwin'
    _args += ['-DOSX=TRUE']
    cpp_args += ['-faligned-allocation']
endif

# Languages
add_languages('c', required: true, native: false)
# Fortran pot kernels on all hosts where a compiler is available. On
# Darwin/CI, pair with system clang++ (not conda arm64-apple-darwin20 clang)
# so C++ targets link the host SDK.
#
# with_fortran_pots is independent of the RPC options: client-only builds
# skip the main library (and with it every pot), but the decision belongs
# to the pot option, not to the RPC role.
_fortran_pots_opt = get_option('with_fortran_pots')
if _fortran_pots_opt.disabled()
    has_fortran = false
else
    has_fortran = add_languages(
        'fortran',
        required: _fortran_pots_opt.enabled(),
        native: false,
    )
endif
fc = disabler()
if has_fortran
    fc = meson.get_compiler('fortran')
    # Matches the RGPOT_HAS_FORTRAN_POTS cflag rgpot.pc exports, so in-tree
    # sources and installed consumers gate the Fortran pots on one name.
    _args += ['-DRGPOT_HAS_FORTRAN_POTS=TRUE']
endif

# i-PI socket server. POSIX sockets only; auto skips Windows.
_ipi_opt = get_option('with_ipi')
has_ipi = false
if host_system == 'windows'
    if _ipi_opt.enabled()
        error(
            'with_ipi requires POSIX sockets and cannot be enabled on Windows',
        )
    endif
elif not _ipi_opt.disabled()
    has_ipi = true
endif
if has_ipi
    _args += ['-DRGPOT_HAS_IPI=TRUE']
endif

# C++ water family. Off unless the consumer asks, same default as eOn.
has_water = get_option('with_water')
if has_water
    _args += ['-DRGPOT_HAS_WATER=TRUE']
endif

# Tabulated EAM / Finnis-Sinclair files. Off unless asked for.
has_eam_table = get_option('with_eam_table')
if has_eam_table
    _args += ['-DRGPOT_HAS_EAM_TABLE=TRUE']
endif

# ORCAPot runs the orca executable as a child process. POSIX only; off unless
# asked for. The executable is looked up at run time, never at configure time.
has_orca = get_option('with_orca')
if has_orca
    if host_system == 'windows'
        error(
            'with_orca runs ORCA through fork and exec and cannot be enabled on Windows',
        )
    endif
    _args += ['-DRGPOT_HAS_ORCA=TRUE']
endif

potlibc_dep = dependency('potlibc', required: get_option('with_cbe'))
has_cbe = potlibc_dep.found()
if has_cbe
    _args += ['-DRGPOT_HAS_CBE=TRUE']
endif

rpc_enabled = get_option('with_rpc') or get_option('with_rpc_client_only')

# QMCPot hands QmcpackParams to the split qmcpackc engine as Cap'n Proto
# messages, so it comes with the RPC stack of the full library. The engine
# is a POSIX library and is opened at run time.
has_qmc = (
    host_system != 'windows'
    and get_option('with_rpc')
    and not get_option('with_rpc_client_only')
)
if has_qmc
    _args += ['-DRGPOT_HAS_QMC=TRUE']
endif
mdi_enabled = get_option('with_mdi')

if mdi_enabled and not get_option('with_rust_core')
    error('with_mdi=true needs with_rust_core=true')
endif

# The MDI TCP test needs pymdi, the driver side of the protocol.
has_pymdi = false
if mdi_enabled
    _pymdi_python = find_program('python3', required: false)
    if _pymdi_python.found()
        has_pymdi = run_command(
            _pymdi_python,
            '-c',
            'import mdi',
            check: false,
        ).returncode() == 0
    endif
endif

if get_option('with_rpc_client_only')
    _args += ['-DRGPOT_RPC_CLIENT_ONLY=TRUE']
endif

cc = meson.get_compiler('c')
cppc = meson.get_compiler('cpp')

# LeakSanitizer suppressions name ___kmp_allocate_align in the libomp this
# clang linked. A pixi environment puts another llvm-openmp on
# LD_LIBRARY_PATH, and that library is what the loader opens when the
# binary only has a RUNPATH. DT_RPATH is searched first, so the suppression
# is resolved against the libomp next to this compiler.
if host_system == 'linux' and 'address' in get_option('b_sanitize')
    _compiler_id = cppc.get_id()
    if _compiler_id == 'clang' or _compiler_id == 'clang-cl'
        _llvm_res = run_command(
            cppc.cmd_array(),
            '-print-resource-dir',
            check: false,
        )
        if _llvm_res.returncode() != 0 or _llvm_res.stdout().strip() == ''
            error(
                'address sanitizer: ' + ' '.join(cppc.cmd_array()) + ' -print-resource-dir failed',
            )
        endif
        _fs_omp = import('fs')
        _omp_libdir = _fs_omp.parent(
            _fs_omp.parent(_llvm_res.stdout().strip()),
        )
        if not (
            _fs_omp.exists(_omp_libdir / 'libomp.so')
            or _fs_omp.exists(_omp_libdir / 'libomp.so.5')
        )
            warning(
                'address sanitizer: no libomp in ' + _omp_libdir + ' (the compiler resource directory)',
            )
        else
            add_project_link_arguments(
                '-Wl,--disable-new-dtags',
                '-Wl,-rpath,' + _omp_libdir,
                language: ['c', 'cpp'],
            )
        endif
    endif
endif

# Non-atomic gcov counters go negative when OpenMP threads share an arc.
# lcov 2 treats that as an error. Atomic updates are the counter fix.
if get_option('b_coverage')
    _atomic_profile_cpp = cppc.get_supported_arguments(
        ['-fprofile-update=atomic'],
    )
    _atomic_profile_c = cc.get_supported_arguments(['-fprofile-update=atomic'])
    if _atomic_profile_cpp.length() == 0 or _atomic_profile_c.length() == 0
        error(
            'b_coverage requires -fprofile-update=atomic; ' + cppc.get_id() + ' did not accept it',
        )
    endif
    add_project_arguments(_atomic_profile_c, language: 'c')
    add_project_arguments(_atomic_profile_cpp, language: 'cpp')
    # Fortran kernels are called from those same OpenMP regions.
    # Pass -fprofile-update=atomic when the Fortran compiler accepts it.
    # gcc must accept it. Other compilers get an explicit message that
    # atomic profile updates are unavailable.
    if has_fortran
        if fc.has_argument('-fprofile-update=atomic')
            add_project_arguments('-fprofile-update=atomic', language: 'fortran')
        elif fc.get_id() == 'gcc'
            error(
                'b_coverage requires -fprofile-update=atomic; ' + fc.get_id() + ' did not accept it',
            )
        else
            message(
                'atomic profile updates are unavailable for Fortran compiler ' + fc.get_id(),
            )
        endif
    endif
endif

# Dependencies
# libm for Unix systems
m_dep = cppc.find_library('m', required: false)
_deps += m_dep
# Identify the active C++ standard library before reading its version macro.
# get_define() returns '' for a macro that is not defined (Meson 0.40 and
# later) and only errors when preprocessing fails, so an empty result cannot
# separate libstdc++ from a libc++ whose macro has no value. Test the symbol
# first: absent means libstdc++, present with an empty value is an error.
#
# Every non-Windows host is probed. On Windows only clang and clang-cl are
# probed, because they can be configured with libc++ (clang-cl with
# -stdlib=libc++, llvm-mingw, MSYS2 CLANG64). MSVC proper (cl.exe, id 'msvc')
# and the other Windows toolchains use their own runtime and are skipped.
_libcpp_ver = ''
_probe_libcpp = (
    host_system != 'windows'
    or cppc.get_id() in ['clang', 'clang-cl']
)
_libcpp_probe_args = cppc.get_supported_arguments(['-std=c++20', '/std:c++20'])
if _probe_libcpp
    if not cppc.has_header('version', args: _libcpp_probe_args)
        error(
            'cannot identify the C++ standard library: <version> is unavailable',
        )
    endif
    if cppc.has_header_symbol(
        'version',
        '_LIBCPP_VERSION',
        args: _libcpp_probe_args,
    )
        _libcpp_ver = cppc.get_define(
            '_LIBCPP_VERSION',
            prefix: '#include <version>',
            args: _libcpp_probe_args,
        ).strip()
        if _libcpp_ver == ''
            error(
                'cannot identify the C++ standard library: _LIBCPP_VERSION was found but its value is empty',
            )
        endif
    else
        message('_LIBCPP_VERSION is absent from <version>; using libstdc++')
    endif
endif

# libstdc++ withholds extern template class basic_string from C++20
# because that instantiation has no starts_with or ends_with. The
# header declares the class extern template, parses <string> without
# inlining, and emits those two members. MSVC has no import library
# of this shape. The same include is applied to asv_fastpath and the
# lepton library. Without it, asv_fastpath.cc
# and lepton Parser.cpp define ~basic_string and _M_create.
_mingw_string_args = []
if host_system == 'windows' and cppc.get_id() == 'gcc'
    _mingw_string_args = [
        '-include',
        meson.current_source_dir() / 'CppCore/rgpot/mingw_cxx20_string.hpp',
    ]
    _args += _mingw_string_args
endif

# Match the active C++ standard library (libc++ or libstdc++) on Unix hosts.
_cxx_rt_flag = ''
if host_system != 'windows'
    if _libcpp_ver != ''
        _cxx_rt_dep = cppc.find_library('c++', required: false)
        if _cxx_rt_dep.found()
            _cxx_rt_flag = '-lc++'
        endif
    else
        _cxx_rt_dep = cppc.find_library('stdc++', required: false)
        # RocksDB can need a newer libstdc++ than the compiler's own, as
        # conda's does with GCC 13. The linker keeps the first libstdc++ it
        # opens, so the one beside RocksDB has to come before every -lstdc++.
        if get_option('with_cache') and not get_option('with_rpc_client_only')
            _rocksdb_dep = dependency('rocksdb')
            _rocksdb_dir = _rocksdb_dep.get_variable(
                pkgconfig: 'libdir',
                default_value: '',
            )
            _rocksdb_src = '''extern "C" void *rocksdb_options_create(void);
int main(void) { return rocksdb_options_create() == nullptr; }
'''
            if _rocksdb_dir != '' and not cppc.links(
                _rocksdb_src,
                dependencies: _rocksdb_dep,
                name: 'RocksDB with the libstdc++ of the compiler',
            )
                _rocksdb_rt = cppc.find_library(
                    'stdc++',
                    dirs: _rocksdb_dir,
                    required: false,
                )
                if _rocksdb_rt.found() and cppc.links(
                    _rocksdb_src,
                    dependencies: [_rocksdb_rt, _rocksdb_dep],
                    name: 'RocksDB with the libstdc++ beside it',
                )
                    _cxx_rt_dep = _rocksdb_rt
                endif
            endif
        endif
        if _cxx_rt_dep.found()
            _cxx_rt_flag = '-lstdc++'
        endif
    endif
    if _cxx_rt_dep.found()
        _deps += [_cxx_rt_dep]
    endif
endif

if not get_option('with_rpc_client_only')
    if _libcpp_ver != '' and _libcpp_ver.to_int() < 190000
        # compiles() never links. On targets where __atomic_fetch_or is a
        # libcall, the builtin needs libatomic or the library fails at link.
        _atomic_or_src = '''#include <stdint.h>
int main(void) {
    uint64_t word = 0;
    uint64_t previous = __atomic_fetch_or(&word, (uint64_t)1, __ATOMIC_RELAXED);
    return (int)(previous ^ word);
}
'''
        if cc.links(_atomic_or_src, name: '__atomic_fetch_or')
            message(
                'libc++ ' + _libcpp_ver + ' (< 19): std::atomic_ref unavailable, using __atomic_fetch_or fallback',
            )
        else
            _libatomic_dep = cc.find_library('atomic', required: false)
            if (
                _libatomic_dep.found()
                and cc.links(
                _atomic_or_src,
                    dependencies: _libatomic_dep,
                    name: '__atomic_fetch_or with libatomic',
                            )
            )
                _deps += _libatomic_dep
                message(
                    'libc++ ' + _libcpp_ver + ' (< 19): std::atomic_ref unavailable, using __atomic_fetch_or with libatomic',
                )
            else
                error(
                    'libc++ ' + _libcpp_ver + ' (< 190000) lacks std::atomic_ref and __atomic_fetch_or does not link, with or without libatomic; upgrade to libc++ 19 or newer',
                )
            endif
        endif
    endif
endif

# Fortran runtime for the umbrella. librgpot is a C++ target that takes the
# kernels through link_whole, which leaves meson no Fortran source of its
# own to infer the runtime from.
#
# Windows + MSVC + Flang: flang-new embeds /DEFAULTLIB:FortranRuntime.dynamic.lib
# (and FortranDecimal.dynamic.lib) in COFF objects. Those libs live next to the
# compiler under Library/lib on conda-forge / pixi. Search that dir so link.exe
# gets full paths rather than LNK1104 on a bare DEFAULTLIB name.
#
# D3 and D4 static wraps need Fortran even when the in-tree pots are off.
# Adding the language here does not set has_fortran, so those pots stay off.
# The search below then records one runtime for every C and C++ consumer.
_dftd_needs_fortran = get_option('with_dftd3') or get_option('with_dftd4')
if _dftd_needs_fortran and not has_fortran
    if not add_languages('fortran', required: true, native: false)
        error('with_dftd3/with_dftd4 need a Fortran compiler')
    endif
endif
fortran_rt_deps = []
if has_fortran or _dftd_needs_fortran
    _fc = meson.get_compiler('fortran')
    _fc_id = _fc.get_id()
    _fc_rt_names = []
    _fc_rt_dirs = []
    if _fc_id == 'gcc'
        _fc_rt_names = ['gfortran']
    elif _fc_id == 'llvm-flang' or _fc_id == 'flang'
        if host_system == 'windows'
            _fc_rt_names = [
                'FortranRuntime.dynamic',
                'FortranDecimal.dynamic',
                'FortranRuntime.static',
                'FortranDecimal.static',
                'FortranRuntime',
                'FortranDecimal',
                'flang_rt.runtime',
                'flang',
            ]
            _fs = import('fs')
            # FC=flang-new is a bare name, which has no directory.
            _fc_bin = find_program(_fc.cmd_array()[0]).full_path()
            if _fs.is_absolute(_fc_bin) or _fs.exists(_fc_bin)
                _fc_bindir = _fs.parent(_fc_bin)
                # .../Library/bin -> .../Library/lib
                _fc_rt_dirs += [_fs.parent(_fc_bindir) / 'lib']
                # .../bin -> .../lib (some layouts)
                _fc_rt_dirs += [_fc_bindir / '..' / 'lib']
                # find_library links a test with an argument of Meson's that
                # Flang rejects, so it reports each archive as not found.
                # Flang's objects name these three, so pass them by path.
                if _fs.exists(_fc_rt_dirs[0] / 'FortranRuntime.dynamic.lib')
                    _fc_res = run_command(
                        _fc,
                        '-print-resource-dir',
                        check: false,
                    )
                    foreach _rt_path : [
                        _fc_rt_dirs[0] / 'FortranRuntime.dynamic.lib',
                        _fc_rt_dirs[0] / 'FortranDecimal.dynamic.lib',
                        _fc_res.stdout().strip() / 'lib/windows/clang_rt.builtins-' + host_machine.cpu_family() + '.lib',
                    ]
                        if _fs.exists(_rt_path)
                            fortran_rt_deps += declare_dependency(
                                link_args: [_rt_path],
                            )
                            message('fortran runtime (file): ' + _rt_path)
                        endif
                    endforeach
                endif
            endif
        else
            _fc_rt_names = ['flang_rt.runtime', 'FortranRuntime', 'flang']
        endif
    elif _fc_id == 'intel-llvm' or _fc_id == 'intel'
        _fc_rt_names = ['ifcoremt']
    endif
    # librgpot_cuh2 and capi_threads link as C++. find_library('gfortran')
    # often comes back as a bare -lgfortran, which gfortran's driver
    # searches and clang/c++ does not (Homebrew keeps the dylib off the
    # default link path). A second bare name beside the compiler file
    # still fails that link: ld reports library 'gfortran' not found.
    # auto and compiler-file pass that file only when the compiler prints
    # an absolute path. A relative name is not accepted. auto then uses
    # the linker name, and the toolchain search path resolves it.
    # compiler-file errors instead. linker-name keeps the bare name for
    # a driver that already searches. The file probe is the gcc id only.
    _frt_mode = get_option('gfortran_runtime')
    if _fc_id == 'gcc' and _frt_mode != 'linker-name'
        _fs_rt = import('fs')
        foreach _cand : [
            'libgfortran.dylib',
            'libgfortran.5.dylib',
            'libgfortran.so',
            'libgfortran.so.5',
            'libgfortran.a',
        ]
            _pf = run_command(
                _fc.cmd_array() + ['-print-file-name=' + _cand],
                check: false,
            )
            if _pf.returncode() == 0
                _rt_path = _pf.stdout().strip()
                if _rt_path != _cand and _fs_rt.is_absolute(_rt_path) and _fs_rt.exists(
                    _rt_path,
                )
                    _rt_link = [_rt_path]
                    # MinGW has no libgfortran.so, so the search above
                    # selects the static archive. libgfortran.a(write.o)
                    # calls quadmath_snprintf, and ld resolves that only
                    # when libquadmath follows libgfortran. The shared
                    # runtime used on Linux and macOS is unchanged.
                    _want_quad = host_system == 'windows' and _cand == 'libgfortran.a'
                    if _want_quad
                        _pq = run_command(
                            _fc.cmd_array() + ['-print-file-name=libquadmath.a'],
                            check: false,
                        )
                        if _pq.returncode() == 0
                            _qp = _pq.stdout().strip()
                            if (
                                _qp != 'libquadmath.a'
                                and _fs_rt.is_absolute(_qp)
                                and _fs_rt.exists(_qp)
                            )
                                _rt_link += [_qp]
                                _want_quad = false
                            endif
                        endif
                    endif
                    fortran_rt_deps += declare_dependency(link_args: _rt_link)
                    foreach _shown : _rt_link
                        message('fortran runtime (compiler file): ' + _shown)
                    endforeach
                    if _want_quad
                        _quad = cc.find_library(
                            'quadmath',
                            static: true,
                            required: false,
                        )
                        if _quad.found()
                            fortran_rt_deps += _quad
                            message('fortran runtime: quadmath')
                        else
                            warning(
                                'static libgfortran on MinGW needs libquadmath after it',
                            )
                        endif
                    endif
                    break
                endif
            endif
        endforeach
        if host_system == 'darwin'
            foreach _cand : [
                'libquadmath.dylib',
                'libquadmath.0.dylib',
                'libquadmath.so',
                'libquadmath.a',
            ]
                _pf = run_command(
                    _fc.cmd_array() + ['-print-file-name=' + _cand],
                    check: false,
                )
                if _pf.returncode() == 0
                    _rt_path = _pf.stdout().strip()
                    if _rt_path != _cand and _fs_rt.is_absolute(_rt_path) and _fs_rt.exists(
                        _rt_path,
                    )
                        fortran_rt_deps += declare_dependency(
                            link_args: [_rt_path],
                        )
                        message('fortran runtime (compiler file): ' + _rt_path)
                        break
                    endif
                endif
            endforeach
        endif
    endif
    # compiler-file refuses the bare name for gfortran. Flang and the
    # other ids have no compiler-file probe, so they still use find_library
    # and do not hit the error below.
    _frt_allow_name = _frt_mode != 'compiler-file' or _fc_id != 'gcc'
    if fortran_rt_deps.length() == 0 and _frt_allow_name
        foreach _n : _fc_rt_names
            if _fc_rt_dirs.length() > 0
                _rt = _fc.find_library(_n, dirs: _fc_rt_dirs, required: false)
            else
                _rt = _fc.find_library(_n, required: false)
            endif
            if _rt.found()
                fortran_rt_deps += _rt
                message('fortran runtime: ' + _n)
                if host_system != 'windows'
                    break
                endif
            endif
        endforeach
    elif fortran_rt_deps.length() == 0
        error(
            'gfortran_runtime=compiler-file: the compiler did not print an absolute gfortran library path. Use auto or linker-name.',
        )
    endif
endif

# --------------------- Optional dependencies
# Each dependency is controlled by a single flag; examples select
# themselves based on which deps are available (see CppCore/meson.build).

has_eigen = false
if get_option('with_eigen') or (
    get_option('with_examples')
    and not get_option('with_rpc_client_only')
)
    eigen_dep = dependency('eigen3', required: false)
    if not eigen_dep.found()
        eigen_dep = dependency(
            'eigen3',
            fallback: ['eigen', 'eigen_dep'],
            required: get_option('with_eigen'),
        )
    endif
    if eigen_dep.found()
        _deps += eigen_dep
        has_eigen = true
    endif
endif

has_xtensor = false
if get_option('with_xtensor')
    _deps += dependency('xtensor')
    _deps += dependency('xtensor-blas')
    _args += ['-DWITH_XTENSOR=TRUE']
    has_xtensor = true
endif

has_fmt = false
if not get_option('pure_lib') or (
    get_option('with_examples')
    and not get_option('with_rpc_client_only')
)
    _args += ['-DNOT_PURE_LIB=TRUE']
    fmt_dep = dependency('fmt', required: true)
    _deps += fmt_dep
    has_fmt = true
endif

has_xtb = false
if get_option('with_xtb')
    xtb_dep = dependency('xtb', required: true)
    _deps += xtb_dep
    _args += ['-DRGPOT_HAS_XTB=TRUE']
    has_xtb = true
endif

has_dxtb = get_option('with_dxtb')
if has_dxtb
    if host_system == 'windows'
        error('with_dxtb=true requires POSIX process and socket APIs')
    endif
    if not rpc_enabled
        error(
            'with_dxtb=true needs with_rpc=true (BuiltinParams / Cap\'n Proto)',
        )
    endif
    dxtb_python = find_program(get_option('dxtb_python'), required: true)
    _dxtb_probe = run_command(
        dxtb_python,
        '-c',
        'import importlib.metadata as m, dxtb, tad_libcint, torch; assert dxtb.__version__ == "0.4.0"; v = tuple(int(p) for p in m.version("tad-libcint").split(".")[:3]); assert v >= (0, 1, 2), v',
        check: false,
    )
    if _dxtb_probe.returncode() != 0
        error(
            'with_dxtb=true requires dxtb 0.4.0, tad-libcint 0.1.2 or newer and PyTorch in dxtb_python: ' + _dxtb_probe.stderr().strip(),
        )
    endif
    _args += ['-DRGPOT_HAS_DXTB=TRUE']
endif

has_xckernel = false
if get_option('with_xckernel')
    _args += ['-DRGPOT_HAS_XCKERNEL=TRUE']
    has_xckernel = true
endif

has_hmgga_o4 = get_option('with_hmgga_o4')
if has_hmgga_o4 and not has_xckernel
    error('with_hmgga_o4=true requires with_xckernel=true')
endif

# Unified LP64 BLAS/LAPACK backend resolution shared by standalone
# librgpot_xckernel.a and the dftd4/multicharge wraps. Probed only when
# at least one BLAS consumer is enabled, so default builds require no BLAS.
# When blas_backend=auto and an explicit legacy -Dlapack= vendor is passed
# (e.g. wheels passing -Dlapack=openblas), align blas_backend to that vendor
# so XcKernel and dftd4 never link two distinct BLAS runtimes.
rgpot_blas_backend = ''
rgpot_blas_dep = disabler()
rgpot_blas_libdir = ''
if has_xckernel or get_option('with_dftd4')
    _blas_req = get_option('blas_backend')
    _lapack_opt = get_option('lapack')
    if _blas_req == 'auto' and _lapack_opt != 'auto'
        if _lapack_opt == 'openblas'
            _blas_req = 'openblas'
        elif _lapack_opt == 'netlib'
            _blas_req = 'netlib'
        elif _lapack_opt in ['mkl', 'mkl-rt']
            _blas_req = 'mkl'
        endif
    endif

    if _blas_req == 'flexiblas' or _blas_req == 'auto'
        _fb = dependency('flexiblas', required: false)
        if _fb.found()
            rgpot_blas_dep = _fb
            rgpot_blas_backend = 'flexiblas'
            if _fb.type_name() == 'pkgconfig'
                rgpot_blas_libdir = _fb.get_variable(
                    pkgconfig: 'libdir',
                    default_value: '',
                )
            endif
        else
            _fb = cc.find_library('flexiblas', required: false)
            if _fb.found()
                rgpot_blas_dep = _fb
                rgpot_blas_backend = 'flexiblas'
            elif _blas_req == 'flexiblas'
                error(
                    'blas_backend=flexiblas requested, but libflexiblas was not found',
                )
            endif
        endif
    endif

    if rgpot_blas_backend == '' and (_blas_req == 'openblas' or _blas_req == 'auto')
        _ob = dependency('openblas', required: false)
        if not _ob.found()
            _ob = cc.find_library('openblas', required: false)
        endif
        if _ob.found()
            rgpot_blas_dep = _ob
            rgpot_blas_backend = 'openblas'
        elif _blas_req == 'openblas'
            error(
                'blas_backend=openblas requested, but libopenblas was not found',
            )
        endif
    endif

    if rgpot_blas_backend == '' and (_blas_req == 'netlib' or _blas_req == 'auto')
        _bl = dependency('blas', required: false)
        if not _bl.found()
            _bl = cc.find_library('blas', required: false)
        endif
        if _bl.found()
            rgpot_blas_dep = _bl
            rgpot_blas_backend = 'netlib'
        elif _blas_req == 'netlib'
            error('blas_backend=netlib requested, but libblas was not found')
        endif
    endif

    if rgpot_blas_backend == '' and (_blas_req == 'mkl' or _blas_req == 'auto')
        _mkl = dependency('mkl-dynamic-lp64-seq', required: false)
        if not _mkl.found()
            _mkl = dependency('mkl-sdl', required: false)
        endif
        if _mkl.found()
            rgpot_blas_dep = _mkl
            rgpot_blas_backend = 'mkl'
        elif _blas_req == 'mkl'
            error(
                'blas_backend=mkl requested, but mkl-dynamic-lp64-seq/mkl-sdl was not found',
            )
        endif
    endif

    if rgpot_blas_backend == ''
        error(
            'No LP64 BLAS backend found for XcKernel/dftd4 (tried flexiblas, openblas, netlib, mkl)',
        )
    endif
    message('rgpot LP64 BLAS backend: ' + rgpot_blas_backend)
endif

# The D3/D4 wraps are static Fortran archives. Their runtime is
# fortran_rt_deps, recorded once above. A find_library('gfortran') here
# would add a second -lgfortran to every consumer, including a C++ link
# that does not search the compiler library directory.

has_dftd3 = false
if get_option('with_dftd3')
    dftd3_dep = dependency(
        's-dftd3',
        required: true,
        fallback: ['s-dftd3', 'sdftd3_dep'],
        default_options: [
            'default_library=static',
            'python=false',
            'openmp=false',
        ],
    )
    _deps += dftd3_dep
    _args += ['-DRGPOT_HAS_DFTD3=TRUE']
    has_dftd3 = true
endif

has_long_range = get_option('with_long_range')

has_dftd4 = false
if get_option('with_dftd4')
    dftd4_dep = dependency('dftd4', required: false)
    if not dftd4_dep.found()
        _dftd4_lapack = get_option('lapack')
        _dftd4_custom_libs = []
        if _dftd4_lapack == 'auto'
            if rgpot_blas_backend == 'flexiblas'
                _dftd4_lapack = 'custom'
                if rgpot_blas_libdir != ''
                    _dftd4_custom_libs = ['-L' + rgpot_blas_libdir, 'flexiblas']
                else
                    _dftd4_custom_libs = ['flexiblas']
                endif
            elif rgpot_blas_backend == 'openblas'
                _dftd4_lapack = 'openblas'
            elif rgpot_blas_backend == 'netlib'
                _dftd4_lapack = 'netlib'
            elif rgpot_blas_backend == 'mkl'
                _dftd4_lapack = 'mkl'
            endif
        endif

        _mchg_opts = {
            'default_library': 'static',
            'openmp': false,
            'lapack': _dftd4_lapack,
        }
        _dftd4_opts = {
            'default_library': 'static',
            'python': false,
            'openmp': false,
            'lapack': _dftd4_lapack,
        }
        if _dftd4_custom_libs.length() > 0
            _mchg_opts += {'custom_libraries': _dftd4_custom_libs}
            _dftd4_opts += {'custom_libraries': _dftd4_custom_libs}
        endif

        # Pre-configure multicharge with the same LP64 BLAS backend before dftd4
        # falls back to it so nested multicharge never yields lapack=auto into a
        # second BLAS/LAPACK library.
        if not dependency('multicharge', version: '>=0.5.0', required: false).found()
            subproject(
                'multicharge',
                default_options: _mchg_opts,
                required: true,
            )
        endif
        dftd4_dep = dependency(
            'dftd4',
            required: true,
            fallback: ['dftd4', 'dftd4_dep'],
            default_options: _dftd4_opts,
        )
    endif
    _deps += dftd4_dep
    _args += ['-DRGPOT_HAS_DFTD4=TRUE']
    has_dftd4 = true
endif

# CP2KPot, potserv's CP2K backend and the libcp2k shim build together or
# not at all, so a build without libcp2k compiles no CP2K code.
has_cp2k = false
if get_option('with_rpc')
    cp2k_lib_dep = dependency('libcp2k', required: get_option('with_cp2k'))
    has_cp2k = cp2k_lib_dep.found()
elif get_option('with_cp2k').enabled()
    error(
        'with_cp2k needs with_rpc: CP2KPot reads CP2KParams from the generated schema',
    )
endif
if has_cp2k
    _args += ['-DRGPOT_HAS_CP2K=TRUE']
endif

has_expr = false
if get_option('with_expr')
    subdir('third_party/lepton')
    _deps += lepton_dep
    _args += ['-DRGPOT_HAS_EXPR=TRUE']
    has_expr = true
endif

# With RPC on, the NWChemPot frontend builds and dlopens the split nwchemc engine
# (libnwchemc.so) at runtime. rgpot carries no in-process NWChem embed.
_args += ['-DRGPOT_HAS_NWCHEM_FRONTEND=TRUE']


has_skala = get_option('with_skala')
if has_skala
    if not get_option('with_rpc') and not get_option('with_rpc_client_only')
        error('with_skala=true needs with_rpc=true (NWChemPot / Cap\'n Proto)')
    endif
    _args += ['-DRGPOT_HAS_SKALA=TRUE']
endif

has_tblite = false
if get_option('with_tblite')
    # Installed pkg-config or cmake, or a wrap/subproject that exports
    # tblite_dep. declare_dependency() in tblite defaults its version to
    # the project version, so the same comparison covers both.
    tblite_dep = dependency(
        'tblite',
        required: true,
        fallback: ['tblite', 'tblite_dep'],
    )
    _deps += tblite_dep
    _args += ['-DRGPOT_HAS_TBLITE=TRUE']
    _tblite_ver = tblite_dep.version()
    if (
        tblite_dep.type_name() == 'internal'
        and (_tblite_ver == 'unknown'
        or _tblite_ver == 'undefined')
    )
        _tblite_sub = subproject('tblite', required: false)
        if _tblite_sub.found()
            _tblite_sub_ver = _tblite_sub.get_variable('tblite_dep').version()
            if _tblite_sub_ver != 'unknown' and _tblite_sub_ver != 'undefined'
                _tblite_ver = _tblite_sub_ver
            endif
        endif
    endif
    if _tblite_ver.version_compare('>=0.6.0')
        _args += ['-DRGPOT_TBLITE_XTB_CONFIG=1']
    endif
    has_tblite = true
endif

has_metatomic = false
has_uma = false
_mta_engine_deps = []
# The UMA engine needs torch alone; the metatomic engine needs torch and the
# metatensor and metatomic packages. with_uma builds the first without the
# second: torch may then be a plain libtorch tree with no Python package.
if get_option('with_metatomic') or get_option('with_uma')
    # Discover torch without importing it (import can load NumPy C extensions
    # during meson configure). Supports multi-ABI builds via:
    #   RGPOT_TORCH_ROOT=/path/to/site-packages/torch  (isolated major)
    #   RGPOT_TORCH_ROOT=/path/to/libtorch  (the C++ distribution: lib,
    #     include and a build-version file; no Python package)
    #   or first torch/version.py on sys.path (PYTHONPATH prefixes).
    # Prefer manual -isystem/-L over cmake Torch: old/CUDA wheels break cmake
    # with missing nvcc; libtorch_cpu.so is enough for the engine plugin.
    # The metatensor and metatomic packages come from the first sys.path entry
    # that holds metatensor/lib. For the multi-ABI prefixes, which hold torch
    # alone, that is the host purelib. pip keeps build requirements in a
    # folder that is on sys.path and is not the purelib.
    _py_probe = run_command(
        find_program('python3'),
        '-c',
        '''
import os
import re
import sys
import sysconfig
from pathlib import Path

purelib = Path(sysconfig.get_paths()["purelib"])

def torch_root() -> Path:
    env = os.environ.get("RGPOT_TORCH_ROOT", "").strip()
    if env:
        p = Path(env)
        if (p / "version.py").is_file():
            return p
        if (p / "torch" / "version.py").is_file():
            return p / "torch"
        if (p / "build-version").is_file() and (p / "lib").is_dir():
            return p
        raise SystemExit(
            f"RGPOT_TORCH_ROOT has neither version.py nor build-version: {env}")
    for entry in sys.path:
        cand = Path(entry) / "torch" / "version.py"
        if cand.is_file():
            return cand.parent
    host = purelib / "torch" / "version.py"
    if host.is_file():
        return host.parent
    raise SystemExit("torch not found (set RGPOT_TORCH_ROOT or install torch)")

def metatensor_site() -> Path:
    for entry in sys.path:
        if (Path(entry) / "metatensor" / "lib").is_dir():
            return Path(entry).resolve()
    return purelib

troot = torch_root()
version_file = troot / "version.py"
if version_file.is_file():
    match = re.search(
        r"^__version__\s*=\s*['\"]([^'\"]+)",
        version_file.read_text(),
        re.MULTILINE,
    )
    if match is None:
        raise SystemExit(f"torch version not found in {version_file}")
    full_version = match.group(1)
else:
    # The C++ distribution names its version in one line, e.g. 2.8.0+cpu.
    full_version = (troot / "build-version").read_text().strip()
    if not re.fullmatch(r"\d+\.\d+(\.\d+)?([+.-].*)?", full_version):
        raise SystemExit(f"torch version not found in {troot / 'build-version'}")
version = ".".join(full_version.split("+")[0].split(".")[:2])
libdir = troot / "lib"
inc = troot / "include"
api_inc = troot / "include" / "torch" / "csrc" / "api" / "include"
if not (libdir / "libtorch_cpu.so").is_file() and not (libdir / "libtorch_cpu.dylib").is_file():
    raise SystemExit(f"libtorch_cpu not under {libdir}")
print(metatensor_site())
print(version)
print(libdir)
print(inc)
print(api_inc)
''',
        check: true,
    ).stdout().strip().split('\n')
    _mts_site = _py_probe[0]
    _torch_major = _py_probe[1]
    _torch_libdir = _py_probe[2]
    _torch_inc = _py_probe[3]
    _torch_api_inc = _py_probe[4]
    # Declaring the runtime library lets Meson populate the build RPATH.
    # The ordered link arguments retain the split-library Torch ABI.
    #
    # -rpath-link and --as-needed are GNU ld only; Apple's ld rejects them
    # outright ("unknown options"), and it resolves the dylibs from -L plus
    # their install_name anyway. Older libtorch splits symbols across
    # libtorch + libtorch_cpu + libc10, which is what --no-as-needed guards
    # on the GNU side.
    _torch_link_args = ['-L' + _torch_libdir]
    if host_system == 'darwin'
        _torch_link_args += ['-ltorch', '-ltorch_cpu', '-lc10']
    else
        _torch_link_args += [
            '-Wl,-rpath-link,' + _torch_libdir,
            '-Wl,--no-as-needed',
            '-ltorch',
            '-ltorch_cpu',
            '-lc10',
            '-Wl,--as-needed',
        ]
    endif
    torch_dep = declare_dependency(
        dependencies: cppc.find_library(
            'torch_cpu',
            dirs: [_torch_libdir],
            static: false,
        ),
        compile_args: [
            '-isystem',
            _torch_inc,
            '-isystem',
            _torch_api_inc,
        ],
        link_args: _torch_link_args,
    )
    # Torch stays off the umbrella _deps list. Putting it there makes
    # librgpot NEEDED libtorch_cpu and `import rgpot` requires torch.
    _args += ['-DRGPOT_HAS_UMA=TRUE']
    has_uma = true
endif

if get_option('with_metatomic')
    # metatensor-torch / metatomic-torch headers live in the
    # python interpreter's site-packages under
    # <site>/metatensor/torch/torch-X.Y/include and
    # <site>/metatomic/torch/torch-X.Y/include. The cmake /
    # pkg-config dependency lookups don't see those, and
    # find_library() doesn't add include paths. The probe above
    # gives <site>; the -isystem includes are propagated manually.
    # Layout (current PyPI wheels):
    #   metatensor/lib/libmetatensor.so
    #   metatensor_torch/torch-X.Y/{lib,include}
    #   metatomic/torch/torch-X.Y/{lib,include}
    # A metatomic or UMA wheel may still ship its own vesin. This build
    # does not compile or link it.
    _mts_torch_root = _mts_site / 'metatensor_torch' / (
        'torch-' + _torch_major
    )
    _mta_torch_root = _mts_site / 'metatomic' / 'torch' / (
        'torch-' + _torch_major
    )
    # Legacy layout fallback
    _mts_torch_legacy = _mts_site / 'metatensor' / 'torch' / (
        'torch-' + _torch_major
    )

    _mts_inc_dirs = [
        _mts_site / 'metatensor' / 'include',
        _mts_torch_root / 'include',
        _mts_torch_legacy / 'include',
        _mta_torch_root / 'include',
    ]
    _mts_inc_args = []
    foreach d : _mts_inc_dirs
        _mts_inc_args += ['-isystem', d]
    endforeach

    # Always use site-packages find_library + -isystem (no pkg-config/cmake): multi-ABI
    # builds must not pull host Torch cmake includes (dtype symbol conflicts).
    _mts_lib_dirs = [
        _mts_torch_root / 'lib',
        _mts_torch_legacy / 'lib',
        _mts_site / 'metatensor' / 'lib',
    ]
    mts_dep = declare_dependency(
        dependencies: [
            cppc.find_library(
                'metatensor',
                dirs: [_mts_site / 'metatensor' / 'lib'],
            ),
            cppc.find_library(
                'metatensor_torch',
                dirs: _mts_lib_dirs,
            ),
        ],
        compile_args: _mts_inc_args,
    )

    mta_dep = cppc.find_library(
        'metatomic_torch',
        dirs: [
            _mta_torch_root / 'lib',
        ],
    )
    # Engine plugin only. Do not add these to _deps: the umbrella
    # librgpot is the pip import path and must stay torch-free.
    _mta_engine_deps = [
        torch_dep,
        mts_dep,
        mta_dep,
        declare_dependency(
            link_args: [
                '-L' + (_mts_torch_root / 'lib'),
                '-L' + (_mta_torch_root / 'lib'),
                '-L' + (_mts_site / 'metatensor' / 'lib'),
            ],
        ),
    ]

    _args += ['-DRGPOT_HAS_METATOMIC=TRUE']
    has_metatomic = true
endif

# --------------------- Rust Core (rgpot-core)
#
# Build the Rust crate via Cargo and link the resulting static library.
# The crate also generates include/rgpot.h via cbindgen. The cargo options
# are set here, and the continuation after the Rust target builds the
# archive.

if get_option('with_rust_core')
    _args += ['-DRGPOT_HAS_RUST_CORE']
    cargo = find_program('cargo', required: true)

    # Cargo build profile; the script that runs cargo takes it by name.
    _cargo_profile_dir = 'debug'
    if get_option('buildtype') == 'release'
        _cargo_profile_dir = 'release'
    endif

    # Add feature flags for the Rust crate
    _cargo_features = []
    if rpc_enabled
        _cargo_features += ['rpc']
        # The rpc feature turns on schema, which guards
        # rgpot_potential_set_peer_capabilities in rgpot.h.
        _args += ['-DRGPOT_HAS_RPC=TRUE', '-DRGPOT_HAS_SCHEMA=TRUE']
    endif
    if get_option('with_cache')
        _cargo_features += ['cache']
    endif
    if mdi_enabled
        _cargo_features += ['mdi']
    endif

    _rgpot_core_dir = meson.current_source_dir() / 'rgpot-core'
endif

# --------------------- Rust target
# Rust target for a GNU-toolchain Windows build: the cross file's
# rust_target property, else the MinGW triple. Empty keeps rustc's
# default. The linker is the C++ compiler from the native or cross file.
rust_target = meson.get_external_property('rust_target', '')
if (
    rust_target == ''
    and host_system == 'windows'
    and host_machine.cpu_family() == 'x86_64'
    and cppc.get_argument_syntax() != 'msvc'
)
    rust_target = 'x86_64-pc-windows-gnu'
endif
rust_linker = ''
if rust_target != ''
    foreach _word : cppc.cmd_array()
        if rust_linker == '' and not _word.endswith('ccache')
            rust_linker = _word
        endif
    endforeach
endif

# --------------------- Rust Core (rgpot-core), continued
#
# The crate's static library, linked into librgpot.
rgpot_core_public_obj = []
if get_option('with_rust_core')
    # The header is a stamp. A dependency that lists it as a source makes
    # every target that uses the dependency wait for cargo, and meson does
    # not hand it to ar, as it would the archive: a static library takes
    # the archive's path on its ar command line when the archive is a
    # source. Only the link arguments name the archive.
    _rust_archive = 'librgpot_core.a'
    if host_system == 'windows' and (
        cppc.get_id() == 'msvc'
        or cppc.get_id() == 'clang-cl'
    )
        _rust_archive = 'rgpot_core.lib'
    endif
    # The library is a generated file, so ninja runs cargo before
    # anything links it. A find_library on the cargo output fails on a
    # fresh setup: nothing has built the file when meson configures.
    rgpot_rust_target = custom_target(
        'rgpot_rust_core',
        command: [
            find_program('python3'),
            files('scripts/build_rust_core.py'),
            '--cargo',
            cargo.full_path(),
            '--manifest',
            _rgpot_core_dir / 'Cargo.toml',
            '--target-dir',
            meson.current_build_dir() / 'cargo-target',
            '--profile',
            _cargo_profile_dir,
            '--artifact',
            _rust_archive,
            '--features',
            ','.join(_cargo_features),
            '@OUTPUT0@',
            '@OUTPUT1@',
        ],
        output: [_rust_archive, 'rgpot_rust_built.h'],
        build_always_stale: true,
        build_by_default: true,
        console: true,
    )
    _rust_link = [rgpot_rust_target[0].full_path()]
    rgpot_rust_lib = declare_dependency(
        sources: [rgpot_rust_target[1]],
        link_args: _rust_link,
    )
    _rust_target_dir = meson.current_build_dir() / 'cargo-target' / _cargo_profile_dir

    # A shared librgpot exports rgpot-core's public C ABI and nothing else
    # of the archive: the archive's members are partial-linked into one
    # object whose only exported globals are the baseline names (ELF:
    # objcopy; Mach-O: ld64's -exported_symbols_list under -r). The object
    # is a source of librgpot (CppCore/meson.build). Other links keep the
    # archive, and a static librgpot leaves it to the consumer.
    rgpot_core_public_names = [files('scripts/abi_core_baseline.txt')]
    if rpc_enabled
        rgpot_core_public_names += [files('scripts/abi_core_rpc_baseline.txt')]
    endif
    if get_option('default_library') == 'shared' and host_system != 'windows'
        if host_system == 'darwin'
            _public_tool = ['--macho']
        else
            _public_tool = ['--objcopy', find_program('objcopy')]
        endif
        rgpot_core_public_obj = [
            custom_target(
                'rgpot_core_public',
                command: [
                    find_program('python3'),
                    files('scripts/rust_core_public_object.py'),
                    _public_tool,
                    '--cc',
                    cppc.cmd_array(),
                    '--',
                    rgpot_rust_target[0],
                    '@OUTPUT@',
                    rgpot_core_public_names,
                ],
                depends: rgpot_rust_target,
                output: 'rgpot_core_public.o',
            ),
        ]
    endif

    # Thread and dl libraries needed by the Rust runtime
    thread_dep = dependency('threads')
    dl_dep = cppc.find_library('dl', required: false)

    _deps += [rgpot_rust_lib, thread_dep, dl_dep]

    # The C ABI is checked on the archive cargo writes. The exports of the
    # shared library are rgpot_so_exports (CppCore/meson.build).
    if host_machine.system() == 'linux'
        test(
            'abi_core_symbols',
            find_program('python3', 'python'),
            args: [
                files('scripts/abi_symbols.py'),
                '-p',
                '^rgpot_',
                _rust_target_dir / _rust_archive,
                files('scripts/abi_core_baseline.txt'),
            ],
            depends: rgpot_rust_target,
            timeout: 30,
        )
    endif

    # The EAM table constructor as a C host calls it, on the archive itself.
    if get_option('with_tests')
        _eam_table_capi = executable(
            'eam_table_capi_test',
            'rgpot-core/tests/c/eam_table_capi.c',
            include_directories: include_directories(
                'rgpot-core' / 'include',
                'include',
            ),
            dependencies: [
                rgpot_rust_lib,
                thread_dep,
                dl_dep,
                meson.get_compiler('c').find_library('m', required: false),
            ],
            # rgpot-core's archive contains the packaged C++ EAM bridge.
            link_language: 'cpp',
            build_by_default: true,
        )
        test(
            'EAMTableCAbiTest',
            _eam_table_capi,
            args: [meson.current_source_dir() / 'CppCore/tests/data/eam_table'],
            depends: rgpot_rust_target,
            timeout: 30,
        )
        test(
            'EAMTableBridgeOomTest',
            executable(
                'eam_table_bridge_oom_test',
                'rgpot-core/tests/c/eam_table_bridge_oom.cpp',
                dependencies: [rgpot_rust_lib, thread_dep, dl_dep],
                build_by_default: true,
            ),
            depends: rgpot_rust_target,
            timeout: 30,
        )
    endif

    # The stress entry points and a minor-6 caller, as a C host calls them.
    if get_option('with_tests')
        _stress_capi = executable(
            'stress_capi_test',
            'rgpot-core/tests/c/stress_capi.c',
            include_directories: include_directories(
                'rgpot-core' / 'include',
                'include',
            ),
            dependencies: [
                rgpot_rust_lib,
                thread_dep,
                dl_dep,
                meson.get_compiler('c').find_library('m', required: false),
            ],
            # The archive contains the C++ EAM bridge.
            link_language: 'cpp',
            build_by_default: true,
        )
        test(
            'StressCAbiTest',
            _stress_capi,
            depends: rgpot_rust_target,
            timeout: 30,
        )
    endif

    # Include paths: generated C header + C++ RAII wrappers
    _incdirs += [
        include_directories('rgpot-core' / 'include'),  # rgpot.h (cbindgen)
        include_directories('include'),  # rgpot/*.hpp (C++ RAII)
    ]
endif

# ------------------------ Highway (runtime ISA dispatch)
# System libhwy >= 1.2 when it is installed. Otherwise the wrap, and only
# when that tree is already on disk or the feature is enabled. auto must
# not download: a nodownload rehearsal can archive the wrap file without
# the extracted sources. Kernel TUs include hwy_disabled.h so a system
# libhwy and the wrap agree on the mask the dispatch table uses.
fs_hwy = import('fs')
highway_opt = get_option('with_highway')
have_highway = false
if not highway_opt.disabled()
    highway_dep = dependency('libhwy', version: '>=1.2', required: false)
    _hwy_sys_unusable = false
    if (
        highway_dep.found()
        and highway_dep.type_name() != 'internal'
        and not cppc.has_header('hwy/highway.h', dependencies: highway_dep)
    )
        warning(
            'system libhwy was found, but the C++ compiler cannot find hwy/highway.h; ignoring unusable system libhwy',
        )
        _hwy_sys_unusable = true
        highway_dep = dependency('', required: false)
    endif
    if not highway_dep.found()
        _hwy_tree = meson.project_source_root() / 'subprojects' / 'highway-1.2.0'
        _hwy_ready = fs_hwy.exists(_hwy_tree / 'hwy' / 'highway.h')
        if _hwy_ready or highway_opt.enabled()
            if _hwy_sys_unusable
                _hwy_sub = subproject('highway', required: highway_opt)
                if _hwy_sub.found()
                    highway_dep = _hwy_sub.get_variable('libhwy_dep')
                endif
            else
                highway_dep = dependency(
                    'libhwy',
                    version: '>=1.2',
                    fallback: ['highway', 'libhwy_dep'],
                    required: highway_opt,
                )
            endif
        endif
    endif
    if highway_dep.found()
        # Not added to _deps. An installed static library copies objects from
        # a link_with dependency, and several pot archives install. Highway
        # stays on rgpot_core, which does not install.
        have_highway = true
        message('highway: enabled')
    else
        message('highway: scalar kernels only')
    endif
else
    message('highway: scalar kernels only')
endif

# The scalar and exact headers of rgsafemath, at the commit third_party/rgsafemath/PIN
# names. EAM, Morse, Gupta and the header-only Langevin stream include them
# directly, including in client-only test builds.
_scalar_inc = include_directories('third_party/rgsafemath')
_scalar_dep = declare_dependency(include_directories: _scalar_inc)
_incdirs += [_scalar_inc]
_deps += [_scalar_dep]
if not get_option('with_rpc_client_only')
    if not meson.is_subproject()
        install_headers(
            'third_party/rgsafemath/rgsafemath_scalar.hpp',
            'third_party/rgsafemath/rgsafemath_exp.h',
            'third_party/rgsafemath/rgsafemath_log.hpp',
            'third_party/rgsafemath/rgsafemath_exact.hpp',
        )
    endif
endif

# --------------------- Projects
_incdirs += [include_directories('CppCore'), include_directories('include')]
# One implementation of the generic engine ABI identity. Every engine plugin
# adds this source through its target's source list.
engine_abi_stamp_source = files('CppCore/rgpot/engine/EngineAbiStamp.cc')
engine_abi_header = files('CppCore/rgpot/engine_c_abi.h')
subdir('CppCore')
rgpot_has_rpc = _rpc_stack
if get_option('with_rpc_client_only')
    rgpot_dep = declare_dependency(
        include_directories: _incdirs,
        link_with: _linkto,
        compile_args: rgpot_consumer_args + ['-DRGPOT_STATIC'],
        dependencies: _deps + [ptlrpc_dep],
    )
    # The client-only archives take no OpenMP flags.
    rgpot_dep_no_openmp = rgpot_dep
endif

# Engine drivers link the umbrella. A client-only build has no LJPot.
if not get_option('with_rpc_client_only')
    subdir('engines')
endif

# --------------------- Python package (pip install rgpot)
if get_option('with_python')
    if get_option('with_rpc_client_only')
        error(
            'with_python requires the full pot library (not with_rpc_client_only)',
        )
    endif
    subdir('python')
endif

# Wheel builds set with_python. meson-python maps {includedir} onto the
# wheel headers scheme, so this header stays out of those wheels.
if not get_option('with_python')
    install_headers('bind/include/rgbind/rgbind.hpp', subdir: 'rgbind')
endif

if not meson.is_subproject() and get_option('with_tests')
    _install_py = find_program('python3', required: false)
    _install_meson = find_program('meson', required: false)
    if _install_py.found() and _install_meson.found()
        _installed_targets = []
        foreach _tgt_name : [
            'rgpot_mpi_lib',
            'gen_rpc',
            'pot_bridge',
            'cp2kc_shim',
            'rgpot_cuh2',
            'xtb_engine',
            'dxtb_engine',
            'metatomic_engine',
            'uma_engine',
            'rgpot',
            'librgpot_soname',
            'classical_engine',
            'mopac_engine',
            'nwchem_engine',
            'cpmd_engine',
            'gpr_model_engine',
            'skala_engine',
            'server',
            'mpi_server',
            'nwchem_mpi_force_host',
            'rgpot_ipi_driver',
            'rgpot_lj',
            'lj_engine',
            'plumed_lib',
            'gmx_dropin',
            'native_lj_engine',
            'openmm_engine',
            '_py_core',
        ]
            if is_variable(_tgt_name)
                _tgt = get_variable(_tgt_name)
                if not is_disabler(_tgt)
                    _installed_targets += [_tgt]
                endif
            endif
        endforeach
        if get_option('with_rpc_client_only')
            foreach _tgt_name : ['nwchempot', 'cpmdpot']
                if is_variable(_tgt_name)
                    _tgt = get_variable(_tgt_name)
                    if not is_disabler(_tgt)
                        _installed_targets += [_tgt]
                    endif
                endif
            endforeach
        endif
        # A .py file is allowed only inside the rgpot package directory
        # that the Python install uses.
        _installed_args = [files('CppCore/tests/check_installed_sources.py')]
        if get_option('with_python')
            _installed_args += [
                '--python-dir',
                py.get_install_dir(pure: false, subdir: 'rgpot'),
            ]
        endif
        if (
            not get_option('with_rpc_client_only')
            and not get_option('neighbour_libs').disabled()
        )
            _installed_targets += _beside_copies
            foreach _tgt : _beside_copies
                _installed_args += [
                    '--beside',
                    import('fs').name(_tgt.full_path()),
                ]
            endforeach
        endif
        test(
            'installed_sources',
            _install_py,
            args: _installed_args + [
                meson.project_build_root(),
                _install_meson.full_path(),
            ],
            depends: _installed_targets,
            kwargs: _rt_kw['installed_sources'],
        )
        if host_system == 'linux'
            test(
                'installed_run_paths',
                _install_py,
                args: [
                    files('CppCore/tests/check_installed_run_paths.py'),
                    get_option('prefix') / get_option('bindir'),
                    get_option('prefix') / get_option('libdir'),
                    meson.project_build_root(),
                    _install_meson.full_path(),
                ],
                depends: _installed_targets,
                kwargs: _rt_kw['installed_run_paths'],
            )
        endif
    endif
endif

# The documentation's run and compile blocks against this build;
# doccheck_static checks the rest against the source.
_doc_python = find_program('python3', required: false)
if get_option('with_tests') and _doc_python.found()
    _doccheck = files('docs/doccheck.py')
    # The C and C++ blocks are built with a cc driver (-fsyntax-only, -l,
    # -Wl,-rpath), and most run blocks link librgpot. Windows has cl.exe.
    if host_system != 'windows'
        _doccheck_depends = []
        foreach _tgt_name : [
            'rgpot',
            'gen_rpc',
            'rgpot_rust_target',
            'rgpot_eval',
            'capi_threads',
            '_py_core',
        ]
            if is_variable(_tgt_name)
                _tgt = get_variable(_tgt_name)
                if not is_disabler(_tgt)
                    _doccheck_depends += [_tgt]
                endif
            endif
        endforeach
        test(
            'doccheck_examples',
            _doc_python,
            args: [
                _doccheck,
                'blocks',
                '--root',
                meson.project_source_root(),
                '--build-dir',
                meson.project_build_root(),
            ],
            depends: _doccheck_depends,
            suite: 'docs',
            timeout: 1200,
            priority: -10,
        )
    endif
endif

# The py entries of CppCore/tests/registry.txt. @root@ is the source root
# and @capnp@ the capnp compiler.
_rt_python = find_program('python3', 'python')
foreach _rt : _rt_tests
    if _rt[1] != 'py'
        continue
    endif
    _rt_args = []
    foreach _arg : _rt[2]
        if _rt_args.length() == 0
            _rt_args += meson.project_source_root() / _arg
        elif _arg == '@root@'
            _rt_args += meson.project_source_root()
        elif _arg == '@capnp@'
            _rt_args += capnp.full_path()
        else
            _rt_args += _arg
        endif
    endforeach
    test(_rt[0], _rt_python, args: _rt_args, kwargs: _rt_kw[_rt[0]])
endforeach

# Every test registered above against registry.txt, given the features
# this configuration found.
if get_option('with_tests') and _rt_atoms['python']
    _rt_isa_variants = false
    if is_variable('_isa_exes')
        _rt_isa_variants = _isa_exes.length() > 0
    endif
    _rt_features = _rt_atoms + {
        'cp2k': has_cp2k,
        'mpi': _mpi_dep.found(),
        'mpiexec': find_program('mpirun', 'mpiexec', required: false).found(),
        'linux': host_system == 'linux',
        'so_exports': rgpot_registers_so_exports,
        'posix': host_system != 'windows',
        'capnp_tool': find_program('capnp', required: false).found(),
        'rustc': find_program('rustc', required: false).found(),
        'tsan': (
            cppc.has_argument('-fsanitize=thread')
            and get_option('b_sanitize') == 'none'
        ),
        'isa_variants': _rt_isa_variants,
        'toplevel': not meson.is_subproject(),
        'xtb': has_xtb,
        'xckernel': has_xckernel,
        'expr': has_expr,
        'skala': has_skala,
    }
    _rt_args = []
    foreach _atom, _on : _rt_features
        _rt_args += _atom + '=' + (_on ? '1' : '0')
    endforeach
    foreach _word : exe_wrapper_args
        _rt_args += ['--exe-wrapper', _word]
    endforeach
    test(
        'test_list_parity',
        _rt_python,
        args: [
            files('CppCore/tests/check_test_registry.py'),
            'meson',
            meson.global_build_root(),
            '--timeout-scale',
            _timeout_scale.to_string(),
        ] + _rt_args,
        kwargs: _rt_kw['test_list_parity'],
    )
endif
