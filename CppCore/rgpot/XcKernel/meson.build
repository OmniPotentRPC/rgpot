# Standalone in-process XcKernel over the vendored libxckernel C ABI.
# Not a Potential, not folded into umbrella librgpot.so, and zero OpenMP
# or Python dependencies; links LP64 BLAS only via -fPIC librgpot_xckernel.a.

_xck_root_inc = include_directories('../..')
xck_inc = include_directories('.')
_xck_gen_inc = include_directories('../../../third_party/libxckernel/include')

_xck_kernels = [
    'xck_lda_r_o0',
    'xck_gga_r_o0',
    'xck_mgga_tau_r_o0',
    'xck_lda_r_o1',
    'xck_lda_ua_o1',
    'xck_lda_ub_o1',
    'xck_lda_r_o2',
    'xck_lda_ua_o2',
    'xck_lda_ub_o2',
    'xck_lda_st_o2_p',
    'xck_lda_st_o2_m',
    'xck_gga_r_o1',
    'xck_gga_ua_o1',
    'xck_gga_ub_o1',
    'xck_gga_r_o2',
    'xck_gga_ua_o2',
    'xck_gga_ub_o2',
    'xck_gga_st_o2_p',
    'xck_gga_st_o2_m',
    'xck_mgga_tau_r_o1',
    'xck_mgga_tau_ua_o1',
    'xck_mgga_tau_ub_o1',
    'xck_mgga_tau_r_o2',
    'xck_mgga_tau_ua_o2',
    'xck_mgga_tau_ub_o2',
    'xck_mgga_tau_st_o2_p',
    'xck_mgga_tau_st_o2_m',
    'xck_mgga_lapl_r_o0',
    'xck_mgga_lapl_r_o1',
    'xck_mgga_lapl_ua_o1',
    'xck_mgga_lapl_ub_o1',
    'xck_mgga_lapl_r_o2',
    'xck_mgga_lapl_ua_o2',
    'xck_mgga_lapl_ub_o2',
    'xck_mgga_lapl_st_o2_p',
    'xck_mgga_lapl_st_o2_m',
]

# Heavy order-4 hmgga kernels stay excluded unless -Dwith_hmgga_o4=true.
_xck_hmgga_o4_kernels = [
    'xck_hmgga_tau_r_o4',
    'xck_hmgga_tau_ua_o4',
    'xck_hmgga_tau_ub_o4',
    'xck_hmgga_lapl_r_o4',
    'xck_hmgga_lapl_ua_o4',
    'xck_hmgga_lapl_ub_o4',
]
if has_hmgga_o4
    _xck_kernels += _xck_hmgga_o4_kernels
else
    foreach _name : _xck_kernels
        if _name.contains('hmgga') and _name.endswith('_o4')
            error('heavy order-4 hmgga kernel enabled while with_hmgga_o4=false: ' + _name)
        endif
    endforeach
endif

# Stage B of every generated kernel is a dgemm or dsyr2k bound to the
# unified LP64 BLAS backend resolved at project root. Do not mutate _deps
# so umbrella librgpot.so never acquires an unwanted BLAS NEEDED edge.
_xck_blas = rgpot_blas_dep

fs = import('fs')
_xck_root = meson.project_source_root() / 'third_party' / 'libxckernel'
if not fs.is_file(_xck_root / 'include' / 'xckernel.h')
    error(
        'with_xckernel=true but third_party/libxckernel/include/xckernel.h is missing. Generate the C package with scripts/gen_libxckernel.sh on a host listed in RGPOT_REGEN_HOSTS',
    )
endif

_xck_src = files('XcKernel.cc')
foreach _name : _xck_kernels
    _tu = _xck_root / 'src' / (_name + '.cpp')
    if not fs.is_file(_tu)
        error('with_xckernel=true missing generated ' + _tu)
    endif
    _xck_src += files(_tu)
endforeach

_xck_cpp_args = cpp_args + ['-DRGPOT_HAS_XCKERNEL=TRUE'] + _fp_contract_off
_xck_install = not meson.is_subproject() and not get_option('with_python')

rgpot_xckernel = static_library(
    'rgpot_xckernel',
    _xck_src,
    dependencies: [_xck_blas],
    cpp_args: _xck_cpp_args,
    include_directories: [_xck_root_inc, xck_inc, _xck_gen_inc],
    pic: true,
    install: _xck_install,
)

if _xck_install
    install_headers(
        '../../../third_party/libxckernel/include/xckernel.h',
        subdir: 'rgpot/XcKernel',
    )
endif

xckernel = rgpot_xckernel

rgpot_xckernel_dep = declare_dependency(
    link_with: [rgpot_xckernel],
    dependencies: [_xck_blas],
    include_directories: [_xck_root_inc, xck_inc, _xck_gen_inc],
    compile_args: ['-DRGPOT_HAS_XCKERNEL=TRUE'] + _fp_contract_off,
    version: meson.project_version(),
)
xckernel_dep = rgpot_xckernel_dep
meson.override_dependency('rgpot-xckernel', rgpot_xckernel_dep)
