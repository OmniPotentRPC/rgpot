eam_cell = static_library(
    'eam_cell',
    ['EAM.cpp', 'EAMPot.cc'],
    dependencies: _deps + [_scalar.get_variable('rgsafemath_scalar_dep')],
    cpp_args: _args + ['-DEAM_STANDALONE'],
    include_directories: ['../../', '.'],
    pic: true,
    install: false,
)
