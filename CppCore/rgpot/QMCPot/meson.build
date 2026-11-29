# Copyright 2023--present rgpot developers
# Static convenience lib; ships inside the librgpot umbrella (link_whole).
# The QMCPACK command is found at run time: nothing here links or loads
# QMCPACK.
qmc_pot = static_library(
    'qmc_pot',
    'QMCFiles.cc',
    'QMCPot.cc',
    dependencies: _deps,
    cpp_args: _args,
    include_directories: ['../../'],
    pic: true,
    install: false,
)
