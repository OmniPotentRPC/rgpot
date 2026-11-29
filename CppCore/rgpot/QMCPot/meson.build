# Copyright 2023--present rgpot developers
# QMCPot: pure consumer of the split qmcpackc engine (libqmcpackc), opened
# with dlopen through the minimum potential ABI profile. Nothing here links,
# loads or parses QMCPACK. Convenience archive inside the librgpot umbrella.
qmc_pot = static_library(
    'qmc_pot',
    'QMCPot.cc',
    dependencies: _deps + [cpmd_dl_dep, ptlrpc_hdr_dep],
    cpp_args: _args,
    include_directories: _incdirs,
    pic: true,
    install: false,
)
