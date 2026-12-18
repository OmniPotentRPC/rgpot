# Static convenience lib; ships inside the librgpot umbrella (link_whole).
sw_si = static_library(
    'sw_si',
    'SWSi.cc',
    'SWPot.cc',
    dependencies: _deps,
    cpp_args: _args,
    include_directories: ['../../'],
    pic: true,
    install: false,
)
