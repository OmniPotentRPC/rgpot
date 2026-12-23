# Static convenience lib; ships inside the librgpot umbrella (link_whole).
sutton_chen = static_library(
    'sutton_chen',
    'SuttonChenPot.cc',
    'SuttonChenImages.cc',
    'SuttonChenScales.cc',
    dependencies: _deps,
    # Contraction off, from _args in CppCore/meson.build. The force pass
    # reads back terms the density pass rounded, and computes the rest
    # again; fusing either into the force sum would split the bits.
    cpp_args: _args,
    include_directories: ['../../'],
    pic: true,
    install: false,
)
