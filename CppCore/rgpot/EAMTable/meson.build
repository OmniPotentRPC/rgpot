# Static convenience lib; ships inside the librgpot umbrella (link_whole).
# Short-cell images. Debug builds compile this unit at optimisation 3.
eam_table_images = static_library(
    'eam_table_images',
    'EAMTableImages.cc',
    dependencies: _deps,
    cpp_args: _args,
    include_directories: ['../../'],
    pic: true,
    install: false,
    override_options: ['optimization=3'],
)
eam_table = static_library(
    'eam_table',
    'EAMTablePot.cc',
    dependencies: _deps,
    cpp_args: _args,
    include_directories: ['../../'],
    link_whole: [eam_table_images],
    pic: true,
    install: false,
)
