# Static convenience lib; ships inside the librgpot umbrella (link_whole).
# Short-cell images. An unoptimised build compiles this unit at
# optimisation 3 (_images_override in CppCore/meson.build).
eam_table_images = static_library(
    'eam_table_images',
    'EAMTableImages.cc',
    dependencies: _deps,
    cpp_args: _args,
    include_directories: ['../../'],
    pic: true,
    install: false,
    override_options: _images_override,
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
