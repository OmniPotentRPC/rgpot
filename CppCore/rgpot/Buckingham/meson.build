# Static convenience lib; ships inside the librgpot umbrella (link_whole).
# Contraction off. sumPairs inlines the half walk into this file, and a
# compiler that contracts across statements would make that copy differ
# from a later unfused reference on a target with a fused multiply-add.
# Short-cell images. An unoptimised build compiles this unit at
# optimisation 3 (_images_override in CppCore/meson.build).
buckingham_images = static_library(
    'buckingham_images',
    'BuckinghamImages.cc',
    dependencies: _deps,
    cpp_args: _args,
    include_directories: ['../../'],
    pic: true,
    install: false,
    override_options: _images_override,
)
buckingham = static_library(
    'buckingham',
    'BuckinghamPot.cc',
    dependencies: _deps,
    cpp_args: _args,
    include_directories: ['../../'],
    link_whole: [buckingham_images],
    pic: true,
    install: false,
)
