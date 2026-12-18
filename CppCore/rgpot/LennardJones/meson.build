# target("avx2") on the cluster kernel is an ifunc resolver. A TSan
# build leaves that unit uninstrumented; see _no_tsan_ifunc in
# CppCore/meson.build. The pot sources stay instrumented.
_lj_kernel = static_library(
    'lj_cluster_kernel',
    'LJClusterKernel.cc',
    dependencies: _deps,
    cpp_args: _args + _no_tsan_ifunc,
    include_directories: ['../../'],
    pic: true,
    install: false,
)
# The short-cell walk lives in this unit. A debug server still runs the
# bridge stress test, so an unoptimised build compiles the unit at
# optimisation 3 (_images_override in CppCore/meson.build). The wide-cell
# sources keep the build's own optimisation.
lj_images = static_library(
    'lj_images',
    'LJImages.cc',
    dependencies: _deps,
    cpp_args: _args,
    include_directories: ['../../'],
    pic: true,
    install: false,
    override_options: _images_override,
)
# Static convenience lib; ships inside the librgpot umbrella (link_whole).
lennard_jones = static_library(
    'lennard_jones',
    'LJPot.cc',
    'LJClusterPot.cc',
    dependencies: _deps,
    # Contraction off, from _args in CppCore/meson.build: the cluster
    # energy pins are the uncontracted i < j sum. The kernel adds each
    # pair in that order.
    cpp_args: _args,
    include_directories: ['../../'],
    link_whole: [_lj_kernel, lj_images],
    pic: true,
    install: false,
)
