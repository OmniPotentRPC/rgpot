# Static convenience lib; ships inside the librgpot umbrella (link_whole).
# Contraction off: the row kernel's clones and the scalar switched kernel
# must round every product and sum on their own. _vector_loops lets the row
# loop vectorise (see CppCore/meson.build).
# Short-cell images. An unoptimised build compiles this unit at
# optimisation 3 (_images_override in CppCore/meson.build).
# MorsePot.cc keeps the build's own optimisation.
morse_images = static_library(
    'morse_images',
    'MorseImages.cc',
    dependencies: _deps,
    cpp_args: _args + _vector_loops,
    include_directories: ['../../', '.'],
    pic: true,
    install: false,
    override_options: _images_override,
)
morse = static_library(
    'morse',
    'MorsePot.cc',
    'cambridge_morse.c',
    dependencies: _deps + [_scalar.get_variable('rgsafemath_scalar_dep')],
    cpp_args: _args + _vector_loops,
    c_args: _fp_contract_off_c + _c99_args,
    include_directories: ['../../', '.'],
    link_whole: [morse_images],
    pic: true,
    install: false,
)
