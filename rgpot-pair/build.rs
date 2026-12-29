fn main() {
    // csrc holds copies of the CppCore/rgpot kernels so the packaged crate
    // builds on its own; ci/check-pair-kernels.sh keeps them identical.
    let root = std::path::PathBuf::from(std::env::var("CARGO_MANIFEST_DIR").unwrap()).join("csrc");
    let morse = root.join("Morse");
    let gupta = root.join("Gupta");
    let mut build = cc::Build::new();
    // The kernels declare loop counters in the for statement and variables
    // after statements. GCC before 5, the manylinux2014 cross compiler,
    // defaults to gnu90 and rejects both. MSVC takes C99 by default.
    let compiler = build.get_compiler();
    if !compiler.is_like_msvc() {
        build.std("gnu99");
    }
    // Contraction stays off, as in the fp-contract probe in
    // CppCore/meson.build. GCC and Clang take -ffp-contract=off.
    // MSVC from Visual Studio 2022 on does not contract by default
    // under /fp:precise. Earlier cl defaulted to fp_contract(on).
    // clang-cl maps that switch to contraction on and
    // ignores a bare -ffp-contract=off, so /clang:-ffp-contract=off
    // follows it. cc's flag_if_supported drops any flag whose probe
    // prints a warning, so these two are passed without a probe. An
    // option name clang-cl does not recognise is ignored with a
    // warning and the compile carries on, while a recognised option
    // with a bad value fails the compile. The Meson probe adds
    // -Werror=unknown-argument, so there an unrecognised name fails
    // configure.
    if compiler.is_like_clang_cl() {
        build.flag("/fp:precise");
        build.flag("/clang:-ffp-contract=off");
    } else if compiler.is_like_msvc() {
        build.flag_if_supported("/fp:precise");
    } else {
        build.flag_if_supported("-ffp-contract=off");
    }
    build
        .define("RGPOT_PAIR_CRATE", None)
        .file(morse.join("cambridge_morse.c"))
        .file(gupta.join("gupta.c"))
        .include(&morse)
        .include(&gupta)
        .compile("rgpot_cluster_kernels");
    for name in [
        "Morse/cambridge_morse.c",
        "Morse/cambridge_morse.h",
        "Morse/cambridge_morse_body.inc",
        "Morse/cluster_lj_body.inc",
        "Morse/morse_fma.h",
        "Gupta/gupta.c",
        "Gupta/gupta.h",
        "Gupta/gupta_body.inc",
        "cpu_features.h",
    ] {
        println!("cargo:rerun-if-changed={}", root.join(name).display());
    }
}
