CppCore/meson.build keeps the mingw wrap link flags in one string.
meson format rejected those flags when the string was split.
The linker flags are unchanged.
Library, CLI and crate behaviour are unchanged.
