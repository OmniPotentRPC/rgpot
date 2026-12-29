#pragma once
// MIT License
// Copyright 2023--present rgpot developers
//
// The minimage loader under rgpot/nlist/Minimage.hpp, for the sources of
// librgpot. It is written without std::string and the other classes the
// C++ runtime library instantiates, so the Fortran kernels, which reach it
// through rgpot_minimage_wrap, link it into a static program on any
// toolchain without a second definition of those members.

#include <cstddef>

#if defined(__GNUC__) || defined(__clang__)
#define RGPOT_MINIMAGE_HIDDEN __attribute__((visibility("hidden")))
#else
#define RGPOT_MINIMAGE_HIDDEN
#endif

namespace rgpot::nlist::detail {

/// Loads the library on the first call. True when a candidate serves.
RGPOT_MINIMAGE_HIDDEN bool minimageLoad() noexcept;

/// True when a library is loaded. Does not try to load one.
RGPOT_MINIMAGE_HIDDEN bool minimageIsLoaded() noexcept;

/// Sets the path tried first. False, and `*loaded_from` the path in use,
/// once a library is loaded.
RGPOT_MINIMAGE_HIDDEN bool minimageSetPath(const char *path, const char **loaded_from) noexcept;

/// The status line of the loaded library, or the list of candidates and
/// why each was not used, into `out` of `cap` bytes.
RGPOT_MINIMAGE_HIDDEN void minimageDescribe(char *out, std::size_t cap) noexcept;

} // namespace rgpot::nlist::detail
