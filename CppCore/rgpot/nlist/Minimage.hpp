#pragma once
// MIT License
// Copyright 2023--present rgpot developers
//
// The minimage library behind the minimum-image wraps.
//
// rgpot compiles against the minimage headers and links nothing. The
// first wrap loads the shared library, in this order:
//
//   1. the path given to setMinimageLibrary,
//   2. the path in the environment variable RGPOT_MINIMAGE_LIBRARY,
//   3. libminimage in the directory that holds librgpot,
//   4. libminimage in the library directory of the prefix rgpot was built for.
//
// The first candidate that loads, serves the ABI of the header rgpot was
// compiled against, and has the lattice operations is used for the rest
// of the process. When none does, minimageStatus throws
// std::runtime_error, and the message names each candidate and why it
// was not used, and rgpot_minimage_wrap (rgpot/nlist/rgpot_minimage.h)
// returns -1.

#include "rgpot/nlist/rgpot_minimage.h"
#include "rgpot/rgpot_api.h"

#include <string>

namespace rgpot::nlist {

/// Name of the environment variable the loader reads.
inline constexpr const char *kMinimageLibraryEnv = "RGPOT_MINIMAGE_LIBRARY";

/// Path the loader tries first. An empty path removes it. Throws
/// `std::logic_error` once a library is loaded.
RGPOT_API void setMinimageLibrary(const std::string &path);

/// Loads the library when it is not loaded yet and returns one line that
/// identifies it:
/// `abi library=minimage header=M.m.r loaded=M.m.r version=V path=P status=verified`.
/// Throws `std::runtime_error` when no candidate can be used.
RGPOT_API std::string minimageStatus();

/// True when a library is loaded. Does not try to load one.
RGPOT_API bool minimageLoaded() noexcept;

} // namespace rgpot::nlist
