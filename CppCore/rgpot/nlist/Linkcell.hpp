#pragma once
// MIT License
// Copyright 2023--present rgpot developers
//
// The linkcell library behind the neighbour search.
//
// rgpot compiles against the linkcell headers and links nothing. The
// first neighbour search loads the shared library, in this order:
//
//   1. the path given to setLinkcellLibrary,
//   2. the path in the environment variable RGPOT_LINKCELL_LIBRARY,
//   3. liblinkcell in the directory that holds librgpot,
//   4. liblinkcell in the library directory of the prefix rgpot was built for.
//
// The first candidate that loads, serves the ABI of the header rgpot was
// compiled against, and has the row-grid operations is used for the
// rest of the process. When none does, the search throws
// std::runtime_error, and the message names each candidate and why it
// was not used.

#include "rgpot/rgpot_api.h"

#include <string>

namespace rgpot::nlist {

/// Name of the environment variable the loader reads.
inline constexpr const char *kLinkcellLibraryEnv = "RGPOT_LINKCELL_LIBRARY";

/// Width passed to `lc_set_threads` once a library is accepted.
/// Unset or blank makes no call, so the library keeps its width.
/// A positive integer is the thread count.
/// `1` runs each search on the calling thread.
/// `0` is still passed. linkcell treats `0` as unset, so the
/// default Rayon pool comes back. A library with no `lc_set_threads`
/// is refused.
/// A negative integer is stored as one caller thread.
/// Anything else refuses the library.
inline constexpr const char *kLinkcellThreadsEnv = "RGPOT_LINKCELL_THREADS";

/// Path the loader tries first. An empty path removes it. Throws
/// `std::logic_error` once a library is loaded, because the lists built
/// from it stay in use.
RGPOT_API void setLinkcellLibrary(const std::string &path);

/// Loads the library when it is not loaded yet and returns one line that
/// identifies it:
/// `abi library=linkcell header=M.m.r loaded=M.m.r version=V path=P status=verified`.
/// `header` is the ABI rgpot was compiled against and `loaded` the one
/// the library reports. Throws `std::runtime_error` as a search does.
RGPOT_API std::string linkcellStatus();

/// True when a library is loaded. Does not try to load one.
RGPOT_API bool linkcellLoaded() noexcept;

} // namespace rgpot::nlist
