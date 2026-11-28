#pragma once
// MIT License
// Copyright 2023--present rgpot developers
//
// The loaded linkcell library, for the sources of librgpot. Callers of
// rgpot use Linkcell.hpp, which needs no linkcell header.

#include "rgpot/nlist/Linkcell.hpp"

#include "linkcell.h"

#include <string>

// These two are for the sources of librgpot and are not exported.
#if defined(__GNUC__) || defined(__clang__)
#define RGPOT_LINKCELL_HIDDEN __attribute__((visibility("hidden")))
#else
#define RGPOT_LINKCELL_HIDDEN
#endif

namespace rgpot::nlist::detail {

/// The row-grid operations of the loaded library. The first call loads
/// it. Every member a search uses is present: the loader refuses a
/// library that lacks one. Throws `std::runtime_error` when no candidate
/// can be used.
RGPOT_LINKCELL_HIDDEN const lc_row_ops &linkcellOps();

/// The message of the last failed call on this thread, or a fixed
/// sentence when the library set none.
RGPOT_LINKCELL_HIDDEN std::string linkcellError(const lc_row_ops &ops);

} // namespace rgpot::nlist::detail

#undef RGPOT_LINKCELL_HIDDEN
