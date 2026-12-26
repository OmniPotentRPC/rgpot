#pragma once
// MIT License
// Copyright 2023--present rgpot developers
//
// The loaded linkcell library, for the sources of librgpot. Callers of
// rgpot use Linkcell.hpp, which needs no linkcell header.

#include "rgpot/nlist/Linkcell.hpp"

#include "linkcell.h"

#include <cstddef>
#include <limits>
#include <optional>
#include <string>

// These are for the sources of librgpot and are not exported.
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

/// A row grid built for one geometry, or the reason there is none.
struct BuiltGrid {
  const lc_row_ops *ops = nullptr;
  /// The grid, which the caller frees with `ops->free`. Null when
  /// `cannot_bin` is set.
  lc_row_grid *handle = nullptr;
  /// linkcell cannot bin this geometry, which is valid: a periodic cell
  /// far longer than its shortest width, or atoms too far apart for a bin
  /// index. Also set once this thread is exiting, so a destructor can
  /// still evaluate a force. Every pair is then a candidate.
  bool cannot_bin = false;
  /// Lattice vectors handed over by their length where the cell gave the
  /// negative. A shift the grid reports along such a vector has the
  /// opposite sign in the cell as given.
  bool flipped[3]{};
  /// An entry whose `dist2` is below this is the nearest image of its
  /// pair, and is inside `search` by the coordinates as given as well.
  /// Negative when a periodic face is closer than twice the search, where
  /// a pair can have several images inside it.
  double sure2 = -1.0;
};

/// Builds the grid of a search of radius `search` over `n` atoms.
///
/// The declaration crosses as a serialized `NeighborRequest` of the
/// shared potential schema: the radius as a closed cutoff, the periodic
/// axes, the lattice, the atom count, a full shell, and whether an atom's
/// own images are rows. The coordinates cross as a typed buffer.
///
/// The radius is widened by a few units in the last place of the
/// coordinates, so the caller must keep a pair by its own distance.
/// Lengths far from one are scaled by a power of two first, and a
/// diagonal cell is handed over by its edge lengths.
///
/// Throws `std::runtime_error` when no library can be loaded and
/// `std::invalid_argument` when linkcell refuses the geometry for any
/// reason other than the cases `cannot_bin` covers.
///
/// On Apple, after `retireLinkcellThread`, the call returns `cannot_bin`
/// and does not call the library. That thread's linkcell locals are
/// already gone, and a search then panics.
RGPOT_LINKCELL_HIDDEN BuiltGrid buildGrid(const double *xyz, std::size_t n, const double *box9,
                                          const bool periodic[3], double search,
                                          bool exclude_self_images);

/// Marks this thread as exiting. Later `buildGrid` calls on it return
/// `cannot_bin` without calling the library. A no-op off Apple.
RGPOT_LINKCELL_HIDDEN void retireLinkcellThread() noexcept;

/// `kLinkcellThreadsEnv` as an integer for `lc_set_threads`.
///
/// A null or blank value asks for no call and leaves `why` empty.
/// A value that is not one integer sets `why` and asks for no call.
/// The integer is passed through, including zero and a negative value.
inline std::optional<int> parseLinkcellThreads(const char *raw, std::string &why) {
  why.clear();
  if (raw == nullptr) {
    return std::nullopt;
  }
  const char *begin = raw;
  while (*begin == ' ' || *begin == '\t' || *begin == '\n' || *begin == '\r') {
    ++begin;
  }
  const char *end = begin;
  while (*end != '\0') {
    ++end;
  }
  while (end > begin &&
         (end[-1] == ' ' || end[-1] == '\t' || end[-1] == '\n' || end[-1] == '\r')) {
    --end;
  }
  if (begin == end) {
    return std::nullopt;
  }
  int sign = 1;
  if (*begin == '+' || *begin == '-') {
    if (*begin == '-') {
      sign = -1;
    }
    ++begin;
    if (begin == end) {
      why = std::string(kLinkcellThreadsEnv) + " is not an integer";
      return std::nullopt;
    }
  }
  int value = 0;
  for (const char *cursor = begin; cursor != end; ++cursor) {
    if (*cursor < '0' || *cursor > '9') {
      why = std::string(kLinkcellThreadsEnv) + " is not an integer";
      return std::nullopt;
    }
    const int digit = *cursor - '0';
    if (value > (std::numeric_limits<int>::max() - digit) / 10) {
      why = std::string(kLinkcellThreadsEnv) + " is outside int";
      return std::nullopt;
    }
    value = value * 10 + digit;
  }
  if (sign < 0) {
    value = -value;
  }
  return value;
}

} // namespace rgpot::nlist::detail

#undef RGPOT_LINKCELL_HIDDEN
