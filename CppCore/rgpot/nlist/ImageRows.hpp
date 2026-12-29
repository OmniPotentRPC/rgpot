#pragma once
// MIT License
// Copyright 2023--present rgpot developers
//
// Every periodic image of every pair inside a cutoff, read from the
// linkcell row grid in blocks, or enumerated directly when that grid
// cannot bin. MultiImage.hpp uses these rows when it does not bin the
// cell itself.

#include "rgpot/rgpot_api.h"

#include <array>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <vector>

namespace rgpot::nlist {

/// One image of a pair: atom `j` displaced by `h a + k b + l c` is a
/// candidate partner of atom `i`.
struct ImageRow {
  std::int32_t i;
  std::int32_t j;
  int h;
  int k;
  int l;
};

/// The half list of images within a cutoff: every `j > i` with each of
/// its images, and each atom with its own images in the positive half
/// space of the shift.
///
/// The rows are candidates. The grid is built for a radius a little
/// wider than the cutoff, so the reader keeps a row by the distance it
/// computes itself. The rows come in ascending `i`, and for one `i` in
/// ascending `j` and then ascending `(h, k, l)`: the order of a scan
/// over the pairs and over the shifts.
///
/// The constructor loads the linkcell library on first use and throws
/// `std::runtime_error` when none can be used, and
/// `std::invalid_argument` when the geometry is refused for a reason other
/// than binning. A valid cell the grid cannot bin, including one whose
/// open axes are far longer than its periodic face and one visited after
/// the neighbour library has been retired on this thread, is walked as
/// every pair and every lattice shift inside the image window. That
/// window is centred on the pair's nearest lattice shift, so an atom
/// given outside the cell meets the same images. One walk is read by one
/// thread.
class HalfImageWalk {
public:
  RGPOT_API HalfImageWalk(const double *pos, std::size_t n, const double *box,
                          const std::array<bool, 3> &periodic, double cutoff);
  RGPOT_API ~HalfImageWalk();
  HalfImageWalk(const HalfImageWalk &) = delete;
  HalfImageWalk &operator=(const HalfImageWalk &) = delete;

  /// False when the grid cannot bin this geometry, so `next` returns every
  /// pair with every shift the cutoff can reach.
  [[nodiscard]] RGPOT_API bool binned() const noexcept;

  /// Replaces `rows` with the next block of whole rows. Returns false,
  /// with `rows` empty, once every atom has been read.
  RGPOT_API bool next(std::vector<ImageRow> &rows);

private:
  struct State;
  std::unique_ptr<State> state_;
};

} // namespace rgpot::nlist
