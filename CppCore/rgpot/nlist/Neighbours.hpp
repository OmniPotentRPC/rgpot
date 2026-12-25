#pragma once
// MIT License
// Copyright 2023--present rgpot developers
//
// One neighbour layer for the classical potentials: the minimum image, an
// optional Verlet list, a streaming walk that does not store pairs, and a
// deterministic OpenMP split. The candidate pairs come from a linkcell
// row grid, reached through the library the loader of Linkcell.hpp finds
// at run time. This layer keeps what a potential computes: which image a
// pair takes, when a list is reused, and the order of a row.

#include "rgpot/Slices.hpp"
#include "rgpot/nlist/MinimumImage.hpp"

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <iterator>
#include <memory>
#include <type_traits>
#include <utility>
#include <vector>

// No dllimport: a static librgpot has no import library to resolve it,
// and a shared one still links the call through its import library.
// MinGW defines _WIN32, so the Windows branch is the one that matches
// there. The other-hosts attribute is only for a build that does not
// define _WIN32.
#if defined(_WIN32) && defined(RGPOT_NLIST_BUILDING)
#define RGPOT_NLIST_API __declspec(dllexport)
#elif !defined(_WIN32)
#define RGPOT_NLIST_API __attribute__((visibility("default")))
#else
#define RGPOT_NLIST_API
#endif

#if defined(__GNUC__) || defined(__clang__)
#define RGPOT_NLIST_NOINLINE __attribute__((noinline))
#elif defined(_MSC_VER)
#define RGPOT_NLIST_NOINLINE __declspec(noinline)
#else
#define RGPOT_NLIST_NOINLINE
#endif

namespace rgpot::nlist {

using rgpot::forEachSlice;
using rgpot::kTeamMinAtoms;
using rgpot::partition;
using rgpot::Range;
using rgpot::teamSize;
using rgpot::threadsRequested;

/// How the minimum image is formed. Round is the orthorhombic truncation
/// used by the pair kernels. Half is one correction about the half-box,
/// used after coordinates have been wrapped into the cell. General is
/// MinimumImage, for a non-orthogonal cell or a periodic side shorter
/// than the search.
enum class Image : std::uint8_t { Round, Half, General };

/// Stored keeps a Verlet list of candidate pairs. Stream walks the cells
/// and stores nothing beyond the atoms and the bins. Auto stores when the
/// candidate index array fits in the memory the OS reports as available,
/// and streams otherwise.
enum class Mode : std::uint8_t { Auto, Stored, Stream };

struct Spec {
  double cutoff = 0;
  double skin = 0;
  std::array<bool, 3> periodic{{true, true, true}};
  Image image = Image::Round;
  Mode mode = Mode::Auto;
};

/// Bytes the process may still allocate, from MemAvailable. Zero when
/// that figure is not reported.
[[nodiscard]] std::uint64_t availableBytes();

/// True when every atom has moved by at most half of `skin` from
/// `reference`. Skin 0 is true only when the coordinates match. A
/// negative or non-finite skin returns false, so the list is not reused.
/// Coordinates are compared as supplied. `Builder` folds periodic coordinates
/// before this test. The same test decides `Builder::update`'s reused flag
/// when the cell is unchanged.
[[nodiscard]] inline bool withinSkin(const double *reference, const double *current,
                                     std::size_t n, double skin) noexcept {
  // A negative or infinite skin is not a buffer. NaN fails both tests.
  if (!std::isfinite(skin) || !(skin >= 0.0)) {
    return false;
  }
  const double limit2 = 0.25 * skin * skin;
  for (std::size_t a = 0; a < n; ++a) {
    const double dx = current[3 * a] - reference[3 * a];
    const double dy = current[3 * a + 1] - reference[3 * a + 1];
    const double dz = current[3 * a + 2] - reference[3 * a + 2];
    if (!(dx * dx + dy * dy + dz * dz <= limit2)) {
      return false;
    }
  }
  return true;
}

/// Cell-aware Verlet check for a deformation from `reference_box` to
/// `current_box`.
///
/// `span[k]` is the largest absolute image index stored on axis k, so
/// every stored shift lies in the box [-span, span]^3. An open axis has
/// span 0. The cell's part of a pair displacement is
/// d(s) = sum_a s_a * (H_a - H_a_ref), which is linear in the shift.
/// The Euclidean norm of a linear map is convex, and a convex function
/// on a box attains its maximum at a corner. Those corners are the eight
/// sign combinations of span, not the positive corners {0, span}^3. A
/// mixed-sign corner is strictly farther when two lattice vectors move
/// in opposite directions, and a list reused from the positive corners
/// then drops a pair. The maximum is subtracted from the skin and the
/// remainder bounds the atoms, the same half-skin test as a fixed cell.
/// sum_a span_a * ||dH_a|| is also an upper bound, by the triangle
/// inequality, but it is larger whenever the lattice-vector changes are
/// not parallel. The corner value is the exact maximum and the loop is
/// the same size as the check it replaces, so that is the bound used.
///
/// A negative or non-finite skin returns false and the list is rebuilt.
/// Coordinates are compared as supplied. `Builder` supplies coordinates
/// folded along every periodic axis.
[[nodiscard]] inline bool withinSkin(const double *reference, const double *current,
                                     std::size_t n, const double *reference_box,
                                     const double *current_box, const double span[3],
                                     double skin) noexcept {
  // A negative or infinite skin is not a buffer. NaN fails both tests.
  if (!std::isfinite(skin) || !(skin >= 0.0)) {
    return false;
  }
  if (std::memcmp(reference_box, current_box, 9 * sizeof(double)) == 0) {
    return withinSkin(reference, current, n, skin);
  }
  double corner = 0.0;
  for (int bits = 0; bits < 8; ++bits) {
    // One corner of [-span, span]^3. The shift box is centred on the
    // origin because image indices run from -span to +span.
    const double s[3] = {
        (bits & 1) ? span[0] : -span[0],
        ((bits >> 1) & 1) ? span[1] : -span[1],
        ((bits >> 2) & 1) ? span[2] : -span[2],
    };
    double d[3] = {};
    for (int a = 0; a < 3; ++a) {
      for (int c = 0; c < 3; ++c) {
        d[c] += s[a] * (current_box[3 * a + c] - reference_box[3 * a + c]);
      }
    }
    const double distance = std::sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]);
    if (!std::isfinite(distance)) {
      return false;
    }
    corner = std::max(corner, distance);
  }
  // The image alone already spends the skin. Atom motion cannot be negative.
  if (!(corner <= skin)) {
    return false;
  }
  return withinSkin(reference, current, n, skin - corner);
}

namespace detail {
/// What the walks of a list take from the box. Defined with the list.
struct ListBox;
} // namespace detail

/// Candidate pairs around one configuration.
///
/// A stored list is reused while every atom has moved by at most half
/// the skin, and the cell, the count and the spec are unchanged. A new
/// edge along an open axis counts as the same cell, and so does a new
/// length of a periodic edge of an orthorhombic cell that keeps every
/// image outside the search, as in a box padded around a cluster. The
/// list holds partner indices only and every walk takes the image from
/// the current coordinates, so the move is measured to the nearest
/// periodic image of the reference position: an atom wrapped back
/// through a face of the cell has moved by its small step, not by a
/// cell vector. Skin 0 reuses the list only when the coordinates
/// match.
///
/// An infinite cutoff or skin makes every pair a candidate. Such an
/// update searches nothing and stores nothing, in any mode: each walk
/// takes the pairs straight from the coordinates, i ascending and then j
/// ascending. A fully periodic cell whose search radius reaches half the
/// sum of its edge lengths is walked the same way, because the nearest
/// image of every pair is then inside the radius.
///
/// Otherwise the candidates are the rows of a linkcell grid built for a
/// closed search radius: every partner with an image at most the radius
/// away. A row is reduced to its distinct partners and sorted by index,
/// and the image of each pair is the one `Image` selects from the
/// coordinates, as it is on a stored list. A stored list keeps those rows
/// and releases the grid. A stream keeps the grid, which holds the bins
/// and no pair, and reads rows from it in blocks.
///
/// A coordinate that is not finite is refused on every cell, as are a
/// singular or ill-conditioned sheared cell and a geometry the grid
/// cannot bin. The first search loads the linkcell library and throws
/// `std::runtime_error` naming what was tried when none can be used.
class Neighbours {
  struct SpecKey {
    double cutoff = 0;
    double skin = 0;
    Image image = Image::Round;
    Mode mode = Mode::Auto;
    std::array<bool, 3> periodic{{true, true, true}};
    constexpr SpecKey() noexcept {}
    bool operator==(const SpecKey &o) const noexcept {
      return cutoff == o.cutoff && skin == o.skin && image == o.image &&
             mode == o.mode && periodic == o.periodic;
    }
  };

public:
  Neighbours() noexcept = default;

  Neighbours(const Neighbours &other)
      : off_(other.off_), nbr_(other.nbr_), ref_(other.ref_), grid_(other.grid_),
        bins_(other.bins_), search_(other.search_), image_(other.image_),
        mode_(other.mode_), key_(other.key_), general_(other.general_),
        use_general_(other.use_general_), skewed_(other.skewed_),
        streaming_(other.streaming_), every_(other.every_),
        built_(other.built_), reused_(other.reused_),
        n_(other.n_), builds_(other.builds_), generation_{nextGeneration()},
        xyz_(other.xyz_) {
    std::memcpy(box_, other.box_, sizeof(box_));
    std::memcpy(len_, other.len_, sizeof(len_));
    std::memcpy(inv_, other.inv_, sizeof(inv_));
    std::memcpy(periodic_, other.periodic_, sizeof(periodic_));
  }

  /// Copies into a new object first, so a throw leaves this one and its
  /// generation as they were. Self-assignment also takes a new generation.
  Neighbours &operator=(const Neighbours &other) {
    Neighbours copy(other);
    swapState(copy);
    generation_.store(copy.generation_.load(std::memory_order_relaxed),
                      std::memory_order_release);
    return *this;
  }

  /// The moved-from object is left as a default-constructed one.
  Neighbours(Neighbours &&other) noexcept : generation_{0} {
    swapState(other);
    other.reset();
  }

  Neighbours &operator=(Neighbours &&other) noexcept {
    if (this != &other) {
      reset();
      swapState(other);
      other.reset();
    }
    generation_.store(0, std::memory_order_release);
    return *this;
  }

  /// A rejected cell or coordinate, a linkcell library that cannot be
  /// loaded, or an exhausted generation counter, throws before anything
  /// changes: a built object keeps its list and its generation, and a
  /// default-constructed one stays empty without one. An allocation that
  /// fails part way through a rebuild leaves the object as a
  /// default-constructed one with a cleared generation, keeping
  /// `builds()`. Nothing is then left to reuse, so the next update builds
  /// from its own coordinates.
  RGPOT_NLIST_API void update(const double *xyz, std::size_t n, const double *box9,
                              const Spec &spec);

  [[nodiscard]] Mode mode() const noexcept { return mode_; }
  [[nodiscard]] bool streaming() const noexcept { return streaming_; }
  /// True when the search has no bound and the walks visit every pair.
  /// Such an update also reports streaming(). One atom has no pairs and
  /// keeps the empty stored list.
  [[nodiscard]] bool allPairs() const noexcept { return streaming_ && std::isinf(search_); }
  /// True when the last update took every pair as a candidate and read
  /// no grid. The radius covers the periodic cell, or the mesh could
  /// not be built. A stored list built from that walk still reports
  /// this. allPairs() is only an unbounded search.
  [[nodiscard]] bool tookEveryPair() const noexcept { return every_; }
  /// True when the last update kept the previous list. The displacement
  /// test is `withinSkin` on the nearest image of each reference position.
  [[nodiscard]] bool reused() const noexcept { return reused_; }
  /// Stored lists built so far. A reuse does not count.
  [[nodiscard]] std::uint64_t builds() const noexcept { return builds_; }
  /// Process-unique non-zero generation id, updated at construction and on
  /// every rebuild, copy and move. Throws `std::overflow_error` when the
  /// 64-bit generation counter has reached `UINT64_MAX`.
  [[nodiscard]] std::uint64_t generation() const {
    const std::uint64_t g = generation_.load(std::memory_order_acquire);
    return g != 0 ? g : assignGeneration();
  }
  /// True when this instance holds an assigned non-zero generation id.
  [[nodiscard]] bool hasGeneration() const noexcept {
    return generation_.load(std::memory_order_acquire) != 0;
  }
  /// Stored pair index. A stream leaves this empty.
  [[nodiscard]] std::size_t slots() const noexcept { return nbr_.size(); }
  /// Number of bins of the grid the last search read, and 1 when it read
  /// none.
  [[nodiscard]] std::size_t cellCount() const noexcept { return bins_; }
  [[nodiscard]] const std::vector<std::int32_t> &offsets() const noexcept {
    return off_;
  }
  [[nodiscard]] const std::vector<std::int32_t> &neighbours() const noexcept {
    return nbr_;
  }

  /// Current minimum-image vector r_i - r_j and its squared length.
  void pairGeometry(std::int32_t i, std::int32_t j, double &dx, double &dy,
                    double &dz, double &r2) const {
    foldPair(i, j, dx, dy, dz);
    r2 = dx * dx + dy * dy + dz * dz;
  }

  /// Directed pairs for atoms in `[begin, end)`. `dx` is `r_i - r_j`
  /// after the selected image. `r2` is the squared length of that vector.
  /// Candidates lie inside the cutoff plus the skin; the caller drops the
  /// rest. In stored mode the partners of each atom are in increasing
  /// index order. In stored mode and in an unbounded search a partner
  /// `j < i` takes the negated vector of `forHalf` from j, so the two
  /// visits of a pair see opposite vectors and the same `r2`, even where
  /// two images tie under MinimumImage, which every sheared cell uses. A
  /// walk may copy `fn`, so state the caller reads back is captured by
  /// reference.
  template <typename Fn>
  void forDirected(std::int64_t begin, std::int64_t end, Fn &&fn) const {
    if (everyPair()) {
      walkAll(begin, end, fn, false);
    } else if (streaming_) {
      walkGrid(begin, end, fn, false);
    } else {
      walkStored(begin, end, fn, false);
    }
  }

  /// The pairs of `forDirected` with `j > i` only. Geometry for `j <= i`
  /// is not computed. A serial two-pass potential uses this so each
  /// unordered pair is visited once per pass.
  template <typename Fn>
  void forHalf(std::int64_t begin, std::int64_t end, Fn &&fn) const {
    if (everyPair()) {
      walkAll(begin, end, fn, true);
    } else if (streaming_) {
      walkGrid(begin, end, fn, true);
    } else {
      walkStored(begin, end, fn, true);
    }
  }

  /// One walk of the pairs, split into `nthreads` slices, each walked once
  /// by `forEachSlice`. `fn(slice, i, j, dx, dy, dz, r2)`. A slice owns a
  /// contiguous run of atoms and walks their rows, so a pair is visited
  /// once on a half walk and once from each side on a directed one, and
  /// one thread walks a slice, so state kept per slice needs no lock. A
  /// slice may visit nothing: there can be more slices than atoms.
  template <typename Fn>
  void forCellTeam(bool half, int nthreads, Fn &&fn) const {
    if (nthreads < 1) {
      nthreads = 1;
    }
    forEachSlice(nthreads, [&](int slice) {
      const auto range = partition(static_cast<std::int64_t>(n_), slice, nthreads);
      auto adapt = [&](std::int32_t i, std::int32_t j, double dx, double dy, double dz,
                       double r2) { fn(slice, i, j, dx, dy, dz, r2); };
      if (half) {
        forHalf(range.begin, range.end, adapt);
      } else {
        forDirected(range.begin, range.end, adapt);
      }
    });
  }

  /// The pairs of `forHalf` over every atom, each once, `j > i`, in the
  /// order in which the rows of `forRowTeam` reach each atom.
  template <typename Fn>
  void forRowHalf(Fn &&fn) const {
    forHalf(0, static_cast<std::int64_t>(n_), fn);
  }

  /// The directed pairs, each atom's row walked by one of `nthreads`
  /// slices: `fn(slice, i, j, dx, dy, dz, r2)`. The atoms are split into
  /// runs, one per slice, so the slice count changes only which thread
  /// walks a row. A row is the row of `forDirected`: the partners in
  /// increasing index order, and a partner below the atom takes the
  /// negated vector of `forRowHalf`, so a sum over a row has the bits of
  /// the same sum over `forRowHalf`.
  template <typename Fn>
  void forRowTeam(int nthreads, Fn &&fn) const {
    if (nthreads < 1) {
      nthreads = 1;
    }
    forEachSlice(nthreads, [&](int slice) {
      const auto range = partition(static_cast<std::int64_t>(n_), slice, nthreads);
      auto adapt = [&](std::int32_t i, std::int32_t j, double dx, double dy, double dz,
                       double r2) { fn(slice, i, j, dx, dy, dz, r2); };
      forDirected(range.begin, range.end, adapt);
    });
  }

  /// Neighbours of one atom: its row of `forDirected`. Several threads
  /// may read different atoms at once.
  template <typename Fn>
  void forAtom(std::int32_t i, Fn fn) const {
    forDirected(static_cast<std::int64_t>(i), static_cast<std::int64_t>(i) + 1, fn);
  }

private:
  /// The linkcell row grid of one search. Defined with the loader.
  struct Grid;

  /// Rows read from the grid for a run of atoms: the partners of the
  /// `k`-th atom of the run are `nbr[off[k] .. off[k + 1])`, distinct and
  /// in increasing index order.
  struct RowBlock {
    std::vector<std::int32_t> off;
    std::vector<std::int32_t> nbr;
  };

  /// True when every pair is a candidate and no grid is read: an
  /// unbounded search, or a radius that covers the periodic cell.
  [[nodiscard]] bool everyPair() const noexcept { return streaming_ && (every_ || std::isinf(search_)); }

  /// The state of a default-constructed object, with a cleared generation so
  /// the next access or rebuild obtains a fresh generation id. A moved-from
  /// object is left this way.
  void reset() noexcept {
    std::vector<std::int32_t>().swap(off_);
    std::vector<std::int32_t>().swap(nbr_);
    std::vector<double>().swap(ref_);
    grid_.reset();
    std::fill(std::begin(box_), std::end(box_), 0.0);
    std::fill(std::begin(len_), std::end(len_), 0.0);
    std::fill(std::begin(inv_), std::end(inv_), 0.0);
    std::fill(std::begin(periodic_), std::end(periodic_), false);
    bins_ = 1;
    search_ = 0;
    image_ = Image::Round;
    mode_ = Mode::Auto;
    key_ = SpecKey{};
    general_ = MinimumImage{};
    use_general_ = false;
    skewed_ = false;
    streaming_ = true;
    every_ = false;
    built_ = false;
    reused_ = false;
    n_ = 0;
    builds_ = 0;
    generation_.store(0, std::memory_order_release);
    xyz_ = nullptr;
  }
  /// The state after an allocation failed part way through an update.
  void discard() noexcept {
    const std::uint64_t builds = builds_;
    reset();
    builds_ = builds;
  }
  /// Exchanges everything but the generation.
  void swapState(Neighbours &other) noexcept {
    using std::swap;
    off_.swap(other.off_);
    nbr_.swap(other.nbr_);
    ref_.swap(other.ref_);
    grid_.swap(other.grid_);
    swap(box_, other.box_);
    swap(len_, other.len_);
    swap(inv_, other.inv_);
    swap(periodic_, other.periodic_);
    swap(bins_, other.bins_);
    swap(search_, other.search_);
    swap(image_, other.image_);
    swap(mode_, other.mode_);
    swap(key_, other.key_);
    swap(general_, other.general_);
    swap(use_general_, other.use_general_);
    swap(skewed_, other.skewed_);
    swap(streaming_, other.streaming_);
    swap(every_, other.every_);
    swap(built_, other.built_);
    swap(reused_, other.reused_);
    swap(n_, other.n_);
    swap(builds_, other.builds_);
    swap(xyz_, other.xyz_);
  }
  /// Fills the stored index from the grid, or from every pair when no
  /// grid is read. Each row keeps the partners the selected image puts
  /// inside the search radius.
  void buildStored(std::uint64_t bound);
  /// Whether the list serves these coordinates in the box it holds.
  [[nodiscard]] bool reusable(const double *xyz, std::size_t n, const Spec &spec) const;
  void swapBox(detail::ListBox &other) noexcept;
  [[nodiscard]] static detail::ListBox listBox(const double *box9, const std::array<bool, 3> &periodic,
                                               bool skewed);
  /// Whether the list holds every pair that the coordinates it was built
  /// from have inside the search in the box `box9` as well.
  [[nodiscard]] bool coversBox(const double *box9, const Spec &spec) const;
  void fold(double &dx, double &dy, double &dz) const;

  /// Reads the rows of atoms from `begin` on into `block`, whole rows
  /// only, until the block holds a few thousand partners or `end` is
  /// reached, and returns the atom after the last row read. `half` keeps
  /// the partners above each atom. One call reads many rows, and each
  /// read of the library fills a buffer of pairs.
  RGPOT_NLIST_API std::int64_t gridRows(std::int64_t begin, std::int64_t end, bool half,
                                        RowBlock &block) const;

  /// `gridRows` over the pairs `wanted` accepts.
  template <typename Keep>
  std::int64_t readRows(std::int64_t begin, std::int64_t end, bool half, RowBlock &block,
                        const Keep &wanted) const;

  /// The kept partners above each atom, atom after atom, appended to
  /// `upper`, and how many each atom has. `inside` measures the pairs that
  /// linkcell does not put below `sure2`.
  template <typename Inside>
  void upperRows(double sure2, const Inside &inside, std::vector<std::int32_t> &upper,
                 std::vector<std::int32_t> &count) const;

  /// The pairs of atom `self` with the partners `[lo, hi)`, which are in
  /// increasing index order. With `Filter` a pair is passed on only
  /// inside the search radius.
  template <bool Filter, typename Fn>
  void walkRow(std::int32_t self, const std::int32_t *lo, const std::int32_t *hi, Fn &fn,
               bool half) const {
    // Round and Half fold the reverse of a pair to the negated vector; only
    // the sign of a zero component can differ, and a sum that starts at
    // zero adds either sign alike. MinimumImage, which General and every
    // sheared cell use, can tie two images, so there a directed walk takes
    // the vector of a lower partner from that partner.
    const bool reverse = !half && use_general_;
    const double search2 = search_ * search_;
    // The partners are sorted, so those after self are a tail of the row.
    const std::int32_t *mid = half || reverse ? std::upper_bound(lo, hi, self) : lo;
    if (reverse) {
      for (const std::int32_t *p = lo; p < mid; ++p) {
        const std::int32_t j = *p;
        if (j == self) {
          continue;
        }
        double dx = 0;
        double dy = 0;
        double dz = 0;
        foldPair(j, self, dx, dy, dz);
        dx = -dx;
        dy = -dy;
        dz = -dz;
        const double r2 = dx * dx + dy * dy + dz * dz;
        if constexpr (Filter) {
          if (!(r2 <= search2)) {
            continue;
          }
        }
        fn(self, j, dx, dy, dz, r2);
      }
    }
    for (const std::int32_t *p = mid; p < hi; ++p) {
      const std::int32_t j = *p;
      double dx = 0;
      double dy = 0;
      double dz = 0;
      foldPair(self, j, dx, dy, dz);
      const double r2 = dx * dx + dy * dy + dz * dz;
      if constexpr (Filter) {
        if (!(r2 <= search2)) {
          continue;
        }
      }
      fn(self, j, dx, dy, dz, r2);
    }
  }

  template <typename Fn>
  void walkStored(std::int64_t begin, std::int64_t end, Fn &fn,
                  bool half) const {
    const std::int32_t *row = nbr_.data();
    for (std::int64_t i = begin; i < end; ++i) {
      const auto a = static_cast<std::size_t>(i);
      walkRow<false>(static_cast<std::int32_t>(i), row + off_[a], row + off_[a + 1], fn, half);
    }
  }

  /// The rows of a stream: read from the grid a block at a time and
  /// walked as a stored row is.
  template <typename Fn>
  void walkGrid(std::int64_t begin, std::int64_t end, Fn &fn, bool half) const {
    RowBlock block;
    for (std::int64_t i = begin; i < end;) {
      const std::int64_t next = gridRows(i, end, half, block);
      const std::int32_t *row = block.nbr.data();
      for (std::int64_t a = i; a < next; ++a) {
        const auto k = static_cast<std::size_t>(a - i);
        walkRow<true>(static_cast<std::int32_t>(a), row + block.off[k], row + block.off[k + 1], fn,
                      half);
      }
      i = next;
    }
  }

  /// Every pair of an unbounded search. A free axis has no image, so the
  /// separation is the coordinate difference that foldPair returns there.
  /// `fn` is a copy that does not escape, so what it captured by value
  /// can stay in registers for the whole walk.
  template <typename Fn>
  void walkAll(std::int64_t begin, std::int64_t end, Fn fn, bool half) const {
    if (!use_general_ && !periodic_[0] && !periodic_[1] && !periodic_[2]) {
      walkAllRows<false>(begin, end, fn, half);
    } else {
      walkAllRows<true>(begin, end, fn, half);
    }
  }

  /// The rows of walkAll. Each row runs over the partners below i, then
  /// those above it, so `fn` has one call site and no pair tests j == i.
  /// Inlined into a large potential call, this loop spilled its registers.
  template <bool Fold, typename Fn>
  RGPOT_NLIST_NOINLINE void walkAllRows(std::int64_t begin, std::int64_t end, Fn fn,
                                        bool half) const {
    const auto n = static_cast<std::int64_t>(n_);
    const double search2 = search_ * search_;
    const double *x = xyz_;
    for (std::int64_t i = begin; i < end; ++i) {
      const auto a = static_cast<std::int32_t>(i);
      [[maybe_unused]] const double xi = x[3 * i];
      [[maybe_unused]] const double yi = x[3 * i + 1];
      [[maybe_unused]] const double zi = x[3 * i + 2];
      for (int run = half ? 1 : 0; run < 2; ++run) {
        const std::int64_t hi = run == 0 ? i : n;
        for (std::int64_t jj = run == 0 ? 0 : i + 1; jj < hi; ++jj) {
          const auto j = static_cast<std::int32_t>(jj);
          double dx = 0;
          double dy = 0;
          double dz = 0;
          if constexpr (Fold) {
            // A general cell folds out of line. Its own copies keep the
            // separations out of memory. There a lower partner gives the
            // vector, as in walkStored.
            double fx = 0;
            double fy = 0;
            double fz = 0;
            if (run == 0 && use_general_) {
              foldPair(j, a, fx, fy, fz);
              fx = -fx;
              fy = -fy;
              fz = -fz;
            } else {
              foldPair(a, j, fx, fy, fz);
            }
            dx = fx;
            dy = fy;
            dz = fz;
          } else {
            dx = xi - x[3 * jj];
            dy = yi - x[3 * jj + 1];
            dz = zi - x[3 * jj + 2];
          }
          const double r2 = dx * dx + dy * dy + dz * dz;
          if (r2 <= search2) {
            fn(a, j, dx, dy, dz, r2);
          }
        }
      }
    }
  }

  void foldPair(std::int32_t i, std::int32_t j, double &dx, double &dy,
                double &dz) const;
  /// foldPair for a walk that drops pairs beyond `within2`. False means
  /// the pair has no image that close; true leaves the foldPair bits.
  [[nodiscard]] bool foldPairWithin(std::int32_t i, std::int32_t j,
                                    double within2, double &dx, double &dy,
                                    double &dz) const;

  friend struct NeighboursTestAccess;

  [[nodiscard]] RGPOT_NLIST_API static std::uint64_t nextGeneration();
  [[nodiscard]] RGPOT_NLIST_API std::uint64_t assignGeneration() const;
  RGPOT_NLIST_API static std::uint64_t
  exchangeGenerationCounter(std::uint64_t value) noexcept;

  std::vector<std::int32_t> off_;
  std::vector<std::int32_t> nbr_;
  std::vector<double> ref_;
  std::shared_ptr<const Grid> grid_;
  double box_[9]{};
  double len_[3]{};
  double inv_[3]{};
  bool periodic_[3]{};
  std::size_t bins_ = 1;
  double search_ = 0;
  Image image_ = Image::Round;
  Mode mode_ = Mode::Auto;
  SpecKey key_{};
  MinimumImage general_;
  bool use_general_ = false;
  bool skewed_ = false;
  bool streaming_ = true;
  bool every_ = false;
  bool built_ = false;
  bool reused_ = false;
  std::size_t n_ = 0;
  std::uint64_t builds_ = 0;
  mutable std::atomic<std::uint64_t> generation_{0};
  const double *xyz_ = nullptr;
};

static_assert(std::is_nothrow_default_constructible_v<Neighbours>);

inline void Neighbours::fold(double &dx, double &dy, double &dz) const {
  if (use_general_) {
    general_.fold(dx, dy, dz);
    return;
  }
  auto round_visit = [](double t) {
    if (!std::isfinite(t)) {
      return 0.0;
    }
    const double shifted = t + std::copysign(0.5, t);
    if (!std::isfinite(shifted) || shifted >= 9223372036854775808.0 ||
        shifted <= -9223372036854775808.0) {
      return 0.0;
    }
    return static_cast<double>(static_cast<long long>(shifted));
  };
  if (image_ == Image::Half) {
    const double h0 = 0.5 * len_[0];
    const double h1 = 0.5 * len_[1];
    const double h2 = 0.5 * len_[2];
    if (periodic_[0]) {
      if (dx > h0) {
        dx -= len_[0];
      } else if (dx < -h0) {
        dx += len_[0];
      }
    }
    if (periodic_[1]) {
      if (dy > h1) {
        dy -= len_[1];
      } else if (dy < -h1) {
        dy += len_[1];
      }
    }
    if (periodic_[2]) {
      if (dz > h2) {
        dz -= len_[2];
      } else if (dz < -h2) {
        dz += len_[2];
      }
    }
    return;
  }
  if (periodic_[0]) {
    dx -= len_[0] * round_visit(dx * inv_[0]);
  }
  if (periodic_[1]) {
    dy -= len_[1] * round_visit(dy * inv_[1]);
  }
  if (periodic_[2]) {
    dz -= len_[2] * round_visit(dz * inv_[2]);
  }
}

inline void Neighbours::foldPair(std::int32_t i, std::int32_t j, double &dx, double &dy,
                                 double &dz) const {
  const auto ui = static_cast<std::size_t>(i) * 3;
  const auto uj = static_cast<std::size_t>(j) * 3;
  dx = xyz_[ui] - xyz_[uj];
  dy = xyz_[ui + 1] - xyz_[uj + 1];
  dz = xyz_[ui + 2] - xyz_[uj + 2];
  fold(dx, dy, dz);
}

inline bool Neighbours::foldPairWithin(std::int32_t i, std::int32_t j,
                                       double within2, double &dx, double &dy,
                                       double &dz) const {
  if (!use_general_) {
    foldPair(i, j, dx, dy, dz);
    return true;
  }
  const auto ui = static_cast<std::size_t>(i) * 3;
  const auto uj = static_cast<std::size_t>(j) * 3;
  dx = xyz_[ui] - xyz_[uj];
  dy = xyz_[ui + 1] - xyz_[uj + 1];
  dz = xyz_[ui + 2] - xyz_[uj + 2];
  return general_.foldWithin(dx, dy, dz, within2);
}

} // namespace rgpot::nlist

#undef RGPOT_NLIST_NOINLINE
#undef RGPOT_NLIST_API
