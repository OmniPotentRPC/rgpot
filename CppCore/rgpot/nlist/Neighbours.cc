// MIT License
// Copyright 2023--present rgpot developers

#define RGPOT_NLIST_BUILDING
#include "rgpot/nlist/Neighbours.hpp"
#include "rgpot/nlist/LinkcellClient.hpp"
#include "rgpot/nlist/ReducedCell.hpp"
#include "rgpot/nlist/detail/OrthorhombicCell.hpp"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <exception>
#include <limits>
#include <mutex>
#include <stdexcept>
#include <string>
#include <utility>

#if defined(_WIN32)
#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN
#endif
#include <windows.h>
// minwindef.h defines far and near as empty legacy macros.
#undef far
#undef near
#elif defined(__APPLE__)
#include <mach/mach.h>
#else
#include <fstream>
#endif

namespace rgpot::nlist {

#if defined(__GNUC__) || defined(__clang__)
__attribute__((visibility("hidden")))
#endif
void invertCell(const double *cell, double inv[9], double dual_norm[3]);

namespace {

/// How far the atoms spread along Cartesian axis `axis`. NaN when a
/// coordinate is NaN.
double spanAlong(const double *xyz, std::size_t n, int axis) {
  double low = xyz[axis];
  double high = low;
  for (std::size_t a = 0; a < n; ++a) {
    const double x = xyz[3 * a + static_cast<std::size_t>(axis)];
    if (!std::isfinite(x)) {
      return std::numeric_limits<double>::quiet_NaN();
    }
    low = std::min(low, x);
    high = std::max(high, x);
  }
  return high - low;
}

/// Partners a block of rows aims for before it is handed to a walk.
constexpr std::size_t kBlockPartners = 4096;

std::atomic<std::uint64_t> &generationCounter() noexcept {
  static std::atomic<std::uint64_t> counter{0};
  return counter;
}

// A skewed cell can have a zero diagonal and uses the full cell inverse.
// Keep the division behind the orthorhombic check to preserve the caller's
// floating-point exception flags.
#if defined(__GNUC__) || defined(__clang__)
__attribute__((noinline))
#elif defined(_MSC_VER)
__declspec(noinline)
#endif
double orthorhombicReciprocal(double len) {
  return 1.0 / len;
}

/// Whether a search can invert this cell. One it cannot is refused by the
/// rebuild, which says why.
bool invertible(const double *box9) {
  double inv[9];
  double dual_norm[3];
  try {
    invertCell(box9, inv, dual_norm);
    return true;
  } catch (const std::invalid_argument &) {
    return false;
  }
}

/// True when no pair is further apart along a periodic axis than one and a
/// half edges, so the single cell `Image::Half` takes off is enough to
/// bring every pair to its nearest image.
bool halfFoldReaches(const double *xyz, std::size_t n, const double *box9,
                     const bool periodic[3]) {
  for (int k = 0; k < 3; ++k) {
    if (periodic[k] && !(spanAlong(xyz, n, k) < 1.5 * box9[4 * k])) {
      return false;
    }
  }
  return true;
}

/// Writes the rows of a full list from its pairs `i < j`. `upper` holds
/// the higher partners of atom 0, then of atom 1 and so on, in any order
/// within an atom, and `count[i]` how many atom `i` has.
///
/// Atoms are filed under their partners in index order, first the lower
/// partners of every atom and then, from those, the higher ones, so every
/// row comes out in index order without a sort.
void storeBothSides(const std::vector<std::int32_t> &upper,
                    const std::vector<std::int32_t> &count,
                    std::vector<std::int32_t> &off,
                    std::vector<std::int32_t> &nbr) {
  const std::size_t n = count.size();
  std::vector<std::int32_t> next(n, 0);
  for (const std::int32_t j : upper) {
    ++next[static_cast<std::size_t>(j)];
  }
  off.resize(n + 1);
  std::int32_t total = 0;
  for (std::size_t a = 0; a < n; ++a) {
    off[a] = total;
    total += next[a] + count[a];
    next[a] = off[a];
  }
  off[n] = total;
  nbr.resize(static_cast<std::size_t>(total));
  const std::int32_t *read = upper.data();
  for (std::size_t i = 0; i < n; ++i) {
    for (std::int32_t k = 0; k < count[i]; ++k) {
      const auto j = static_cast<std::size_t>(*read++);
      nbr[static_cast<std::size_t>(next[j]++)] = static_cast<std::int32_t>(i);
    }
  }
  // The lower partners of `j` are all in place, and `next[j]` is the start
  // of its higher ones. No atom below `j` gains a partner after `j`.
  for (std::size_t j = 0; j < n; ++j) {
    const std::int32_t end = off[j + 1] - count[j];
    for (std::int32_t p = off[j]; p < end; ++p) {
      const auto i = static_cast<std::size_t>(nbr[static_cast<std::size_t>(p)]);
      nbr[static_cast<std::size_t>(next[i]++)] = static_cast<std::int32_t>(j);
    }
  }
}

} // namespace

std::uint64_t Neighbours::nextGeneration() {
  auto &counter = generationCounter();
  std::uint64_t cur = counter.load(std::memory_order_relaxed);
  while (cur != std::numeric_limits<std::uint64_t>::max()) {
    if (counter.compare_exchange_weak(cur, cur + 1, std::memory_order_relaxed,
                                      std::memory_order_relaxed)) {
      return cur + 1;
    }
  }
  throw std::overflow_error("Neighbours: generation counter exhausted");
}

std::uint64_t Neighbours::assignGeneration() const {
  static std::mutex init_mutex;
  std::lock_guard<std::mutex> lock(init_mutex);
  std::uint64_t g = generation_.load(std::memory_order_relaxed);
  if (g == 0) {
    g = nextGeneration();
    generation_.store(g, std::memory_order_release);
  }
  return g;
}

std::uint64_t
Neighbours::exchangeGenerationCounter(std::uint64_t value) noexcept {
  return generationCounter().exchange(value, std::memory_order_acq_rel);
}

std::uint64_t availableBytes() {
#if defined(_WIN32)
  MEMORYSTATUSEX status{};
  status.dwLength = sizeof(status);
  if (!GlobalMemoryStatusEx(&status)) {
    return 0;
  }
  return static_cast<std::uint64_t>(status.ullAvailPhys);
#elif defined(__APPLE__)
  vm_statistics64_data_t vm{};
  mach_msg_type_number_t count = HOST_VM_INFO64_COUNT;
  if (host_statistics64(mach_host_self(), HOST_VM_INFO64,
                        reinterpret_cast<host_info64_t>(&vm),
                        &count) != KERN_SUCCESS) {
    return 0;
  }
  const auto page = static_cast<std::uint64_t>(vm_page_size);
  return (static_cast<std::uint64_t>(vm.free_count) +
          static_cast<std::uint64_t>(vm.inactive_count)) *
         page;
#else
  std::ifstream in("/proc/meminfo");
  std::string key;
  std::uint64_t kb = 0;
  std::string unit;
  while (in >> key >> kb >> unit) {
    if (key == "MemAvailable:") {
      return kb * 1024ULL;
    }
  }
  return 0;
#endif
}

/// The grid of one search and the library it came from. The handle is
/// released when the last list that reads it goes.
struct Neighbours::Grid {
  const lc_row_ops *ops = nullptr;
  lc_row_grid *handle = nullptr;
  /// A pair linkcell measures below this squared length is at its nearest
  /// image and inside the search radius, whichever of the two libraries
  /// measures it. Negative when no pair can be taken that way.
  double sure2 = -1.0;

  Grid() = default;
  Grid(const Grid &) = delete;
  Grid &operator=(const Grid &) = delete;
  ~Grid() {
    if (handle != nullptr) {
      ops->free(handle);
    }
  }
};

/// What the walks take from the box. `general` is set by the caller, and
/// only when the walks fold with it.
struct detail::ListBox {
  double box[9]{};
  double len[3]{};
  double inv[3]{};
  bool periodic[3]{};
  MinimumImage general;
};

void Neighbours::swapBox(detail::ListBox &other) noexcept {
  using std::swap;
  swap(box_, other.box);
  swap(len_, other.len);
  swap(inv_, other.inv);
  swap(periodic_, other.periodic);
  swap(general_, other.general);
}

detail::ListBox Neighbours::listBox(const double *box9, const std::array<bool, 3> &periodic,
                                    bool skewed) {
  detail::ListBox next;
  std::memcpy(next.box, box9, sizeof(next.box));
  for (std::size_t k = 0; k < 3; ++k) {
    next.len[k] = box9[4 * k];
    // A periodic axis of an orthorhombic cell needs a length to fold by.
    next.periodic[k] = periodic[k] && (skewed || next.len[k] > 0.0);
    next.inv[k] = !skewed && next.periodic[k] ? orthorhombicReciprocal(next.len[k]) : 0.0;
  }
  return next;
}

bool Neighbours::coversBox(const double *box9, const Spec &spec) const {
  // A search over every pair has no grid to save, and one that covered its
  // cell may not have to look at every pair in the new one.
  if (!built_ || everyPair() || ref_.empty() || detail::orthorhombicCell(box9) == skewed_) {
    return false;
  }
  for (std::size_t k = 0; k < 3; ++k) {
    const double *edge = box9 + 3 * k;
    if (std::memcmp(box_ + 3 * k, edge, 3 * sizeof(double)) == 0) {
      continue;
    }
    if (!std::isfinite(edge[0]) || !std::isfinite(edge[1]) || !std::isfinite(edge[2])) {
      return false;
    }
    if (!spec.periodic[k]) {
      // No image is taken along an open axis, whatever its vector.
      if (skewed_ ? !invertible(box9) : !(box9[4 * k] > 0.0)) {
        return false;
      }
      continue;
    }
    // Every pair the list was built from is inside the search as it
    // stands or through an image of the old edge. The first kind is in the
    // list for any edge, and an edge that keeps every image outside the
    // search leaves no other kind.
    if (skewed_) {
      return false;
    }
    const double span = spanAlong(ref_.data(), n_, static_cast<int>(k));
    const double slack =
        64.0 * std::numeric_limits<double>::epsilon() * (span + box9[4 * k] + search_);
    if (!(box9[4 * k] - span > search_ + slack)) {
      return false;
    }
  }
  return true;
}

bool Neighbours::reusable(const double *xyz, std::size_t n, const Spec &spec) const {
  if (!built_ || n != n_) {
    return false;
  }
  SpecKey key;
  key.cutoff = spec.cutoff;
  key.skin = spec.skin;
  key.image = spec.image;
  key.mode = spec.mode;
  key.periodic = spec.periodic;
  if (!(key == key_)) {
    return false;
  }
  if (everyPair()) {
    return true;
  }
  // A stream reads rows the grid found for the coordinates it was built
  // from, so it is reused only for an identical geometry. A stored list
  // keeps its candidates out to the skin.
  if (streaming_) {
    return std::memcmp(ref_.data(), xyz, n * 3 * sizeof(double)) == 0;
  }
  const double limit2 = 0.25 * spec.skin * spec.skin;
  for (std::size_t a = 0; a < n; ++a) {
    double dx = xyz[3 * a] - ref_[3 * a];
    double dy = xyz[3 * a + 1] - ref_[3 * a + 1];
    double dz = xyz[3 * a + 2] - ref_[3 * a + 2];
    if (dx * dx + dy * dy + dz * dz <= limit2) {
      continue;
    }
    fold(dx, dy, dz);
    if (!(dx * dx + dy * dy + dz * dz <= limit2)) {
      return false;
    }
  }
  return true;
}

template <typename Keep>
std::int64_t Neighbours::readRows(std::int64_t begin, std::int64_t end, bool half,
                                  RowBlock &block, const Keep &wanted) const {
  block.off.clear();
  block.nbr.clear();
  block.off.push_back(0);
  const Grid &grid = *grid_;
  // The library hands over one entry at a time. A buffered read would walk
  // a row again from its start for every buffer the row does not fit in.
  struct Reader {
    RowBlock &block;
    const Keep &wanted;
    std::int32_t open;
    std::exception_ptr failure;

    /// Every pair of the open row has been read: its partners are put in
    /// index order, and a partner met through several images is kept once.
    void close() {
      const auto first = block.nbr.begin() + block.off.back();
      std::sort(first, block.nbr.end());
      block.nbr.erase(std::unique(first, block.nbr.end()), block.nbr.end());
      block.off.push_back(static_cast<std::int32_t>(block.nbr.size()));
      ++open;
    }

    /// False when the block is full, with `open` the row to read next.
    bool take(const lc_row &read) {
      if (read.i != open) {
        while (open < read.i) {
          close();
        }
        if (block.nbr.size() >= kBlockPartners) {
          return false;
        }
      }
      if (wanted(read)) {
        block.nbr.push_back(read.j);
      }
      return true;
    }
  } reader{block, wanted, static_cast<std::int32_t>(begin), nullptr};
  const std::int32_t status = grid.ops->rows(
      grid.handle, static_cast<std::uint64_t>(begin),
      static_cast<std::uint64_t>(end), half ? 1 : 0,
      [](void *user, const lc_row *read) -> std::int32_t {
        auto &target = *static_cast<Reader *>(user);
        // An exception must not cross the library.
        try {
          return target.take(*read) ? 0 : 1;
        } catch (...) {
          target.failure = std::current_exception();
          return 1;
        }
      },
      &reader);
  if (reader.failure) {
    std::rethrow_exception(reader.failure);
  }
  if (status == LC_STATUS_OK) {
    while (reader.open < end) {
      reader.close();
    }
  } else if (status != LC_STATUS_STOPPED) {
    throw std::runtime_error(std::string("linkcell: ") + detail::linkcellError(*grid.ops));
  }
  return reader.open;
}

std::int64_t Neighbours::gridRows(std::int64_t begin, std::int64_t end, bool half,
                                  RowBlock &block) const {
  return readRows(begin, end, half, block, [](const lc_row &) { return true; });
}

template <typename Inside>
void Neighbours::upperRows(double sure2, const Inside &inside,
                           std::vector<std::int32_t> &upper,
                           std::vector<std::int32_t> &count) const {
  struct Reader {
    const double sure2;
    const Inside &inside;
    std::vector<std::int32_t> &upper;
    std::int32_t *count;
    /// The last atom that measured each partner, so a partner met through
    /// several images is measured and kept once.
    std::vector<std::int32_t> seen;
    std::exception_ptr failure;

    void take(const lc_row &read) {
      if (!(read.dist2 < sure2)) {
        auto &last = seen[static_cast<std::size_t>(read.j)];
        if (last == read.i) {
          return;
        }
        last = read.i;
        if (!inside(read.i, read.j)) {
          return;
        }
      }
      upper.push_back(read.j);
      ++count[read.i];
    }
  } reader{sure2, inside, upper, count.data(), std::vector<std::int32_t>(n_, -1), nullptr};
  const std::int32_t status = grid_->ops->rows(
      grid_->handle, 0, static_cast<std::uint64_t>(n_), 1,
      [](void *user, const lc_row *read) -> std::int32_t {
        auto &target = *static_cast<Reader *>(user);
        // An exception must not cross the library.
        try {
          target.take(*read);
          return 0;
        } catch (...) {
          target.failure = std::current_exception();
          return 1;
        }
      },
      &reader);
  if (reader.failure) {
    std::rethrow_exception(reader.failure);
  }
  if (status != LC_STATUS_OK) {
    throw std::runtime_error(std::string("linkcell: ") + detail::linkcellError(*grid_->ops));
  }
}

void Neighbours::buildStored(std::uint64_t bound) {
  const double search2 = search_ * search_;
  const auto n = static_cast<std::int64_t>(n_);
  // Whether the selected image puts the pair inside the search radius. A
  // general cell can tie two images, so the lower atom measures the pair
  // for both, as it does in the walks.
  auto inside = [&](std::int32_t a, std::int32_t b) {
    double dx = 0;
    double dy = 0;
    double dz = 0;
    return foldPairWithin(std::min(a, b), std::max(a, b), search2, dx, dy, dz) &&
           dx * dx + dy * dy + dz * dz <= search2;
  };
  // linkcell's own distance decides every pair but those near the radius.
  // There the last bits count, and the walks measure from the coordinates
  // as given.
  const double sure2 = grid_ ? grid_->sure2 : -1.0;
  // A region costs more than a short gather. The pair kernels use 4096
  // before they thread a half list, and a dilute system reports about one
  // candidate per atom, so the gather stays serial unless the bound holds
  // more candidates than atoms.
  constexpr std::uint64_t kMinParallelCandidates = 4096;
  const bool worth = bound >= kMinParallelCandidates && bound > n_;
  const int nt = worth ? teamSize(n_, kTeamMinAtoms) : 1;
  if (nt <= 1) {
    std::vector<std::int32_t> upper;
    std::vector<std::int32_t> count(n_, 0);
    if (grid_) {
      upperRows(sure2, inside, upper, count);
    } else {
      for (std::int64_t a = 0; a < n; ++a) {
        const std::size_t before = upper.size();
        for (std::int64_t b = a + 1; b < n; ++b) {
          if (inside(static_cast<std::int32_t>(a), static_cast<std::int32_t>(b))) {
            upper.push_back(static_cast<std::int32_t>(b));
          }
        }
        count[static_cast<std::size_t>(a)] =
            static_cast<std::int32_t>(upper.size() - before);
      }
    }
    storeBothSides(upper, count, off_, nbr_);
    return;
  }
  // The partners of the atoms in `[begin, end)` in `nbr`, row after row,
  // and each row's length in `count`.
  auto gather = [&](std::int64_t begin, std::int64_t end, std::vector<std::int32_t> &nbr,
                    std::vector<std::int32_t> &count) {
    count.assign(static_cast<std::size_t>(end - begin), 0);
    if (!grid_) {
      for (std::int64_t a = begin; a < end; ++a) {
        const std::size_t before = nbr.size();
        for (std::int64_t b = 0; b < n; ++b) {
          if (b != a && inside(static_cast<std::int32_t>(a), static_cast<std::int32_t>(b))) {
            nbr.push_back(static_cast<std::int32_t>(b));
          }
        }
        count[static_cast<std::size_t>(a - begin)] =
            static_cast<std::int32_t>(nbr.size() - before);
      }
      return;
    }
    RowBlock block;
    for (std::int64_t i = begin; i < end;) {
      const std::int64_t next =
          readRows(i, end, false, block, [&](const lc_row &read) {
            return read.dist2 < sure2 || inside(read.i, read.j);
          });
      nbr.insert(nbr.end(), block.nbr.begin(), block.nbr.end());
      for (std::int64_t a = i; a < next; ++a) {
        const auto k = static_cast<std::size_t>(a - i);
        count[static_cast<std::size_t>(a - begin)] = block.off[k + 1] - block.off[k];
      }
      i = next;
    }
  };
  // One buffer per slice, written only by the slice that owns it. Joining
  // in slice order is the atom order of one thread, and each row is in
  // index order, so the list does not depend on the slice count.
  struct Part {
    std::vector<std::int32_t> nbr;
    std::vector<std::int32_t> count;
  };
  std::vector<Part> parts(static_cast<std::size_t>(nt));
  forEachSlice(nt, [&](int t) {
    const auto range = partition(n, t, nt);
    auto &part = parts[static_cast<std::size_t>(t)];
    gather(range.begin, range.end, part.nbr, part.count);
  });
  std::size_t total = 0;
  for (const Part &part : parts) {
    total += part.nbr.size();
  }
  nbr_.clear();
  nbr_.reserve(total);
  off_.assign(n_ + 1, 0);
  std::size_t cursor = 0;
  std::size_t atom = 0;
  for (const Part &part : parts) {
    nbr_.insert(nbr_.end(), part.nbr.begin(), part.nbr.end());
    for (const std::int32_t c : part.count) {
      off_[atom] = static_cast<std::int32_t>(cursor);
      cursor += static_cast<std::size_t>(c);
      ++atom;
    }
  }
  off_[n_] = static_cast<std::int32_t>(nbr_.size());
}

void Neighbours::update(const double *xyz, std::size_t n, const double *box9,
                        const Spec &spec) {
  const bool same_cell = built_ && std::memcmp(box_, box9, sizeof(box_)) == 0;
  bool keep = false;
  if (same_cell) {
    keep = reusable(xyz, n, spec);
  } else if (coversBox(box9, spec)) {
    // The moves are measured in the new box, which is put back when the
    // list cannot be kept.
    detail::ListBox next = listBox(box9, spec.periodic, skewed_);
    if (use_general_) {
      next.general = MinimumImage(box9, spec.periodic);
    }
    swapBox(next);
    keep = reusable(xyz, n, spec);
    if (!keep) {
      swapBox(next);
    }
  }
  if (keep) {
    (void)generation();
    xyz_ = xyz;
    reused_ = true;
    return;
  }

  // Everything that can refuse the geometry runs before any member
  // changes, so a throw leaves the previous list and its generation.
  const bool skewed = same_cell ? skewed_ : !detail::orthorhombicCell(box9);
  const bool next_use_general = skewed || spec.image == Image::General;
  const bool same_general = same_cell && use_general_ && key_.periodic == spec.periodic;
  // The grid is built in the short vectors of the lattice. Candidates are
  // partner indices, so nothing has to be mapped back.
  const ReducedCell reduced = skewed ? reduceCell(box9, spec.periodic) : ReducedCell{};
  const double *walked = reduced.changed && !reduced.refused ? reduced.box.data() : box9;
  // Folding works in either cell. A strongly slanted one makes it search
  // many images, and one with only a little slant keeps its own bits.
  const double *folded = box9;
  if (walked != box9) {
    ReducedCell given = changeCell(box9, spec.periodic, ReducedCell{}.change);
    const double reach = spec.cutoff + spec.skin;
    if (given.refused || !(given.images(reach) <= 2.0 * reduced.images(reach))) {
      folded = walked;
    }
  }
  detail::ListBox next_box = listBox(box9, spec.periodic, skewed);
  if (next_use_general) {
    next_box.general = same_general ? general_ : MinimumImage(folded, spec.periodic);
  }
  const bool *next_periodic = next_box.periodic;
  double next_search = spec.cutoff + spec.skin;
  if (!(next_search > 0.0)) {
    next_search = 0.0;
  }
  const bool searched = n >= 2 && next_search > 0.0 && !std::isinf(next_search);
  bool next_every = false;
  std::size_t next_bins = 1;
  std::uint64_t bound = 0;
  std::shared_ptr<Grid> next_grid;
  if (searched) {
    for (std::size_t k = 0; k < 3 * n; ++k) {
      if (!std::isfinite(xyz[k])) {
        throw std::invalid_argument("fractional coordinate must be finite");
      }
    }
    const bool any_periodic = next_periodic[0] || next_periodic[1] || next_periodic[2];
    if (skewed && any_periodic) {
      // A sheared cell that cannot be inverted cannot be searched, and a
      // coordinate whose fractional image overflows has no bin.
      double inv[9]{};
      double dual_norm[3]{};
      invertCell(walked, inv, dual_norm);
      if (reduced.refused) {
        throw std::invalid_argument(std::string("neighbour list: ") + kRefusedCell);
      }
      for (std::size_t a = 0; a < n; ++a) {
        const double px = xyz[3 * a] - xyz[0];
        const double py = xyz[3 * a + 1] - xyz[1];
        const double pz = xyz[3 * a + 2] - xyz[2];
        for (int k = 0; k < 3; ++k) {
          const double s = (px * inv[k] + py * inv[3 + k]) + pz * inv[6 + k];
          if (!std::isfinite(s)) {
            throw std::invalid_argument("fractional coordinate must be finite");
          }
        }
      }
    }
    double edges = 0.0;
    for (int a = 0; a < 3; ++a) {
      edges += std::sqrt(walked[3 * a] * walked[3 * a] +
                         walked[3 * a + 1] * walked[3 * a + 1] +
                         walked[3 * a + 2] * walked[3 * a + 2]);
    }
    // The nearest image of a pair in a fully periodic cell is at most half
    // the sum of the edge lengths away. A radius that reaches that far
    // takes every pair, and there is nothing to search.
    next_every = next_periodic[0] && next_periodic[1] && next_periodic[2] &&
                 next_search >= 0.5 * edges;
    if (next_every) {
      const auto pairs = static_cast<std::uint64_t>(n);
      bound = pairs > 0xffffffffULL ? std::numeric_limits<std::uint64_t>::max()
                                    : pairs * (pairs - 1);
    } else {
      // A closed radius, and an atom's own images are never a pair here.
      // buildGrid widens the radius by rounding slack, and every walk
      // keeps a pair by its own distance against search_.
      next_grid = std::make_shared<Grid>();
      const detail::BuiltGrid built =
          detail::buildGrid(xyz, n, walked, next_periodic, next_search, true);
      next_grid->ops = built.ops;
      next_grid->handle = built.handle;
      if (spec.image != Image::Half || skewed || halfFoldReaches(xyz, n, box9, next_periodic)) {
        next_grid->sure2 = built.sure2;
      }
      if (built.cannot_bin) {
        // A cell too long for its bins, atoms too far apart for a bin
        // index, or a thread that is already exiting, is walked as one
        // bin: every pair is a candidate, as in a cell the radius covers.
        next_grid.reset();
        next_every = true;
        const auto pairs = static_cast<std::uint64_t>(n);
        bound = pairs > 0xffffffffULL ? std::numeric_limits<std::uint64_t>::max()
                                      : pairs * (pairs - 1);
      }
    }
    if (next_grid) {
      const lc_row_ops &ops = *next_grid->ops;
      lc_row_info info;
      std::memset(&info, 0, sizeof info);
      info.size = static_cast<std::uint32_t>(sizeof info);
      if (ops.bound(next_grid->handle, &bound) != LC_STATUS_OK ||
          ops.info(next_grid->handle, &info) != LC_STATUS_OK) {
        throw std::invalid_argument(std::string("linkcell: ") + detail::linkcellError(ops));
      }
      next_bins = std::max<std::size_t>(1, static_cast<std::size_t>(info.bins));
    }
  }
  const std::uint64_t next_gen = nextGeneration();

  // Nothing has changed up to here. From here only an allocation, or a
  // read of the grid, can throw, and the generation is stored once the
  // rebuild is complete.
  auto rebuild = [&]() {
    built_ = false;
    xyz_ = xyz;
    reused_ = false;
    n_ = n;
    swapBox(next_box);
    skewed_ = skewed;
    image_ = spec.image;
    use_general_ = next_use_general;
    search_ = next_search;
    key_.cutoff = spec.cutoff;
    key_.skin = spec.skin;
    key_.image = spec.image;
    key_.mode = spec.mode;
    key_.periodic = spec.periodic;
    off_.clear();
    nbr_.clear();
    grid_ = std::move(next_grid);
    bins_ = next_bins;
    every_ = next_every;
    streaming_ = true;
    if (n < 2 || !(search_ > 0.0)) {
      streaming_ = false;
      mode_ = Mode::Stored;
      off_.assign(n + 1, 0);
      built_ = true;
      ref_.assign(xyz, xyz + 3 * n);
      return;
    }
    if (std::isinf(search_)) {
      mode_ = Mode::Stream;
      built_ = true;
      return;
    }
    const auto avail = availableBytes();
    const auto index_bytes = static_cast<std::uint64_t>(sizeof(std::int32_t));
    const bool bounded = bound <= static_cast<std::uint64_t>(0x7fffffff);
    const bool over_budget = avail > 0 && bound > avail / index_bytes;
    const bool fits = bounded && !over_budget;
    const bool want_store = spec.mode != Mode::Stream && fits;
    if (want_store) {
      streaming_ = false;
      buildStored(bound);
      // A stored list is walked from its own rows.
      grid_.reset();
      mode_ = Mode::Stored;
      ++builds_;
    } else {
      mode_ = Mode::Stream;
    }
    built_ = true;
    ref_.assign(xyz, xyz + 3 * n);
  };
  try {
    rebuild();
  } catch (...) {
    discard();
    throw;
  }
  generation_.store(next_gen, std::memory_order_release);
}

} // namespace rgpot::nlist
