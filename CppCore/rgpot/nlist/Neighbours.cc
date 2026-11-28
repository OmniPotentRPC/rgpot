// MIT License
// Copyright 2023--present rgpot developers

#define RGPOT_NLIST_BUILDING
#include "rgpot/nlist/Neighbours.hpp"
#include "rgpot/nlist/LinkcellClient.hpp"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdlib>
#include <cstring>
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

bool orthorhombicCell(const double box[9]) {
  return box[1] == 0.0 && box[2] == 0.0 && box[3] == 0.0 && box[5] == 0.0 &&
         box[6] == 0.0 && box[7] == 0.0 && box[0] >= 0.0 && box[4] >= 0.0 &&
         box[8] >= 0.0;
}

/// Pairs one read of the library copies out.
constexpr std::size_t kReadRows = 256;

/// Partners a block of rows aims for before it is handed to a walk.
constexpr std::size_t kBlockPartners = 4096;

std::atomic<std::uint64_t> &generationCounter() noexcept {
  static std::atomic<std::uint64_t> counter{0};
  return counter;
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

  Grid() = default;
  Grid(const Grid &) = delete;
  Grid &operator=(const Grid &) = delete;
  ~Grid() {
    if (handle != nullptr) {
      ops->free(handle);
    }
  }
};

bool Neighbours::reusable(const double *xyz, std::size_t n, const Spec &spec,
                          bool same_cell) const {
  if (!built_ || n != n_) {
    return false;
  }
  SpecKey key;
  key.cutoff = spec.cutoff;
  key.skin = spec.skin;
  key.image = spec.image;
  key.mode = spec.mode;
  key.periodic = spec.periodic;
  if (!(key == key_) || !same_cell) {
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

std::int64_t Neighbours::gridRows(std::int64_t begin, std::int64_t end, bool half,
                                  RowBlock &block) const {
  block.off.clear();
  block.nbr.clear();
  block.off.push_back(0);
  const Grid &grid = *grid_;
  // A row is closed once every pair of it has been read: its partners
  // are put in index order, and a partner met through several images is
  // kept once.
  auto close = [&]() {
    const auto first = block.nbr.begin() + block.off.back();
    std::sort(first, block.nbr.end());
    block.nbr.erase(std::unique(first, block.nbr.end()), block.nbr.end());
    block.off.push_back(static_cast<std::int32_t>(block.nbr.size()));
  };
  lc_row rows[kReadRows];
  lc_row_cursor cursor{static_cast<std::size_t>(begin), 0};
  const auto last = static_cast<std::size_t>(end);
  auto open = static_cast<std::size_t>(begin);
  while (cursor.point < last && (block.nbr.size() < kBlockPartners || cursor.entry != 0)) {
    std::size_t count = 0;
    if (grid.ops->fill(grid.handle, &cursor, last, half ? 1 : 0, rows, kReadRows, &count) != 0) {
      throw std::runtime_error(std::string("linkcell: ") + detail::linkcellError(*grid.ops));
    }
    for (std::size_t k = 0; k < count; ++k) {
      const auto i = static_cast<std::size_t>(rows[k].i);
      for (; open < i; ++open) {
        close();
      }
      block.nbr.push_back(rows[k].j);
    }
    // Rows before the cursor are complete, and so is the row at the
    // cursor when it has no entry read yet.
    for (; open < cursor.point; ++open) {
      close();
    }
  }
  return static_cast<std::int64_t>(open);
}

void Neighbours::buildStored(std::uint64_t bound) {
  const double search2 = search_ * search_;
  const auto n = static_cast<std::int64_t>(n_);
  // The partners of atom `a` that the selected image puts inside the
  // search radius, appended to `out` in the order given.
  auto keep = [&](std::int64_t a, std::int32_t j, std::vector<std::int32_t> &out) {
    double dx = 0;
    double dy = 0;
    double dz = 0;
    if (!foldPairWithin(static_cast<std::int32_t>(a), j, search2, dx, dy, dz)) {
      return;
    }
    if (dx * dx + dy * dy + dz * dz <= search2) {
      out.push_back(j);
    }
  };
  // Rows of the atoms in `[begin, end)`: their kept partners in `nbr`,
  // row after row, and each row's length in `count`.
  auto gather = [&](std::int64_t begin, std::int64_t end, std::vector<std::int32_t> &nbr,
                    std::vector<std::int32_t> &count) {
    count.assign(static_cast<std::size_t>(end - begin), 0);
    if (!grid_) {
      for (std::int64_t a = begin; a < end; ++a) {
        const std::size_t before = nbr.size();
        for (std::int64_t j = 0; j < n; ++j) {
          if (j != a) {
            keep(a, static_cast<std::int32_t>(j), nbr);
          }
        }
        count[static_cast<std::size_t>(a - begin)] =
            static_cast<std::int32_t>(nbr.size() - before);
      }
      return;
    }
    RowBlock block;
    for (std::int64_t i = begin; i < end;) {
      const std::int64_t next = gridRows(i, end, false, block);
      for (std::int64_t a = i; a < next; ++a) {
        const auto k = static_cast<std::size_t>(a - i);
        const std::size_t before = nbr.size();
        for (std::int32_t p = block.off[k]; p < block.off[k + 1]; ++p) {
          keep(a, block.nbr[static_cast<std::size_t>(p)], nbr);
        }
        count[static_cast<std::size_t>(a - begin)] =
            static_cast<std::int32_t>(nbr.size() - before);
      }
      i = next;
    }
  };
  // A region costs more than a short gather. The pair kernels use 4096
  // before they thread a half list, and a dilute system reports about one
  // candidate per atom, so the gather stays serial unless the bound holds
  // more candidates than atoms.
  constexpr std::uint64_t kMinParallelCandidates = 4096;
  const bool worth = bound >= kMinParallelCandidates && bound > n_;
  const int nt = worth ? teamSize(n_, kTeamMinAtoms) : 1;
  // One buffer per slice, written only by the slice that owns it. Joining
  // in slice order is the atom order of one thread, and each row is in
  // index order, so the list does not depend on the slice count.
  struct Part {
    std::vector<std::int32_t> nbr;
    std::vector<std::int32_t> count;
  };
  std::vector<Part> parts(static_cast<std::size_t>(nt < 1 ? 1 : nt));
  if (nt <= 1) {
    gather(0, n, parts[0].nbr, parts[0].count);
  } else {
    forEachSlice(nt, [&](int t) {
      const auto range = partition(n, t, nt);
      auto &part = parts[static_cast<std::size_t>(t)];
      gather(range.begin, range.end, part.nbr, part.count);
    });
  }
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
  if (reusable(xyz, n, spec, same_cell)) {
    (void)generation();
    xyz_ = xyz;
    reused_ = true;
    return;
  }

  // Everything that can refuse the geometry runs before any member
  // changes, so a throw leaves the previous list and its generation.
  const bool skewed = same_cell ? skewed_ : !orthorhombicCell(box9);
  const bool next_use_general = skewed || spec.image == Image::General;
  const bool same_general = same_cell && use_general_ && key_.periodic == spec.periodic;
  MinimumImage next_general = !next_use_general ? MinimumImage{}
                              : same_general    ? general_
                                                : MinimumImage(box9, spec.periodic);
  bool next_periodic[3]{};
  for (int k = 0; k < 3; ++k) {
    // A periodic axis of an orthorhombic cell needs a length to fold by.
    next_periodic[k] =
        spec.periodic[static_cast<std::size_t>(k)] && (skewed || box9[4 * k] > 0.0);
  }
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
      invertCell(box9, inv, dual_norm);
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
      edges += std::sqrt(box9[3 * a] * box9[3 * a] + box9[3 * a + 1] * box9[3 * a + 1] +
                         box9[3 * a + 2] * box9[3 * a + 2]);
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
      const lc_row_ops &ops = detail::linkcellOps();
      // linkcell takes lengths near one. A search radius far from that is
      // brought there by a power of two, which changes no rounding.
      int exponent = 0;
      (void)std::frexp(next_search, &exponent);
      const double scale = exponent > 9 || exponent < -9 ? std::ldexp(1.0, -exponent) : 1.0;
      double lattice[9];
      for (int k = 0; k < 9; ++k) {
        lattice[k] = box9[k] * scale;
      }
      if (lattice[1] == 0.0 && lattice[2] == 0.0 && lattice[3] == 0.0 && lattice[5] == 0.0 &&
          lattice[6] == 0.0 && lattice[7] == 0.0) {
        // An edge and its negative span the same lattice.
        lattice[0] = std::abs(lattice[0]);
        lattice[4] = std::abs(lattice[4]);
        lattice[8] = std::abs(lattice[8]);
      }
      std::vector<double> scaled;
      const double *points = xyz;
      double reach = 0.0;
      if (scale != 1.0) {
        scaled.resize(3 * n);
        for (std::size_t k = 0; k < 3 * n; ++k) {
          scaled[k] = xyz[k] * scale;
        }
        points = scaled.data();
      }
      for (std::size_t k = 0; k < 3 * n; ++k) {
        reach = std::max(reach, std::abs(points[k]));
      }
      // The grid measures a pair from coordinates it folded into the
      // cell, and the walks measure it from the coordinates as given. The
      // two can differ in the last bits, more for an atom far outside the
      // cell. The radius is widened by more than that difference, and
      // every walk then keeps a pair by its own distance.
      double radius = next_search * scale;
      radius += 64.0 * std::numeric_limits<double>::epsilon() * (reach + edges * scale + radius);
      const lc_cell cell{lattice[0], lattice[1], lattice[2], lattice[3], lattice[4], lattice[5],
                         lattice[6], lattice[7], lattice[8], 0.0,        0.0,        0.0};
      const int pbc[3] = {next_periodic[0] ? 1 : 0, next_periodic[1] ? 1 : 0,
                          next_periodic[2] ? 1 : 0};
      next_grid = std::make_shared<Grid>();
      next_grid->ops = &ops;
      // A closed radius, and an atom's own images are never a pair here.
      if (ops.build(points, n, &cell, pbc, radius, nullptr, 0.0, 1, 1, &next_grid->handle) != 0) {
        const std::string why = detail::linkcellError(ops);
        next_grid.reset();
        // A cell too long for its bins, or atoms too far apart for a bin
        // index, is walked as one bin: every pair is a candidate, as in a
        // cell the radius covers. linkcell names those two refusals
        // "linked-cell mesh is too fine" and "n * k overflows".
        if (why.find("mesh is too fine") == std::string::npos &&
            why.find("overflows") == std::string::npos) {
          throw std::invalid_argument("linkcell: " + why);
        }
        next_every = true;
        const auto pairs = static_cast<std::uint64_t>(n);
        bound = pairs > 0xffffffffULL ? std::numeric_limits<std::uint64_t>::max()
                                      : pairs * (pairs - 1);
      }
    }
    if (next_grid) {
      const lc_row_ops &ops = *next_grid->ops;
      if (ops.bound(next_grid->handle, &bound) != 0) {
        throw std::invalid_argument(std::string("linkcell: ") + detail::linkcellError(ops));
      }
      next_bins = std::max<std::size_t>(1, ops.bins(next_grid->handle));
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
    std::memcpy(box_, box9, sizeof(box_));
    len_[0] = box9[0];
    len_[1] = box9[4];
    len_[2] = box9[8];
    for (int k = 0; k < 3; ++k) {
      periodic_[k] = next_periodic[k];
      inv_[k] = !skewed && periodic_[k] && len_[k] > 0.0 ? 1.0 / len_[k] : 0.0;
    }
    skewed_ = skewed;
    image_ = spec.image;
    use_general_ = next_use_general;
    general_ = std::move(next_general);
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
