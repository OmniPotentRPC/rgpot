// MIT License
// Copyright 2023--present rgpot developers
//
// Microseconds per call of the pair loops that do not read the shared
// neighbour list, each against that list doing the same work:
//
//   images   the bins of nlist/ImageBins.hpp, which visitInclusiveHalfImages
//            uses on a short orthogonal cell, against nlist::HalfImageWalk on
//            the linkcell row grid, which it uses on a larger one.
//            Lennard-Jones energy and forces of fcc crystals the cutoff
//            reaches past half a face of: cubes at the default cutoff of
//            LJPot (15) and slabs one fcc cell thick at 2.5.
//   cluster  LJClusterPot on an open fcc cuboctahedron: the direct i < j
//            walk of a cluster that fits inside the cutoff, against the held
//            cell list and the stream of a cluster that does not. The two
//            cutoffs lie on either side of the box diagonal, so all three
//            sum every pair.
//   emt      the Asap NeighborList that EMTPot holds against updateCells
//            with a skin of a tenth of the cutoff, on a copper crystal: the
//            list built and read, and the held list read on the next frame.
//
// Both sides of a row see the same frames, the structure plus Gaussian noise
// of --sigma per coordinate. A check line gives the largest relative gap
// between their results, and the program exits 1 when it is above 1e-9 or
// when the two sides count different pairs. A result line gives the median
// over --runs, the two sides in turn, and the ratio of the medians. Above 1
// the own loop is the faster one.
//
// OMP_NUM_THREADS is set to 1. Pin the process, as with taskset -c 0.
//
// pair_loop_bench [--parts images,cluster,emt] [--runs 7] [--seconds 0.05]
//                 [--sigma 0.02] [--seed 7]

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <memory>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

#include "rgpot/EMT/Asap/Atoms.h"
#include "rgpot/EMT/Asap/EMTDefaultParameterProvider.h"
#include "rgpot/EMT/Asap/NeighborList.h"
#include "rgpot/EMT/Asap/SuperCell.h"
#include "rgpot/LennardJones/LJClusterPot.hpp"
#include "rgpot/LennardJones/LJPair.hpp"
#include "rgpot/nlist/MultiImage.hpp"
#include "rgpot/nlist/NeighbourList.hpp"

namespace {

constexpr int kFrames = 8;
constexpr double kTolerance = 1e-9;
/// Nearest neighbours of the Lennard-Jones structures, sigma = 1.
const double kBond = std::pow(2.0, 1.0 / 6.0);

using Frames = std::vector<std::vector<double>>;
using Box = std::array<double, 9>;

struct Opts {
  std::string parts = "images,cluster,emt";
  int runs = 7;
  double seconds = 0.05;
  double sigma = 0.02;
  std::uint64_t seed = 7;
};

Opts parse(int argc, char **argv) {
  Opts o;
  for (int i = 1; i + 1 < argc; i += 2) {
    const std::string k = argv[i];
    const char *v = argv[i + 1];
    if (k == "--parts") {
      o.parts = v;
    } else if (k == "--runs") {
      o.runs = std::max(1, std::atoi(v));
    } else if (k == "--seconds") {
      o.seconds = std::atof(v);
    } else if (k == "--sigma") {
      o.sigma = std::atof(v);
    } else if (k == "--seed") {
      o.seed = static_cast<std::uint64_t>(std::strtoull(v, nullptr, 10));
    } else {
      std::fprintf(stderr, "unknown option %s\n", k.c_str());
      std::exit(2);
    }
  }
  return o;
}

void serial() {
#if defined(_WIN32)
  _putenv_s("OMP_NUM_THREADS", "1");
#else
  setenv("OMP_NUM_THREADS", "1", 1);
#endif
}

struct Crystal {
  std::vector<double> pos;
  Box box{};
};

/// `nx` by `ny` by `nz` fcc cells of edge `a`, a quarter cell away from the
/// faces, so that noise moves no atom out of the box.
Crystal fcc(double a, int nx, int ny, int nz) {
  constexpr double kSites[4][3] = {
      {0.0, 0.0, 0.0}, {0.5, 0.5, 0.0}, {0.5, 0.0, 0.5}, {0.0, 0.5, 0.5}};
  Crystal c;
  for (int i = 0; i < nx; ++i) {
    for (int j = 0; j < ny; ++j) {
      for (int k = 0; k < nz; ++k) {
        for (const auto &s : kSites) {
          c.pos.push_back((i + 0.25 + s[0]) * a);
          c.pos.push_back((j + 0.25 + s[1]) * a);
          c.pos.push_back((k + 0.25 + s[2]) * a);
        }
      }
    }
  }
  c.box = {nx * a, 0.0, 0.0, 0.0, ny * a, 0.0, 0.0, 0.0, nz * a};
  return c;
}

/// fcc sites (i, j, k) * nn / sqrt(2) with i + j + k even inside the
/// cuboctahedron |i|, |j|, |k| <= shells, |i| + |j| + |k| <= 2 shells.
std::vector<double> cuboctahedron(int shells, double nn) {
  const double h = nn / std::sqrt(2.0);
  std::vector<double> pos;
  for (int i = -shells; i <= shells; ++i) {
    for (int j = -shells; j <= shells; ++j) {
      for (int k = -shells; k <= shells; ++k) {
        if ((i + j + k) % 2 != 0 ||
            std::abs(i) + std::abs(j) + std::abs(k) > 2 * shells) {
          continue;
        }
        pos.push_back(i * h);
        pos.push_back(j * h);
        pos.push_back(k * h);
      }
    }
  }
  return pos;
}

Frames frames(const std::vector<double> &base, const Opts &o) {
  std::mt19937_64 gen(o.seed);
  std::normal_distribution<double> noise(0.0, o.sigma);
  Frames out(kFrames, base);
  for (auto &f : out) {
    for (double &x : f) {
      x += noise(gen);
    }
  }
  return out;
}

double boxDiagonal(const std::vector<double> &pos) {
  double sum = 0.0;
  for (std::size_t axis = 0; axis < 3; ++axis) {
    double low = pos[axis];
    double high = low;
    for (std::size_t a = axis; a < pos.size(); a += 3) {
      low = std::min(low, pos[a]);
      high = std::max(high, pos[a]);
    }
    sum += (high - low) * (high - low);
  }
  return std::sqrt(sum);
}

double median(std::vector<double> v) {
  std::sort(v.begin(), v.end());
  const std::size_t m = v.size() / 2;
  return v.size() % 2 ? v[m] : 0.5 * (v[m - 1] + v[m]);
}

/// Seconds of `calls` calls, one frame after the other.
template <typename Side> double timed(Side &side, int calls) {
  const auto t0 = std::chrono::steady_clock::now();
  for (int k = 0; k < calls; ++k) {
    side(k % kFrames);
  }
  return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0)
      .count();
}

/// Calls that take at least `seconds`, after one pass over the frames.
template <typename Side> int callsFor(Side &side, double seconds) {
  timed(side, kFrames);
  int calls = kFrames;
  while (timed(side, calls) < seconds) {
    calls *= 2;
  }
  return calls;
}

template <typename Own, typename Shared>
void row(const char *name, std::size_t n, const Opts &o, Own &own,
         Shared &shared) {
  const int own_calls = callsFor(own, o.seconds);
  const int shared_calls = callsFor(shared, o.seconds);
  std::vector<double> own_us;
  std::vector<double> shared_us;
  for (int run = 0; run < o.runs; ++run) {
    own_us.push_back(1e6 * timed(own, own_calls) / own_calls);
    shared_us.push_back(1e6 * timed(shared, shared_calls) / shared_calls);
  }
  const auto own_range = std::minmax_element(own_us.begin(), own_us.end());
  const auto shared_range =
      std::minmax_element(shared_us.begin(), shared_us.end());
  std::printf("result row=%s n_atoms=%zu own_us=%.3f (%.3f to %.3f) "
              "shared_us=%.3f (%.3f to %.3f) shared/own=%.3f\n",
              name, n, median(own_us), *own_range.first, *own_range.second,
              median(shared_us), *shared_range.first, *shared_range.second,
              median(shared_us) / median(own_us));
  std::fflush(stdout);
}

/// Largest difference of two vectors over the largest entry of the first.
double gap(const std::vector<double> &a, const std::vector<double> &b) {
  double diff = 0.0;
  double scale = 0.0;
  for (std::size_t k = 0; k < a.size(); ++k) {
    diff = std::max(diff, std::fabs(a[k] - b[k]));
    scale = std::max(scale, std::fabs(a[k]));
  }
  return diff / scale;
}

bool agree(const char *name, std::size_t n, double worst, bool same_pairs) {
  std::printf("check row=%s n_atoms=%zu largest_relative_gap=%.3g "
              "same_pairs=%d\n",
              name, n, worst, same_pairs ? 1 : 0);
  if (same_pairs && worst <= kTolerance) {
    return true;
  }
  std::printf("FAIL row=%s n_atoms=%zu: the two sides differ\n", name, n);
  return false;
}

/// Lennard-Jones energy and forces over the pairs a walk hands to add().
struct Lattice {
  const Frames &fr;
  const Box &box;
  double cutoff;
  std::vector<double> force;
  double energy = 0.0;
  std::int64_t pairs = 0;
  rgpot::simd::LjParams params =
      rgpot::makeLjParams(1.0, 1.0, 0.0, 0.0, rgpot::QuinticSwitch{});

  Lattice(const Frames &f, const Box &b, double c)
      : fr(f), box(b), cutoff(c), force(f[0].size()) {}

  void clear() {
    std::fill(force.begin(), force.end(), 0.0);
    energy = 0.0;
    pairs = 0;
  }

  void add(std::int32_t i, std::int32_t j, double dx, double dy, double dz,
           double r2) {
    double pair_e = 0.0;
    double fscale = 0.0;
    rgpot::evalLjPair(r2, params, pair_e, fscale);
    const auto a = static_cast<std::size_t>(3 * i);
    const auto b = static_cast<std::size_t>(3 * j);
    ++pairs;
    energy += pair_e;
    force[a] += fscale * dx;
    force[a + 1] += fscale * dy;
    force[a + 2] += fscale * dz;
    force[b] -= fscale * dx;
    force[b + 1] -= fscale * dy;
    force[b + 2] -= fscale * dz;
  }
};

struct OwnBins : Lattice {
  using Lattice::Lattice;
  void operator()(int k) {
    clear();
    const std::vector<double> &pos = fr[static_cast<std::size_t>(k)];
    double inverse[9];
    int extent[3];
    if (!rgpot::nlist::detail::invertColumns(box.data(), inverse)) {
      throw std::invalid_argument("pair_loop_bench: singular cell");
    }
    for (int axis = 0; axis < 3; ++axis) {
      extent[axis] = rgpot::nlist::detail::inclusiveExtent(
          cutoff, rgpot::nlist::faceSpacing(box.data(), axis), axis,
          "pair_loop_bench");
    }
    if (!rgpot::nlist::detail::tryOrthogonalImages<true>(
            pos.data(), pos.size() / 3, box.data(), extent, inverse, cutoff,
            "pair_loop_bench: two atoms on one point",
            [this](std::int32_t i, std::int32_t j, double dx, double dy,
                   double dz, double r2) { add(i, j, dx, dy, dz, r2); })) {
      throw std::runtime_error("pair_loop_bench: the bins refused the cell");
    }
  }
};

struct RowGrid : Lattice {
  using Lattice::Lattice;
  void operator()(int k) {
    clear();
    const std::vector<double> &pos = fr[static_cast<std::size_t>(k)];
    rgpot::nlist::HalfImageWalk walk(pos.data(), pos.size() / 3, box.data(),
                                     {true, true, true}, cutoff);
    std::vector<rgpot::nlist::ImageRow> rows;
    while (walk.next(rows)) {
      for (const rgpot::nlist::ImageRow &r : rows) {
        const auto i = static_cast<std::size_t>(3 * r.i);
        const auto j = static_cast<std::size_t>(3 * r.j);
        const double dx = pos[i] - pos[j] - r.h * box[0];
        const double dy = pos[i + 1] - pos[j + 1] - r.k * box[4];
        const double dz = pos[i + 2] - pos[j + 2] - r.l * box[8];
        const double r2 = dx * dx + dy * dy + dz * dz;
        if (r2 > 0.0 && r2 <= cutoff * cutoff) {
          add(r.i, r.j, dx, dy, dz, r2);
        }
      }
    }
  }
};

bool images(const Opts &o) {
  struct Case {
    const char *name;
    int nx, ny, nz;
    double cutoff;
  };
  constexpr Case kCases[] = {
      {"images_cube", 2, 2, 2, 15.0},    {"images_cube", 4, 4, 4, 15.0},
      {"images_cube", 10, 10, 10, 15.0}, {"images_slab", 4, 2, 1, 2.5},
      {"images_slab", 8, 8, 1, 2.5},     {"images_slab", 40, 25, 1, 2.5}};
  bool ok = true;
  for (const Case &c : kCases) {
    const Crystal crystal = fcc(kBond * std::sqrt(2.0), c.nx, c.ny, c.nz);
    const Frames fr = frames(crystal.pos, o);
    const std::size_t n = crystal.pos.size() / 3;
    OwnBins own(fr, crystal.box, c.cutoff);
    RowGrid shared(fr, crystal.box, c.cutoff);
    double worst = 0.0;
    bool same_pairs = true;
    for (int k = 0; k < kFrames; ++k) {
      own(k);
      shared(k);
      worst = std::max({worst, gap(own.force, shared.force),
                        std::fabs((own.energy - shared.energy) / own.energy)});
      same_pairs = same_pairs && own.pairs == shared.pairs;
    }
    ok = agree(c.name, n, worst, same_pairs) && ok;
    row(c.name, n, o, own, shared);
  }
  return ok;
}

/// One LJClusterPot kept across the frames, as a relaxation keeps it.
struct Cluster {
  const Frames &fr;
  rgpot::LJClusterPot pot;
  std::vector<double> force;

  Cluster(const Frames &f, double cutoff, rgpot::nlist::Mode mode)
      : fr(f), pot(rgpot::LJClusterConfig{.cutoff = cutoff}),
        force(f[0].size()) {
    pot.setNeighbourMode(mode);
  }

  void operator()(int k) {
    const std::vector<double> &pos = fr[static_cast<std::size_t>(k)];
    rgpot::ForceOut out{};
    out.F = force.data();
    pot.forceImpl({pos.size() / 3, pos.data(), nullptr, nullptr}, &out);
  }
};

bool cluster(const Opts &o) {
  using rgpot::nlist::Mode;
  bool ok = true;
  for (int shells : {1, 2, 3, 6}) {
    const Frames fr = frames(cuboctahedron(shells, kBond), o);
    const std::size_t n = fr[0].size() / 3;
    double shortest = boxDiagonal(fr[0]);
    double longest = shortest;
    for (const auto &f : fr) {
      shortest = std::min(shortest, boxDiagonal(f));
      longest = std::max(longest, boxDiagonal(f));
    }
    // No pair of a cuboctahedron spans the diagonal of its box, so the
    // cutoff just below the shortest diagonal still reaches every pair.
    Cluster direct(fr, 1.001 * longest, Mode::Auto);
    Cluster held(fr, 0.999 * shortest, Mode::Auto);
    Cluster stream(fr, 0.999 * shortest, Mode::Stream);
    double worst = 0.0;
    for (int k = 0; k < kFrames; ++k) {
      direct(k);
      held(k);
      stream(k);
      worst = std::max({worst, gap(direct.force, held.force),
                        gap(direct.force, stream.force)});
    }
    if (direct.pot.retainedPairs() != 0 || held.pot.retainedPairs() == 0) {
      std::printf("FAIL row=cluster n_atoms=%zu: the walks are not the ones "
                  "this row names\n",
                  n);
      return false;
    }
    ok = agree("cluster", n, worst, true) && ok;
    row("cluster_held", n, o, direct, held);
    row("cluster_stream", n, o, direct, stream);
  }
  return ok;
}

/// The list cutoff EMT asks for with the default parameters of copper.
double copperListCutoff() {
  struct Provider : EMTDefaultParameterProvider {
    double value() {
      GetParameters(29);
      calc_cutoff();
      return GetListCutoffDistance();
    }
  } provider;
  return provider.value();
}

struct AsapSide {
  std::vector<std::vector<Vec>> fr;
  double cutoff;
  bool held;
  SuperCell cell;
  Atoms atoms;
  std::unique_ptr<NeighborList> list;
  std::vector<int> other;
  std::vector<Vec> diff;
  std::vector<double> dist2;
  std::int64_t pairs = 0;
  double sum = 0.0;

  static std::vector<std::vector<Vec>> asVec(const Frames &f) {
    std::vector<std::vector<Vec>> out;
    for (const auto &pos : f) {
      auto &v = out.emplace_back();
      for (std::size_t a = 0; a < pos.size(); a += 3) {
        v.emplace_back(pos[a], pos[a + 1], pos[a + 2]);
      }
    }
    return out;
  }
  static SuperCell cellOf(const Box &b) {
    const Vec basis[3] = {Vec(b[0], b[1], b[2]), Vec(b[3], b[4], b[5]),
                          Vec(b[6], b[7], b[8])};
    const bool periodic[3] = {true, true, true};
    return SuperCell(basis, periodic);
  }

  AsapSide(const Frames &f, const Box &b, double c, bool keep)
      : fr(asVec(f)), cutoff(c), held(keep), cell(cellOf(b)),
        atoms(fr[0].data(), static_cast<int>(fr[0].size()), &cell) {}

  void operator()(int k) {
    atoms.SetCartesianPositions(fr[static_cast<std::size_t>(k)].data());
    if (held && list) {
      list->CheckAndUpdateNeighborList();
    } else {
      list = std::make_unique<NeighborList>(&atoms, cutoff);
    }
    const auto room = static_cast<std::size_t>(list->MaxNeighborListLength());
    other.resize(room);
    diff.resize(room);
    dist2.resize(room);
    pairs = 0;
    sum = 0.0;
    for (int a = 0; a < atoms.GetNumberOfRealAtoms(); ++a) {
      int size = static_cast<int>(room);
      const int got =
          list->GetNeighbors(a, other.data(), diff.data(), dist2.data(), size);
      pairs += got;
      for (int p = 0; p < got; ++p) {
        sum += dist2[static_cast<std::size_t>(p)];
      }
    }
  }
};

struct CellSide {
  const Frames &fr;
  const Box &box;
  double cutoff;
  bool held;
  rgpot::nlist::Neighbours cells;
  std::int64_t pairs = 0;
  double sum = 0.0;

  CellSide(const Frames &f, const Box &b, double c, bool keep)
      : fr(f), box(b), cutoff(c), held(keep) {}

  void operator()(int k) {
    const std::vector<double> &pos = fr[static_cast<std::size_t>(k)];
    if (!held) {
      cells = rgpot::nlist::Neighbours{};
    }
    const std::size_t n = pos.size() / 3;
    rgpot::nlist::updateCells(cells, pos.data(), n, box.data(), cutoff,
                              0.1 * cutoff, rgpot::nlist::Image::Round,
                              rgpot::nlist::Mode::Auto, {true, true, true});
    const double cutoff2 = cutoff * cutoff;
    std::int64_t count = 0;
    double total = 0.0;
    rgpot::nlist::visitHalf(
        cells, 0, static_cast<std::int64_t>(n),
        [&](std::int32_t, std::int32_t, double, double, double, double r2) {
          if (r2 < cutoff2) {
            ++count;
            total += r2;
          }
        });
    pairs = count;
    sum = total;
  }
};

bool emt(const Opts &o) {
  const double cutoff = copperListCutoff();
  std::printf("emt list cutoff: %.6f\n", cutoff);
  bool ok = true;
  // The Asap cells need every face above twice the list radius, which is
  // 1.1 times the cutoff. Four copper cells are the first to clear it.
  for (int cells : {4, 6, 10}) {
    const Crystal crystal = fcc(3.615, cells, cells, cells);
    const Frames fr = frames(crystal.pos, o);
    const std::size_t n = crystal.pos.size() / 3;
    for (const bool held : {false, true}) {
      const char *name = held ? "emt_read" : "emt_build";
      AsapSide own(fr, crystal.box, cutoff, held);
      CellSide shared(fr, crystal.box, cutoff, held);
      double worst = 0.0;
      bool same_pairs = true;
      for (int k = 0; k < kFrames; ++k) {
        own(k);
        shared(k);
        worst = std::max(worst, std::fabs((own.sum - shared.sum) / own.sum));
        same_pairs = same_pairs && own.pairs == shared.pairs;
      }
      ok = agree(name, n, worst, same_pairs) && ok;
      row(name, n, o, own, shared);
    }
  }
  return ok;
}

} // namespace

int main(int argc, char **argv) {
  const Opts o = parse(argc, argv);
  serial();
#if defined(__VERSION__)
  std::printf("compiler: %s\n", __VERSION__);
#endif
  std::printf("runs: %d seconds: %g sigma: %g seed: %llu frames: %d\n", o.runs,
              o.seconds, o.sigma, static_cast<unsigned long long>(o.seed),
              kFrames);
  bool ok = true;
  const std::string parts = "," + o.parts + ",";
  if (parts.find(",images,") != std::string::npos) {
    ok = images(o) && ok;
  }
  if (parts.find(",cluster,") != std::string::npos) {
    ok = cluster(o) && ok;
  }
  if (parts.find(",emt,") != std::string::npos) {
    ok = emt(o) && ok;
  }
  return ok ? 0 : 1;
}
