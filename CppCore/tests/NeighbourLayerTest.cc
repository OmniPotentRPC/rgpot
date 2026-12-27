// MIT License
// Copyright 2023--present rgpot developers

#include <algorithm>
#include <array>
#include <atomic>
#include <cfenv>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <map>
#include <new>
#include <numeric>
#include <unordered_map>
#include <optional>
#include <random>
#include <stdexcept>
#include <thread>
#include <type_traits>
#include <utility>
#include <vector>

#include <catch2/catch_all.hpp>

#include "TestFixtures.hpp"
#include "lsan_libomp.hpp"
#include "rgpot/EAM/EAMPot.hpp"
#include "rgpot/LennardJones/LJClusterPot.hpp"
#include "rgpot/LennardJones/LJPot.hpp"
#include "rgpot/StillingerWeber/SWSi.hpp"
#include "rgpot/SuttonChen/SuttonChenPot.hpp"
#include "rgpot/Tersoff/TersoffSiC.hpp"
#include "rgpot/nlist/Neighbours.hpp"

#if defined(_OPENMP)
#include <omp.h>
#endif

namespace {

std::atomic<std::uint64_t> allocationCalls{0};

// Allocations this thread may still make before one throws; -1 never throws.
thread_local std::int64_t allocationsBeforeFailure = -1;

} // namespace

void *operator new(std::size_t size) {
  if (allocationsBeforeFailure == 0) {
    allocationsBeforeFailure = -1;
    throw std::bad_alloc();
  }
  if (allocationsBeforeFailure > 0) {
    --allocationsBeforeFailure;
  }
  void *memory = std::malloc(size == 0 ? 1 : size);
  if (memory == nullptr) {
    throw std::bad_alloc();
  }
  allocationCalls.fetch_add(1, std::memory_order_relaxed);
  return memory;
}

void operator delete(void *memory) noexcept { std::free(memory); }

void operator delete(void *memory, std::size_t) noexcept { std::free(memory); }

namespace {

void setThreads(const char *value) {
  rgpot::test_fixtures::setOmpThreads(value);
}

#if defined(_OPENMP) && _OPENMP >= 200805
/// While this lives, no parallel region starts more than one thread, as
/// inside another region or under OMP_THREAD_LIMIT=1.
class OneThreadTeams {
public:
  OneThreadTeams() { omp_set_max_active_levels(0); }
  ~OneThreadTeams() { omp_set_max_active_levels(levels_); }
  OneThreadTeams(const OneThreadTeams &) = delete;
  OneThreadTeams &operator=(const OneThreadTeams &) = delete;

private:
  int levels_ = omp_get_max_active_levels();
};
#endif

bool close(double a, double b) {
  const double scale = std::max(1.0, std::max(std::abs(a), std::abs(b)));
  return std::abs(a - b) <= 1e-9 * scale;
}

std::uint64_t bits(double v) {
  std::uint64_t out = 0;
  std::memcpy(&out, &v, sizeof(out));
  return out;
}

std::vector<double> fcc(int n, double a) {
  const double b[4][3] = {
      {0, 0, 0}, {0, 0.5, 0.5}, {0.5, 0, 0.5}, {0.5, 0.5, 0}};
  std::vector<double> pos;
  for (int ix = 0; ix < n; ++ix) {
    for (int iy = 0; iy < n; ++iy) {
      for (int iz = 0; iz < n; ++iz) {
        for (const auto &p : b) {
          pos.push_back((ix + p[0]) * a);
          pos.push_back((iy + p[1]) * a);
          pos.push_back((iz + p[2]) * a);
        }
      }
    }
  }
  return pos;
}

std::vector<double> diamond(int n, double a) {
  const double b[8][3] = {{0, 0, 0},          {0.5, 0.5, 0},
                          {0.5, 0, 0.5},      {0, 0.5, 0.5},
                          {0.25, 0.25, 0.25}, {0.75, 0.75, 0.25},
                          {0.75, 0.25, 0.75}, {0.25, 0.75, 0.75}};
  std::vector<double> pos;
  for (int ix = 0; ix < n; ++ix) {
    for (int iy = 0; iy < n; ++iy) {
      for (int iz = 0; iz < n; ++iz) {
        for (const auto &p : b) {
          pos.push_back((ix + p[0]) * a);
          pos.push_back((iy + p[1]) * a);
          pos.push_back((iz + p[2]) * a);
        }
      }
    }
  }
  return pos;
}

template <typename Pot>
void checkModes(Pot &stored, Pot &stream, const std::vector<double> &pos,
                const std::vector<int> &z, double length) {
  rgpot::types::AtomMatrix xyz(z.size(), 3);
  for (std::size_t i = 0; i < z.size(); ++i) {
    xyz(i, 0) = pos[3 * i];
    xyz(i, 1) = pos[3 * i + 1];
    xyz(i, 2) = pos[3 * i + 2];
  }
  const std::array<std::array<double, 3>, 3> box{{
      {length, 0, 0},
      {0, length, 0},
      {0, 0, length},
  }};
  const auto a = stored(xyz, z, box);
  const auto b = stream(xyz, z, box);
  const auto c = stream(xyz, z, box);
  REQUIRE(close(std::get<0>(a), std::get<0>(b)));
  REQUIRE(bits(std::get<0>(b)) == bits(std::get<0>(c)));
  const auto &fa = std::get<1>(a);
  const auto &fb = std::get<1>(b);
  const auto &fc = std::get<1>(c);
  for (std::size_t i = 0; i < z.size() * 3; ++i) {
    REQUIRE(close(fa.data()[i], fb.data()[i]));
    REQUIRE(bits(fb.data()[i]) == bits(fc.data()[i]));
  }
}

} // namespace

TEST_CASE("neighbour modes agree for the classical potentials", "[nlist]") {
  setThreads("");
  const auto metal = fcc(3, 4.05);
  const std::vector<int> al(metal.size() / 3, 13);
  rgpot::EAMPot eam_s;
  rgpot::EAMPot eam_w;
  eam_s.setNeighbourMode(rgpot::nlist::Mode::Stored);
  eam_w.setNeighbourMode(rgpot::nlist::Mode::Stream);
  checkModes(eam_s, eam_w, metal, al, 3 * 4.05);

  rgpot::LJConfig ljcfg;
  ljcfg.cutoff = 2.5;
  ljcfg.psi = 1.0;
  rgpot::LJPot lj_s(ljcfg);
  rgpot::LJPot lj_w(ljcfg);
  lj_s.setNeighbourMode(rgpot::nlist::Mode::Stored);
  lj_w.setNeighbourMode(rgpot::nlist::Mode::Stream);
  const double a_lj = std::pow(2.0, 1.0 / 6.0) * std::sqrt(2.0);
  const auto ljpos = fcc(3, a_lj);
  const std::vector<int> ar(ljpos.size() / 3, 18);
  checkModes(lj_s, lj_w, ljpos, ar, 3 * a_lj);

  rgpot::SuttonChenConfig sc;
  sc.cutoff = 3.0;
  sc.periodic = true;
  rgpot::SuttonChenPot sc_s(sc);
  rgpot::SuttonChenPot sc_w(sc);
  sc_s.setNeighbourMode(rgpot::nlist::Mode::Stored);
  sc_w.setNeighbourMode(rgpot::nlist::Mode::Stream);
  const auto scpos = fcc(3, std::sqrt(2.0));
  const std::vector<int> pt(scpos.size() / 3, 78);
  checkModes(sc_s, sc_w, scpos, pt, 3 * std::sqrt(2.0));

  const auto si = diamond(2, 5.431);
  const std::vector<int> zsi(si.size() / 3, 14);
  rgpot::StillingerWeberSi sw_s;
  rgpot::StillingerWeberSi sw_w;
  sw_s.setNeighbourMode(rgpot::nlist::Mode::Stored);
  sw_w.setNeighbourMode(rgpot::nlist::Mode::Stream);
  checkModes(sw_s, sw_w, si, zsi, 2 * 5.431);

  rgpot::TersoffSiC te_s;
  rgpot::TersoffSiC te_w;
  te_s.setNeighbourMode(rgpot::nlist::Mode::Stored);
  te_w.setNeighbourMode(rgpot::nlist::Mode::Stream);
  checkModes(te_s, te_w, si, zsi, 2 * 5.431);
}

template <typename Pot>
void checkThreads(Pot &&serial_pot, Pot &&parallel_pot,
                  const std::vector<double> &pos, const std::vector<int> &z,
                  double length) {
  rgpot::types::AtomMatrix xyz(z.size(), 3);
  for (std::size_t i = 0; i < z.size(); ++i) {
    xyz(i, 0) = pos[3 * i];
    xyz(i, 1) = pos[3 * i + 1];
    xyz(i, 2) = pos[3 * i + 2];
  }
  const std::array<std::array<double, 3>, 3> box{{
      {length, 0, 0},
      {0, length, 0},
      {0, 0, length},
  }};
  setThreads("");
  const auto serial = serial_pot(xyz, z, box);
  setThreads("2");
  const auto a = parallel_pot(xyz, z, box);
  const auto b = parallel_pot(xyz, z, box);
  REQUIRE(bits(std::get<0>(a)) == bits(std::get<0>(b)));
  REQUIRE(close(std::get<0>(serial), std::get<0>(a)));
  const auto &fs = std::get<1>(serial);
  const auto &fa = std::get<1>(a);
  const auto &fb = std::get<1>(b);
  for (std::size_t i = 0; i < z.size() * 3; ++i) {
    REQUIRE(close(fs.data()[i], fa.data()[i]));
    REQUIRE(bits(fa.data()[i]) == bits(fb.data()[i]));
  }
#if defined(_OPENMP) && _OPENMP >= 200805
  // Both slices on one thread give the bits of two threads.
  {
    const OneThreadTeams one;
    const auto c = parallel_pot(xyz, z, box);
    REQUIRE(bits(std::get<0>(c)) == bits(std::get<0>(a)));
    const auto &fc = std::get<1>(c);
    for (std::size_t i = 0; i < z.size() * 3; ++i) {
      REQUIRE(bits(fc.data()[i]) == bits(fa.data()[i]));
    }
  }
#endif
  setThreads("");
}

TEST_CASE("threaded classical forces repeat and stay near one thread",
          "[nlist]") {
  const auto metal = fcc(3, 4.05);
  const std::vector<int> al(metal.size() / 3, 13);
  rgpot::EAMPot eam_one;
  rgpot::EAMPot eam_two;
  eam_one.setNeighbourMode(rgpot::nlist::Mode::Stored);
  eam_two.setNeighbourMode(rgpot::nlist::Mode::Stored);
  checkThreads(std::move(eam_one), std::move(eam_two), metal, al, 3 * 4.05);
  rgpot::EAMPot eam_one_s;
  rgpot::EAMPot eam_two_s;
  eam_one_s.setNeighbourMode(rgpot::nlist::Mode::Stream);
  eam_two_s.setNeighbourMode(rgpot::nlist::Mode::Stream);
  checkThreads(std::move(eam_one_s), std::move(eam_two_s), metal, al, 3 * 4.05);

  rgpot::LJConfig ljcfg;
  ljcfg.cutoff = 2.5;
  ljcfg.psi = 1.0;
  const double a_lj = std::pow(2.0, 1.0 / 6.0) * std::sqrt(2.0);
  const auto ljpos = fcc(3, a_lj);
  const std::vector<int> ar(ljpos.size() / 3, 18);
  rgpot::LJPot lj_one(ljcfg);
  rgpot::LJPot lj_two(ljcfg);
  lj_one.setNeighbourMode(rgpot::nlist::Mode::Stored);
  lj_two.setNeighbourMode(rgpot::nlist::Mode::Stored);
  checkThreads(std::move(lj_one), std::move(lj_two), ljpos, ar, 3 * a_lj);
  rgpot::LJPot lj_one_s(ljcfg);
  rgpot::LJPot lj_two_s(ljcfg);
  lj_one_s.setNeighbourMode(rgpot::nlist::Mode::Stream);
  lj_two_s.setNeighbourMode(rgpot::nlist::Mode::Stream);
  checkThreads(std::move(lj_one_s), std::move(lj_two_s), ljpos, ar, 3 * a_lj);
  rgpot::LJClusterConfig clcfg;
  clcfg.cutoff = 2.5;
  checkThreads(rgpot::LJClusterPot(clcfg), rgpot::LJClusterPot(clcfg), ljpos,
               ar, 3 * a_lj);

  rgpot::SuttonChenConfig sc;
  sc.cutoff = 3.0;
  sc.periodic = true;
  const auto scpos = fcc(3, std::sqrt(2.0));
  const std::vector<int> pt(scpos.size() / 3, 78);
  rgpot::SuttonChenPot sc_one(sc);
  rgpot::SuttonChenPot sc_two(sc);
  sc_one.setNeighbourMode(rgpot::nlist::Mode::Stored);
  sc_two.setNeighbourMode(rgpot::nlist::Mode::Stored);
  checkThreads(std::move(sc_one), std::move(sc_two), scpos, pt,
               3 * std::sqrt(2.0));
  rgpot::SuttonChenPot sc_one_s(sc);
  rgpot::SuttonChenPot sc_two_s(sc);
  sc_one_s.setNeighbourMode(rgpot::nlist::Mode::Stream);
  sc_two_s.setNeighbourMode(rgpot::nlist::Mode::Stream);
  checkThreads(std::move(sc_one_s), std::move(sc_two_s), scpos, pt,
               3 * std::sqrt(2.0));

  const auto si = diamond(2, 5.431);
  const std::vector<int> zsi(si.size() / 3, 14);
  rgpot::StillingerWeberSi sw_one;
  rgpot::StillingerWeberSi sw_two;
  sw_one.setNeighbourMode(rgpot::nlist::Mode::Stored);
  sw_two.setNeighbourMode(rgpot::nlist::Mode::Stored);
  checkThreads(std::move(sw_one), std::move(sw_two), si, zsi, 2 * 5.431);
  rgpot::StillingerWeberSi sw_one_s;
  rgpot::StillingerWeberSi sw_two_s;
  sw_one_s.setNeighbourMode(rgpot::nlist::Mode::Stream);
  sw_two_s.setNeighbourMode(rgpot::nlist::Mode::Stream);
  checkThreads(std::move(sw_one_s), std::move(sw_two_s), si, zsi, 2 * 5.431);

  rgpot::TersoffSiC te_one;
  rgpot::TersoffSiC te_two;
  te_one.setNeighbourMode(rgpot::nlist::Mode::Stored);
  te_two.setNeighbourMode(rgpot::nlist::Mode::Stored);
  checkThreads(std::move(te_one), std::move(te_two), si, zsi, 2 * 5.431);
  rgpot::TersoffSiC te_one_s;
  rgpot::TersoffSiC te_two_s;
  te_one_s.setNeighbourMode(rgpot::nlist::Mode::Stream);
  te_two_s.setNeighbourMode(rgpot::nlist::Mode::Stream);
  checkThreads(std::move(te_one_s), std::move(te_two_s), si, zsi, 2 * 5.431);
}

namespace {

double roundVisit(double t) {
  if (!std::isfinite(t)) {
    return 0.0;
  }
  const double shifted = t + std::copysign(0.5, t);
  if (!std::isfinite(shifted) || shifted >= 9223372036854775808.0 ||
      shifted <= -9223372036854775808.0) {
    return 0.0;
  }
  return static_cast<double>(static_cast<long long>(shifted));
}

void foldDelta(double &dx, double &dy, double &dz, double lx, double ly,
               double lz, bool periodic) {
  if (!periodic) {
    return;
  }
  dx -= lx * roundVisit(dx / lx);
  dy -= ly * roundVisit(dy / ly);
  dz -= lz * roundVisit(dz / lz);
}

using PairMap = std::map<std::pair<int, int>, double>;

PairMap directPairs(const std::vector<double> &pos, double lx, double ly,
                    double lz, double cutoff, bool periodic) {
  const double cut2 = cutoff * cutoff;
  const int n = static_cast<int>(pos.size() / 3);
  PairMap out;
  for (int i = 0; i < n; ++i) {
    for (int j = i + 1; j < n; ++j) {
      double dx = pos[3 * i] - pos[3 * j];
      double dy = pos[3 * i + 1] - pos[3 * j + 1];
      double dz = pos[3 * i + 2] - pos[3 * j + 2];
      foldDelta(dx, dy, dz, lx, ly, lz, periodic);
      const double r2 = dx * dx + dy * dy + dz * dz;
      if (r2 <= cut2) {
        out[{i, j}] = r2;
      }
    }
  }
  return out;
}

std::vector<double> fccBlock(int nx, int ny, int nz, double a) {
  const double b[4][3] = {
      {0, 0, 0}, {0, 0.5, 0.5}, {0.5, 0, 0.5}, {0.5, 0.5, 0}};
  std::vector<double> pos;
  for (int ix = 0; ix < nx; ++ix) {
    for (int iy = 0; iy < ny; ++iy) {
      for (int iz = 0; iz < nz; ++iz) {
        for (const auto &p : b) {
          pos.push_back((ix + p[0]) * a);
          pos.push_back((iy + p[1]) * a);
          pos.push_back((iz + p[2]) * a);
        }
      }
    }
  }
  return pos;
}

PairMap walkedPairs(rgpot::nlist::Neighbours &cells, std::size_t n,
                    double cutoff) {
  const double cut2 = cutoff * cutoff;
  PairMap out;
  cells.forHalf(
      0, static_cast<std::int64_t>(n),
      [&](std::int32_t i, std::int32_t j, double, double, double, double r2) {
        if (r2 <= cut2) {
          const int lo = std::min(i, j);
          const int hi = std::max(i, j);
          out[{lo, hi}] = r2;
        }
      });
  return out;
}

void requireSamePairs(const PairMap &got, const PairMap &ref) {
  REQUIRE(got.size() == ref.size());
  for (const auto &item : ref) {
    const auto it = got.find(item.first);
    REQUIRE(it != got.end());
    const double scale = std::max(1.0, std::abs(item.second));
    REQUIRE(std::abs(it->second - item.second) <= 1e-12 * scale);
  }
}

void loadCells(rgpot::nlist::Neighbours &cells, const std::vector<double> &pos,
               double lx, double ly, double lz, double cutoff, bool periodic,
               rgpot::nlist::Mode mode) {
  const double box[9] = {lx, 0, 0, 0, ly, 0, 0, 0, lz};
  rgpot::nlist::Spec spec;
  spec.cutoff = cutoff;
  spec.skin = 0;
  spec.periodic = {periodic, periodic, periodic};
  spec.image = rgpot::nlist::Image::Round;
  spec.mode = mode;
  cells.update(pos.data(), pos.size() / 3, box, spec);
}

// fcc(n, a) mapped into `cell`, which should be about n * a wide, with a
// jitter that keeps pairs off bin and image boundaries.
std::vector<double> shearedFcc(int n, double a, const double cell[9]) {
  const double side = n * a;
  const auto cube = fcc(n, a);
  const std::size_t count = cube.size() / 3;
  std::vector<double> pos(cube.size());
  for (std::size_t i = 0; i < count; ++i) {
    double f[3];
    for (std::size_t k = 0; k < 3; ++k) {
      const auto slot = static_cast<double>(3 * i + k);
      f[k] = cube[3 * i + k] / side + 0.002 * std::sin(1.3 * slot + 0.7);
    }
    for (int c = 0; c < 3; ++c) {
      pos[3 * i + c] = f[0] * cell[c] + f[1] * cell[3 + c] + f[2] * cell[6 + c];
    }
  }
  return pos;
}

} // namespace

TEST_CASE("repeated orthorhombic stream updates do not add staging allocations",
          "[nlist][stream][allocation]") {
  setThreads("1");
  auto first = fccBlock(10, 5, 4, 2.0);
  auto second = first;
  second[0] += 0.1;
  const std::size_t n = first.size() / 3;
  const double cell[9] = {20.0, 0.0, 0.0, 0.0, 10.0, 0.0, 0.0, 0.0, 8.0};
  rgpot::nlist::Spec spec;
  spec.cutoff = 3.0;
  spec.skin = 0.0;
  spec.periodic = {true, true, true};
  spec.mode = rgpot::nlist::Mode::Stream;

  rgpot::nlist::Neighbours cells;
  cells.update(first.data(), n, cell, spec);
  cells.update(second.data(), n, cell, spec);
  for (int step = 0; step < 8; ++step) {
    const auto before = allocationCalls.load(std::memory_order_relaxed);
    const auto &positions = step % 2 == 0 ? first : second;
    cells.update(positions.data(), n, cell, spec);
    const auto growth =
        allocationCalls.load(std::memory_order_relaxed) - before;
    // The Cartesian builder retains all neighbour-list arrays. Its only
    // allocations are the existing temporary fill array and Linux memory
    // availability probe; a transactional Neighbours object adds four.
    REQUIRE(growth <= 2);
  }
  setThreads("");
}

TEST_CASE("a short cutoff stream matches the direct pair sum",
          "[nlist][stream][direct]") {
  setThreads("1");
  const double a = 4.05;
  const double cutoff = 2.5;
  auto pos = fccBlock(10, 4, 4, a);
  const double lx = 10 * a;
  const double ly = 4 * a;
  const double lz = 4 * a;
  const auto none = directPairs(pos, lx, ly, lz, cutoff, false);
  REQUIRE(none.empty());

  rgpot::nlist::Neighbours streamed;
  loadCells(streamed, pos, lx, ly, lz, cutoff, false,
            rgpot::nlist::Mode::Stream);
  REQUIRE(streamed.streaming());
  REQUIRE(streamed.slots() == 0);
  requireSamePairs(walkedPairs(streamed, pos.size() / 3, cutoff), none);

  // One pair inside the cutoff. The rest of the lattice stays outside it.
  pos[3] = 1.2;
  pos[4] = 0;
  pos[5] = 0;
  const auto close = directPairs(pos, lx, ly, lz, cutoff, false);
  REQUIRE(close.count({0, 1}) == 1);

  rgpot::nlist::Neighbours again;
  loadCells(again, pos, lx, ly, lz, cutoff, false, rgpot::nlist::Mode::Stream);
  requireSamePairs(walkedPairs(again, pos.size() / 3, cutoff), close);

  rgpot::nlist::Neighbours stored;
  loadCells(stored, pos, lx, ly, lz, cutoff, false, rgpot::nlist::Mode::Stored);
  REQUIRE(stored.mode() == rgpot::nlist::Mode::Stored);
  requireSamePairs(walkedPairs(stored, pos.size() / 3, cutoff), close);

  rgpot::nlist::Neighbours automatic;
  loadCells(automatic, pos, lx, ly, lz, cutoff, false,
            rgpot::nlist::Mode::Auto);
  REQUIRE(automatic.mode() == rgpot::nlist::Mode::Stored);
  REQUIRE(!automatic.streaming());
  requireSamePairs(walkedPairs(automatic, pos.size() / 3, cutoff), close);

  setThreads("4");
  std::vector<PairMap> parts(4);
  again.forCellTeam(true, 4,
                    [&](int thread, std::int32_t i, std::int32_t j, double,
                        double, double, double r2) {
                      if (r2 <= cutoff * cutoff) {
                        const int lo = std::min(i, j);
                        const int hi = std::max(i, j);
                        parts[static_cast<std::size_t>(thread)][{lo, hi}] = r2;
                      }
                    });
  PairMap merged;
  for (const auto &part : parts) {
    for (const auto &item : part) {
      REQUIRE(merged.insert(item).second);
    }
  }
  requireSamePairs(merged, close);
}

TEST_CASE("periodic and long-cutoff streams match the direct pair sum",
          "[nlist][stream][direct]") {
  setThreads("1");
  const double a = 4.05;
  auto pos = fccBlock(10, 4, 4, a);
  const double lx = 10 * a;
  const double ly = 4 * a;
  const double lz = 4 * a;
  // Image of atom 0 across the x boundary, inside a 2.5 A cutoff.
  pos[3] = lx - 0.4;
  pos[4] = 0;
  pos[5] = 0;
  const double cutoff = 2.5;
  const auto boundary = directPairs(pos, lx, ly, lz, cutoff, true);
  REQUIRE(boundary.count({0, 1}) == 1);
  rgpot::nlist::Neighbours cells;
  loadCells(cells, pos, lx, ly, lz, cutoff, true, rgpot::nlist::Mode::Stream);
  REQUIRE(cells.streaming());
  requireSamePairs(walkedPairs(cells, pos.size() / 3, cutoff), boundary);

  const auto wide = fccBlock(4, 4, 4, a);
  const double side = 4 * a;
  const double long_cut = 6.0;
  const auto many = directPairs(wide, side, side, side, long_cut, true);
  REQUIRE(many.size() > 100);
  rgpot::nlist::Neighbours tiles;
  loadCells(tiles, wide, side, side, side, long_cut, true,
            rgpot::nlist::Mode::Stream);
  requireSamePairs(walkedPairs(tiles, wide.size() / 3, long_cut), many);
}

TEST_CASE("orthorhombic periodic coordinates outside the box keep near pairs",
          "[nlist][stream][direct]") {
  setThreads("1");
  constexpr double lx = 30.0;
  constexpr double ly = 30.0;
  constexpr double lz = 30.0;
  constexpr double cutoff = 3.0;
  const std::vector<double> edge = {-1.5, 15.0, 15.0, 26.0, 15.0, 15.0};
  const auto edge_ref = directPairs(edge, lx, ly, lz, cutoff, true);
  REQUIRE(edge_ref.size() == 1);
  REQUIRE(edge_ref.count({0, 1}) == 1);
  for (const auto mode :
       {rgpot::nlist::Mode::Stream, rgpot::nlist::Mode::Stored}) {
    rgpot::nlist::Neighbours cells;
    loadCells(cells, edge, lx, ly, lz, cutoff, true, mode);
    requireSamePairs(walkedPairs(cells, edge.size() / 3, cutoff), edge_ref);
  }

  std::mt19937_64 rng(397);
  std::uniform_real_distribution<double> unit(0.0, 1.0);
  std::uniform_int_distribution<int> wraps(-2, 2);
  constexpr std::size_t n = 64;
  for (int trial = 0; trial < 24; ++trial) {
    std::vector<double> pos(3 * n);
    for (std::size_t a = 0; a < n; ++a) {
      const int wx = wraps(rng);
      const int wy = wraps(rng);
      const int wz = wraps(rng);
      pos[3 * a] = unit(rng) * lx + static_cast<double>(wx) * lx;
      pos[3 * a + 1] = unit(rng) * ly + static_cast<double>(wy) * ly;
      pos[3 * a + 2] = unit(rng) * lz + static_cast<double>(wz) * lz;
    }
    // Keep one pair near through periodic wrapping and out of [0, L) on x.
    pos[0] = -1.5;
    pos[1] = 15.0;
    pos[2] = 15.0;
    pos[3] = 26.0;
    pos[4] = 15.0;
    pos[5] = 15.0;

    const auto ref = directPairs(pos, lx, ly, lz, cutoff, true);
    INFO("trial " << trial << " pairs " << ref.size());
    REQUIRE(ref.count({0, 1}) == 1);
    for (const auto mode :
         {rgpot::nlist::Mode::Stream, rgpot::nlist::Mode::Stored}) {
      rgpot::nlist::Neighbours cells;
      loadCells(cells, pos, lx, ly, lz, cutoff, true, mode);
      requireSamePairs(walkedPairs(cells, n, cutoff), ref);
    }
  }
}

TEST_CASE("a sheared cell wider than twice the search needs no image search",
          "[nlist][triclinic]") {
  // The kernel cell of the ASE morse-bulk check: a jittered copper cell,
  // sheared as tests/python/test_ase_dropin.py shears it and tiled 3x3x3 by
  // the calculator, 864 atoms. Every lattice plane spacing is above twice
  // the cutoff plus the MorsePot skin, so the image bounds settle all 745k
  // candidate pairs and neither the build nor the walks search over images.
  setThreads("1");
  const double a = 3.6;
  const double side = 6 * a;
  const double cell[9] = {
      side, 0, 0, 0.08 * side, side, 0, 0.04 * side, -0.06 * side, side};
  const auto pos = shearedFcc(6, a, cell);
  const std::size_t n = pos.size() / 3;
  const double cutoff = 2.7 * 2.866;
  const rgpot::nlist::MinimumImage image(cell, {true, true, true});
  PairMap direct;
  for (std::size_t i = 0; i < n; ++i) {
    for (std::size_t j = i + 1; j < n; ++j) {
      double dx = pos[3 * i] - pos[3 * j];
      double dy = pos[3 * i + 1] - pos[3 * j + 1];
      double dz = pos[3 * i + 2] - pos[3 * j + 2];
      image.fold(dx, dy, dz);
      const double r2 = dx * dx + dy * dy + dz * dz;
      if (r2 <= cutoff * cutoff) {
        direct[{static_cast<int>(i), static_cast<int>(j)}] = r2;
      }
    }
  }
  REQUIRE(direct.size() > 10000);
  for (const auto mode :
       {rgpot::nlist::Mode::Stored, rgpot::nlist::Mode::Stream}) {
    rgpot::nlist::Spec spec;
    spec.cutoff = cutoff;
    spec.skin = mode == rgpot::nlist::Mode::Stored ? cutoff / 5.0 : 0.0;
    spec.image = rgpot::nlist::Image::Round;
    spec.mode = mode;
    rgpot::nlist::Neighbours cells;
    const auto before = rgpot::nlist::MinimumImage::searches();
    cells.update(pos.data(), n, cell, spec);
    REQUIRE(cells.streaming() == (mode == rgpot::nlist::Mode::Stream));
    const auto walked = walkedPairs(cells, n, cutoff);
    REQUIRE(rgpot::nlist::MinimumImage::searches() == before);
    requireSamePairs(walked, direct);
  }
}

TEST_CASE("a stored half walk folds only the pairs it visits",
          "[nlist][triclinic]") {
  // The cell is wider than twice the cutoff but not twice the cutoff plus
  // the skin, so folds of stored pairs near half its width search over
  // images. A pair and its reverse search alike, so a half walk that folds
  // only j > i searches half as often as the directed walk.
  setThreads("1");
  const double a = 3.6;
  const double side = 3 * a;
  const double cell[9] = {
      side, 0, 0, 0.08 * side, side, 0, 0.04 * side, -0.06 * side, side};
  const auto pos = shearedFcc(3, a, cell);
  const auto n = static_cast<std::int64_t>(pos.size() / 3);
  rgpot::nlist::Spec spec;
  spec.cutoff = 5.0;
  spec.skin = 1.0;
  spec.image = rgpot::nlist::Image::Round;
  spec.mode = rgpot::nlist::Mode::Stored;
  rgpot::nlist::Neighbours cells;
  cells.update(pos.data(), pos.size() / 3, cell, spec);
  REQUIRE(cells.mode() == rgpot::nlist::Mode::Stored);

  std::uint64_t directed = 0;
  auto start = rgpot::nlist::MinimumImage::searches();
  cells.forDirected(0, n,
                    [&](std::int32_t, std::int32_t, double, double, double,
                        double) { ++directed; });
  const auto directed_searches = rgpot::nlist::MinimumImage::searches() - start;

  std::uint64_t half = 0;
  bool ordered = true;
  start = rgpot::nlist::MinimumImage::searches();
  cells.forHalf(
      0, n,
      [&](std::int32_t i, std::int32_t j, double, double, double, double) {
        ordered = ordered && j > i;
        ++half;
      });
  const auto half_searches = rgpot::nlist::MinimumImage::searches() - start;

  REQUIRE(ordered);
  REQUIRE(directed == 2 * half);
  REQUIRE(directed_searches > 0);
  REQUIRE(2 * half_searches == directed_searches);
}

namespace {

/// Pairs within `cutoff` from one walk, sorted, with the bits of the
/// image vector the walk gave.
using PairBits = std::vector<std::array<std::uint64_t, 5>>;

PairBits sortedPairs(PairBits pairs) {
  std::sort(pairs.begin(), pairs.end());
  return pairs;
}

struct Walks {
  PairBits half, team, atom;
};

Walks walk(const rgpot::nlist::Neighbours &cells, std::size_t n,
           double cutoff) {
  const double cut2 = cutoff * cutoff;
  Walks out;
  auto into = [&](PairBits &dst, bool once) {
    return [&dst, cut2, once](std::int32_t i, std::int32_t j, double dx,
                              double dy, double dz, double r2) {
      if (r2 < cut2 && (!once || i < j)) {
        dst.push_back({static_cast<std::uint64_t>(i),
                       static_cast<std::uint64_t>(j), bits(dx), bits(dy),
                       bits(dz)});
      }
    };
  };
  cells.forHalf(0, static_cast<std::int64_t>(n), into(out.half, false));
  auto team = into(out.team, false);
  cells.forCellTeam(true, 1,
                    [&](int, std::int32_t i, std::int32_t j, double dx,
                        double dy, double dz,
                        double r2) { team(i, j, dx, dy, dz, r2); });
  auto atom = into(out.atom, true);
  for (std::size_t i = 0; i < n; ++i) {
    cells.forAtom(static_cast<std::int32_t>(i), atom);
  }
  out.half = sortedPairs(out.half);
  out.team = sortedPairs(out.team);
  out.atom = sortedPairs(out.atom);
  return out;
}

/// Wrap every coordinate of an orthorhombic cell into [0, side).
void wrapInto(std::vector<double> &pos, double side) {
  for (double &x : pos) {
    x -= side * std::floor(x / side);
  }
}

} // namespace

TEST_CASE("a stored list survives atoms wrapped through the faces",
          "[nlist][skin]") {
  // Five bins per side, so the tile walk takes the image of each pair from
  // the bins of its atoms.
  const double a = 3.6;
  const double side = 9 * a;
  const double cutoff = 5.0;
  const double box[9] = {side, 0, 0, 0, side, 0, 0, 0, side};
  auto pos = fcc(9, a);
  for (std::size_t k = 0; k < pos.size(); ++k) {
    pos[k] += 0.05 * std::sin(1.7 * static_cast<double>(k));
  }
  wrapInto(pos, side);
  const std::size_t n = pos.size() / 3;

  rgpot::nlist::Spec spec;
  spec.cutoff = cutoff;
  spec.skin = 1.0;
  spec.image = rgpot::nlist::Image::Round;
  spec.mode = rgpot::nlist::Mode::Stored;
  rgpot::nlist::Neighbours warm;

  auto check = [&](const std::vector<double> &xyz, const double *cell,
                   bool reused, std::uint64_t builds) {
    warm.update(xyz.data(), xyz.size() / 3, cell, spec);
    REQUIRE(warm.mode() == rgpot::nlist::Mode::Stored);
    REQUIRE(warm.reused() == reused);
    REQUIRE(warm.builds() == builds);
    rgpot::nlist::Neighbours fresh;
    fresh.update(xyz.data(), xyz.size() / 3, cell, spec);
    const Walks got = walk(warm, xyz.size() / 3, cutoff);
    const Walks want = walk(fresh, xyz.size() / 3, cutoff);
    REQUIRE(!want.half.empty());
    REQUIRE(got.half == want.half);
    REQUIRE(got.team == want.team);
    REQUIRE(got.atom == want.atom);
  };

  check(pos, box, false, 1);

  // Under half the skin, inside the cell.
  for (std::size_t k = 0; k < pos.size(); ++k) {
    pos[k] += 0.1 * std::cos(0.9 * static_cast<double>(k));
  }
  wrapInto(pos, side);
  check(pos, box, true, 1);

  // A step along x that takes the atoms near both x faces through them.
  std::size_t crossed = 0;
  for (std::size_t i = 0; i < n; ++i) {
    const double step = (i % 2 == 0 ? 0.25 : -0.25);
    const double x = pos[3 * i] + step;
    crossed += (x < 0.0 || x >= side) ? 1 : 0;
    pos[3 * i] = x;
  }
  wrapInto(pos, side);
  REQUIRE(crossed > 0);
  check(pos, box, true, 1);

  // One atom past half the skin.
  pos[0] += 0.6;
  wrapInto(pos, side);
  check(pos, box, false, 2);

  // Another cell.
  const double grown = side * 1.002;
  const double big[9] = {grown, 0, 0, 0, grown, 0, 0, 0, grown};
  for (double &x : pos) {
    x *= 1.002;
  }
  check(pos, big, false, 3);

  // Another atom count.
  pos.resize(pos.size() - 3);
  check(pos, big, false, 4);
}

TEST_CASE("forCellTeam on a stored list walks the stored index across threads "
          "and Verlet reuse",
          "[nlist][stored][threads]") {
  const double a = 3.6;
  const double side = 8 * a;
  const double cutoff = 5.0;
  const double box[9] = {side, 0, 0, 0, side, 0, 0, 0, side};
  auto pos = fcc(8, a);
  for (std::size_t k = 0; k < pos.size(); ++k) {
    pos[k] += 0.04 * std::sin(1.9 * static_cast<double>(k));
  }
  wrapInto(pos, side);
  const std::size_t n = pos.size() / 3;

  rgpot::nlist::Spec spec;
  spec.cutoff = cutoff;
  spec.skin = 1.0;
  spec.image = rgpot::nlist::Image::Round;
  spec.mode = rgpot::nlist::Mode::Stored;
  rgpot::nlist::Neighbours stored;
  stored.update(pos.data(), n, box, spec);
  REQUIRE_FALSE(stored.streaming());

  for (int step = 0; step < 2; ++step) {
    if (step == 1) {
      for (std::size_t k = 0; k < pos.size(); ++k) {
        pos[k] += 0.12 * std::cos(1.1 * static_cast<double>(k));
      }
      stored.update(pos.data(), n, box, spec);
      REQUIRE(stored.reused());
    }
    PairBits want_half;
    stored.forHalf(0, static_cast<std::int64_t>(n),
                   [&](std::int32_t i, std::int32_t j, double dx, double dy,
                       double dz, double r2) {
                     if (r2 <= cutoff * cutoff) {
                       want_half.push_back({static_cast<std::uint64_t>(i),
                                            static_cast<std::uint64_t>(j),
                                            bits(dx), bits(dy), bits(dz)});
                     }
                   });
    // forHalf walks rows in atom-index order. A stored forCellTeam gives
    // slice s only the central atoms in partition(n, s, nt) and walks those
    // rows the same way, so the slices joined in order are the half walk.
    // Sorting that join compared the pairs as a set and let a tile walk,
    // which owns cells rather than those atom runs, pass.
    REQUIRE_FALSE(want_half.empty());

    struct TeamWalk {
      int nt = 0;
      std::vector<char> owns;
      PairBits got;
    };
    std::vector<TeamWalk> walks;
    for (const int nt : {1, 2, 4}) {
      TeamWalk walk;
      walk.nt = nt;
      std::vector<PairBits> per_slice(static_cast<std::size_t>(nt));
      // One byte per slice. forEachSlice may run the slices on different
      // threads, and each slice is written by only one of them.
      walk.owns.assign(static_cast<std::size_t>(nt), 1);
      stored.forCellTeam(true, nt,
                         [&](int slice, std::int32_t i, std::int32_t j,
                             double dx, double dy, double dz, double r2) {
                           const auto run = rgpot::nlist::partition(
                               static_cast<std::int64_t>(n), slice, nt);
                           const auto s = static_cast<std::size_t>(slice);
                           if (static_cast<std::int64_t>(i) < run.begin ||
                               static_cast<std::int64_t>(i) >= run.end) {
                             walk.owns[s] = 0;
                           }
                           if (r2 <= cutoff * cutoff) {
                             per_slice[s].push_back(
                                 {static_cast<std::uint64_t>(i),
                                  static_cast<std::uint64_t>(j), bits(dx),
                                  bits(dy), bits(dz)});
                           }
                         });
      for (const auto &part : per_slice) {
        walk.got.insert(walk.got.end(), part.begin(), part.end());
      }
      walks.push_back(std::move(walk));
    }
    // Ownership first. One slice owns every atom, so a cell walk and a row
    // walk agree there, and the split is what a tile stencil changes.
    for (const TeamWalk &walk : walks) {
      for (int slice = 0; slice < walk.nt; ++slice) {
        INFO("step=" << step << " nt=" << walk.nt << " slice=" << slice);
        REQUIRE(walk.owns[static_cast<std::size_t>(slice)] != 0);
      }
    }
    for (const TeamWalk &walk : walks) {
      // Report the first row that disagrees. Catch would otherwise print
      // both walks.
      std::size_t mismatch = walk.got.size();
      const bool same_length = walk.got.size() == want_half.size();
      if (same_length) {
        for (std::size_t k = 0; k < walk.got.size(); ++k) {
          if (walk.got[k] != want_half[k]) {
            mismatch = k;
            break;
          }
        }
      }
      INFO("step=" << step << " nt=" << walk.nt << " got=" << walk.got.size()
                   << " want=" << want_half.size()
                   << " first_mismatch=" << mismatch);
      REQUIRE(same_length);
      REQUIRE(mismatch == walk.got.size());
    }
  }
  setThreads("");
}

namespace {

/// Every visit of a walk in order, with the bits of its image vector.
using Visits = std::vector<std::array<std::uint64_t, 6>>;

auto into(Visits &dst) {
  return [&dst](std::int32_t i, std::int32_t j, double dx, double dy, double dz,
                double r2) {
    dst.push_back({static_cast<std::uint64_t>(i), static_cast<std::uint64_t>(j),
                   bits(dx), bits(dy), bits(dz), bits(r2)});
  };
}

Visits halfVisits(const rgpot::nlist::Neighbours &cells, std::size_t n) {
  Visits out;
  cells.forHalf(0, static_cast<std::int64_t>(n), into(out));
  return out;
}

Visits directedVisits(const rgpot::nlist::Neighbours &cells, std::size_t n) {
  Visits out;
  cells.forDirected(0, static_cast<std::int64_t>(n), into(out));
  return out;
}

/// fcc(n, a) centred on the origin, with a jitter.
std::vector<double> jitteredCluster(int n, double a) {
  auto pos = fcc(n, a);
  const double centre = 0.5 * (n - 0.5) * a;
  for (std::size_t k = 0; k < pos.size(); ++k) {
    pos[k] += 0.07 * std::sin(2.3 * static_cast<double>(k)) - centre;
  }
  return pos;
}

constexpr double kInf = std::numeric_limits<double>::infinity();

// The box a cluster potential passes when it has no cell.
constexpr double kFreeBox[9] = {1.0e6, 0, 0, 0, 1.0e6, 0, 0, 0, 1.0e6};

/// The directed walk of an unbounded search split into `nslices`, joined
/// in slice order. A slice holds the n - 1 pairs of each atom in its run,
/// so a slice past the atom count holds none.
Visits teamVisits(const rgpot::nlist::Neighbours &cells, std::size_t n,
                  int nslices) {
  std::vector<Visits> parts(static_cast<std::size_t>(nslices));
  cells.forCellTeam(false, nslices,
                    [&](int t, std::int32_t i, std::int32_t j, double dx,
                        double dy, double dz, double r2) {
                      into(parts[static_cast<std::size_t>(t)])(i, j, dx, dy, dz,
                                                               r2);
                    });
  Visits joined;
  for (int t = 0; t < nslices; ++t) {
    const auto run =
        rgpot::nlist::partition(static_cast<std::int64_t>(n), t, nslices);
    const auto &part = parts[static_cast<std::size_t>(t)];
    REQUIRE(part.size() ==
            static_cast<std::size_t>(run.end - run.begin) * (n - 1));
    joined.insert(joined.end(), part.begin(), part.end());
  }
  return joined;
}

} // namespace

TEST_CASE("an unbounded search visits every pair in the order of one bin",
          "[nlist][allpairs]") {
  setThreads("1");
  const auto pos = jitteredCluster(3, 3.9);
  const std::size_t n = pos.size() / 3;
  // A search wider than the cluster puts every atom in one bin. The stored
  // walk of that bin is the order of the unbounded walk.
  rgpot::nlist::Spec wide;
  wide.cutoff = 1.0e6;
  wide.skin = 2.0e5;
  wide.image = rgpot::nlist::Image::Round;
  wide.mode = rgpot::nlist::Mode::Stored;
  rgpot::nlist::Neighbours one_bin;
  one_bin.update(pos.data(), n, kFreeBox, wide);
  REQUIRE(one_bin.mode() == rgpot::nlist::Mode::Stored);
  REQUIRE(one_bin.slots() == n * (n - 1));
  const Visits half_ref = halfVisits(one_bin, n);
  const Visits directed_ref = directedVisits(one_bin, n);

  for (const auto mode : {rgpot::nlist::Mode::Auto, rgpot::nlist::Mode::Stored,
                          rgpot::nlist::Mode::Stream}) {
    INFO("mode " << static_cast<int>(mode));
    rgpot::nlist::Spec spec = wide;
    spec.cutoff = kInf;
    spec.skin = mode == rgpot::nlist::Mode::Stream ? 0.0 : kInf;
    spec.mode = mode;
    rgpot::nlist::Neighbours all;
    all.update(pos.data(), n, kFreeBox, spec);
    REQUIRE(all.allPairs());
    REQUIRE(all.streaming());
    REQUIRE(all.mode() == rgpot::nlist::Mode::Stream);
    REQUIRE(all.slots() == 0);
    REQUIRE(all.builds() == 0);
    REQUIRE(halfVisits(all, n) == half_ref);
    const Visits directed = directedVisits(all, n);
    REQUIRE(directed == directed_ref);

    Visits by_atom;
    for (std::size_t i = 0; i < n; ++i) {
      all.forAtom(static_cast<std::int32_t>(i), into(by_atom));
    }
    REQUIRE(by_atom == directed);

    // A team splits the atoms into one run per slice. Every slice is
    // walked, also when the runtime starts fewer threads than slices.
    REQUIRE(teamVisits(all, n, 3) == directed);
#if defined(_OPENMP) && _OPENMP >= 200805
    {
      const OneThreadTeams one;
      REQUIRE(teamVisits(all, n, 3) == directed);
    }
#endif
  }

  // More slices than atoms leaves some slices without atoms.
  const auto few = jitteredCluster(1, 3.9);
  const std::size_t m = few.size() / 3;
  rgpot::nlist::Spec unbounded = wide;
  unbounded.cutoff = kInf;
  unbounded.skin = kInf;
  rgpot::nlist::Neighbours small;
  small.update(few.data(), m, kFreeBox, unbounded);
  REQUIRE(small.allPairs());
  REQUIRE(teamVisits(small, m, static_cast<int>(m) + 2) ==
          directedVisits(small, m));

  // A finite search past the cluster still bins.
  rgpot::nlist::Neighbours finite;
  finite.update(pos.data(), n, kFreeBox, wide);
  REQUIRE(!finite.allPairs());
}

TEST_CASE("an unbounded search keeps its update until the atoms, the cell or "
          "the search change",
          "[nlist][allpairs][skin]") {
  setThreads("1");
  auto pos = jitteredCluster(2, 3.9);
  const std::size_t n = pos.size() / 3;
  rgpot::nlist::Spec spec;
  spec.cutoff = kInf;
  spec.skin = kInf;
  spec.image = rgpot::nlist::Image::Round;
  spec.mode = rgpot::nlist::Mode::Auto;
  rgpot::nlist::Neighbours all;
  all.update(pos.data(), n, kFreeBox, spec);
  REQUIRE(all.allPairs());
  REQUIRE(!all.reused());

  // No move takes a pair out of an unbounded search, however far.
  for (std::size_t k = 0; k < pos.size(); ++k) {
    pos[k] += 3.0 * std::cos(1.3 * static_cast<double>(k));
  }
  all.update(pos.data(), n, kFreeBox, spec);
  REQUIRE(all.reused());
  rgpot::nlist::Neighbours fresh;
  fresh.update(pos.data(), n, kFreeBox, spec);
  REQUIRE(halfVisits(all, n) == halfVisits(fresh, n));
  REQUIRE(directedVisits(all, n) == directedVisits(fresh, n));

  const double other_box[9] = {2.0e6, 0, 0, 0, 2.0e6, 0, 0, 0, 2.0e6};
  all.update(pos.data(), n, other_box, spec);
  REQUIRE(!all.reused());
  REQUIRE(all.allPairs());

  all.update(pos.data(), n - 1, other_box, spec);
  REQUIRE(!all.reused());
  REQUIRE(halfVisits(all, n - 1).size() == (n - 1) * (n - 2) / 2);

  rgpot::nlist::Spec bounded = spec;
  bounded.cutoff = 4.0;
  bounded.skin = 0.8;
  all.update(pos.data(), n - 1, other_box, bounded);
  REQUIRE(!all.reused());
  REQUIRE(!all.allPairs());
  REQUIRE(all.mode() == rgpot::nlist::Mode::Stored);
  REQUIRE(all.slots() < (n - 1) * (n - 2));

  all.update(pos.data(), n - 1, other_box, spec);
  REQUIRE(!all.reused());
  REQUIRE(all.allPairs());
  REQUIRE(all.slots() == 0);
}

TEST_CASE("an unbounded periodic search takes the nearest image of every pair",
          "[nlist][allpairs][direct]") {
  setThreads("1");
  const double a = 4.05;
  auto pos = fccBlock(3, 2, 2, a);
  for (std::size_t k = 0; k < pos.size(); ++k) {
    pos[k] += 0.05 * std::cos(1.1 * static_cast<double>(k));
  }
  const std::size_t n = pos.size() / 3;
  const auto direct = directPairs(pos, 3 * a, 2 * a, 2 * a, kInf, true);
  REQUIRE(direct.size() == n * (n - 1) / 2);
  rgpot::nlist::Neighbours all;
  loadCells(all, pos, 3 * a, 2 * a, 2 * a, kInf, true,
            rgpot::nlist::Mode::Auto);
  REQUIRE(all.allPairs());
  requireSamePairs(walkedPairs(all, n, kInf), direct);
}

TEST_CASE(
    "a directed walk gives a lower partner the negated vector of the half walk",
    "[nlist][triclinic][allpairs]") {
  // A team adds the force of a pair at both of its rows, one thread at
  // both ends from the half walk, and the bits agree only if the second
  // row sees the negated vector. Sites without a jitter put pairs on the
  // half cell, where a sheared cell ties two images.
  setThreads("1");
  const double a = 3.6;
  const double side = 3 * a;
  const double cubic[9] = {side, 0, 0, 0, side, 0, 0, 0, side};
  const double sheared[9] = {
      side, 0, 0, 0.08 * side, side, 0, 0.04 * side, -0.06 * side, side};
  const auto cube = fcc(3, a);
  const std::size_t n = cube.size() / 3;
  const auto rows = static_cast<std::int64_t>(n);
  for (const double *cell : {cubic, sheared}) {
    std::vector<double> pos(cube.size());
    for (std::size_t i = 0; i < n; ++i) {
      for (std::size_t c = 0; c < 3; ++c) {
        pos[3 * i + c] =
            (cube[3 * i] * cell[c] + cube[3 * i + 1] * cell[3 + c] +
             cube[3 * i + 2] * cell[6 + c]) /
            side;
      }
    }
    for (const auto image :
         {rgpot::nlist::Image::Round, rgpot::nlist::Image::General}) {
      for (const double cutoff : {5.0, kInf}) {
        INFO("sheared " << (cell == sheared) << " image "
                        << static_cast<int>(image) << " cutoff " << cutoff);
        rgpot::nlist::Spec spec;
        spec.cutoff = cutoff;
        spec.skin = 1.0;
        spec.image = image;
        spec.mode = rgpot::nlist::Mode::Stored;
        rgpot::nlist::Neighbours cells;
        cells.update(pos.data(), n, cell, spec);
        std::map<std::pair<std::int32_t, std::int32_t>, std::array<double, 4>>
            half;
        cells.forHalf(0, rows,
                      [&](std::int32_t i, std::int32_t j, double dx, double dy,
                          double dz,
                          double r2) { half[{i, j}] = {dx, dy, dz, r2}; });
        std::size_t lower = 0;
        std::size_t apart = 0;
        cells.forDirected(0, rows,
                          [&](std::int32_t i, std::int32_t j, double dx,
                              double dy, double dz, double r2) {
                            if (j > i) {
                              return;
                            }
                            ++lower;
                            const auto &h = half.at({j, i});
                            if (dx != -h[0] || dy != -h[1] || dz != -h[2] ||
                                bits(r2) != bits(h[3])) {
                              ++apart;
                            }
                          });
        REQUIRE(lower == half.size());
        REQUIRE(apart == 0);
      }
    }
  }
}

namespace {

// Magnitude at which the cofactor determinant of the tilted cell below
// overflows double, including after scaling by 1e-3 and by 1e3.
constexpr double kDetOverflowScale = 1e105;

void cellPoint(const double cell[9], double f0, double f1, double f2,
               double out[3]) {
  out[0] = f0 * cell[0] + f1 * cell[3] + f2 * cell[6];
  out[1] = f0 * cell[1] + f1 * cell[4] + f2 * cell[7];
  out[2] = f0 * cell[2] + f1 * cell[5] + f2 * cell[8];
}

// Pairs whose minimum image is within cutoff. Each atom is inserted at the
// 27 images of shifts -1, 0 and 1, and a search reads the bins within two
// steps of the atom. A pair inside the cutoff is in that stencil only when
// both checks below pass. The cutoff is shorter than half of every cell
// height, so the close image is one of those 27 shifts. The stored
// positions span less than one lattice step on every axis, so that shift
// is taken from the stored coordinates and not from a farther copy. A
// common translation does not change the span. The span is measured from
// the first atom, where the displacements stay small. The extra bin covers
// a rounding step. The fold is the same one an all-pairs scan would apply.
std::vector<std::pair<std::int32_t, std::int32_t>>
foldedPairsWithin(const std::vector<double> &pos, const double cell[9],
                  double cutoff) {
  const rgpot::nlist::MinimumImage mi(cell, {true, true, true});
  const auto &inv = mi.inverse();
  for (int axis = 0; axis < 3; ++axis) {
    const double dual =
        std::hypot(inv[static_cast<std::size_t>(axis)],
                   std::hypot(inv[static_cast<std::size_t>(3 + axis)],
                              inv[static_cast<std::size_t>(6 + axis)]));
    REQUIRE(dual > 0.0);
    REQUIRE(cutoff * dual < 0.5);
  }
  // Span of the fractional coordinates. Height alone is not enough: a
  // side-10 cell and cutoff 3 still drop atoms at 0 and 20, whose
  // minimum-image distance is 0, because the close copy is two steps away.
  const std::size_t n = pos.size() / 3;
  REQUIRE(n > 0);
  const double x0 = pos[0];
  const double y0 = pos[1];
  const double z0 = pos[2];
  const auto frac = [&](double x, double y, double z, int axis) {
    return x * inv[static_cast<std::size_t>(axis)] +
           y * inv[static_cast<std::size_t>(3 + axis)] +
           z * inv[static_cast<std::size_t>(6 + axis)];
  };
  double lo[3];
  double hi[3];
  for (int axis = 0; axis < 3; ++axis) {
    const double f = frac(0.0, 0.0, 0.0, axis);
    REQUIRE(std::isfinite(f));
    lo[axis] = f;
    hi[axis] = f;
  }
  for (std::size_t i = 1; i < n; ++i) {
    const double dx = pos[3 * i] - x0;
    const double dy = pos[3 * i + 1] - y0;
    const double dz = pos[3 * i + 2] - z0;
    for (int axis = 0; axis < 3; ++axis) {
      const double f = frac(dx, dy, dz, axis);
      REQUIRE(std::isfinite(f));
      if (f < lo[axis]) {
        lo[axis] = f;
      }
      if (f > hi[axis]) {
        hi[axis] = f;
      }
    }
  }
  for (int axis = 0; axis < 3; ++axis) {
    REQUIRE(hi[axis] - lo[axis] < 1.0);
  }
  const double cut2 = cutoff * cutoff;
  struct Key {
    std::int64_t x;
    std::int64_t y;
    std::int64_t z;
    bool operator==(const Key &other) const {
      return x == other.x && y == other.y && z == other.z;
    }
  };
  struct KeyHash {
    std::size_t operator()(const Key &key) const {
      std::size_t h = static_cast<std::size_t>(key.x) * 1315423911u;
      h ^= static_cast<std::size_t>(key.y) + 0x9e3779b97f4a7c15ULL + (h << 6) +
           (h >> 2);
      h ^= static_cast<std::size_t>(key.z) + 0x9e3779b97f4a7c15ULL + (h << 6) +
           (h >> 2);
      return h;
    }
  };
  const auto bin_of = [&](double x, double y, double z) {
    return Key{static_cast<std::int64_t>(std::floor(x / cutoff)),
               static_cast<std::int64_t>(std::floor(y / cutoff)),
               static_cast<std::int64_t>(std::floor(z / cutoff))};
  };
  std::unordered_map<Key, std::vector<std::int32_t>, KeyHash> bins;
  bins.reserve(n * 2);
  for (std::size_t i = 0; i < n; ++i) {
    for (int a = -1; a <= 1; ++a) {
      for (int b = -1; b <= 1; ++b) {
        for (int c = -1; c <= 1; ++c) {
          double shift[3];
          cellPoint(cell, static_cast<double>(a), static_cast<double>(b),
                    static_cast<double>(c), shift);
          const Key key =
              bin_of(pos[3 * i] + shift[0], pos[3 * i + 1] + shift[1],
                     pos[3 * i + 2] + shift[2]);
          bins[key].push_back(static_cast<std::int32_t>(i));
        }
      }
    }
  }
  std::vector<std::pair<std::int32_t, std::int32_t>> out;
  for (std::size_t i = 0; i < n; ++i) {
    const Key origin =
        bin_of(pos[3 * i], pos[3 * i + 1], pos[3 * i + 2]);
    for (int ox = -2; ox <= 2; ++ox) {
      for (int oy = -2; oy <= 2; ++oy) {
        for (int oz = -2; oz <= 2; ++oz) {
          const auto found =
              bins.find(Key{origin.x + ox, origin.y + oy, origin.z + oz});
          if (found == bins.end()) {
            continue;
          }
          for (const std::int32_t j : found->second) {
            if (j <= static_cast<std::int32_t>(i)) {
              continue;
            }
            double dx = pos[3 * i] - pos[3 * static_cast<std::size_t>(j)];
            double dy =
                pos[3 * i + 1] - pos[3 * static_cast<std::size_t>(j) + 1];
            double dz =
                pos[3 * i + 2] - pos[3 * static_cast<std::size_t>(j) + 2];
            mi.fold(dx, dy, dz);
            if (dx * dx + dy * dy + dz * dz <= cut2) {
              out.emplace_back(static_cast<std::int32_t>(i), j);
            }
          }
        }
      }
    }
  }
  std::sort(out.begin(), out.end());
  out.erase(std::unique(out.begin(), out.end()), out.end());
  return out;
}

void tiltedCell(double scale, double cell[9]) {
  const double side = 10.0 * scale;
  const double tilt = 6.0 * scale;
  cell[0] = side;
  cell[1] = 0.0;
  cell[2] = 0.0;
  cell[3] = 0.0;
  cell[4] = side;
  cell[5] = 0.0;
  cell[6] = tilt;
  cell[7] = 0.0;
  cell[8] = side;
}

// w*x and y*z round to one double, so the naive minor w*x - y*z is 0
// while the fused minor is not. The cell is skewed and ill conditioned.
void cancellingCell(double scale, double cell[9]) {
  const double w = 3560.0;
  const double x = 4432.0;
  const double y = 628.0;
  const double z = (w * x) / y;
  cell[0] = scale;
  cell[1] = 0.0;
  cell[2] = 0.0;
  cell[3] = 0.0;
  cell[4] = w * scale;
  cell[5] = y * scale;
  cell[6] = 0.0;
  cell[7] = z * scale;
  cell[8] = x * scale;
}

/// Every lattice image with index coordinates in [-4, 4] along periodic
/// axes (and 0 along non-periodic axes). The minimum image of each pair
/// must lie strictly inside that box on periodic axes.
PairMap bruteAllImages(const std::vector<double> &pos, const double cell[9],
                       double cutoff,
                       std::array<bool, 3> periodic = {true, true, true}) {
  constexpr int kRad = 4;
  const double cut2 = cutoff * cutoff;
  const int n = static_cast<int>(pos.size() / 3);
  const int ra = periodic[0] ? kRad : 0;
  const int rb = periodic[1] ? kRad : 0;
  const int rc = periodic[2] ? kRad : 0;
  PairMap out;
  for (int i = 0; i < n; ++i) {
    for (int j = i + 1; j < n; ++j) {
      double best = 0.0;
      int ba = 0;
      int bb = 0;
      int bc = 0;
      bool any = false;
      for (int a = -ra; a <= ra; ++a) {
        for (int b = -rb; b <= rb; ++b) {
          for (int c = -rc; c <= rc; ++c) {
            double shift[3];
            cellPoint(cell, static_cast<double>(a), static_cast<double>(b),
                      static_cast<double>(c), shift);
            const double dx = pos[3 * i] - pos[3 * j] - shift[0];
            const double dy = pos[3 * i + 1] - pos[3 * j + 1] - shift[1];
            const double dz = pos[3 * i + 2] - pos[3 * j + 2] - shift[2];
            const double r2 = dx * dx + dy * dy + dz * dz;
            if (!any || r2 < best) {
              best = r2;
              ba = a;
              bb = b;
              bc = c;
              any = true;
            }
          }
        }
      }
      REQUIRE(any);
      REQUIRE(std::abs(ba) < kRad);
      REQUIRE(std::abs(bb) < kRad);
      REQUIRE(std::abs(bc) < kRad);
      if (best <= cut2) {
        out[{i, j}] = best;
      }
    }
  }
  return out;
}

void requireSameKeys(const PairMap &got, const PairMap &ref) {
  REQUIRE(got.size() == ref.size());
  for (const auto &item : ref) {
    REQUIRE(got.find(item.first) != got.end());
  }
}

std::vector<double> facePair(const double cell[9]) {
  std::vector<double> pos(6);
  cellPoint(cell, 0.05, 0.5, 0.02, pos.data());
  cellPoint(cell, 0.05, 0.5, 0.98, pos.data() + 3);
  return pos;
}

void requireTiltPairs(double scale) {
  double cell[9];
  tiltedCell(scale, cell);
  const double cutoff = 2.5 * scale;
  const auto pos = facePair(cell);
  const auto ref = bruteAllImages(pos, cell, cutoff);
  REQUIRE(ref.size() == 1);
  for (const auto mode :
       {rgpot::nlist::Mode::Stream, rgpot::nlist::Mode::Stored}) {
    rgpot::nlist::Spec spec;
    spec.cutoff = cutoff;
    spec.skin = 0.0;
    spec.periodic = {true, true, true};
    spec.image = rgpot::nlist::Image::Round;
    spec.mode = mode;
    rgpot::nlist::Neighbours cells;
    cells.update(pos.data(), pos.size() / 3, cell, spec);
    requireSameKeys(walkedPairs(cells, pos.size() / 3, cutoff), ref);
  }
}

void requireCancellingThrows(double scale) {
  double cell[9];
  cancellingCell(scale, cell);
  const auto pos = facePair(cell);
  rgpot::nlist::Spec spec;
  spec.cutoff = std::abs(scale);
  spec.skin = 0.0;
  spec.periodic = {true, true, true};
  spec.image = rgpot::nlist::Image::Round;
  spec.mode = rgpot::nlist::Mode::Stream;
  rgpot::nlist::Neighbours cells;
  REQUIRE_THROWS_WITH(
      cells.update(pos.data(), pos.size() / 3, cell, spec),
      Catch::Matchers::ContainsSubstring("too ill conditioned"));
}

} // namespace

TEST_CASE("a strongly skewed triclinic cell matches brute force images",
          "[nlist][triclinic][skew]") {
  setThreads("1");
  requireTiltPairs(kDetOverflowScale);
}

TEST_CASE("a strongly skewed cell scaled by 1e-3 matches brute force images",
          "[nlist][triclinic][skew]") {
  setThreads("1");
  requireTiltPairs(kDetOverflowScale * 1e-3);
}

TEST_CASE("a strongly skewed cell scaled by 1e3 matches brute force images",
          "[nlist][triclinic][skew]") {
  setThreads("1");
  requireTiltPairs(kDetOverflowScale * 1e3);
}

TEST_CASE("naive cofactor cancellation on a skewed cell is rejected",
          "[nlist][triclinic][singular]") {
  setThreads("1");
  requireCancellingThrows(1.0);
}

TEST_CASE("naive cofactor cancellation scaled by 1e-3 is rejected",
          "[nlist][triclinic][singular]") {
  setThreads("1");
  requireCancellingThrows(1e-3);
}

TEST_CASE("naive cofactor cancellation scaled by 1e3 is rejected",
          "[nlist][triclinic][singular]") {
  setThreads("1");
  requireCancellingThrows(1e3);
}

TEST_CASE("naive cofactor cancellation scaled by 1e-110 is rejected",
          "[nlist][triclinic][singular]") {
  setThreads("1");
  requireCancellingThrows(1e-110);
}

TEST_CASE("mixed periodicity on a skewed cell keeps the 0.466 pair and matches "
          "brute force",
          "[nlist][triclinic][mixed]") {
  setThreads("1");
  const double cutoff = 1.0;

  // Exact regression case: a skewed cell with periodicity {true, true, false}
  // and a pair across the periodic b face at distance 0.04 * hypot(6, 10) =
  // 0.466476... with cutoff 1.0.
  {
    const double cell[9] = {10.0, 0.0, 0.0, 6.0, 10.0, 0.0, 0.0, 0.0, 10.0};
    const std::array<bool, 3> periodic{true, true, false};
    std::vector<double> pos(6);
    cellPoint(cell, 0.05, 0.02, 0.5, pos.data());
    cellPoint(cell, 0.05, 0.98, 0.5, pos.data() + 3);
    const auto ref = bruteAllImages(pos, cell, cutoff, periodic);
    REQUIRE(ref.size() == 1);
    const double dist = std::sqrt(ref.begin()->second);
    REQUIRE(std::abs(dist - 0.04 * std::hypot(6.0, 10.0)) < 1e-12);
    REQUIRE(std::abs(dist - 0.466476151587624) < 1e-12);
    for (const auto mode :
         {rgpot::nlist::Mode::Stream, rgpot::nlist::Mode::Stored}) {
      rgpot::nlist::Spec spec;
      spec.cutoff = cutoff;
      spec.skin = 0.0;
      spec.periodic = periodic;
      spec.image = rgpot::nlist::Image::Round;
      spec.mode = mode;
      rgpot::nlist::Neighbours cells;
      cells.update(pos.data(), pos.size() / 3, cell, spec);
      requireSamePairs(walkedPairs(cells, pos.size() / 3, cutoff), ref);
    }
  }

  // All six mixed periodicity patterns on a fully skewed triclinic cell, with
  // pairs wrapping across each periodic face (at distance ~0.466) and pairs
  // along non-periodic axes that cross fractional 0 and 1 and extend outside
  // [0, 1).
  const double cell[9] = {10.0, 0.0, 0.0, 6.0, 10.0, 0.0, 6.0, 6.0, 10.0};
  const double fracs[][3] = {
      // Face-wrapping pairs along axis 0, axis 1, and axis 2.
      {0.02, 0.25, 0.50},
      {0.98, 0.25, 0.50},
      {0.25, 0.02, 0.50},
      {0.25, 0.98, 0.50},
      {0.25, 0.50, 0.02},
      {0.25, 0.50, 0.98},
      // Non-periodic pairs straddling fractional 0 and 1, and outside [0, 1).
      {-0.02, 0.50, 0.50},
      {0.02, 0.50, 0.50},
      {0.50, -0.02, 0.50},
      {0.50, 0.02, 0.50},
      {0.50, 0.50, -0.02},
      {0.50, 0.50, 0.02},
      {1.35, -0.35, 1.40},
      {1.38, -0.35, 1.40},
      {-0.45, 1.45, -0.40},
      {-0.45, 1.48, -0.40},
      {0.40, 0.40, -0.55},
      {0.40, 0.40, -0.52},
  };
  const std::size_t n = sizeof(fracs) / sizeof(fracs[0]);
  std::vector<double> pos(3 * n);
  for (std::size_t a = 0; a < n; ++a) {
    cellPoint(cell, fracs[a][0], fracs[a][1], fracs[a][2], pos.data() + 3 * a);
  }
  const std::array<bool, 3> patterns[] = {
      {true, true, false},  {true, false, true},  {false, true, true},
      {true, false, false}, {false, true, false}, {false, false, true},
  };
  for (const auto &periodic : patterns) {
    INFO("p0=" << periodic[0] << " p1=" << periodic[1]
               << " p2=" << periodic[2]);
    const auto ref = bruteAllImages(pos, cell, cutoff, periodic);
    REQUIRE(!ref.empty());
    for (const auto mode :
         {rgpot::nlist::Mode::Stream, rgpot::nlist::Mode::Stored}) {
      rgpot::nlist::Spec spec;
      spec.cutoff = cutoff;
      spec.skin = 0.0;
      spec.periodic = periodic;
      spec.image = rgpot::nlist::Image::Round;
      spec.mode = mode;
      rgpot::nlist::Neighbours cells;
      cells.update(pos.data(), n, cell, spec);
      requireSamePairs(walkedPairs(cells, n, cutoff), ref);
    }
  }
}

TEST_CASE("ulp cutoff boundaries and subnormal off-diagonal offsets match "
          "brute force",
          "[nlist][triclinic][boundary]") {
  setThreads("1");
  const double cutoff = 1.0;
  const double d_below = std::nextafter(cutoff, 0.0);
  const double d_exact = cutoff;
  const double d_above =
      std::nextafter(cutoff, std::numeric_limits<double>::infinity());
  const double sub = std::numeric_limits<double>::denorm_min();

  // 1. Direct and periodic-wrapped pairs at 1-ulp below, at, and 1-ulp above
  // the cutoff in a skewed triclinic cell.
  {
    const double cell[9] = {10.0, 0.0, 0.0, 0.0, 10.0, 0.0, 6.0, 0.0, 10.0};
    for (const double d : {d_below, d_exact, d_above}) {
      // Atom 0 at (0, 0.5, 5) and Atom 1 at (d, 10.5, 5) wrap across b =
      // (0, 10, 0) to exact displacement (-d, 0, 0), and Atom 2 at (0, 5, 5)
      // with Atom 3 at (d, 5, 5) has direct displacement (-d, 0, 0).
      const std::vector<double> pos = {
          0.0, 0.5, 5.0, d, 10.5, 5.0, 0.0, 5.0, 5.0, d, 5.0, 5.0,
      };
      for (const auto &periodic : {std::array<bool, 3>{true, true, true},
                                   std::array<bool, 3>{true, true, false}}) {
        const auto ref = bruteAllImages(pos, cell, cutoff, periodic);
        if (d <= cutoff) {
          REQUIRE(ref.count({0, 1}) == 1);
          REQUIRE(ref.count({2, 3}) == 1);
        } else {
          REQUIRE(ref.count({0, 1}) == 0);
          REQUIRE(ref.count({2, 3}) == 0);
        }
        for (const auto mode :
             {rgpot::nlist::Mode::Stream, rgpot::nlist::Mode::Stored}) {
          rgpot::nlist::Spec spec;
          spec.cutoff = cutoff;
          spec.skin = 0.0;
          spec.periodic = periodic;
          spec.image = rgpot::nlist::Image::Round;
          spec.mode = mode;
          rgpot::nlist::Neighbours cells;
          cells.update(pos.data(), pos.size() / 3, cell, spec);
          requireSamePairs(walkedPairs(cells, pos.size() / 3, cutoff), ref);
        }
      }
    }
  }

  // 2. Zero, subnormal, and small nonzero off-diagonal entries, with
  // subnormal offsets on both the cell and the coordinates.
  const double scale = 10.0;
  const double tiny_shear =
      4096.0 * std::numeric_limits<double>::epsilon() * scale;
  const double offsets[] = {
      0.0,
      sub,
      -sub,
      0.5 * std::numeric_limits<double>::min(),
      std::nextafter(tiny_shear, 0.0),
      tiny_shear,
      std::nextafter(tiny_shear, std::numeric_limits<double>::infinity()),
      -std::nextafter(tiny_shear, std::numeric_limits<double>::infinity()),
  };
  for (const double off : offsets) {
    const double cell[9] = {10.0, 0.0, 0.0, off, 8.0, 0.0, 0.0, -off, 8.0};
    const std::vector<double> pos = {
        0.0, sub,     -sub, d_below,    sub, -sub,      0.0,        4.0,
        4.0, d_exact, 4.0,  4.0,        0.0, 2.0,       6.0,        d_above,
        2.0, 6.0,     0.1,  0.02 * 8.0, 4.0, 0.1 + off, 0.98 * 8.0, 4.0,
    };
    const auto ref = bruteAllImages(pos, cell, cutoff);
    REQUIRE(ref.count({0, 1}) == 1);
    REQUIRE(ref.count({2, 3}) == 1);
    REQUIRE(ref.count({4, 5}) == 0);
    REQUIRE(ref.count({6, 7}) == 1);
    for (const auto mode :
         {rgpot::nlist::Mode::Stream, rgpot::nlist::Mode::Stored}) {
      rgpot::nlist::Spec spec;
      spec.cutoff = cutoff;
      spec.skin = 0.0;
      spec.periodic = {true, true, true};
      spec.image = rgpot::nlist::Image::Round;
      spec.mode = mode;
      rgpot::nlist::Neighbours cells;
      cells.update(pos.data(), pos.size() / 3, cell, spec);
      requireSamePairs(walkedPairs(cells, pos.size() / 3, cutoff), ref);
    }
  }
}

TEST_CASE("non-finite fractional coordinates throw in skewed cell binning",
          "[nlist][triclinic][nonfinite]") {
  setThreads("1");
  double cell[9];
  tiltedCell(1e-3, cell);
  const double nan = std::numeric_limits<double>::quiet_NaN();
  const double inf = std::numeric_limits<double>::infinity();
  const double huge = std::numeric_limits<double>::max();

  // NaN coordinate, infinite coordinate, and finite coordinate whose product
  // with frac_inv (~100 for scale 1e-3) overflows double to infinity.
  const std::vector<double> bad_cases[] = {
      {nan, 0.0, 0.0, 0.0, 0.0, 0.0},
      {0.0, inf, 0.0, 0.0, 0.0, 0.0},
      {huge, 0.0, 0.0, 0.0, 0.0, 0.0},
  };
  for (const auto &pos : bad_cases) {
    for (const auto &periodic : {std::array<bool, 3>{true, true, true},
                                 std::array<bool, 3>{true, true, false}}) {
      for (const double cutoff : {2.5e-3, 1.0}) {
        rgpot::nlist::Spec spec;
        spec.cutoff = cutoff;
        spec.skin = 0.0;
        spec.periodic = periodic;
        spec.image = rgpot::nlist::Image::Round;
        spec.mode = rgpot::nlist::Mode::Stream;
        rgpot::nlist::Neighbours cells;
        REQUIRE_THROWS_AS(cells.update(pos.data(), pos.size() / 3, cell, spec),
                          std::invalid_argument);
        REQUIRE_THROWS_WITH(
            cells.update(pos.data(), pos.size() / 3, cell, spec),
            Catch::Matchers::ContainsSubstring("fractional coordinate"));
      }
    }
  }
}

TEST_CASE("disproportionate open rows with a small shear match brute force",
          "[nlist][triclinic][mixed]") {
  setThreads("1");
  const double cutoff = 1.0;
  const double open_a = 5.0e8;
  const double open_b = 4.0e8;
  const double shear = 3.0e-4;
  const double cross = -2.0e-4;

  // 2D periodic slabs with a huge open row (5e8 vs periodic 10.0) and a small
  // real shear (3e-4). Atom 0 and Atom 1 sit across two Cartesian bin
  // boundaries (1.9999 in bin 1 vs 3.0001 in bin 3) while their periodic
  // minimum image across the sheared row has distance ~0.9999 < cutoff.
  struct SlabCase {
    double cell[9];
    std::array<bool, 3> periodic;
    std::vector<double> pos;
  };
  const SlabCase slabs[] = {
      {
          {10.0, 0.0, 0.0, shear, 10.0, 0.0, 0.0, 0.0, open_a},
          {true, true, false},
          {
              1.9999,
              0.0001,
              0.0,
              3.0001,
              9.9999,
              0.0,
              0.05,
              5.0,
              -1.2,
              9.85,
              5.0,
              -0.8,
              5.0,
              0.1,
              2.5,
              5.0 + shear,
              9.8,
              2.7,
          },
      },
      {
          {10.0, 0.0, 0.0, 0.0, open_a, 0.0, shear, 0.0, 10.0},
          {true, false, true},
          {
              1.9999,
              0.0,
              0.0001,
              3.0001,
              0.0,
              9.9999,
              0.05,
              -1.2,
              5.0,
              9.85,
              -0.8,
              5.0,
              5.0,
              2.5,
              0.1,
              5.0 + shear,
              2.7,
              9.8,
          },
      },
      {
          {open_a, 0.0, 0.0, 0.0, 10.0, 0.0, 0.0, shear, 10.0},
          {false, true, true},
          {
              0.0,
              1.9999,
              0.0001,
              0.0,
              3.0001,
              9.9999,
              -1.2,
              0.05,
              5.0,
              -0.8,
              9.85,
              5.0,
              2.5,
              5.0,
              0.1,
              2.7,
              5.0 + shear,
              9.8,
          },
      },
  };
  for (const auto &tc : slabs) {
    const auto ref = bruteAllImages(tc.pos, tc.cell, cutoff, tc.periodic);
    REQUIRE(ref.count({0, 1}) == 1);
    REQUIRE(ref.size() >= 3);
    for (const auto mode :
         {rgpot::nlist::Mode::Stream, rgpot::nlist::Mode::Stored,
          rgpot::nlist::Mode::Auto}) {
      rgpot::nlist::Spec spec;
      spec.cutoff = cutoff;
      spec.skin = 0.0;
      spec.periodic = tc.periodic;
      spec.image = rgpot::nlist::Image::Round;
      spec.mode = mode;
      rgpot::nlist::Neighbours cells;
      cells.update(tc.pos.data(), tc.pos.size() / 3, tc.cell, spec);
      requireSamePairs(walkedPairs(cells, tc.pos.size() / 3, cutoff), ref);
    }
  }

  // 1D periodic wires with two disproportionate open rows (5e8 and 4e8) and a
  // small real shear along the open axes. Anchor atoms establish a 5.0-wide
  // span along an open axis so Atom 0 (1.9999) and Atom 1 (3.0001) land two
  // Cartesian 1.0-wide bins apart while wrapping along the tilted periodic
  // vector brings them within 0.9999 < cutoff.
  const SlabCase wires[] = {
      {
          {10.0, shear, cross, 0.0, open_a, 0.0, 0.0, 0.0, open_b},
          {true, false, false},
          {
              0.05,
              1.9999,
              0.2,
              10.05,
              3.0001,
              0.2 + cross,
              5.0,
              0.0,
              -1.0,
              5.0,
              5.0,
              2.0,
              0.10,
              2.5,
              0.5,
              9.85,
              2.5 - shear,
              0.5 - cross,
          },
      },
      {
          {open_a, 0.0, 0.0, shear, 10.0, cross, 0.0, 0.0, open_b},
          {false, true, false},
          {
              1.9999,
              0.05,
              0.2,
              3.0001,
              10.05,
              0.2 + cross,
              0.0,
              5.0,
              -1.0,
              5.0,
              5.0,
              2.0,
              2.5,
              0.10,
              0.5,
              2.5 - shear,
              9.85,
              0.5 - cross,
          },
      },
      {
          {open_a, 0.0, 0.0, 0.0, open_b, 0.0, shear, cross, 10.0},
          {false, false, true},
          {
              1.9999,
              0.2,
              0.05,
              3.0001,
              0.2 + cross,
              10.05,
              0.0,
              -1.0,
              5.0,
              5.0,
              2.0,
              5.0,
              2.5,
              0.5,
              0.10,
              2.5 - shear,
              0.5 - cross,
              9.85,
          },
      },
  };
  for (const auto &tc : wires) {
    const auto ref = bruteAllImages(tc.pos, tc.cell, cutoff, tc.periodic);
    REQUIRE(ref.count({0, 1}) == 1);
    REQUIRE(ref.count({4, 5}) == 1);
    for (const auto mode :
         {rgpot::nlist::Mode::Stream, rgpot::nlist::Mode::Stored,
          rgpot::nlist::Mode::Auto}) {
      rgpot::nlist::Spec spec;
      spec.cutoff = cutoff;
      spec.skin = 0.0;
      spec.periodic = tc.periodic;
      spec.image = rgpot::nlist::Image::Round;
      spec.mode = mode;
      rgpot::nlist::Neighbours cells;
      cells.update(tc.pos.data(), tc.pos.size() / 3, tc.cell, spec);
      requireSamePairs(walkedPairs(cells, tc.pos.size() / 3, cutoff), ref);
    }
  }
}

TEST_CASE("fractional bin edges keep nextafter cutoff pairs across exact bin "
          "boundaries",
          "[nlist][triclinic][boundary]") {
  setThreads("1");
  const double cutoff = 1.0;
  const double d_below = std::nextafter(cutoff, 0.0);
  // Column 0 of cell^-1 is (0.1, -0.075, 0) with exact Euclidean norm 0.125 =
  // 1/8. Without an ulp cushion on frac_edge, axisCount(1.0, 0.125) selects 8
  // fractional bins and rounding in r * frac_inv places pairs at distance
  // nextafter(cutoff, 0) two bins apart.
  const double cell[9] = {10.0, 0.0, 0.0, 7.5, 10.0, 0.0, 0.0, 0.0, 10.0};

  const std::vector<double> direct_pair = {
      1.2499999999999996,   0.0, 5.0, 2.0499999999999994,
      -0.60000000000000009, 5.0,
  };
  const std::vector<double> wrapped_pair = {
      1.2499999999999996,   0.0,   0.25, 2.0499999999999994,
      -0.60000000000000009, 10.25,
  };
  for (const auto &periodic : {std::array<bool, 3>{true, true, true},
                               std::array<bool, 3>{true, true, false}}) {
    const auto ref = bruteAllImages(direct_pair, cell, cutoff, periodic);
    REQUIRE(ref.size() == 1);
    REQUIRE(std::sqrt(ref.at({0, 1})) == d_below);
    for (const auto mode :
         {rgpot::nlist::Mode::Stream, rgpot::nlist::Mode::Stored,
          rgpot::nlist::Mode::Auto}) {
      rgpot::nlist::Spec spec;
      spec.cutoff = cutoff;
      spec.skin = 0.0;
      spec.periodic = periodic;
      spec.image = rgpot::nlist::Image::Round;
      spec.mode = mode;
      rgpot::nlist::Neighbours cells;
      cells.update(direct_pair.data(), direct_pair.size() / 3, cell, spec);
      requireSamePairs(walkedPairs(cells, direct_pair.size() / 3, cutoff), ref);
    }
  }
  {
    const std::array<bool, 3> periodic{true, true, true};
    const auto ref = bruteAllImages(wrapped_pair, cell, cutoff, periodic);
    REQUIRE(ref.size() == 1);
    REQUIRE(std::sqrt(ref.at({0, 1})) <= d_below);
    for (const auto mode :
         {rgpot::nlist::Mode::Stream, rgpot::nlist::Mode::Stored,
          rgpot::nlist::Mode::Auto}) {
      rgpot::nlist::Spec spec;
      spec.cutoff = cutoff;
      spec.skin = 0.0;
      spec.periodic = periodic;
      spec.image = rgpot::nlist::Image::Round;
      spec.mode = mode;
      rgpot::nlist::Neighbours cells;
      cells.update(wrapped_pair.data(), wrapped_pair.size() / 3, cell, spec);
      requireSamePairs(walkedPairs(cells, wrapped_pair.size() / 3, cutoff),
                       ref);
    }
  }

  // Open axis 0 with anchor atoms spanning fractional [0, 1] so the open axis
  // hits the same 1 / 0.125 = 8 bin boundary without the ulp cushion.
  const std::vector<double> open_axis_pos = {
      1.2499999999999996,
      0.0,
      5.0,
      2.0499999999999994,
      -0.60000000000000009,
      5.0,
      0.0,
      0.0,
      0.0,
      10.0,
      0.0,
      8.5,
  };
  const std::array<bool, 3> open_a{false, true, true};
  const auto open_ref = bruteAllImages(open_axis_pos, cell, cutoff, open_a);
  REQUIRE(open_ref.count({0, 1}) == 1);
  REQUIRE(std::sqrt(open_ref.at({0, 1})) == d_below);
  for (const auto mode :
       {rgpot::nlist::Mode::Stream, rgpot::nlist::Mode::Stored,
        rgpot::nlist::Mode::Auto}) {
    rgpot::nlist::Spec spec;
    spec.cutoff = cutoff;
    spec.skin = 0.0;
    spec.periodic = open_a;
    spec.image = rgpot::nlist::Image::Round;
    spec.mode = mode;
    rgpot::nlist::Neighbours cells;
    cells.update(open_axis_pos.data(), open_axis_pos.size() / 3, cell, spec);
    requireSamePairs(walkedPairs(cells, open_axis_pos.size() / 3, cutoff),
                     open_ref);
  }
}

namespace {

void requireMatchesBuilder(const rgpot::nlist::Neighbours &got,
                           const rgpot::nlist::Neighbours &fresh,
                           std::size_t n) {
  REQUIRE(got.mode() == fresh.mode());
  REQUIRE(got.streaming() == fresh.streaming());
  REQUIRE(got.allPairs() == fresh.allPairs());
  REQUIRE(got.slots() == fresh.slots());
  REQUIRE(got.offsets() == fresh.offsets());
  REQUIRE(got.neighbours() == fresh.neighbours());
  REQUIRE(halfVisits(got, n) == halfVisits(fresh, n));
  REQUIRE(directedVisits(got, n) == directedVisits(fresh, n));
  for (std::size_t a = 0; a < n; ++a) {
    Visits got_atom;
    Visits fresh_atom;
    got.forAtom(static_cast<std::int32_t>(a), into(got_atom));
    fresh.forAtom(static_cast<std::int32_t>(a), into(fresh_atom));
    REQUIRE(got_atom == fresh_atom);
  }
  std::vector<Visits> got_team(3);
  std::vector<Visits> fresh_team(3);
  got.forRowTeam(3, [&](int s, std::int32_t i, std::int32_t j, double dx,
                        double dy, double dz, double r2) {
    into(got_team[static_cast<std::size_t>(s)])(i, j, dx, dy, dz, r2);
  });
  fresh.forRowTeam(3, [&](int s, std::int32_t i, std::int32_t j, double dx,
                          double dy, double dz, double r2) {
    into(fresh_team[static_cast<std::size_t>(s)])(i, j, dx, dy, dz, r2);
  });
  REQUIRE(got_team == fresh_team);
}

} // namespace

TEST_CASE("failed Neighbours::update leaves prior state intact and matches a "
          "fresh builder",
          "[nlist][triclinic][transactional]") {
  setThreads("1");
  const double nan = std::numeric_limits<double>::quiet_NaN();
  const double cell_a[9] = {10.0, 0.0, 0.0, 6.0, 10.0, 0.0, 0.0, 0.0, 10.0};
  const double cell_b[9] = {10.0, 0.0, 0.0, 0.0, 10.0, 0.0, 6.0, 0.0, 10.0};
  const double singular_cell[9] = {0.0, 0.0, 0.0, 6.0, 10.0,
                                   0.0, 0.0, 0.0, 10.0};
  const double nan_cell[9] = {nan, 0.0, 0.0, 6.0, 10.0, 0.0, 0.0, 0.0, 10.0};
  double ill_cell[9];
  cancellingCell(1.0, ill_cell);

  const std::vector<double> pos_a = {
      0.5, 0.2, 5.0, 6.5, 9.9, 5.0, 2.0, 2.0, 0.1, 2.3, 2.1, 0.2,
  };
  const std::vector<double> pos_c = {
      0.2, 5.0, 0.2, 6.2, 5.0, 9.9, 4.0, 4.0, 4.0, 4.4, 4.2, 4.1, 7.0, 7.0, 7.0,
  };
  const std::size_t n_a = pos_a.size() / 3;
  const std::size_t n_c = pos_c.size() / 3;
  std::vector<double> pos_nan = pos_a;
  pos_nan[0] = nan;
  std::vector<double> pos_more(24, 1.0);

  for (const auto mode :
       {rgpot::nlist::Mode::Stored, rgpot::nlist::Mode::Stream,
        rgpot::nlist::Mode::Auto}) {
    for (const double skin : {0.0, 0.4}) {
      rgpot::nlist::Spec spec;
      spec.cutoff = 1.5;
      spec.skin = skin;
      spec.periodic = {true, true, true};
      spec.image = rgpot::nlist::Image::Round;
      spec.mode = mode;

      rgpot::nlist::Neighbours cells;
      cells.update(pos_a.data(), n_a, cell_a, spec);
      rgpot::nlist::Neighbours fresh_a;
      fresh_a.update(pos_a.data(), n_a, cell_a, spec);
      requireMatchesBuilder(cells, fresh_a, n_a);

      // 1. Valid -> throwing bad cells (ill-conditioned in buildCells with
      // larger n, singular in MinimumImage, NaN cell) -> prior state intact,
      // then valid build on cell_b matches a fresh builder.
      REQUIRE_THROWS_AS(
          cells.update(pos_more.data(), pos_more.size() / 3, ill_cell, spec),
          std::invalid_argument);
      requireMatchesBuilder(cells, fresh_a, n_a);

      REQUIRE_THROWS_AS(cells.update(pos_a.data(), n_a, singular_cell, spec),
                        std::invalid_argument);
      requireMatchesBuilder(cells, fresh_a, n_a);

      REQUIRE_THROWS_AS(cells.update(pos_a.data(), n_a, nan_cell, spec),
                        std::invalid_argument);
      requireMatchesBuilder(cells, fresh_a, n_a);

      // 2. Valid -> NaN position on a new cell_b (throws inside fractional
      // binning) -> valid pos_a on cell_b. A non-transactional update that
      // wrote box_ = cell_b and cleared off_/nbr_ while keeping built_ = true
      // and ref_ = pos_a would falsely treat this valid call as reusable.
      REQUIRE_THROWS_AS(cells.update(pos_nan.data(), n_a, cell_b, spec),
                        std::invalid_argument);
      requireMatchesBuilder(cells, fresh_a, n_a);

      cells.update(pos_a.data(), n_a, cell_b, spec);
      REQUIRE_FALSE(cells.reused());
      rgpot::nlist::Neighbours fresh_b;
      fresh_b.update(pos_a.data(), n_a, cell_b, spec);
      requireMatchesBuilder(cells, fresh_b, n_a);

      // 3. Valid -> NaN position on the same cell_b and spec (throws in
      // reusable skin fold or fractional binning) -> valid build on pos_c.
      REQUIRE_THROWS_AS(cells.update(pos_nan.data(), n_a, cell_b, spec),
                        std::invalid_argument);
      requireMatchesBuilder(cells, fresh_b, n_a);

      cells.update(pos_c.data(), n_c, cell_a, spec);
      REQUIRE_FALSE(cells.reused());
      rgpot::nlist::Neighbours fresh_c;
      fresh_c.update(pos_c.data(), n_c, cell_a, spec);
      requireMatchesBuilder(cells, fresh_c, n_c);
    }
  }
}

TEST_CASE("tiny skewed cell with subnormal determinant matches brute force "
          "pair count",
          "[nlist][triclinic][subnormal]") {
  setThreads("1");
  // side^3 ~ 1.00051e-321 is nonzero subnormal, where an unscaled cofactor
  // inverse loses precision and leaves the pair unfolded at 5.00185e-108 >
  // cutoff instead of folding it to 4.99985e-108 <= cutoff.
  const double side = 1.00017e-107;
  const double tilt = 1.0e-111;
  const double cell[9] = {side, 0.0, 0.0, tilt, side, 0.0, 0.0, 0.0, side};
  const double raw_det = (cell[0] * cell[4]) * cell[8];
  REQUIRE(std::fpclassify(raw_det) == FP_SUBNORMAL);

  const double cutoff = 5.0e-108;
  const std::vector<double> pos = {
      0.0, 0.0, 0.0, 5.00185e-108, 0.0, 0.0,
  };
  for (const auto &periodic : {std::array<bool, 3>{true, true, true},
                               std::array<bool, 3>{true, true, false}}) {
    const auto ref = bruteAllImages(pos, cell, cutoff, periodic);
    REQUIRE(ref.size() == 1);
    REQUIRE(std::abs(std::sqrt(ref.at({0, 1})) - 4.99985e-108) < 1.0e-120);
    for (const auto mode :
         {rgpot::nlist::Mode::Stream, rgpot::nlist::Mode::Stored,
          rgpot::nlist::Mode::Auto}) {
      rgpot::nlist::Spec spec;
      spec.cutoff = cutoff;
      spec.skin = 0.0;
      spec.periodic = periodic;
      spec.image = rgpot::nlist::Image::Round;
      spec.mode = mode;
      rgpot::nlist::Neighbours cells;
      cells.update(pos.data(), pos.size() / 3, cell, spec);
      const auto got = walkedPairs(cells, pos.size() / 3, cutoff);
      REQUIRE(got.size() == ref.size());
      REQUIRE(got.count({0, 1}) == 1);
      REQUIRE(std::abs(std::sqrt(got.at({0, 1})) - 4.99985e-108) < 1.0e-120);
    }
  }

  const double sc = 2.814e-108;
  const double deep_cell[9] = {sc, 0.0, 0.0, 0.1 * sc, sc, 0.0, 0.0, 0.0, sc};
  REQUIRE(std::fpclassify((deep_cell[0] * deep_cell[4]) * deep_cell[8]) ==
          FP_SUBNORMAL);
  const double deep_cut = 0.50 * sc;
  const std::vector<double> deep_pos = {0.0, 0.0, 0.0, 0.51 * sc, 0.0, 0.0};
  const auto deep_ref = bruteAllImages(deep_pos, deep_cell, deep_cut);
  REQUIRE(deep_ref.size() == 1);
  for (const auto mode :
       {rgpot::nlist::Mode::Stream, rgpot::nlist::Mode::Stored,
        rgpot::nlist::Mode::Auto}) {
    rgpot::nlist::Spec spec;
    spec.cutoff = deep_cut;
    spec.skin = 0.0;
    spec.periodic = {true, true, true};
    spec.image = rgpot::nlist::Image::Round;
    spec.mode = mode;
    rgpot::nlist::Neighbours cells;
    cells.update(deep_pos.data(), deep_pos.size() / 3, deep_cell, spec);
    REQUIRE(walkedPairs(cells, deep_pos.size() / 3, deep_cut).size() ==
            deep_ref.size());
  }
}

namespace {

PairMap walkedCellTeamPairs(const rgpot::nlist::Neighbours &cells,
                            std::size_t n, double cutoff, int nthreads) {
  (void)n;
  const double cut2 = cutoff * cutoff;
  std::vector<PairMap> per_slice(static_cast<std::size_t>(nthreads));
  cells.forCellTeam(true, nthreads,
                    [&](int slice, std::int32_t i, std::int32_t j, double,
                        double, double, double r2) {
                      if (r2 <= cut2) {
                        const int lo = std::min(i, j);
                        const int hi = std::max(i, j);
                        auto &dst = per_slice[static_cast<std::size_t>(slice)];
                        REQUIRE(dst.find({lo, hi}) == dst.end());
                        dst[{lo, hi}] = r2;
                      }
                    });
  PairMap out;
  for (const auto &part : per_slice) {
    for (const auto &item : part) {
      REQUIRE(out.find(item.first) == out.end());
      out.emplace(item.first, item.second);
    }
  }
  return out;
}

PairMap walkedRowTeamPairs(const rgpot::nlist::Neighbours &cells, double cutoff,
                           int nthreads) {
  const double cut2 = cutoff * cutoff;
  std::vector<PairMap> per_slice(static_cast<std::size_t>(nthreads));
  cells.forRowTeam(nthreads, [&](int slice, std::int32_t i, std::int32_t j,
                                 double, double, double, double r2) {
    if (r2 <= cut2) {
      const int lo = std::min(i, j);
      const int hi = std::max(i, j);
      per_slice[static_cast<std::size_t>(slice)][{lo, hi}] = r2;
    }
  });
  PairMap out;
  for (const auto &part : per_slice) {
    for (const auto &item : part) {
      out.emplace(item.first, item.second);
    }
  }
  return out;
}

std::vector<double> translateCoords(const std::vector<double> &base,
                                    const std::array<double, 3> &shift) {
  std::vector<double> out = base;
  for (std::size_t a = 0; a < out.size() / 3; ++a) {
    out[3 * a] += shift[0];
    out[3 * a + 1] += shift[1];
    out[3 * a + 2] += shift[2];
  }
  return out;
}

std::array<double, 3> latticePlusDelta(const double cell[9], double m0,
                                       double m1, double m2,
                                       const std::array<double, 3> &delta) {
  return {
      m0 * cell[0] + m1 * cell[3] + m2 * cell[6] + delta[0],
      m0 * cell[1] + m1 * cell[4] + m2 * cell[7] + delta[1],
      m0 * cell[2] + m1 * cell[5] + m2 * cell[8] + delta[2],
  };
}

} // namespace

TEST_CASE("skewed-cell large translations match brute force on serial and "
          "OpenMP paths",
          "[nlist][triclinic][translation]") {
  // 1. Multi-atom skewed cell translated by 0, 1e6, 1e9, and near-lattice
  // multiples across periodic, mixed, and open boundaries.
  {
    const double cell[9] = {10.0, 0.0, 0.0, 7.3, 10.1, 0.0, 2.7, -3.1, 9.9};
    const rgpot::nlist::MinimumImage mi(cell, {true, true, true});
    const auto &inv = mi.inverse();
    const double dn0 = std::hypot(inv[0], std::hypot(inv[3], inv[6]));
    const double cutoff = (1.0 / 9.0 - 1e-13) / dn0;

    // 4x4x2 skewed grid with paired partners within cutoff (and periodic face
    // pairs) so every boundary condition has pairs across bin boundaries.
    std::vector<double> base;
    base.reserve(68 * 3);
    int idx = 0;
    for (int ix = 0; ix < 4; ++ix) {
      for (int iy = 0; iy < 4; ++iy) {
        for (int iz = 0; iz < 2; ++iz) {
          const double f0 = (ix + 0.12) / 4.0 + 0.02 * std::sin(1.3 * idx);
          const double f1 = (iy + 0.15) / 4.0 + 0.02 * std::cos(1.7 * idx);
          const double f2 = (iz + 0.19) / 2.0 + 0.02 * std::sin(2.1 * idx);
          double p[3];
          cellPoint(cell, f0, f1, f2, p);
          base.push_back(p[0]);
          base.push_back(p[1]);
          base.push_back(p[2]);
          const double sep = cutoff * ((idx % 4 == 0) ? 0.995 : 0.75);
          base.push_back(p[0] + (inv[0] / dn0) * sep);
          base.push_back(p[1] + (inv[3] / dn0) * sep);
          base.push_back(p[2] + (inv[6] / dn0) * sep);
          ++idx;
        }
      }
    }
    {
      double p0[3];
      double p1[3];
      cellPoint(cell, 0.01, 0.5, 0.5, p0);
      cellPoint(cell, 0.99, 0.5, 0.5, p1);
      base.insert(base.end(), {p0[0], p0[1], p0[2], p1[0], p1[1], p1[2]});
    }

    const std::vector<std::array<double, 3>> offsets = {
        {0.0, 0.0, 0.0},
        {1.0e6, -0.7e6, 0.5e6},
        {1.0e9, 1.13e9, -0.71e9},
        latticePlusDelta(cell, 100000.0, -80000.0, 60000.0,
                         {0.17, -0.23, 0.31}),
        latticePlusDelta(cell, 1.0e8, 5.0e7, -3.0e7, {0.11, 0.19, -0.07}),
    };

    for (const auto &periodic : {std::array<bool, 3>{true, true, true},
                                 std::array<bool, 3>{true, true, false},
                                 std::array<bool, 3>{false, false, false}}) {
      for (const auto &offset : offsets) {
        const auto pos = translateCoords(base, offset);
        const std::size_t n = pos.size() / 3;
        const auto ref = bruteAllImages(pos, cell, cutoff, periodic);
        REQUIRE_FALSE(ref.empty());
        for (const auto mode :
             {rgpot::nlist::Mode::Stream, rgpot::nlist::Mode::Stored,
              rgpot::nlist::Mode::Auto}) {
          rgpot::nlist::Spec spec;
          spec.cutoff = cutoff;
          spec.skin = 0.0;
          spec.periodic = periodic;
          spec.image = rgpot::nlist::Image::Round;
          spec.mode = mode;

          setThreads("1");
          rgpot::nlist::Neighbours serial_nb;
          serial_nb.update(pos.data(), n, cell, spec);
          requireSamePairs(walkedPairs(serial_nb, n, cutoff), ref);

          setThreads("4");
          rgpot::nlist::Neighbours omp_nb;
          omp_nb.update(pos.data(), n, cell, spec);
          requireSamePairs(walkedPairs(omp_nb, n, cutoff), ref);
          requireSamePairs(walkedCellTeamPairs(omp_nb, n, cutoff, 4), ref);
          requireSamePairs(walkedRowTeamPairs(omp_nb, cutoff, 4), ref);
        }
      }
    }
  }

  // 2. Boundary-straddling pair constructed directly at large coordinates so
  // the pair separation stays within cutoff across 1e6, 1e9, 1e12, and a
  // near-lattice-vector shift.
  {
    const double cell[9] = {10.0, 0.0, 0.0, 7.3, 10.1, 0.0, 2.7, -3.1, 9.9};
    const rgpot::nlist::MinimumImage mi(cell, {true, true, true});
    const auto &inv = mi.inverse();
    const double dn0 = std::hypot(inv[0], std::hypot(inv[3], inv[6]));
    const double cutoff = (1.0 / 9.0 - 1e-13) / dn0;
    const double step = cutoff * (1.0 - 1e-10);
    const std::array<double, 3> lattice_near =
        latticePlusDelta(cell, 1.0e8, -7.0e7, 4.0e7, {0.13, -0.19, 0.29});
    const std::vector<std::array<double, 3>> origins = {
        {1.0e6, -0.5e6, 0.3e6},
        {1.0e9, 1.13e9, -0.71e9},
        {0.83e12, -0.41e12, 0.67e12},
        lattice_near,
    };
    for (const auto &orig : origins) {
      for (int k = 0; k < 9; ++k) {
        const double x0 = orig[0] + (static_cast<double>(k) / 9.0) * cell[0];
        const double y0 = orig[1];
        const double z0 = orig[2];
        const std::vector<double> pos = {
            x0,
            y0,
            z0,
            x0 + (inv[0] / dn0) * step,
            y0 + (inv[3] / dn0) * step,
            z0 + (inv[6] / dn0) * step,
        };
        const auto ref = bruteAllImages(pos, cell, cutoff);
        if (ref.empty()) {
          continue;
        }
        for (const auto mode :
             {rgpot::nlist::Mode::Stream, rgpot::nlist::Mode::Stored}) {
          rgpot::nlist::Spec spec;
          spec.cutoff = cutoff;
          spec.skin = 0.0;
          spec.periodic = {true, true, true};
          spec.image = rgpot::nlist::Image::Round;
          spec.mode = mode;

          setThreads("1");
          rgpot::nlist::Neighbours serial_nb;
          serial_nb.update(pos.data(), 2, cell, spec);
          requireSamePairs(walkedPairs(serial_nb, 2, cutoff), ref);

          setThreads("4");
          rgpot::nlist::Neighbours omp_nb;
          omp_nb.update(pos.data(), 2, cell, spec);
          requireSamePairs(walkedCellTeamPairs(omp_nb, 2, cutoff, 4), ref);
          requireSamePairs(walkedRowTeamPairs(omp_nb, cutoff, 4), ref);
        }
      }
    }
  }

  // 3. Large system (n >= kTeamMinAtoms) exercising buildStored's OpenMP
  // gather path. The serial walk, the threaded walk, forCellTeam, and
  // forRowTeam are each compared with the reference under 1e6, 1e9, and
  // near-lattice-vector translations.
  {
    const double L = 42.0;
    const double cell[9] = {L,   0.0,      0.0,       0.18 * L, L,
                            0.0, 0.09 * L, -0.14 * L, L};
    const double cutoff = 3.0;
    const std::size_t n = static_cast<std::size_t>(rgpot::nlist::kTeamMinAtoms);
    std::vector<double> base;
    base.reserve(n * 3);
    const int gx = 16;
    const int gy = 16;
    const int gz = 8;
    const double basis[4][3] = {
        {0.0, 0.0, 0.0}, {0.0, 0.5, 0.5}, {0.5, 0.0, 0.5}, {0.5, 0.5, 0.0}};
    std::size_t idx = 0;
    for (int ix = 0; ix < gx && idx < n; ++ix) {
      for (int iy = 0; iy < gy && idx < n; ++iy) {
        for (int iz = 0; iz < gz && idx < n; ++iz) {
          for (const auto &b : basis) {
            if (idx >= n) {
              break;
            }
            const double f0 =
                (ix + b[0]) / gx + 0.002 * std::sin(1.1 * idx + 0.3);
            const double f1 =
                (iy + b[1]) / gy + 0.002 * std::cos(1.7 * idx + 0.5);
            const double f2 =
                (iz + b[2]) / gz + 0.002 * std::sin(2.3 * idx + 0.9);
            double p[3];
            cellPoint(cell, f0, f1, f2, p);
            base.push_back(p[0]);
            base.push_back(p[1]);
            base.push_back(p[2]);
            ++idx;
          }
        }
      }
    }
    REQUIRE(base.size() == n * 3);

    using PairVec = std::vector<std::pair<std::int32_t, std::int32_t>>;
    auto collect_sorted = [&](const rgpot::nlist::Neighbours &nb,
                              bool use_team) {
      PairVec out;
      if (!use_team) {
        nb.forHalf(0, static_cast<std::int64_t>(n),
                   [&](std::int32_t i, std::int32_t j, double, double, double,
                       double r2) {
                     if (r2 <= cutoff * cutoff) {
                       out.emplace_back(std::min(i, j), std::max(i, j));
                     }
                   });
      } else {
        std::vector<PairVec> slices(4);
        nb.forCellTeam(true, 4,
                       [&](int s, std::int32_t i, std::int32_t j, double,
                           double, double, double r2) {
                         if (r2 <= cutoff * cutoff) {
                           slices[static_cast<std::size_t>(s)].emplace_back(
                               std::min(i, j), std::max(i, j));
                         }
                       });
        for (const auto &part : slices) {
          out.insert(out.end(), part.begin(), part.end());
        }
      }
      std::sort(out.begin(), out.end());
      return out;
    };
    auto collect_rows = [&](const rgpot::nlist::Neighbours &nb) {
      std::vector<PairVec> slices(4);
      nb.forRowTeam(4, [&](int s, std::int32_t i, std::int32_t j, double,
                           double, double, double r2) {
        if (r2 <= cutoff * cutoff) {
          slices[static_cast<std::size_t>(s)].emplace_back(std::min(i, j),
                                                           std::max(i, j));
        }
      });
      PairVec out;
      for (const auto &part : slices) {
        out.insert(out.end(), part.begin(), part.end());
      }
      std::sort(out.begin(), out.end());
      out.erase(std::unique(out.begin(), out.end()), out.end());
      return out;
    };

    const std::vector<std::array<double, 3>> big_offsets = {
        {0.0, 0.0, 0.0},
        {1.0e6, -0.7e6, 0.4e6},
        {1.0e9, 1.2e9, -0.8e9},
        latticePlusDelta(cell, 2.0e7, -1.5e7, 1.0e7, {0.15, -0.22, 0.31}),
    };
    // The oracle folds every pair. On MinGW at -O0 that fold is
    // fma_soft: the hardware body is not inlined, and mingw-w64's
    // fma is not fused, so the instruction is not used. Four
    // translations of 8192 atoms take about 800s and the debug wine
    // job kills the test at 360s. fma_insn takes fma_soft only when
    // __OPTIMIZE__ is undefined, so a GCC or Clang build without it
    // checks the complete rows, partners on both sides, of every
    // 31st atom. 31 is coprime to the 4 * gz atoms of each (ix, iy)
    // column, so the sampled atoms take every basis site and every z
    // layer, and with them every cell face and its periodic images.
    // The stored list is still built at kTeamMinAtoms, and
    // the OpenMP gather, forCellTeam and the half walk still run on
    // every atom. An optimized build checks every row.
#if (defined(__GNUC__) || defined(__clang__)) && !defined(__OPTIMIZE__)
    constexpr std::size_t row_stride = 31;
#else
    constexpr std::size_t row_stride = 1;
#endif
    static_assert(std::gcd(row_stride, std::size_t{4 * gz}) == 1,
                  "oracle rows must cycle through every basis site and layer");
    auto in_sample = [](std::size_t k) { return k % row_stride == 0; };
    auto sampled = [&](const PairVec &pairs) {
      if (row_stride == 1) {
        return pairs;
      }
      PairVec kept;
      for (const auto &pair : pairs) {
        if (in_sample(static_cast<std::size_t>(pair.first)) ||
            in_sample(static_cast<std::size_t>(pair.second))) {
          kept.push_back(pair);
        }
      }
      return kept;
    };
    for (const auto &off : big_offsets) {
      const auto pos = translateCoords(base, off);
      const PairVec brute = sampled(foldedPairsWithin(pos, cell, cutoff));
      REQUIRE_FALSE(brute.empty());

      rgpot::nlist::Spec spec;
      spec.cutoff = cutoff;
      spec.skin = 0.2;
      spec.periodic = {true, true, true};
      spec.image = rgpot::nlist::Image::Round;
      spec.mode = rgpot::nlist::Mode::Stored;

      setThreads("1");
      rgpot::nlist::Neighbours serial_nb;
      serial_nb.update(pos.data(), n, cell, spec);
      REQUIRE_FALSE(serial_nb.streaming());
      const auto serial_pairs = collect_sorted(serial_nb, false);
      REQUIRE(sampled(serial_pairs) == brute);

      setThreads("4");
      rgpot::nlist::Neighbours omp_nb;
      omp_nb.update(pos.data(), n, cell, spec);
      REQUIRE_FALSE(omp_nb.streaming());
      REQUIRE(omp_nb.slots() == serial_nb.slots());
      REQUIRE(collect_sorted(omp_nb, false) == serial_pairs);
      REQUIRE(collect_sorted(omp_nb, true) == serial_pairs);
      REQUIRE(sampled(collect_rows(omp_nb)) == brute);
    }
  }
  setThreads("");
}

TEST_CASE("property sweep over random skewed cells and random translations "
          "matches brute force",
          "[nlist][triclinic][property]") {
  std::mt19937_64 rng(0x5eede41234ULL);
  std::uniform_real_distribution<double> u01(0.0, 1.0);
  std::uniform_real_distribution<double> ulen(5.0, 14.0);
  std::uniform_real_distribution<double> ushear(-0.35, 0.35);

  const std::array<bool, 3> pbc_patterns[] = {
      {true, true, true},
      {true, true, false},
      {true, false, true},
      {false, false, false},
  };
  const double scales[] = {0.0, 1.0e3, 1.0e6, 1.0e9};

  for (int trial = 0; trial < 36; ++trial) {
    const double l0 = ulen(rng);
    const double l1 = ulen(rng);
    const double l2 = ulen(rng);
    const double cell[9] = {
        l0,
        0.0,
        0.0,
        ushear(rng) * l0,
        l1,
        0.0,
        ushear(rng) * l0,
        ushear(rng) * l1,
        l2,
    };
    const auto &periodic = pbc_patterns[trial % 4];
    const rgpot::nlist::MinimumImage mi(cell, {true, true, true});
    const auto &inv = mi.inverse();
    const double dn0 = std::hypot(inv[0], std::hypot(inv[3], inv[6]));
    double cutoff = 1.0 + 2.0 * u01(rng);
    if (trial % 2 == 1) {
      // Tune cutoff just under 1 / k * dual_norm[0] to stress bin boundaries.
      const int kbins = 3 + (trial % 7);
      cutoff = (1.0 / static_cast<double>(kbins) - 1e-12) / dn0;
    }

    const std::size_t n = 24;
    std::vector<double> base;
    base.reserve(n * 3);
    for (std::size_t a = 0; a < n - 2; ++a) {
      double p[3];
      cellPoint(cell, u01(rng) * 1.4 - 0.2, u01(rng) * 1.4 - 0.2,
                u01(rng) * 1.4 - 0.2, p);
      base.push_back(p[0]);
      base.push_back(p[1]);
      base.push_back(p[2]);
    }
    // Add one pair aligned along dual[0] near cutoff to probe boundary binning.
    double anchor[3];
    cellPoint(cell, 0.25, 0.5, 0.5, anchor);
    const double step = cutoff * (1.0 - 1e-9);
    base.push_back(anchor[0]);
    base.push_back(anchor[1]);
    base.push_back(anchor[2]);
    base.push_back(anchor[0] + (inv[0] / dn0) * step);
    base.push_back(anchor[1] + (inv[3] / dn0) * step);
    base.push_back(anchor[2] + (inv[6] / dn0) * step);

    const double sc = scales[trial % 4];
    std::array<double, 3> shift{};
    if (trial % 3 == 0 && sc > 0.0) {
      const double m0 = std::floor(sc / l0) * (u01(rng) - 0.5) * 2.0;
      const double m1 = std::floor(sc / l1) * (u01(rng) - 0.5) * 2.0;
      const double m2 = std::floor(sc / l2) * (u01(rng) - 0.5) * 2.0;
      shift = latticePlusDelta(cell, m0, m1, m2,
                               {0.5 * (u01(rng) - 0.5), 0.5 * (u01(rng) - 0.5),
                                0.5 * (u01(rng) - 0.5)});
    } else {
      shift = {sc * (2.0 * u01(rng) - 1.0), sc * (2.0 * u01(rng) - 1.0),
               sc * (2.0 * u01(rng) - 1.0)};
    }
    const auto pos = translateCoords(base, shift);
    const auto ref = bruteAllImages(pos, cell, cutoff, periodic);

    INFO("trial=" << trial << " scale=" << sc << " cutoff=" << cutoff);
    for (const auto mode :
         {rgpot::nlist::Mode::Stream, rgpot::nlist::Mode::Stored,
          rgpot::nlist::Mode::Auto}) {
      rgpot::nlist::Spec spec;
      spec.cutoff = cutoff;
      spec.skin = 0.0;
      spec.periodic = periodic;
      spec.image = rgpot::nlist::Image::Round;
      spec.mode = mode;

      setThreads("1");
      rgpot::nlist::Neighbours serial_nb;
      serial_nb.update(pos.data(), n, cell, spec);
      requireSamePairs(walkedPairs(serial_nb, n, cutoff), ref);

      setThreads("4");
      rgpot::nlist::Neighbours omp_nb;
      omp_nb.update(pos.data(), n, cell, spec);
      requireSamePairs(walkedPairs(omp_nb, n, cutoff), ref);
      requireSamePairs(walkedCellTeamPairs(omp_nb, n, cutoff, 4), ref);
      requireSamePairs(walkedRowTeamPairs(omp_nb, cutoff, 4), ref);
    }
  }
  setThreads("");
}

TEST_CASE(
    "Neighbours generation id advances on construction, rebuild, copy and move",
    "[nlist][generation]") {
  const double a = 3.6;
  const double side = 3 * a;
  const double box[9] = {side, 0, 0, 0, side, 0, 0, 0, side};
  auto pos = fcc(3, a);
  const std::size_t n = pos.size() / 3;
  rgpot::nlist::Spec spec;
  spec.cutoff = 5.0;
  spec.skin = 1.0;
  spec.image = rgpot::nlist::Image::Round;
  spec.mode = rgpot::nlist::Mode::Stored;

  rgpot::nlist::Neighbours first;
  const auto g_ctor = first.generation();
  REQUIRE(g_ctor > 0);

  first.update(pos.data(), n, box, spec);
  const auto g_build1 = first.generation();
  REQUIRE(g_build1 > g_ctor);

  // Within-skin reuse preserves the generation id.
  for (double &x : pos) {
    x += 0.05;
  }
  first.update(pos.data(), n, box, spec);
  REQUIRE(first.reused());
  REQUIRE(first.generation() == g_build1);

  // Past-skin rebuild assigns a new generation id.
  pos[0] += 1.0;
  first.update(pos.data(), n, box, spec);
  REQUIRE_FALSE(first.reused());
  const auto g_build2 = first.generation();
  REQUIRE(g_build2 > g_build1);

  // Copy construction and copy assignment assign fresh generation ids.
  rgpot::nlist::Neighbours copy_ctor(first);
  const auto g_copy_ctor = copy_ctor.generation();
  REQUIRE(g_copy_ctor > g_build2);

  rgpot::nlist::Neighbours copy_assign;
  const auto g_before_copy_assign = copy_assign.generation();
  copy_assign = first;
  const auto g_copy_assign = copy_assign.generation();
  REQUIRE(g_copy_assign > g_before_copy_assign);
  REQUIRE(g_copy_assign != first.generation());

  // Move construction and move assignment assign fresh generation ids to both
  // destination and moved-from instances.
  rgpot::nlist::Neighbours move_ctor(std::move(copy_ctor));
  const auto g_move_ctor = move_ctor.generation();
  REQUIRE(g_move_ctor > g_copy_assign);
  REQUIRE(copy_ctor.generation() != g_copy_ctor);
  REQUIRE(copy_ctor.generation() != g_move_ctor);

  rgpot::nlist::Neighbours move_assign;
  move_assign = std::move(copy_assign);
  REQUIRE(move_assign.generation() > g_move_ctor);
  REQUIRE(copy_assign.generation() != g_copy_assign);
  REQUIRE(copy_assign.generation() != move_assign.generation());
}

TEST_CASE("fastTiles stencil cache invalidates when a streaming Neighbours "
          "reuses a destroyed address",
          "[nlist][generation]") {
  const double a = 3.6;
  const double side = 6 * a;
  const double box[9] = {side, 0, 0, 0, side, 0, 0, 0, side};
  const auto pos1 = fcc(6, a);
  const std::size_t n = pos1.size() / 3;
  // Displace atom 0 by 0.2 A in x so pos2 has distinct pair distances while
  // keeping the same grid dimensions (nx_, ny_, nz_) and search radius.
  auto pos2 = pos1;
  pos2[0] += 0.2;

  rgpot::nlist::Spec spec;
  spec.cutoff = 4.5;
  spec.skin = 0.0;
  spec.image = rgpot::nlist::Image::Round;
  spec.mode = rgpot::nlist::Mode::Stream;

  auto totalR2 = [&](rgpot::nlist::Neighbours &nb) {
    double sum = 0.0;
    nb.forHalf(0, static_cast<std::int64_t>(n),
               [&](std::int32_t, std::int32_t, double, double, double,
                   double r2) { sum += r2; });
    return sum;
  };

  double want1 = 0.0;
  {
    rgpot::nlist::Neighbours ref1;
    ref1.update(pos1.data(), n, box, spec);
    want1 = totalR2(ref1);
  }
  double want2 = 0.0;
  {
    rgpot::nlist::Neighbours ref2;
    ref2.update(pos2.data(), n, box, spec);
    want2 = totalR2(ref2);
  }
  REQUIRE(std::abs(want2 - want1) > 1e-3);

  // Use a single coordinate buffer and in-place std::optional<Neighbours> so
  // both `this` and `xyz_` are identical across the two instances, and step 2
  // on the second instance has `reused() == true` so `reused_ || memcmp(...)`
  // is true without comparing `cache.xyz`.
  std::vector<double> xyz_buf = pos1;
  std::optional<rgpot::nlist::Neighbours> opt;
  opt.emplace();
  const void *addr1 = &(*opt);
  opt->update(xyz_buf.data(), n, box, spec);
  REQUIRE(totalR2(*opt) == want1);
  opt.reset();

  // Reconstruct in place at the exact same address with pos2 in xyz_buf.
  xyz_buf = pos2;
  opt.emplace();
  REQUIRE(&(*opt) == addr1);
  // First update builds bins on pos2 (without calling forHalf yet, so fastTiles
  // cache still holds instance 1's tile). Second update with identical xyz_buf
  // sets reused_ = true.
  opt->update(xyz_buf.data(), n, box, spec);
  REQUIRE_FALSE(opt->reused());
  opt->update(xyz_buf.data(), n, box, spec);
  REQUIRE(opt->reused());

  const double got2 = totalR2(*opt);
  REQUIRE(got2 == want2);
}

TEST_CASE("fractional binning rejects a non-finite coordinate",
          "[nlist][fractional]") {
  const double a = 3.6;
  const double side = 3 * a;
  const double box[9] = {side, 0, 0, 0.2 * side, side, 0,
                         0.1 * side, 0.15 * side, side};
  auto pos = fcc(3, a);
  pos[0] = std::numeric_limits<double>::quiet_NaN();
  rgpot::nlist::Spec spec;
  spec.cutoff = 4.0;
  spec.skin = 0.0;
  spec.image = rgpot::nlist::Image::Round;
  spec.mode = rgpot::nlist::Mode::Stream;
  rgpot::nlist::Neighbours cells;
  REQUIRE_THROWS_WITH(
      cells.update(pos.data(), pos.size() / 3, box, spec),
      "fractional coordinate must be finite");
}

TEST_CASE("a fully periodic general cell without a reciprocal basis is not "
          "binned in Cartesian coordinates",
          "[nlist][fractional]") {
  // c = a + b, so the volume is zero, while every diagonal entry is
  // positive and the cell is sheared. That is the condition that used
  // to leave fractional binning and continue in Cartesian coordinates.
  const double box[9] = {2, 0, 1, 0, 2, 1, 2, 2, 2};
  const double m0 = box[4] * box[8] - box[5] * box[7];
  const double m1 = box[3] * box[8] - box[5] * box[6];
  const double m2 = box[3] * box[7] - box[4] * box[6];
  const double det = box[0] * m0 - box[1] * m1 + box[2] * m2;
  REQUIRE(det == 0.0);
  REQUIRE(box[0] > 0.0);
  REQUIRE(box[4] > 0.0);
  REQUIRE(box[8] > 0.0);
  auto pos = fcc(2, 1.0);
  rgpot::nlist::Spec spec;
  spec.cutoff = 1.5;
  spec.skin = 0.0;
  spec.image = rgpot::nlist::Image::Round;
  spec.mode = rgpot::nlist::Mode::Stream;
  spec.periodic = {true, true, true};
  rgpot::nlist::Neighbours cells;
  REQUIRE_THROWS_WITH(
      cells.update(pos.data(), pos.size() / 3, box, spec),
      "periodic cell must be nonsingular");

  // An open axis, and an orthogonal cell, stay on Cartesian binning.
  spec.periodic = {true, true, false};
  const double open_box[9] = {4, 0, 0.4, 0.3, 4, 0, 0.2, 0.5, 4};
  REQUIRE_NOTHROW(cells.update(pos.data(), pos.size() / 3, open_box, spec));

  spec.periodic = {true, true, true};
  const double ortho[9] = {4, 0, 0, 0, 4, 0, 0, 0, 4};
  rgpot::nlist::Neighbours ortho_cells;
  REQUIRE_NOTHROW(
      ortho_cells.update(pos.data(), pos.size() / 3, ortho, spec));
  REQUIRE(ortho_cells.streaming());
}

TEST_CASE("skewed cells with zero diagonal entries do not form diagonal "
          "reciprocals",
          "[nlist][fractional][singular]") {
  const double pos[6] = {0.2, 0.2, 0.2, 3.9, 0.2, 0.2};
  rgpot::nlist::Spec spec;
  spec.cutoff = 0.5;
  spec.mode = rgpot::nlist::Mode::Stream;
  spec.periodic = {true, true, true};

  // This is a nonsingular permutation of an orthorhombic basis. Its first two
  // diagonal entries are zero, so diagonal reciprocals are not cell inverses.
  const double skewed[9] = {0, 4, 0, 4, 0, 0, 0, 0, 4};
  std::feclearexcept(FE_DIVBYZERO);
  rgpot::nlist::Neighbours cells;
  REQUIRE_NOTHROW(cells.update(pos, 2, skewed, spec));
  CHECK((std::fetestexcept(FE_DIVBYZERO) & FE_DIVBYZERO) == 0);
  std::size_t pairs = 0;
  cells.forHalf(0, 2,
                [&](std::int32_t, std::int32_t, double, double, double,
                    double r2) { pairs += r2 <= spec.cutoff * spec.cutoff; });
  CHECK(pairs == 1);

  // Repeating one row removes the reciprocal basis and takes the established
  // singular-cell error path before any diagonal reciprocal can be formed.
  const double degenerate[9] = {0, 4, 0, 0, 4, 0, 0, 0, 4};
  std::feclearexcept(FE_DIVBYZERO);
  rgpot::nlist::Neighbours rejected;
  REQUIRE_THROWS_WITH(rejected.update(pos, 2, degenerate, spec),
                      "periodic cell must be nonsingular");
  CHECK((std::fetestexcept(FE_DIVBYZERO) & FE_DIVBYZERO) == 0);
}

namespace {

struct HalfPair {
  std::int32_t i;
  std::int32_t j;
  double r2;
};

std::vector<HalfPair> halfPairsWithin(const rgpot::nlist::Neighbours &cells, std::size_t n,
                                      double cutoff) {
  std::vector<HalfPair> pairs;
  cells.forHalf(0, static_cast<std::int64_t>(n),
                [&](std::int32_t i, std::int32_t j, double, double, double, double r2) {
                  if (r2 <= cutoff * cutoff) {
                    pairs.push_back({i, j, r2});
                  }
                });
  std::sort(pairs.begin(), pairs.end(), [](const HalfPair &x, const HalfPair &y) {
    return x.i != y.i ? x.i < y.i : x.j < y.j;
  });
  return pairs;
}

bool samePairs(const std::vector<HalfPair> &got, const std::vector<HalfPair> &want) {
  if (got.size() != want.size()) {
    return false;
  }
  for (std::size_t p = 0; p < got.size(); ++p) {
    if (got[p].i != want[p].i || got[p].j != want[p].j || got[p].r2 != want[p].r2) {
      return false;
    }
  }
  return true;
}

} // namespace

TEST_CASE("a failed update leaves nothing a later update can reuse",
          "[nlist][generation][throw]") {
  const double a = 3.6;
  const double side = 3 * a;
  const double box[9] = {side, 0, 0, 0.2 * side, side, 0, 0.1 * side, 0.15 * side, side};
  // c = a + b, so this sheared cell has no reciprocal basis.
  const double flat[9] = {side, 0, 0.5 * side, 0, side, 0.5 * side, side, side, side};
  const auto pos = fcc(3, a);
  const std::size_t n = pos.size() / 3;
  auto bad = pos;
  bad[0] = std::numeric_limits<double>::quiet_NaN();
  const double cutoff = 4.0;

  for (const auto mode : {rgpot::nlist::Mode::Stored, rgpot::nlist::Mode::Stream}) {
    rgpot::nlist::Spec spec;
    spec.cutoff = cutoff;
    spec.skin = mode == rgpot::nlist::Mode::Stored ? 0.5 : 0.0;
    spec.image = rgpot::nlist::Image::Round;
    spec.mode = mode;
    INFO("mode " << static_cast<int>(mode));

    rgpot::nlist::Neighbours fresh;
    fresh.update(pos.data(), n, box, spec);
    const auto want = halfPairsWithin(fresh, n, cutoff);
    REQUIRE_FALSE(want.empty());

    SECTION("a non-finite coordinate") {
      // A stored list measures the move through MinimumImage first, and
      // that is where the coordinate is refused. A stream, and an empty
      // object in either mode, bins it.
      const char *binned = "fractional coordinate must be finite";
      const char *refused = mode == rgpot::nlist::Mode::Stored
                                ? "pair displacement must be finite"
                                : binned;
      rgpot::nlist::Neighbours empty;
      REQUIRE_THROWS_WITH(empty.update(bad.data(), n, box, spec), binned);
      CHECK(empty.slots() == 0);
      CHECK_FALSE(empty.hasGeneration());
      CHECK_FALSE(empty.reused());
      REQUIRE_THROWS_WITH(empty.update(bad.data(), n, box, spec), binned);

      rgpot::nlist::Neighbours cells;
      cells.update(pos.data(), n, box, spec);
      REQUIRE(samePairs(halfPairsWithin(cells, n, cutoff), want));
      const auto built = cells.generation();
      REQUIRE_THROWS_WITH(cells.update(bad.data(), n, box, spec), refused);
      CHECK(cells.generation() == built);
      CHECK(samePairs(halfPairsWithin(cells, n, cutoff), want));
      // A repeated bad update still throws instead of reusing failed input.
      REQUIRE_THROWS_WITH(cells.update(bad.data(), n, box, spec), refused);
      cells.update(pos.data(), n, box, spec);
      CHECK(samePairs(halfPairsWithin(cells, n, cutoff), want));
    }

    SECTION("a cell without a reciprocal basis") {
      const char *refused = "periodic cell must be nonsingular";
      rgpot::nlist::Neighbours empty;
      REQUIRE_THROWS_WITH(empty.update(pos.data(), n, flat, spec), refused);
      CHECK(empty.slots() == 0);
      CHECK_FALSE(empty.hasGeneration());
      REQUIRE_THROWS_WITH(empty.update(pos.data(), n, flat, spec), refused);

      rgpot::nlist::Neighbours cells;
      cells.update(pos.data(), n, box, spec);
      const auto built = cells.generation();
      REQUIRE_THROWS_WITH(cells.update(pos.data(), n, flat, spec), refused);
      CHECK(cells.generation() == built);
      // The same call again must report the same error, not reuse the
      // failed call's cell or coordinates.
      REQUIRE_THROWS_WITH(cells.update(pos.data(), n, flat, spec), refused);
      cells.update(pos.data(), n, box, spec);
      CHECK(samePairs(halfPairsWithin(cells, n, cutoff), want));
    }
  }
}

namespace {

/// Runs `call` with allocation `fail_at` on this thread, counted from 0,
/// throwing std::bad_alloc. True when the call reached that allocation.
template <typename Call>
bool failsAtAllocation(std::int64_t fail_at, Call &&call) {
  allocationsBeforeFailure = fail_at;
  try {
    call();
  } catch (const std::bad_alloc &) {
    allocationsBeforeFailure = -1;
    return true;
  }
  allocationsBeforeFailure = -1;
  return false;
}

} // namespace

TEST_CASE("an allocation failure in an update leaves no list to reuse",
          "[nlist][generation][throw][allocation]") {
  setThreads("1");
  const double a = 3.6;
  const double side = 4 * a;
  const double ortho[9] = {side, 0, 0, 0, side, 0, 0, 0, side};
  const double skewed[9] = {side,       0,           0,   0.2 * side, side,
                            0,          0.1 * side, 0.15 * side, side};
  const auto pos = fcc(4, a);
  const std::size_t n = pos.size() / 3;
  // Atom 0 moves by a small step and is wrapped back through the x face,
  // which a stored list keeps.
  auto wrapped = pos;
  wrapped[0] += side + 0.05;

  struct Step {
    const char *name;
    const double *box;
    rgpot::nlist::Mode mode;
    double cutoff_after;
    const std::vector<double> *after;
  };
  const std::vector<Step> steps = {
      // A spec change on unchanged coordinates: a rebuild, through its
      // generation, its grid and its rows.
      {"orthorhombic stored rebuild", ortho, rgpot::nlist::Mode::Stored, 5.0, &pos},
      {"orthorhombic stream rebuild", ortho, rgpot::nlist::Mode::Stream, 5.0, &pos},
      // The same on a sheared cell.
      {"skewed stored rebuild", skewed, rgpot::nlist::Mode::Stored, 5.0, &pos},
      {"skewed stream rebuild", skewed, rgpot::nlist::Mode::Stream, 5.0, &pos},
      // A reuse of a stored list after a wrap. It keeps the rows and has no
      // bins to redo, so it allocates nothing.
      {"orthorhombic wrapped reuse", ortho, rgpot::nlist::Mode::Stored, 4.0, &wrapped},
      {"skewed wrapped reuse", skewed, rgpot::nlist::Mode::Stored, 4.0, &wrapped},
  };

  std::int64_t total_injected = 0;
  for (const Step &step : steps) {
    INFO(step.name);
    rgpot::nlist::Spec before;
    before.cutoff = 4.0;
    before.skin = step.mode == rgpot::nlist::Mode::Stored ? 0.5 : 0.0;
    before.image = rgpot::nlist::Image::Round;
    before.mode = step.mode;
    rgpot::nlist::Spec after = before;
    after.cutoff = step.cutoff_after;
    const std::vector<double> &next = *step.after;

    rgpot::nlist::Neighbours fresh_before;
    fresh_before.update(pos.data(), n, step.box, before);
    const auto want_before = halfPairsWithin(fresh_before, n, before.cutoff);
    rgpot::nlist::Neighbours fresh_after;
    fresh_after.update(next.data(), n, step.box, after);
    const auto want_after = halfPairsWithin(fresh_after, n, after.cutoff);
    REQUIRE_FALSE(want_before.empty());
    REQUIRE_FALSE(want_after.empty());

    std::int64_t injected = 0;
    for (std::int64_t k = 0;; ++k) {
      INFO("allocation " << k);
      rgpot::nlist::Neighbours cells;
      cells.update(pos.data(), n, step.box, before);
      const auto built = cells.generation();
      if (!failsAtAllocation(k, [&] { cells.update(next.data(), n, step.box, after); })) {
        CHECK(samePairs(halfPairsWithin(cells, n, after.cutoff), want_after));
        break;
      }
      ++injected;
      // Either the update changed nothing, or it left an empty object
      // with no generation that nothing keyed on the old one can match.
      if (cells.hasGeneration()) {
        CHECK(cells.generation() == built);
        CHECK_FALSE(cells.reused());
        CHECK(samePairs(halfPairsWithin(cells, n, before.cutoff), want_before));
      } else {
        CHECK(cells.slots() == 0);
        CHECK(cells.offsets().empty());
        CHECK_FALSE(cells.reused());
        CHECK(halfPairsWithin(cells, 0, before.cutoff).empty());
      }
      cells.update(next.data(), n, step.box, after);
      const auto got = halfPairsWithin(cells, n, after.cutoff);
      CHECK(got.size() == want_after.size());
      CHECK(samePairs(got, want_after));
      if (step.cutoff_after != before.cutoff) {
        CHECK_FALSE(cells.reused());
        CHECK(cells.generation() != built);
      }
    }
#if defined(__linux__)
    // The harness fails the allocations librgpot makes. Those of the
    // linkcell library are made by its own allocator and are not reached.
    if (step.after == &wrapped) {
      CHECK(injected == 0);
    } else {
      CHECK(injected > 0);
    }
#endif
    total_injected += injected;
  }
  setThreads("");
  if (total_injected == 0) {
    SKIP("operator new is not replaced inside librgpot on this platform");
  }
}

TEST_CASE("fractional bins kept from a shorter search are not reused for a "
          "longer one",
          "[nlist][fractional][cache]") {
  setThreads("1");
  const double a = 3.6;
  const double side = 5 * a;
  const double box[9] = {side,       0,           0,   0.2 * side, side,
                         0,          0.1 * side, 0.15 * side, side};
  const auto first = fcc(5, a);
  auto second = first;
  second[0] += 0.3;
  const std::size_t n = first.size() / 3;

  for (const auto mode : {rgpot::nlist::Mode::Stream, rgpot::nlist::Mode::Stored}) {
    INFO("mode " << static_cast<int>(mode));
    rgpot::nlist::Spec short_spec;
    short_spec.cutoff = 2.6;
    short_spec.skin = 0.0;
    short_spec.image = rgpot::nlist::Image::Round;
    short_spec.mode = mode;
    rgpot::nlist::Spec long_spec = short_spec;
    long_spec.cutoff = 5.5;

    rgpot::nlist::Neighbours fresh;
    fresh.update(first.data(), n, box, long_spec);
    const auto want = halfPairsWithin(fresh, n, long_spec.cutoff);
    REQUIRE_FALSE(want.empty());

    rgpot::nlist::Neighbours cells;
    cells.update(first.data(), n, box, short_spec);
    cells.update(second.data(), n, box, long_spec);
    cells.update(first.data(), n, box, long_spec);
    CHECK_FALSE(cells.reused());
    const auto got = halfPairsWithin(cells, n, long_spec.cutoff);
    CHECK(got.size() == want.size());
    CHECK(samePairs(got, want));
  }
  setThreads("");
}

TEST_CASE("Neighbours copy assignment changes the generation only with the "
          "state",
          "[nlist][generation][copy]") {
  setThreads("1");
  const double a = 3.6;
  const double side = 3 * a;
  const double box[9] = {side, 0, 0, 0, side, 0, 0, 0, side};
  const auto pos = fcc(3, a);
  const auto other_pos = fcc(2, a);
  const std::size_t n = pos.size() / 3;
  const std::size_t other_n = other_pos.size() / 3;
  rgpot::nlist::Spec spec;
  spec.cutoff = 4.0;
  spec.skin = 0.5;
  spec.image = rgpot::nlist::Image::Round;
  spec.mode = rgpot::nlist::Mode::Stored;

  rgpot::nlist::Neighbours source;
  source.update(pos.data(), n, box, spec);
  const auto want = halfPairsWithin(source, n, spec.cutoff);
  rgpot::nlist::Neighbours target;
  target.update(other_pos.data(), other_n, box, spec);
  const auto target_pairs = halfPairsWithin(target, other_n, spec.cutoff);
  REQUIRE_FALSE(target_pairs.empty());

  std::int64_t injected = 0;
  for (std::int64_t k = 0;; ++k) {
    INFO("allocation " << k);
    const auto before = target.generation();
    if (!failsAtAllocation(k, [&] { target = source; })) {
      break;
    }
    ++injected;
    CHECK(target.generation() == before);
    CHECK(samePairs(halfPairsWithin(target, other_n, spec.cutoff), target_pairs));
  }

  const auto source_gen = source.generation();
  const auto assigned = target.generation();
  CHECK(assigned != source_gen);
  CHECK(samePairs(halfPairsWithin(target, n, spec.cutoff), want));
  CHECK(target.slots() == source.slots());
  CHECK(source.generation() == source_gen);
  // The copied list is reused like the source's.
  target.update(pos.data(), n, box, spec);
  CHECK(target.reused());
  CHECK(target.generation() == assigned);

  // Self-assignment keeps the list under a new generation.
  auto &self = target;
  target = self;
  CHECK(target.generation() != assigned);
  CHECK(samePairs(halfPairsWithin(target, n, spec.cutoff), want));

  setThreads("");
  if (injected == 0) {
    SKIP("operator new is not replaced inside librgpot on this platform");
  }
}

TEST_CASE("a moved-from Neighbours is empty and builds again",
          "[nlist][generation][move]") {
  const double a = 3.6;
  const double side = 3 * a;
  const double box[9] = {side, 0, 0, 0, side, 0, 0, 0, side};
  const auto pos = fcc(3, a);
  const std::size_t n = pos.size() / 3;
  const double cutoff = 4.0;

  for (const auto mode : {rgpot::nlist::Mode::Stored, rgpot::nlist::Mode::Stream}) {
    rgpot::nlist::Spec spec;
    spec.cutoff = cutoff;
    spec.skin = mode == rgpot::nlist::Mode::Stored ? 0.5 : 0.0;
    spec.image = rgpot::nlist::Image::Round;
    spec.mode = mode;
    INFO("mode " << static_cast<int>(mode));

    rgpot::nlist::Neighbours fresh;
    fresh.update(pos.data(), n, box, spec);
    const auto want = halfPairsWithin(fresh, n, cutoff);
    REQUIRE_FALSE(want.empty());

    auto checkEmptyThenRebuild = [&](rgpot::nlist::Neighbours &from) {
      CHECK(from.slots() == 0);
      CHECK(from.offsets().empty());
      CHECK_FALSE(from.reused());
      CHECK(from.builds() == 0);
      CHECK(halfPairsWithin(from, 0, cutoff).empty());
      from.update(pos.data(), n, box, spec);
      CHECK_FALSE(from.reused());
      CHECK(samePairs(halfPairsWithin(from, n, cutoff), want));
    };

    SECTION("move construction") {
      rgpot::nlist::Neighbours src;
      src.update(pos.data(), n, box, spec);
      rgpot::nlist::Neighbours dst(std::move(src));
      CHECK(samePairs(halfPairsWithin(dst, n, cutoff), want));
      checkEmptyThenRebuild(src);
    }

    SECTION("move assignment") {
      rgpot::nlist::Neighbours src;
      src.update(pos.data(), n, box, spec);
      rgpot::nlist::Neighbours dst;
      dst = std::move(src);
      CHECK(samePairs(halfPairsWithin(dst, n, cutoff), want));
      checkEmptyThenRebuild(src);
    }
  }
}

TEST_CASE("a box too long for an int grid is binned as one cell",
          "[nlist][cells]") {
  // 3e9 cells of edge 1 per axis is past the largest int.
  const double L = 3.0e9;
  const double box[9] = {L, 0, 0, 0, L, 0, 0, 0, L};
  const std::vector<double> pos = {0.0, 0.0, 0.0, 0.6, 0.0, 0.0,
                                   0.0, 0.7, 0.0, L - 0.5, 0.0, 0.0};
  const std::size_t n = pos.size() / 3;
  const double cutoff = 1.0;

  for (const bool periodic : {true, false}) {
    std::vector<HalfPair> want;
    for (std::size_t i = 0; i < n; ++i) {
      for (std::size_t j = i + 1; j < n; ++j) {
        double r2 = 0.0;
        for (std::size_t k = 0; k < 3; ++k) {
          double d = pos[3 * i + k] - pos[3 * j + k];
          if (periodic) {
            d -= L * std::round(d / L);
          }
          r2 += d * d;
        }
        if (r2 <= cutoff * cutoff) {
          want.push_back({static_cast<std::int32_t>(i), static_cast<std::int32_t>(j), r2});
        }
      }
    }
    REQUIRE(want.size() == (periodic ? 5U : 3U));

    for (const auto mode : {rgpot::nlist::Mode::Stored, rgpot::nlist::Mode::Stream}) {
      rgpot::nlist::Spec spec;
      spec.cutoff = cutoff;
      spec.skin = 0.0;
      spec.image = rgpot::nlist::Image::Round;
      spec.mode = mode;
      spec.periodic = {periodic, periodic, periodic};
      INFO("periodic " << periodic << " mode " << static_cast<int>(mode));
      rgpot::nlist::Neighbours cells;
      REQUIRE_NOTHROW(cells.update(pos.data(), n, box, spec));
      const auto got = halfPairsWithin(cells, n, cutoff);
      REQUIRE(got.size() == want.size());
      for (std::size_t p = 0; p < got.size(); ++p) {
        CHECK(got[p].i == want[p].i);
        CHECK(got[p].j == want[p].j);
        CHECK(got[p].r2 == Catch::Approx(want[p].r2).epsilon(1e-12));
      }
    }
  }
}

namespace rgpot::nlist {

struct NeighboursTestAccess {
  static std::uint64_t setCounter(std::uint64_t value) noexcept {
    return Neighbours::exchangeGenerationCounter(value);
  }
  static std::uint64_t nextGeneration() {
    return Neighbours::nextGeneration();
  }
};

} // namespace rgpot::nlist

namespace {

class GenerationCounterGuard {
public:
  explicit GenerationCounterGuard(std::uint64_t seeded) noexcept
      : saved_(rgpot::nlist::NeighboursTestAccess::setCounter(seeded)) {}
  GenerationCounterGuard(const GenerationCounterGuard &) = delete;
  GenerationCounterGuard &operator=(const GenerationCounterGuard &) = delete;
  ~GenerationCounterGuard() {
    (void)rgpot::nlist::NeighboursTestAccess::setCounter(saved_);
  }

private:
  std::uint64_t saved_;
};

} // namespace

TEST_CASE("Neighbours is nothrow default-constructible and refuses generation "
          "counter wraparound",
          "[nlist][generation]") {
  STATIC_REQUIRE(std::is_nothrow_default_constructible_v<rgpot::nlist::Neighbours>);
  STATIC_REQUIRE(std::is_nothrow_move_constructible_v<rgpot::nlist::Neighbours>);
  STATIC_REQUIRE(std::is_nothrow_move_assignable_v<rgpot::nlist::Neighbours>);

  constexpr std::uint64_t umax = std::numeric_limits<std::uint64_t>::max();
  const char *exhausted = "Neighbours: generation counter exhausted";

  SECTION("single-threaded exhaustion never produces 0") {
    GenerationCounterGuard guard(umax - 2);

    const double a = 3.6;
    const double side = 3 * a;
    const double box[9] = {side, 0, 0, 0, side, 0, 0, 0, side};
    auto pos = fcc(3, a);
    const std::size_t n = pos.size() / 3;
    rgpot::nlist::Spec spec;
    spec.cutoff = 4.0;
    spec.skin = 0.5;
    spec.image = rgpot::nlist::Image::Round;
    spec.mode = rgpot::nlist::Mode::Stored;

    rgpot::nlist::Neighbours first;
    const auto g1 = first.generation();
    REQUIRE(g1 == umax - 1);
    REQUIRE(g1 != 0);

    rgpot::nlist::Neighbours built;
    REQUIRE_NOTHROW(built.update(pos.data(), n, box, spec));
    const auto g2 = built.generation();
    REQUIRE(g2 == umax);
    REQUIRE(g2 != 0);

    // Within-skin reuse keeps the already-assigned umax generation without
    // advancing the exhausted counter.
    for (double &x : pos) {
      x += 0.05;
    }
    REQUIRE_NOTHROW(built.update(pos.data(), n, box, spec));
    REQUIRE(built.reused());
    REQUIRE(built.generation() == umax);

    // Default construction remains noexcept even when the counter is at umax.
    rgpot::nlist::Neighbours at_limit;
    CHECK_FALSE(at_limit.hasGeneration());
    REQUIRE_THROWS_AS(at_limit.generation(), std::overflow_error);
    REQUIRE_THROWS_WITH(at_limit.generation(), exhausted);
    CHECK_FALSE(at_limit.hasGeneration());

    REQUIRE_THROWS_AS(rgpot::nlist::NeighboursTestAccess::nextGeneration(),
                      std::overflow_error);
    REQUIRE_THROWS_WITH(rgpot::nlist::NeighboursTestAccess::nextGeneration(),
                        exhausted);

    // Copy construction and copy assignment report exhaustion cleanly.
    REQUIRE_THROWS_AS(rgpot::nlist::Neighbours(first), std::overflow_error);
    REQUIRE_THROWS_AS(at_limit = first, std::overflow_error);

    // A rebuild at exhaustion leaves the prior list intact and refuses to
    // fall back to 0; a fresh instance fails without acquiring a generation.
    const auto built_slots = built.slots();
    pos[0] += 2.0;
    REQUIRE_THROWS_AS(built.update(pos.data(), n, box, spec),
                      std::overflow_error);
    CHECK(built.slots() == built_slots);
    CHECK(built.hasGeneration());
    CHECK(built.generation() == umax);

    rgpot::nlist::Neighbours unbuilt;
    REQUIRE_THROWS_AS(unbuilt.update(pos.data(), n, box, spec),
                      std::overflow_error);
    CHECK(unbuilt.slots() == 0);
    CHECK_FALSE(unbuilt.hasGeneration());
    REQUIRE_THROWS_AS(unbuilt.generation(), std::overflow_error);

    // Move construction remains noexcept at exhaustion; subsequent generation
    // queries on both objects report exhaustion rather than returning 0.
    rgpot::nlist::Neighbours moved(std::move(first));
    CHECK_FALSE(moved.hasGeneration());
    CHECK_FALSE(first.hasGeneration());
    REQUIRE_THROWS_AS(moved.generation(), std::overflow_error);
    REQUIRE_THROWS_AS(first.generation(), std::overflow_error);
  }

  SECTION("concurrent allocation across exhaustion is race-free and never "
          "produces 0") {
    constexpr std::size_t kThreads = 8;
    constexpr std::size_t kPerThread = 32;
    constexpr std::uint64_t kRemaining = 64;
    static_assert(kThreads * kPerThread > kRemaining);

    GenerationCounterGuard guard(umax - kRemaining);

    std::atomic<std::size_t> ready{0};
    std::atomic<bool> start{false};
    std::atomic<std::size_t> overflows{0};
    std::atomic<std::size_t> unexpected{0};
    std::atomic<bool> saw_zero{false};
    std::vector<std::vector<std::uint64_t>> thread_ids(kThreads);
    std::vector<std::thread> workers;
    workers.reserve(kThreads);

    for (std::size_t t = 0; t < kThreads; ++t) {
      workers.emplace_back([&, t] {
        thread_ids[t].reserve(kPerThread);
        ready.fetch_add(1, std::memory_order_acq_rel);
        while (!start.load(std::memory_order_acquire)) {
          std::this_thread::yield();
        }
        for (std::size_t k = 0; k < kPerThread; ++k) {
          rgpot::nlist::Neighbours cell;
          try {
            const std::uint64_t g = cell.generation();
            if (g == 0) {
              saw_zero.store(true, std::memory_order_relaxed);
            }
            thread_ids[t].push_back(g);
          } catch (const std::overflow_error &) {
            overflows.fetch_add(1, std::memory_order_relaxed);
          } catch (...) {
            unexpected.fetch_add(1, std::memory_order_relaxed);
          }
        }
      });
    }

    while (ready.load(std::memory_order_acquire) < kThreads) {
      std::this_thread::yield();
    }
    start.store(true, std::memory_order_release);
    for (auto &w : workers) {
      w.join();
    }

    CHECK_FALSE(saw_zero.load());
    CHECK(unexpected.load() == 0);
    CHECK(overflows.load() == kThreads * kPerThread - kRemaining);

    std::vector<std::uint64_t> all;
    for (const auto &vec : thread_ids) {
      all.insert(all.end(), vec.begin(), vec.end());
    }
    REQUIRE(all.size() == kRemaining);
    std::sort(all.begin(), all.end());
    for (std::uint64_t i = 0; i < kRemaining; ++i) {
      CHECK(all[i] == (umax - kRemaining + 1 + i));
    }
  }

  SECTION("concurrent lazy generation() on one const Neighbours assigns once") {
    constexpr std::size_t kThreads = 8;
    const rgpot::nlist::Neighbours shared;
    std::atomic<std::size_t> ready{0};
    std::atomic<bool> start{false};
    std::vector<std::uint64_t> observed(kThreads, 0);
    std::vector<std::thread> workers;
    workers.reserve(kThreads);

    for (std::size_t t = 0; t < kThreads; ++t) {
      workers.emplace_back([&, t] {
        ready.fetch_add(1, std::memory_order_acq_rel);
        while (!start.load(std::memory_order_acquire)) {
          std::this_thread::yield();
        }
        observed[t] = shared.generation();
      });
    }

    while (ready.load(std::memory_order_acquire) < kThreads) {
      std::this_thread::yield();
    }
    start.store(true, std::memory_order_release);
    for (auto &w : workers) {
      w.join();
    }

    REQUIRE(observed[0] > 0);
    for (std::size_t t = 1; t < kThreads; ++t) {
      CHECK(observed[t] == observed[0]);
    }
  }
}

namespace {

/// Each atom's visits in the order forRowHalf makes them: a pair (i, j)
/// visits i with its vector and j with the negated vector.
std::vector<Visits> halfRows(const rgpot::nlist::Neighbours &cells, std::size_t n) {
  std::vector<Visits> rows(n);
  cells.forRowHalf(
      [&](std::int32_t i, std::int32_t j, double dx, double dy, double dz, double r2) {
        into(rows[static_cast<std::size_t>(i)])(i, j, dx, dy, dz, r2);
        into(rows[static_cast<std::size_t>(j)])(j, i, -dx, -dy, -dz, r2);
      });
  return rows;
}

/// The rows of forRowTeam on `nslices` slices.
std::vector<Visits> teamRows(const rgpot::nlist::Neighbours &cells, std::size_t n,
                             int nslices) {
  std::vector<Visits> rows(n);
  cells.forRowTeam(nslices, [&](int, std::int32_t i, std::int32_t j, double dx, double dy,
                                double dz, double r2) {
    into(rows[static_cast<std::size_t>(i)])(i, j, dx, dy, dz, r2);
  });
  return rows;
}

void checkRows(const char *name, const std::vector<double> &pos, const double box[9],
               double cutoff, bool periodic, rgpot::nlist::Image image,
               rgpot::nlist::Mode mode) {
  INFO(name);
  const std::size_t n = pos.size() / 3;
  rgpot::nlist::Spec spec;
  spec.cutoff = cutoff;
  spec.skin = mode == rgpot::nlist::Mode::Stream ? 0.0 : 1.0;
  spec.periodic = {periodic, periodic, periodic};
  spec.image = image;
  spec.mode = mode;
  rgpot::nlist::Neighbours cells;
  cells.update(pos.data(), n, box, spec);
  REQUIRE(cells.streaming() == (mode == rgpot::nlist::Mode::Stream));
  // forRowHalf takes the pairs of forHalf, each with its bits, in its own
  // order.
  Visits first;
  cells.forRowHalf(into(first));
  auto by_pair = halfVisits(cells, n);
  std::sort(first.begin(), first.end());
  std::sort(by_pair.begin(), by_pair.end());
  REQUIRE(first == by_pair);
  const auto half = halfRows(cells, n);
  std::size_t visits = 0;
  for (const auto &row : half) {
    visits += row.size();
  }
  REQUIRE(visits > 10 * n);
  for (const int nslices : {1, 3}) {
    INFO(nslices << " slices");
    REQUIRE(teamRows(cells, n, nslices) == half);
  }
}

} // namespace

TEST_CASE("a row walk takes each atom's partners in the order of forRowHalf",
          "[nlist][stream][rows]") {
  // One thread sums an atom's terms over forRowHalf, a team over the atom's
  // row, and the bits agree only if both take the same terms in the same
  // order. The streams reach each walk of the layer: the 27-cell
  // tiles with cell shifts and with rounded images, the tiles of the cells
  // that hold a pair, the one bin of an open box, and the scattered walk
  // of a sheared cell and of MinimumImage.
  setThreads("1");
  const double a = 4.05;
  const auto jittered = [](std::vector<double> pos, double side) {
    for (std::size_t k = 0; k < pos.size(); ++k) {
      pos[k] += 0.05 * std::sin(1.9 * static_cast<double>(k) + 0.4);
    }
    wrapInto(pos, side);
    return pos;
  };
  using rgpot::nlist::Image;
  using rgpot::nlist::Mode;
  const double six = 6 * a;
  const double six_box[9] = {six, 0, 0, 0, six, 0, 0, 0, six};
  const auto block6 = jittered(fccBlock(6, 6, 6, a), six);
  const double four = 4 * a;
  const double four_box[9] = {four, 0, 0, 0, four, 0, 0, 0, four};
  const auto block4 = jittered(fccBlock(4, 4, 4, a), four);
  checkRows("tiles, cell shifts", block6, six_box, 4.0, true, Image::Round, Mode::Stream);
  checkRows("tiles, rounded images", block4, four_box, 4.0, true, Image::Round, Mode::Stream);
  checkRows("tiles of occupied cells", block6, six_box, 3.0, true, Image::Round,
            Mode::Stream);
  checkRows("tiles, half image", block6, six_box, 4.0, true, Image::Half, Mode::Stream);
  checkRows("one bin of an open box", jitteredCluster(4, 3.9), kFreeBox, 5.0, false,
            Image::Round, Mode::Stream);
  checkRows("MinimumImage", block4, four_box, 4.0, true, Image::General, Mode::Stream);
  const double side = 6 * 3.6;
  const double sheared[9] = {side, 0, 0, 0.08 * side, side, 0, 0.04 * side, -0.06 * side, side};
  const auto tilted = shearedFcc(6, 3.6, sheared);
  checkRows("sheared stream", tilted, sheared, 5.0, true, Image::Round, Mode::Stream);
  checkRows("sheared stored list", tilted, sheared, 5.0, true, Image::Round, Mode::Stored);
  checkRows("stored list", block6, six_box, 4.0, true, Image::Round, Mode::Stored);
  checkRows("unbounded search", jitteredCluster(3, 3.9), kFreeBox, kInf, false, Image::Round,
            Mode::Stream);
}

namespace {

/// The atoms of `pos`, each moved by up to `reach` on every axis, wrapped
/// into [0, side) and put in a fixed shuffled order.
std::vector<double> shuffledAcrossCells(const std::vector<double> &pos, double side,
                                        double reach, std::uint32_t seed) {
  const std::size_t n = pos.size() / 3;
  std::mt19937 gen(seed);
  const auto unit = [&gen] {
    return static_cast<double>(gen()) / static_cast<double>(std::mt19937::max());
  };
  std::vector<double> moved = pos;
  for (double &x : moved) {
    x += reach * (2.0 * unit() - 1.0);
  }
  wrapInto(moved, side);
  std::vector<std::size_t> order(n);
  for (std::size_t k = 0; k < n; ++k) {
    order[k] = k;
  }
  for (std::size_t k = n; k > 1; --k) {
    std::swap(order[k - 1], order[static_cast<std::size_t>(gen()) % k]);
  }
  std::vector<double> out(3 * n);
  for (std::size_t k = 0; k < n; ++k) {
    for (std::size_t c = 0; c < 3; ++c) {
      out[3 * k + c] = moved[3 * order[k] + c];
    }
  }
  return out;
}

/// Each atom's visits in the order forHalf makes them, as in halfRows.
std::vector<Visits> forHalfRows(const rgpot::nlist::Neighbours &cells, std::size_t n) {
  std::vector<Visits> rows(n);
  cells.forHalf(0, static_cast<std::int64_t>(n),
                [&](std::int32_t i, std::int32_t j, double dx, double dy, double dz, double r2) {
                  into(rows[static_cast<std::size_t>(i)])(i, j, dx, dy, dz, r2);
                  into(rows[static_cast<std::size_t>(j)])(j, i, -dx, -dy, -dz, r2);
                });
  return rows;
}

} // namespace

TEST_CASE("a row walk keeps the order of forRowHalf on shuffled atoms that cross cells",
          "[nlist][stream][rows]") {
  // A lattice in index order puts the atoms of a bin next to each other,
  // so the order of the bins and that of the indices agree. Shuffled, and
  // moved across the faces of their cells, they do not. A row is in index
  // order whatever the bins hold.
  setThreads("1");
  const double a = 4.05;
  const double six = 6 * a;
  const double six_box[9] = {six, 0, 0, 0, six, 0, 0, 0, six};
  const auto block6 = shuffledAcrossCells(fccBlock(6, 6, 6, a), six, 0.3, 178);
  const double four = 4 * a;
  const double four_box[9] = {four, 0, 0, 0, four, 0, 0, 0, four};
  const auto block4 = shuffledAcrossCells(fccBlock(4, 4, 4, a), four, 0.3, 179);
  using rgpot::nlist::Image;
  using rgpot::nlist::Mode;
  checkRows("shuffled tiles, cell shifts", block6, six_box, 4.0, true, Image::Round,
            Mode::Stream);
  checkRows("shuffled tiles, rounded images", block4, four_box, 4.0, true, Image::Round,
            Mode::Stream);
  checkRows("shuffled tiles, half image", block6, six_box, 4.0, true, Image::Half,
            Mode::Stream);
  checkRows("shuffled MinimumImage", block4, four_box, 4.0, true, Image::General,
            Mode::Stream);
  checkRows("shuffled stored list", block6, six_box, 4.0, true, Image::Round, Mode::Stored);

  // forHalf reaches each atom from its partners in index order, which is
  // the order of its row, so the two walks agree on a stream as well.
  rgpot::nlist::Spec spec;
  spec.cutoff = 4.0;
  spec.skin = 0.0;
  spec.periodic = {true, true, true};
  spec.image = Image::Round;
  spec.mode = Mode::Stream;
  rgpot::nlist::Neighbours cells;
  const std::size_t n = block6.size() / 3;
  cells.update(block6.data(), n, six_box, spec);
  REQUIRE(cells.streaming());
  CHECK(forHalfRows(cells, n) == teamRows(cells, n, 3));
}

namespace {

/// The stored rows of `cells` against their definition: atom `i` lists
/// every `j` whose own distance is at most the search radius, in index
/// order. The energy and the forces of a pair function that does not go
/// to zero at the radius are summed both ways, so a pair on the wrong side
/// of the radius shows there too.
void checkStoredRows(const std::vector<double> &pos, const double *cell,
                     const rgpot::nlist::Spec &spec) {
  rgpot::nlist::Neighbours cells;
  const std::size_t n = pos.size() / 3;
  cells.update(pos.data(), n, cell, spec);
  REQUIRE(cells.mode() == rgpot::nlist::Mode::Stored);
  const double search2 = (spec.cutoff + spec.skin) * (spec.cutoff + spec.skin);

  std::vector<std::int32_t> off(1, 0);
  std::vector<std::vector<std::int32_t>> rows(n);
  double energy = 0.0;
  std::vector<double> force(3 * n, 0.0);
  auto add = [](double &e, std::vector<double> &f, std::int32_t i, std::int32_t j,
                const double (&d)[3], double r2) {
    e += 1.0 / r2;
    for (std::size_t c = 0; c < 3; ++c) {
      f[3 * static_cast<std::size_t>(i) + c] += 2.0 * d[c] / (r2 * r2);
      f[3 * static_cast<std::size_t>(j) + c] -= 2.0 * d[c] / (r2 * r2);
    }
  };
  for (std::size_t i = 0; i < n; ++i) {
    for (std::size_t j = i + 1; j < n; ++j) {
      double d[3];
      double r2 = 0.0;
      const auto a = static_cast<std::int32_t>(i);
      const auto b = static_cast<std::int32_t>(j);
      cells.pairGeometry(a, b, d[0], d[1], d[2], r2);
      if (r2 <= search2) {
        rows[i].push_back(b);
        rows[j].push_back(a);
        add(energy, force, a, b, d, r2);
      }
    }
  }
  std::vector<std::int32_t> nbr;
  for (auto &row : rows) {
    std::sort(row.begin(), row.end());
    nbr.insert(nbr.end(), row.begin(), row.end());
    off.push_back(static_cast<std::int32_t>(nbr.size()));
  }
  REQUIRE(!nbr.empty());
  REQUIRE(cells.offsets() == off);
  REQUIRE(cells.neighbours() == nbr);

  double walked = 0.0;
  std::vector<double> pull(3 * n, 0.0);
  cells.forHalf(0, static_cast<std::int64_t>(n),
                [&](std::int32_t i, std::int32_t j, double dx, double dy, double dz, double r2) {
                  add(walked, pull, i, j, {dx, dy, dz}, r2);
                });
  REQUIRE(bits(walked) == bits(energy));
  REQUIRE(pull == force);
}

} // namespace

TEST_CASE("a stored list keeps exactly the pairs its own distance puts inside the search",
          "[nlist][boundary]") {
  using rgpot::nlist::Image;
  setThreads("1");
  // Whole shells of an fcc lattice lie on the search radius, and atoms
  // carried off by whole cells land on either side of it in the last bits.
  const double a = 3.6;
  const double side = 4 * a;
  const auto lattice = fcc(4, a);
  const double cube[9] = {side, 0, 0, 0, side, 0, 0, 0, side};
  const double sheared[9] = {side, 0, 0, a, side, 0, -a, a, side};
  auto carry = [&](const double *cell) {
    auto pos = lattice;
    for (std::size_t k = 0; k < pos.size(); ++k) {
      for (std::size_t v = 0; v < 3; ++v) {
        pos[k] += cell[3 * v + k % 3] * static_cast<double>(static_cast<int>((k / 3 + 2 * v) % 7) - 3);
      }
    }
    return pos;
  };
  const auto carried = carry(cube);
  const auto carried_sheared = carry(sheared);
  const double none = 0.0;
  const double inf = std::numeric_limits<double>::infinity();
  // The second and the fourth shell, and half the cell.
  for (const double shell : {a, a * std::sqrt(2.0), 0.5 * side}) {
    for (const double cutoff : {std::nextafter(shell, none), shell, std::nextafter(shell, inf)}) {
      for (const auto &periodic :
           {std::array<bool, 3>{true, true, true}, std::array<bool, 3>{true, true, false},
            std::array<bool, 3>{false, true, false}}) {
        INFO("cutoff " << cutoff << " open axes " << !periodic[0] << !periodic[1] << !periodic[2]);
        rgpot::nlist::Spec spec;
        spec.cutoff = cutoff;
        spec.mode = rgpot::nlist::Mode::Stored;
        spec.periodic = periodic;
        for (const auto image : {Image::Round, Image::Half, Image::General}) {
          spec.image = image;
          checkStoredRows(lattice, cube, spec);
          checkStoredRows(carried, cube, spec);
        }
        checkStoredRows(lattice, sheared, spec);
        checkStoredRows(carried_sheared, sheared, spec);
      }
    }
  }

  // A cell shorter than twice the search on one side, where a partner is
  // met through more than one image.
  const auto slab = fccBlock(2, 4, 4, a);
  const double thin[9] = {2 * a, 0, 0, 0, side, 0, 0, 0, side};
  rgpot::nlist::Spec spec;
  spec.cutoff = a * std::sqrt(2.0);
  spec.mode = rgpot::nlist::Mode::Stored;
  for (const auto image : {Image::Round, Image::Half, Image::General}) {
    spec.image = image;
    checkStoredRows(slab, thin, spec);
  }

  // Enough atoms for a team, which reads each row on its own.
  const auto many = fcc(13, a);
  const double wide = 13 * a;
  const double large[9] = {wide, 0, 0, 0, wide, 0, 0, 0, wide};
  spec.image = Image::Round;
  spec.cutoff = a;
  for (const char *threads : {"1", "4"}) {
    setThreads(threads);
    checkStoredRows(many, large, spec);
  }
  setThreads("");
}

TEST_CASE("a stored list of a nearly right-angled cell keeps no pair outside the search",
          "[nlist][boundary]") {
  // The search radius is the nearest shell of the unsheared crystal. The shear
  // moves part of that shell out, and a distance that ignores it misses that.
  const double a = 3.6;
  const double tilt = 3.0e-11;
  for (const int cells : {4, 13}) {
    const double side = cells * a;
    const double cell[9] = {side, tilt, tilt, tilt, side, tilt, tilt, tilt, side};
    auto pos = fcc(cells, a);
    for (std::size_t k = 0; k < pos.size(); k += 3) {
      const double f[3] = {pos[k] / side, pos[k + 1] / side, pos[k + 2] / side};
      for (std::size_t c = 0; c < 3; ++c) {
        pos[k + c] = f[0] * cell[c] + f[1] * cell[3 + c] + f[2] * cell[6 + c];
      }
    }
    rgpot::nlist::Spec spec;
    spec.cutoff = a * std::sqrt(0.5);
    spec.mode = rgpot::nlist::Mode::Stored;
    // The larger crystal has enough atoms for a team.
    for (const char *threads : {"1", "4"}) {
      setThreads(threads);
      INFO("cells " << cells << " threads " << threads);
      checkStoredRows(pos, cell, spec);
    }
  }
  setThreads("");
}

TEST_CASE("a stored list outlives a box whose images stay out of reach",
          "[nlist][skin]") {
  using rgpot::nlist::Image;
  using rgpot::nlist::Mode;
  setThreads("1");
  const double a = 3.6;
  const double side = 4 * a;
  auto pos = fcc(4, a);
  for (std::size_t k = 0; k < pos.size(); ++k) {
    pos[k] += 0.05 * std::sin(1.7 * static_cast<double>(k));
  }
  const std::size_t n = pos.size() / 3;
  rgpot::nlist::Spec spec;
  spec.cutoff = 5.0;
  spec.skin = 1.0;

  // The next update of `warm`, against a list built for it alone.
  auto check = [&](rgpot::nlist::Neighbours &warm, const std::array<double, 9> &box,
                   bool reused) {
    const auto builds = warm.builds();
    const auto generation = warm.hasGeneration() ? warm.generation() : 0;
    warm.update(pos.data(), n, box.data(), spec);
    REQUIRE(warm.reused() == reused);
    REQUIRE(warm.builds() == builds + (reused || spec.mode == Mode::Stream ? 0 : 1));
    REQUIRE((warm.generation() == generation) == reused);
    rgpot::nlist::Neighbours fresh;
    fresh.update(pos.data(), n, box.data(), spec);
    const Walks got = walk(warm, n, spec.cutoff);
    const Walks want = walk(fresh, n, spec.cutoff);
    REQUIRE(!want.half.empty());
    REQUIRE(got.half == want.half);
    REQUIRE(got.team == want.team);
    REQUIRE(got.atom == want.atom);
  };
  auto jiggle = [&](double by) {
    for (std::size_t k = 0; k < pos.size(); ++k) {
      pos[k] += by * std::cos(0.9 * static_cast<double>(k));
    }
  };
  auto cube = [](double x, double y, double z) {
    return std::array<double, 9>{x, 0, 0, 0, y, 0, 0, 0, z};
  };
  const auto start = pos;

  for (const auto image : {Image::Round, Image::Half, Image::General}) {
    pos = start;
    spec.image = image;
    spec.mode = Mode::Stored;

    // An open axis takes any length, alone or with a small move.
    spec.periodic = {true, true, false};
    rgpot::nlist::Neighbours slab;
    check(slab, cube(side, side, side), false);
    check(slab, cube(side, side, 3 * side), true);
    check(slab, cube(side, side, 0.5 * side), true);
    jiggle(0.1);
    check(slab, cube(side, side, 2 * side), true);
    // A periodic edge that images cross does not.
    check(slab, cube(1.01 * side, side, 2 * side), false);
    check(slab, cube(1.01 * side, side, side), true);
    jiggle(0.6);
    check(slab, cube(1.01 * side, side, 2 * side), false);

    // Every axis periodic, in a box padded around the atoms.
    spec.periodic = {true, true, true};
    rgpot::nlist::Neighbours cluster;
    const double pad = side + 12.0;
    check(cluster, cube(pad, pad, pad), false);
    check(cluster, cube(pad + 0.3, pad - 0.2, pad + 7.0), true);
    jiggle(0.1);
    check(cluster, cube(pad, pad + 1.0, pad), true);
    // An image comes inside the search, and then leaves it again. A list
    // that holds pairs through an image serves the longer box too.
    check(cluster, cube(pad, pad, side + 1.5), false);
    check(cluster, cube(pad, pad, pad), true);
    check(cluster, cube(pad, pad, side + 1.5), false);
    // An atom carried off by a cell of the new box has not moved.
    check(cluster, cube(pad, pad, pad), true);
    pos[0] += pad;
    check(cluster, cube(pad, pad, pad), true);
    pos[0] -= pad;

    // A stream reads the bins of the old box only for the same atoms.
    spec.mode = Mode::Stream;
    rgpot::nlist::Neighbours stream;
    check(stream, cube(pad, pad, pad), false);
    check(stream, cube(pad, pad, pad + 2.0), true);
    jiggle(0.1);
    check(stream, cube(pad, pad, pad), false);
  }

  // A sheared slab: the open vector may take any direction.
  pos = start;
  spec.image = Image::Round;
  spec.mode = Mode::Stored;
  spec.periodic = {true, true, false};
  rgpot::nlist::Neighbours sheared;
  check(sheared, {side, 0, 0, a, side, 0, 0, 0, side}, false);
  check(sheared, {side, 0, 0, a, side, 0, 0, 0, 4 * side}, true);
  check(sheared, {side, 0, 0, a, side, 0, a, -a, 2 * side}, true);
  check(sheared, {side, 0, 0, 2 * a, side, 0, a, -a, 2 * side}, false);
  // A box the search refuses leaves the list as it was.
  const std::array<double, 9> flat{side, 0, 0, 2 * a, side, 0, 0, 0, 0};
  REQUIRE_THROWS_AS(sheared.update(pos.data(), n, flat.data(), spec), std::invalid_argument);
  check(sheared, {side, 0, 0, 2 * a, side, 0, a, -a, 2 * side}, true);
  setThreads("");
}
