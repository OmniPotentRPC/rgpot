// MIT License
// Copyright 2023--present rgpot developers
//
// The image sums of MultiImage.hpp on orthogonal cells, against a sum over
// every pair and every shift. The cells lie on both sides of the switch from
// the bins of ImageBins.hpp to the linkcell row grid.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <random>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>

#include <catch2/catch_all.hpp>

#include "hide_beside.hpp"
#include "rgpot/nlist/Linkcell.hpp"
#include "rgpot/nlist/MultiImage.hpp"

namespace {

using rgpot::nlist::visitHalfImages;
using rgpot::nlist::visitInclusiveHalfImages;
using Axes = std::array<bool, 3>;

constexpr double kCutoff = 5.0;
constexpr Axes kPeriodic{true, true, true};

struct Image {
  int i;
  int j;
  double dx;
  double dy;
  double dz;
  double r2;
};

struct Case {
  std::string name;
  std::array<double, 3> edges; ///< In units of the cutoff.
  std::size_t atoms;
  double filled; ///< Part of each edge the atoms are spread over.
  bool grid;     ///< The row grid is expected.
  Axes axes = kPeriodic;
};

/// Sites drawn in the filled part of the cell, some of them then moved out of
/// the cell by whole edges when `moved` is set.
std::vector<double> sites(const Case &c, bool moved) {
  std::mt19937_64 rng(11);
  std::uniform_real_distribution<double> unit(0.0, 1.0);
  std::vector<double> pos;
  for (std::size_t a = 0; a < c.atoms; ++a) {
    for (std::size_t q = 0; q < 3; ++q) {
      const double edge = c.edges[q] * kCutoff;
      double x = c.filled * edge * unit(rng);
      if (moved && c.axes[q] && a % 7 == q) {
        x += edge * (static_cast<double>(a % 5) - 2.0);
      }
      pos.push_back(x);
    }
  }
  return pos;
}

/// Each `j > i` with every image, and each atom with half of its own.
std::vector<Image> everyImage(const std::vector<double> &pos,
                              const std::array<double, 9> &box,
                              const Axes &axes, bool inclusive) {
  std::vector<Image> all;
  const int n = static_cast<int>(pos.size() / 3);
  for (int i = 0; i < n; ++i) {
    for (int j = i; j < n; ++j) {
      int low[3];
      int high[3];
      double d[3];
      for (int q = 0; q < 3; ++q) {
        const auto axis = static_cast<std::size_t>(q);
        d[q] = pos[static_cast<std::size_t>(3 * i + q)] -
               pos[static_cast<std::size_t>(3 * j + q)];
        const double edge = box[4 * axis];
        low[q] = axes[axis]
                     ? static_cast<int>(std::floor((d[q] - kCutoff) / edge)) - 1
                     : 0;
        high[q] = axes[axis]
                      ? static_cast<int>(std::ceil((d[q] + kCutoff) / edge)) + 1
                      : 0;
      }
      for (int h = low[0]; h <= high[0]; ++h) {
        for (int k = low[1]; k <= high[1]; ++k) {
          for (int l = low[2]; l <= high[2]; ++l) {
            if (i == j && !rgpot::nlist::detail::keepSelfShift(h, k, l)) {
              continue;
            }
            const double dx = d[0] - h * box[0];
            const double dy = d[1] - k * box[4];
            const double dz = d[2] - l * box[8];
            const double r2 = dx * dx + dy * dy + dz * dz;
            if (inclusive ? r2 <= kCutoff * kCutoff : r2 < kCutoff * kCutoff) {
              all.push_back({i, j, dx, dy, dz, r2});
            }
          }
        }
      }
    }
  }
  return all;
}

void requireSame(std::vector<Image> got, std::vector<Image> want) {
  // The sums add in the order of the pairs, so that order is part of it.
  REQUIRE(std::is_sorted(got.begin(), got.end(),
                         [](const Image &a, const Image &b) {
                           return std::tie(a.i, a.j) < std::tie(b.i, b.j);
                         }));
  // An atom's own images come as one of each opposite two, and the bins and
  // the grid need not keep the same one.
  for (std::vector<Image> *list : {&got, &want}) {
    for (Image &a : *list) {
      const double zero = 0.0;
      if (a.i == a.j &&
          std::tie(a.dx, a.dy, a.dz) < std::tie(zero, zero, zero)) {
        a.dx = -a.dx;
        a.dy = -a.dy;
        a.dz = -a.dz;
      }
    }
  }
  const auto byPlace = [](const Image &a, const Image &b) {
    return std::tie(a.i, a.j, a.dx, a.dy, a.dz) <
           std::tie(b.i, b.j, b.dx, b.dy, b.dz);
  };
  std::sort(got.begin(), got.end(), byPlace);
  std::sort(want.begin(), want.end(), byPlace);
  REQUIRE(got.size() == want.size());
  const bool same = std::equal(
      got.begin(), got.end(), want.begin(), [](const Image &a, const Image &b) {
        return std::tie(a.i, a.j, a.dx, a.dy, a.dz, a.r2) ==
               std::tie(b.i, b.j, b.dx, b.dy, b.dz, b.r2);
      });
  REQUIRE(same);
}

std::array<double, 9> boxOf(const Case &c) {
  return {c.edges[0] * kCutoff, 0, 0, 0, c.edges[1] * kCutoff, 0, 0, 0,
          c.edges[2] * kCutoff};
}

bool gridPays(const Case &c, const std::vector<double> &pos) {
  int extent[3];
  for (std::size_t q = 0; q < 3; ++q) {
    extent[q] = c.axes[q] ? static_cast<int>(std::ceil(1.0 / c.edges[q])) : 0;
  }
  return rgpot::nlist::detail::rowGridPays(pos.data(), c.atoms, boxOf(c).data(),
                                           extent, kCutoff);
}

const std::vector<Case> &cases() {
  static const std::vector<Case> all{
      {"a cube shorter than the cutoff", {0.7, 0.7, 0.7}, 12, 1.0, false},
      {"a cube below twice the cutoff", {1.8, 1.8, 1.8}, 60, 1.0, false},
      {"a cube above twice the cutoff", {2.3, 2.3, 2.3}, 80, 1.0, true},
      {"a cube of several cutoffs", {5.5, 5.5, 5.5}, 160, 1.0, true},
      {"one short edge", {0.6, 4.5, 4.5}, 90, 1.0, true},
      {"two short edges", {0.6, 0.8, 9.0}, 60, 1.0, false},
      {"two short edges and a long one", {0.6, 0.8, 30.0}, 90, 1.0, true},
      {"a dense cluster in a wide box", {8.0, 8.0, 8.0}, 60, 0.12, false},
      {"a wide cluster in a wider box", {12.0, 12.0, 12.0}, 160, 0.4, true},
      {"few atoms", {6.0, 6.0, 6.0}, 5, 1.0, false},
      {"a nearly empty cell", {40.0, 40.0, 40.0}, 20, 1.0, false},
      {"a thin film with an open axis",
       {4.0, 4.0, 1.0},
       80,
       1.0,
       true,
       {true, true, false}},
      {"a wire with two open axes",
       {0.7, 1.0, 1.0},
       20,
       1.0,
       false,
       {true, false, false}},
  };
  return all;
}

} // namespace

TEST_CASE("Image sums of orthogonal cells match every pair and shift",
          "[nlist][images]") {
  for (const Case &c : cases()) {
    for (const bool moved : {false, true}) {
      CAPTURE(c.name, moved);
      const std::vector<double> pos = sites(c, moved);
      const std::array<double, 9> box = boxOf(c);
      std::vector<Image> got;
      const auto keep = [&](int i, int j, double dx, double dy, double dz,
                            double r2) {
        got.push_back({i, j, dx, dy, dz, r2});
      };
      visitHalfImages(pos.data(), c.atoms, box.data(), c.axes, kCutoff, keep);
      requireSame(got, everyImage(pos, box, c.axes, false));
      if (c.axes == kPeriodic) {
        got.clear();
        visitInclusiveHalfImages(pos.data(), c.atoms, box.data(), kCutoff,
                                 "test", nullptr, keep);
        requireSame(got, everyImage(pos, box, c.axes, true));
      }
    }
  }
}

TEST_CASE("The row grid is used where a pair has few images",
          "[nlist][images]") {
  for (const Case &c : cases()) {
    CAPTURE(c.name);
    REQUIRE(gridPays(c, sites(c, false)) == c.grid);
  }
}

TEST_CASE("A pair on the cutoff of a large cell is kept only when asked",
          "[nlist][images]") {
  // A cubic lattice of spacing 2.5 has whole shells at exactly 5.
  const Case c{"lattice", {4.0, 4.0, 4.0}, 512, 1.0, true};
  std::vector<double> pos;
  for (int a = 0; a < 512; ++a) {
    pos.insert(pos.end(), {2.5 * (a / 64), 2.5 * (a / 8 % 8), 2.5 * (a % 8)});
  }
  REQUIRE(gridPays(c, pos));
  const std::array<double, 9> box = boxOf(c);
  std::size_t strict = 0;
  std::size_t closed = 0;
  std::size_t onCutoff = 0;
  visitHalfImages(pos.data(), 512, box.data(), kPeriodic, kCutoff,
                  [&](int, int, double, double, double, double) { ++strict; });
  visitInclusiveHalfImages(pos.data(), 512, box.data(), kCutoff, "test",
                           nullptr,
                           [&](int, int, double, double, double, double r2) {
                             ++closed;
                             onCutoff += r2 == kCutoff * kCutoff ? 1 : 0;
                           });
  // 26 sites are closer than two spacings and 6 sit at two spacings.
  REQUIRE(strict == 512 * 26 / 2);
  REQUIRE(onCutoff == 512 * 6 / 2);
  REQUIRE(closed == strict + onCutoff);
}

TEST_CASE("A coincident pair of a large cell is reported", "[nlist][images]") {
  const Case c{"cube", {4.0, 4.0, 4.0}, 100, 1.0, true};
  std::vector<double> pos = sites(c, false);
  std::copy_n(pos.begin(), 3, pos.begin() + 150);
  pos[150] += c.edges[0] * kCutoff;
  // The moved copy must be an exact image, so its shift is undone exactly.
  pos[0] = pos[150] - c.edges[0] * kCutoff;
  REQUIRE(gridPays(c, pos));
  const std::array<double, 9> box = boxOf(c);
  const auto nothing = [](int, int, double, double, double, double) {};
  REQUIRE_THROWS_AS(visitInclusiveHalfImages(pos.data(), c.atoms, box.data(),
                                             kCutoff, "test", "coincident",
                                             nothing),
                    std::domain_error);
  REQUIRE_NOTHROW(visitInclusiveHalfImages(pos.data(), c.atoms, box.data(),
                                           kCutoff, "test", nullptr, nothing));
}

// Runs with RGPOT_LINKCELL_LIBRARY naming a file that does not exist.
TEST_CASE("A large orthogonal cell needs no linkcell library", "[missing]") {
  const std::string beside = rgpot::test::besideLibraryName("linkcell");
  [[maybe_unused]] const rgpot::test::HideBeside hidden(beside.c_str());
  const Case c{"cube", {5.5, 5.5, 5.5}, 160, 1.0, true};
  const std::vector<double> pos = sites(c, false);
  REQUIRE(gridPays(c, pos));
  const std::array<double, 9> box = boxOf(c);
  std::vector<Image> got;
  visitHalfImages(pos.data(), c.atoms, box.data(), kPeriodic, kCutoff,
                  [&](int i, int j, double dx, double dy, double dz,
                      double r2) { got.push_back({i, j, dx, dy, dz, r2}); });
  requireSame(got, everyImage(pos, box, kPeriodic, false));
  REQUIRE_FALSE(rgpot::nlist::linkcellLoaded());
}
