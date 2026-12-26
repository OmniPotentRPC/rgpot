// MIT License
// Copyright 2023--present rgpot developers
//
// One lattice written in many cells. A cell with b + 17 a in place of b is
// thin between its faces, and its lists, energies, forces and stresses are
// those of the short vectors all the same, at the same cost.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <random>
#include <set>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>

#include <catch2/catch_all.hpp>

#include "ImageSums.hpp"
#include "rgpot/Born/BornPot.hpp"
#include "rgpot/Buckingham/BuckinghamPot.hpp"
#include "rgpot/D2Pot/D2Pot.hpp"
#include "rgpot/EAM/EAMPot.hpp"
#include "rgpot/EMT/EMTPot.hpp"
#include "rgpot/LennardJones/LJPot.hpp"
#include "rgpot/MEAM/MEAMPot.hpp"
#include "rgpot/Mie/MiePot.hpp"
#include "rgpot/Morse/MorsePot.hpp"
#include "rgpot/StillingerWeber/SWSi.hpp"
#include "rgpot/SuttonChen/SuttonChenPot.hpp"
#include "rgpot/SuttonChen/SuttonChenScales.hpp"
#include "rgpot/Tersoff/TersoffSiC.hpp"
#include "rgpot/nlist/ImageRows.hpp"
#include "rgpot/nlist/MinimumImage.hpp"
#include "rgpot/nlist/NeighbourList.hpp"
#include "rgpot/nlist/ReducedCell.hpp"

using Catch::Matchers::ContainsSubstring;
using Catch::Matchers::WithinAbs;
using image_sums::Form;
using image_sums::kSlantedForms;
using image_sums::written;
namespace nlist = rgpot::nlist;

namespace {

using Cell = std::array<double, 9>;
using Mask = std::array<bool, 3>;
/// First atom, second atom, and the image of the second.
using Key = std::array<int, 5>;

constexpr Mask kPeriodic{true, true, true};

double uniform(std::mt19937 &rng, double lo, double hi) {
  return std::uniform_real_distribution<double>(lo, hi)(rng);
}

/// A cube of `edge` with every component moved by up to `skew` of it.
Cell randomCell(std::mt19937 &rng, double edge, double skew) {
  Cell cell{};
  for (std::size_t k = 0; k < 9; ++k) {
    cell[k] = edge * ((k % 4 == 0 ? 1.0 : 0.0) + uniform(rng, -skew, skew));
  }
  return cell;
}

std::vector<double> cartesian(const std::vector<double> &fractional,
                              const Cell &cell) {
  std::vector<double> out(fractional.size());
  for (std::size_t k = 0; k < out.size(); ++k) {
    const std::size_t a = k - k % 3;
    for (std::size_t r = 0; r < 3; ++r) {
      out[k] += fractional[a + r] * cell[3 * r + k % 3];
    }
  }
  return out;
}

/// The inverse of a matrix of integers with determinant 1 or -1.
Form inverted(const Form &m) {
  const auto minor = [&](int r, int c) {
    const int a = (r + 1) % 3;
    const int b = (r + 2) % 3;
    const int d = (c + 1) % 3;
    const int e = (c + 2) % 3;
    return m[3 * a + d] * m[3 * b + e] - m[3 * a + e] * m[3 * b + d];
  };
  const int det = m[0] * minor(0, 0) + m[1] * minor(0, 1) + m[2] * minor(0, 2);
  REQUIRE(std::abs(det) == 1);
  Form out{};
  for (int r = 0; r < 3; ++r) {
    for (int c = 0; c < 3; ++c) {
      out[3 * c + r] = det * minor(r, c);
    }
  }
  return out;
}

double distance2(const std::vector<double> &pos, int i, int j, int h, int k,
                 int l, const Cell &cell) {
  double sum = 0.0;
  for (std::size_t c = 0; c < 3; ++c) {
    const double d = pos[3 * j + c] - pos[3 * i + c] + h * cell[c] +
                     k * cell[3 + c] + l * cell[6 + c];
    sum += d * d;
  }
  return sum;
}

/// Every directed pair within `cutoff`, searched in the short vectors
/// `cell`, with its image written in the vectors `form` makes of them.
std::set<Key> allPairs(const std::vector<double> &pos, const Cell &cell,
                       const Mask &periodic, double cutoff, const Form &form) {
  const Form back = inverted(form);
  std::array<int, 3> reach{};
  for (std::size_t k = 0; k < 3; ++k) {
    reach[k] = periodic[k] ? 5 : 0;
  }
  const int n = static_cast<int>(pos.size() / 3);
  std::set<Key> out;
  for (int i = 0; i < n; ++i) {
    for (int j = 0; j < n; ++j) {
      for (int h = -reach[0]; h <= reach[0]; ++h) {
        for (int k = -reach[1]; k <= reach[1]; ++k) {
          for (int l = -reach[2]; l <= reach[2]; ++l) {
            if (i == j && h == 0 && k == 0 && l == 0) {
              continue;
            }
            if (distance2(pos, i, j, h, k, l, cell) < cutoff * cutoff) {
              Key key{i, j, 0, 0, 0};
              for (std::size_t c = 0; c < 3; ++c) {
                key[2 + c] = h * back[c] + k * back[3 + c] + l * back[6 + c];
              }
              out.insert(key);
            }
          }
        }
      }
    }
  }
  return out;
}

Key opposite(const Key &key) {
  return {key[1], key[0], -key[2], -key[3], -key[4]};
}

/// The rows of `table`, each checked against the relation of its vector.
std::set<Key> rowsOf(const nlist::Table &table, const std::vector<double> &pos,
                     const Cell &cell) {
  std::set<Key> out;
  for (std::size_t p = 0; p < table.size(); ++p) {
    const int i = table.first[p];
    const int j = table.second[p];
    const std::int32_t *s = &table.shift[3 * p];
    for (std::size_t c = 0; c < 3; ++c) {
      const double want = pos[3 * j + c] - pos[3 * i + c] + s[0] * cell[c] +
                          s[1] * cell[3 + c] + s[2] * cell[6 + c];
      REQUIRE_THAT(table.vector[3 * p + c], WithinAbs(want, 1e-9));
    }
    REQUIRE(out.insert({i, j, s[0], s[1], s[2]}).second);
  }
  return out;
}

/// `half` holds one direction of each pair of `full`, and of two opposite
/// images of one atom the one its documentation names.
void requireHalf(const std::set<Key> &half, const std::set<Key> &full) {
  std::set<Key> both = half;
  for (const Key &key : half) {
    REQUIRE(both.insert(opposite(key)).second);
    if (key[0] == key[1]) {
      const int sum = key[2] + key[3] + key[4];
      const int last = key[4] != 0 ? key[4] : (key[3] != 0 ? key[3] : key[2]);
      REQUIRE((sum > 0 || (sum == 0 && last > 0)));
    }
  }
  REQUIRE(both == full);
}

nlist::Query queryOf(double cutoff, const Mask &periodic, nlist::Shell shell) {
  nlist::Query query;
  query.cutoff = cutoff;
  query.periodic = periodic;
  query.shape = nlist::Pairs{shell};
  return query;
}

nlist::Table walked(const std::vector<double> &pos, const Cell &cell,
                    const nlist::Query &query) {
  nlist::Walk walk(pos.data(), pos.size() / 3, cell.data(), query);
  nlist::Table out;
  std::array<std::int32_t, 7> first{};
  std::array<std::int32_t, 7> second{};
  std::array<std::int32_t, 21> shift{};
  std::array<double, 21> vector{};
  std::array<double, 7> distance{};
  for (bool done = false; !done;) {
    const std::size_t n =
        walk.pull({first, second, shift, vector, distance, {}}, done);
    out.first.insert(out.first.end(), first.begin(), first.begin() + n);
    out.second.insert(out.second.end(), second.begin(), second.begin() + n);
    out.shift.insert(out.shift.end(), shift.begin(), shift.begin() + 3 * n);
    out.vector.insert(out.vector.end(), vector.begin(), vector.begin() + 3 * n);
  }
  return out;
}

/// The pairs of a HalfImageWalk, whose rows must come in order.
std::set<Key> halfWalk(const std::vector<double> &pos, const Cell &cell,
                       double cutoff) {
  nlist::HalfImageWalk walk(pos.data(), pos.size() / 3, cell.data(), kPeriodic,
                            cutoff);
  std::vector<Key> seen;
  for (std::vector<nlist::ImageRow> rows; walk.next(rows);) {
    for (const nlist::ImageRow &row : rows) {
      // The shift of a row belongs to `r_i - r_j - S H`.
      if (distance2(pos, row.i, row.j, row.h, row.k, row.l, cell) <
          cutoff * cutoff) {
        seen.push_back({row.i, row.j, row.h, row.k, row.l});
      }
    }
  }
  REQUIRE(std::is_sorted(seen.begin(), seen.end()));
  return {seen.begin(), seen.end()};
}

/// A form that combines the periodic vectors alone, by the same steps.
Form masked(const Form &form, const Mask &periodic) {
  Form out{1, 0, 0, 0, 1, 0, 0, 0, 1};
  for (std::size_t r = 0; r < 3; ++r) {
    for (std::size_t c = 0; c < r; ++c) {
      if (!periodic[r] || !periodic[c]) {
        continue;
      }
      // The row r gains a multiple of the row c.
      for (std::size_t k = 0; k < 3; ++k) {
        out[3 * r + k] += form[3 * r + c] * out[3 * c + k];
      }
    }
  }
  return periodic == kPeriodic ? form : out;
}

std::int64_t determinant(const std::array<std::int64_t, 9> &m) {
  return m[0] * (m[4] * m[8] - m[5] * m[7]) -
         m[1] * (m[3] * m[8] - m[5] * m[6]) +
         m[2] * (m[3] * m[7] - m[4] * m[6]);
}

/// Atoms on `basis` in each of `repeat`^3 random cells of `edge`, moved a
/// little off their sites, in every form of the cell.
template <typename Pot>
void requireEveryForm(Pot &&pot, int z, double edge,
                      const std::vector<double> &basis, int repeat = 1) {
  std::mt19937 rng(29);
  const bool stress = pot.caps().stress;
  for (int trial = 0; trial < 6; ++trial) {
    INFO("lattice " << trial);
    std::vector<double> sites;
    for (int a = 0; a < repeat * repeat * repeat; ++a) {
      const std::array<int, 3> at{a % repeat, a / repeat % repeat,
                                  a / repeat / repeat};
      for (std::size_t k = 0; k < basis.size(); ++k) {
        sites.push_back((basis[k] + at[k % 3] + uniform(rng, -0.02, 0.02)) /
                        repeat);
      }
    }
    const Cell cell = randomCell(rng, edge * repeat, 0.12);
    const std::vector<double> pos = cartesian(sites, cell);
    const std::vector<int> numbers(pos.size() / 3, z);
    const image_sums::Result want =
        image_sums::evaluate(pot, numbers, pos, cell, stress);
    double scale = 1.0 + std::abs(want.energy);
    for (double f : want.forces) {
      scale += std::abs(f);
    }
    for (std::size_t f = 0; f < kSlantedForms.size(); ++f) {
      INFO("form " << f);
      const image_sums::Result got = image_sums::evaluate(
          pot, numbers, pos, written(kSlantedForms[f], cell), stress);
      REQUIRE_THAT(got.energy, WithinAbs(want.energy, 1e-10 * scale));
      for (std::size_t k = 0; k < got.forces.size(); ++k) {
        REQUIRE_THAT(got.forces[k], WithinAbs(want.forces[k], 1e-9 * scale));
      }
      for (std::size_t k = 0; k < 9; ++k) {
        REQUIRE_THAT(got.stress[k], WithinAbs(want.stress[k], 1e-9 * scale));
      }
    }
  }
}

const std::vector<double> kFcc{0, 0, 0, .5, .5, 0, .5, 0, .5, 0, .5, .5};
const std::vector<double> kDiamond{0,   0,   0,   .5,  .5,  0,   .5,  0,
                                   .5,  0,   .5,  .5,  .25, .25, .25, .75,
                                   .75, .25, .75, .25, .75, .25, .75, .75};

} // namespace

TEST_CASE("One lattice has one set of face spacings", "[nlist][slanted]") {
  std::mt19937 rng(5);
  for (int trial = 0; trial < 200; ++trial) {
    const Cell cell = randomCell(rng, 4.0, 0.45);
    if (std::abs(rgpot::cellVolume(cell.data())) < 1.0) {
      continue;
    }
    for (const Mask &periodic :
         {kPeriodic, Mask{true, true, false}, Mask{false, true, true},
          Mask{true, false, true}, Mask{false, true, false}}) {
      const nlist::ReducedCell want = nlist::reduceCell(cell.data(), periodic);
      REQUIRE_FALSE(want.refused);
      for (const Form &whole : kSlantedForms) {
        const Form form = masked(whole, periodic);
        const Cell slanted = written(form, cell);
        const nlist::ReducedCell got =
            nlist::reduceCell(slanted.data(), periodic);
        REQUIRE_FALSE(got.refused);
        REQUIRE(std::abs(determinant(got.change)) == 1);
        std::array<double, 3> a{};
        std::array<double, 3> b{};
        for (std::size_t k = 0; k < 3; ++k) {
          a[k] = periodic[k] ? got.height[k] : 0.0;
          b[k] = periodic[k] ? want.height[k] : 0.0;
        }
        std::sort(a.begin(), a.end());
        std::sort(b.begin(), b.end());
        for (std::size_t k = 0; k < 3; ++k) {
          REQUIRE_THAT(a[k], WithinAbs(b[k], 1e-5 * b[k] + 1e-12));
        }
        for (std::size_t r = 0; r < 3; ++r) {
          for (std::size_t c = 0; periodic[r] && c < 3; ++c) {
            double sum = 0.0;
            for (std::size_t k = 0; k < 3; ++k) {
              sum += static_cast<double>(got.change[3 * r + k]) *
                     slanted[3 * k + c];
            }
            REQUIRE_THAT(got.box[3 * r + c], WithinAbs(sum, 1e-9));
          }
        }
      }
    }
  }
}

TEST_CASE("A cell with the widest spacings keeps its own vectors",
          "[nlist][slanted]") {
  const double half = std::sqrt(3.0) / 2.0;
  for (const Cell &cell :
       {Cell{4, 0, 0, 0, 5, 0, 0, 0, 6}, Cell{0, 2, 2, 2, 0, 2, 2, 2, 0},
        Cell{4, 0, 0, 2, 4 * half, 0, 0, 0, 7},
        Cell{4, 0, 0, -2, 4 * half, 0, 0, 0, 7}}) {
    const nlist::ReducedCell got = nlist::reduceCell(cell.data(), kPeriodic);
    REQUIRE_FALSE(got.changed);
    REQUIRE(got.box == cell);
  }
}

TEST_CASE("A cell without a lattice in double precision is refused",
          "[nlist][slanted]") {
  const double nan = std::numeric_limits<double>::quiet_NaN();
  const Cell far{4, 0, 0, 4e12 + 1, 4, 0, 0, 0, 4};
  for (const Cell &cell :
       {far, Cell{4, 4, 0, 4, 4, 0, 0, 0, 4}, Cell{4, 0, nan, 0, 4, 0, 0, 0, 4}}) {
    REQUIRE(nlist::reduceCell(cell.data(), kPeriodic).refused);
  }
  // Without a periodic axis no vector is read.
  REQUIRE_FALSE(
      nlist::reduceCell(far.data(), Mask{false, false, false}).refused);

  const std::vector<double> pos{0, 0, 0, 2, 0.5, 0};
  nlist::Table table;
  REQUIRE_THROWS_WITH(
      nlist::build(table, pos.data(), 2, far.data(),
                   queryOf(3.0, kPeriodic, nlist::Shell::Full)),
      ContainsSubstring("so slanted"));
  // The kernels refuse the longest slants as cells without a volume.
  const Cell less{4, 0, 0, 4e9 + 1, 4, 0, 0, 0, 4};
  rgpot::LJPot lj;
  rgpot::EMTPot emt;
  REQUIRE_THROWS_AS(image_sums::evaluate(lj, {18, 18}, pos, far, false),
                    std::invalid_argument);
  REQUIRE_THROWS_AS(image_sums::evaluate(emt, {29, 29}, pos, far, false),
                    std::invalid_argument);
  REQUIRE_THROWS_WITH(image_sums::evaluate(lj, {18, 18}, pos, less, false),
                      ContainsSubstring("ill conditioned"));
  REQUIRE_THROWS_WITH(image_sums::evaluate(emt, {29, 29}, pos, less, false),
                      ContainsSubstring("so slanted"));
}

TEST_CASE("A cell too thin for the cutoff is refused before it fills memory",
          "[nlist][slanted]") {
  const std::vector<double> pos{0, 0, 0};
  nlist::Table table;
  for (const Cell &cell :
       {Cell{1e-7, 0, 0, 0, 30, 0, 0, 0, 30}, Cell{1e-3, 0, 0, 0, 1e-3, 0, 0, 0, 30},
        Cell{.02, 0, 0, 0, .02, 0, 0, 0, .02},
        Cell{1e-12, 0, 0, 0, 30, 0, 0, 0, 30}}) {
    try {
      nlist::build(table, pos.data(), 1, cell.data(),
                   queryOf(6.0, kPeriodic, nlist::Shell::Full));
      FAIL("the list was built");
    } catch (const nlist::Error &error) {
      REQUIRE(error.code() == nlist::Code::Nomem);
      REQUIRE_THAT(error.what(), ContainsSubstring("use a shorter cutoff"));
    }
    rgpot::LJPot lj;
    REQUIRE_THROWS_WITH(image_sums::evaluate(lj, {18}, pos, cell, false),
                        ContainsSubstring("exceeds cap"));
  }
}

TEST_CASE("Lists of a slanted cell hold the images of the caller's vectors",
          "[nlist][slanted]") {
  std::mt19937 rng(17);
  const double cutoff = 4.3;
  for (int trial = 0; trial < 12; ++trial) {
    const Cell cell = randomCell(rng, 3.6, 0.2);
    std::vector<double> sites(15);
    for (double &v : sites) {
      v = uniform(rng, -1.5, 1.5);
    }
    const std::vector<double> pos = cartesian(sites, cell);
    for (const Mask &periodic :
         {kPeriodic, Mask{true, true, false}, Mask{true, false, true},
          Mask{false, true, true}, Mask{false, false, true}}) {
      for (std::size_t f = 0; f < kSlantedForms.size(); ++f) {
        INFO("lattice " << trial << " form " << f << " periodic "
                        << periodic[0] << periodic[1] << periodic[2]);
        const Form form = masked(kSlantedForms[f], periodic);
        const Cell slanted = written(form, cell);
        const std::set<Key> want =
            allPairs(pos, cell, periodic, cutoff, form);
        const nlist::Query full = queryOf(cutoff, periodic, nlist::Shell::Full);
        const nlist::Query half = queryOf(cutoff, periodic, nlist::Shell::Half);
        nlist::Table table;
        nlist::build(table, pos.data(), 5, slanted.data(), full);
        REQUIRE(rowsOf(table, pos, slanted) == want);
        nlist::buildByAtom(table, pos.data(), 5, slanted.data(), full);
        REQUIRE(rowsOf(table, pos, slanted) == want);
        REQUIRE(rowsOf(walked(pos, slanted, full), pos, slanted) == want);
        nlist::build(table, pos.data(), 5, slanted.data(), half);
        requireHalf(rowsOf(table, pos, slanted), want);
        requireHalf(rowsOf(walked(pos, slanted, half), pos, slanted), want);

        nlist::Query cluster = full;
        cluster.shape = nlist::Cluster4{};
        nlist::build(table, pos.data(), 5, slanted.data(), cluster);
        std::set<Key> lanes;
        for (std::size_t p = 0; p < table.size(); ++p) {
          for (int lane = 0; lane < 4; ++lane) {
            if ((table.mask[p] >> lane & 1) != 0) {
              const std::int32_t *s = &table.shift[3 * p];
              REQUIRE(lanes
                          .insert({table.first[p] + lane, table.second[p], s[0],
                                   s[1], s[2]})
                          .second);
            }
          }
        }
        REQUIRE(lanes == want);
      }
    }
  }
}

TEST_CASE("A walk over a slanted cell sorts by the caller's images",
          "[nlist][slanted]") {
  std::mt19937 rng(23);
  const double cutoff = 4.3;
  for (int trial = 0; trial < 12; ++trial) {
    const Cell cell = randomCell(rng, 3.6, 0.2);
    std::vector<double> sites(15);
    for (double &v : sites) {
      v = uniform(rng, -1.5, 1.5);
    }
    const std::vector<double> pos = cartesian(sites, cell);
    for (const Form &form : kSlantedForms) {
      const Cell slanted = written(form, cell);
      const std::set<Key> want =
          allPairs(pos, cell, kPeriodic, cutoff, form);
      requireHalf(halfWalk(pos, slanted, cutoff), want);
    }
  }
}

TEST_CASE("A nearly diagonal cell with negative edges keeps every pair",
          "[nlist][slanted]") {
  std::mt19937 rng(41);
  const double a = 5.431;
  for (const Cell &cell :
       {Cell{-a, 0, 0, -3e-14, a, 0, 3e-12, 1.6e-14, -a},
        Cell{a, 2e-12, 0, 0, -a, 1e-13, 0, 0, a}, Cell{-a, 0, 0, 0, -a, 0, 0, 0, a},
        Cell{-a, 0, 0, 0.1, a, 0, 0, 0.2, -a}}) {
    std::vector<double> pos(24);
    for (double &v : pos) {
      v = uniform(rng, -0.1, a);
    }
    for (double cutoff : {2.5, 3.77, 9.0}) {
      const std::set<Key> want = allPairs(pos, cell, kPeriodic, cutoff,
                                          {1, 0, 0, 0, 1, 0, 0, 0, 1});
      requireHalf(halfWalk(pos, cell, cutoff), want);
    }
  }
}

TEST_CASE("A small nearly diagonal cell with negative edges keeps every pair",
          "[nlist][slanted]") {
  std::mt19937 rng(43);
  const double a = 0.2;
  for (const Cell &cell :
       {Cell{-a, 0, 0, -9e-13, a, 0, 0, 0, -a},
        Cell{a, 9e-13, 0, 0, -a, 0, 0, 0, a}}) {
    std::vector<double> pos(24);
    for (double &v : pos) {
      v = uniform(rng, -0.004, a);
    }
    for (double cutoff : {0.09, 0.14, 0.33}) {
      const std::set<Key> want = allPairs(pos, cell, kPeriodic, cutoff,
                                          {1, 0, 0, 0, 1, 0, 0, 0, 1});
      requireHalf(halfWalk(pos, cell, cutoff), want);
    }
  }
}

TEST_CASE("A kept list of a slanted cell follows atoms that wrap",
          "[nlist][slanted]") {
  std::mt19937 rng(31);
  const Cell cell = randomCell(rng, 5.0, 0.15);
  const Form form = kSlantedForms[1];
  const Cell slanted = written(form, cell);
  std::vector<double> sites(18);
  for (double &v : sites) {
    v = uniform(rng, 0.0, 1.0);
  }
  std::vector<double> pos = cartesian(sites, cell);
  nlist::Query query = queryOf(4.0, kPeriodic, nlist::Shell::Full);
  query.skin = 1.0;
  query.cut = nlist::Cut::Loose;
  nlist::Builder builder;
  builder.update(pos.data(), 6, slanted.data(), query);
  REQUIRE(builder.builds() == 1);
  for (int step = 0; step < 6; ++step) {
    for (std::size_t k = 0; k < pos.size(); ++k) {
      pos[k] += uniform(rng, -0.05, 0.05);
      // One whole vector of the caller's cell at a time.
      if (k / 3 == static_cast<std::size_t>(step)) {
        pos[k] += slanted[3 * (step % 3) + k % 3];
      }
    }
    builder.update(pos.data(), 6, slanted.data(), query);
    REQUIRE(builder.reused());
    const nlist::Table &table = builder.table();
    std::set<Key> near;
    for (std::size_t p = 0; p < table.size(); ++p) {
      const std::int32_t *s = &table.shift[3 * p];
      const int i = table.first[p];
      const int j = table.second[p];
      if (distance2(pos, i, j, s[0], s[1], s[2], slanted) < 16.0) {
        near.insert({i, j, s[0], s[1], s[2]});
      }
    }
    // The brute force looks five cells far, so it gets the wrapped atoms.
    const nlist::Query fresh = queryOf(4.0, kPeriodic, nlist::Shell::Full);
    nlist::Table again;
    nlist::build(again, pos.data(), 6, slanted.data(), fresh);
    REQUIRE(near == rowsOf(again, pos, slanted));
  }
}

TEST_CASE("The nearest image beside an open axis is one of the lattice",
          "[nlist][slanted]") {
  std::mt19937 rng(37);
  for (const Mask &periodic : {Mask{true, true, false}, Mask{true, false, true},
                               Mask{false, true, true}}) {
    for (int trial = 0; trial < 50; ++trial) {
      const Cell cell = randomCell(rng, 4.0, 0.3);
      for (const Form &whole : kSlantedForms) {
        const Form form = masked(whole, periodic);
        const nlist::MinimumImage image(written(form, cell).data(), periodic);
        const std::vector<double> d{uniform(rng, -9, 9), uniform(rng, -9, 9),
                                    uniform(rng, -9, 9)};
        double best = std::numeric_limits<double>::infinity();
        const std::vector<double> two{0, 0, 0, d[0], d[1], d[2]};
        for (int h = -9; h <= 9; ++h) {
          for (int k = -9; k <= 9; ++k) {
            best = std::min(best,
                            distance2(two, 0, 1, periodic[0] ? h : 0,
                                      periodic[1] ? (periodic[0] ? k : h) : 0,
                                      periodic[2] ? k : 0, cell));
          }
        }
        double x = d[0];
        double y = d[1];
        double z = d[2];
        image.fold(x, y, z);
        REQUIRE_THAT(x * x + y * y + z * z, WithinAbs(best, 1e-8));
      }
    }
  }
}

TEST_CASE("Pair potentials do not see how a cell is written",
          "[slanted][images]") {
  requireEveryForm(rgpot::LJPot({.u0 = 0.0104, .cutoff = 9.0, .psi = 3.4}), 18,
                   5.26, kFcc);
  requireEveryForm(rgpot::MorsePot(), 78, 3.92, kFcc);
  requireEveryForm(rgpot::BornPot(), 18, 5.26, kFcc);
  requireEveryForm(rgpot::BuckinghamPot(
                       {.cutoff = 8.0, .A = 1000.0, .rho = 0.3, .C = 50.0, .pairs = {}}),
                   18, 5.26, kFcc);
  requireEveryForm(
      rgpot::MiePot({.cutoff = 8.0, .epsilon = 0.01, .sigma = 3.4, .pairs = {}}), 18, 5.26,
      kFcc);
  requireEveryForm(rgpot::D2Pot({.cutoff = 20.0}), 18, 5.26, kFcc);
}

TEST_CASE("Metal potentials do not see how a cell is written",
          "[slanted][images]") {
  rgpot::SuttonChenConfig gold = rgpot::sutton_chen_gold();
  gold.cutoff = 8.0;
  gold.periodic = true;
  requireEveryForm(rgpot::SuttonChenPot(gold), 79, 4.08, kFcc);
  requireEveryForm(rgpot::EAMPot(), 13, 4.05, kFcc);
  // EMT needs a cell wider than twice its cutoff.
  requireEveryForm(rgpot::EMTPot(), 29, 3.61, kFcc, 4);
  rgpot::MEAMConfig nickel;
  nickel.library = "CppCore/tests/data/meam/library.meam";
  nickel.parameters = "CppCore/tests/data/meam/Ni.meam";
  nickel.elements = {"Ni"};
  nickel.periodic = true;
  nickel.stress = true;
  requireEveryForm(rgpot::MEAMPot(nickel), 28, 3.52, kFcc);
}

TEST_CASE("Silicon potentials do not see how a cell is written",
          "[slanted][images]") {
  requireEveryForm(rgpot::StillingerWeberSi(), 14, 5.43, kDiamond);
  requireEveryForm(rgpot::TersoffSiC(), 14, 5.43, kDiamond);
}
