// MIT License
// Copyright 2023--present rgpot developers

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <memory>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

#include <catch2/catch_all.hpp>

#include "CoincidentAtoms.hpp"
#include "rgpot/Born/BornPot.hpp"
#include "rgpot/Buckingham/BuckinghamPot.hpp"
#include "rgpot/D2Pot/D2CpmdPot.hpp"
#include "rgpot/D2Pot/D2Pot.hpp"
#include "rgpot/EAM/EAMPot.hpp"
#include "rgpot/EMT/EMTPot.hpp"
#include "rgpot/LennardJones/LJClusterPot.hpp"
#include "rgpot/LennardJones/LJPot.hpp"
#include "rgpot/MEAM/MEAMPot.hpp"
#include "rgpot/Mie/MiePot.hpp"
#include "rgpot/Morse/MorsePot.hpp"
#include "rgpot/QSC/QSCPot.hpp"
#include "rgpot/StillingerWeber/SWPot.hpp"
#include "rgpot/StillingerWeber/SWSi.hpp"
#include "rgpot/SuttonChen/SuttonChenPot.hpp"
#include "rgpot/SuttonChen/SuttonChenScales.hpp"
#include "rgpot/Tersoff/TersoffSiC.hpp"
#include "rgpot/ZBL/ZBLPot.hpp"
#include "rgpot/nlist/Coincident.hpp"
#include "rgpot/nlist/PairSum.hpp"

using coincident::crystal;
using coincident::diamond;
using coincident::fcc;
using coincident::requireAllRefused;
using coincident::System;
using rgpot::nlist::requireSeparateAtoms;

namespace {

const std::string kData = "CppCore/tests/data/";

template <class Pot, class... Args> auto maker(Args... args) {
  return [=] { return std::make_unique<Pot>(args...); };
}

std::vector<int> four(int z) { return {z, z, z, z}; }

} // namespace

TEST_CASE("A pair potential refuses two atoms on one point", "[coincident]") {
  // The short cell sums every image and the wide one folds to the nearest.
  // The larger wide cell runs on a team where there is one.
  const int cells = GENERATE(1, 3, 6);
  CAPTURE(cells);

  rgpot::MorseConfig morse;
  morse.cutoff = 5.0;
  requireAllRefused("Morse", maker<rgpot::MorsePot>(morse),
                    crystal(3.92, cells, fcc(), four(78)));

  rgpot::LJConfig lj;
  lj.cutoff = 2.0;
  requireAllRefused("LJ", maker<rgpot::LJPot>(lj),
                    crystal(1.6, cells, fcc(), four(18)));

  rgpot::BuckinghamConfig buckingham;
  buckingham.A = 1388.77;
  buckingham.rho = 0.3623;
  buckingham.C = 175.0;
  buckingham.cutoff = 6.0;
  requireAllRefused("Buckingham", maker<rgpot::BuckinghamPot>(buckingham),
                    crystal(5.0, cells, fcc(), four(8)));

  requireAllRefused("Born", maker<rgpot::BornPot>(rgpot::BornConfig{}),
                    crystal(5.6, cells, fcc(), four(11)));

  rgpot::MieConfig mie;
  mie.epsilon = 0.01;
  mie.sigma = 3.4;
  requireAllRefused("Mie", maker<rgpot::MiePot>(mie),
                    crystal(5.4, cells, fcc(), four(18)));
}

TEST_CASE("A short-ranged potential refuses two atoms on one point",
          "[coincident]") {
  const int cells = GENERATE(1, 6);
  CAPTURE(cells);
  requireAllRefused("LJCluster",
                    maker<rgpot::LJClusterPot>(rgpot::LJClusterConfig{}),
                    crystal(1.6, cells, fcc(), four(18)), false);
  requireAllRefused("ZBL", maker<rgpot::ZBLPot>(rgpot::ZBLConfig{}),
                    crystal(4.0, cells, fcc(), {14, 79, 8, 1}));
}

TEST_CASE("A many-body potential refuses two atoms on one point",
          "[coincident]") {
  const int cells = GENERATE(1, 3, 6);
  CAPTURE(cells);
  const int wide = std::min(cells, 4);

  requireAllRefused("StillingerWeberSi", maker<rgpot::StillingerWeberSi>(),
                    crystal(5.43, wide, diamond(), std::vector<int>(8, 14)));
  const auto table = rgpot::StillingerWeberConfig::fromFile(
      kData + "image_sums/sw_table.sw");
  requireAllRefused("StillingerWeber", maker<rgpot::StillingerWeberPot>(table),
                    crystal(5.43, wide, diamond(), std::vector<int>(8, 14)));
  requireAllRefused("TersoffSiC", maker<rgpot::TersoffSiC>(),
                    crystal(4.36, wide, diamond(),
                            {14, 14, 14, 14, 6, 6, 6, 6}));

  rgpot::QSCConfig qsc;
  qsc.cutoff = 6.0;
  requireAllRefused("QSC", maker<rgpot::QSCPot>(qsc),
                    crystal(3.9, wide, fcc(), {46, 47, 46, 79}));

  auto platinum = rgpot::sutton_chen_platinum();
  platinum.periodic = true;
  platinum.cutoff = 7.0;
  requireAllRefused("Sutton-Chen", maker<rgpot::SuttonChenPot>(platinum),
                    crystal(3.92, cells, fcc(), four(78)));
  requireAllRefused("EAM", maker<rgpot::EAMPot>(),
                    crystal(4.05, cells, fcc(), four(13)));
}

TEST_CASE("EMT, MEAM and D2 refuse two atoms on one point", "[coincident]") {
  requireAllRefused("EMT", maker<rgpot::EMTPot>(),
                    crystal(3.6, 4, fcc(), four(29)));
  rgpot::MEAMConfig nickel;
  nickel.library = kData + "meam/library.meam";
  nickel.parameters = kData + "meam/Ni.meam";
  nickel.elements = {"Ni4"};
  requireAllRefused("MEAM", maker<rgpot::MEAMPot>(nickel),
                    crystal(3.6, 2, fcc(), four(28)));
  rgpot::D2Config d2;
  d2.cutoff = 12.0;
  requireAllRefused("D2", maker<rgpot::D2Pot>(d2),
                    crystal(5.0, 1, fcc(), {6, 8, 1, 6}));
  requireAllRefused("CPMD's D2", maker<rgpot::D2CpmdPot>(rgpot::D2CpmdConfig{}),
                    crystal(7.0, 1, fcc(), {6, 8, 1, 6}));
}

TEST_CASE("The search for coincident atoms finds exactly those",
          "[coincident]") {
  std::mt19937_64 random(20261225);
  std::uniform_real_distribution<double> unit(0.0, 1.0);
  const std::vector<std::array<double, 9>> boxes{
      {10.0, 0.0, 0.0, 0.0, 11.0, 0.0, 0.0, 0.0, 12.0},
      {10.0, 0.0, 0.0, 4.9, 11.0, 0.0, -3.0, 5.0, 12.0},
      {0.0, 10.0, 1.0, 11.0, 0.0, 2.0, 0.0, 3.0, 12.0},
      // One and two open directions, and an open system.
      {10.0, 0.0, 0.0, 3.0, 11.0, 1.0, 0.0, 0.0, 0.0},
      {0.0, 0.0, 0.0, 3.0, 11.0, 1.0, 0.0, 0.0, 0.0},
      {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0},
  };
  const std::size_t n = 200;
  for (const auto &box : boxes) {
    for (int trial = 0; trial < 40; ++trial) {
      std::vector<double> pos(3 * n);
      for (double &x : pos) {
        x = 60.0 * unit(random) - 30.0;
      }
      REQUIRE_NOTHROW(requireSeparateAtoms(pos.data(), n, box.data(), "x"));
      const std::size_t i = random() % n;
      const std::size_t j = (i + 1 + random() % (n - 1)) % n;
      // On a corner of the search bins now and then.
      if (trial % 4 == 0) {
        for (std::size_t k = 0; k < 3; ++k) {
          pos[3 * i + k] = std::round(pos[3 * i + k] * 1024.0) / 1024.0 +
                           (trial % 8 == 0 ? 0.0 : 0.5 / 1024.0);
        }
      }
      for (std::size_t k = 0; k < 3; ++k) {
        pos[3 * j + k] = pos[3 * i + k];
      }
      for (std::size_t row = 0; row < 3; ++row) {
        const int turns = static_cast<int>(random() % 7) - 3;
        for (std::size_t k = 0; k < 3; ++k) {
          pos[3 * j + k] += turns * box[3 * row + k];
        }
      }
      const std::string both = "x (" + std::to_string(std::min(i, j)) +
                               " and " + std::to_string(std::max(i, j)) + ")";
      REQUIRE_THROWS_WITH(requireSeparateAtoms(pos.data(), n, box.data(), "x"),
                          both);
      // A short separation is a separation.
      pos[3 * j + 1] += 1.0e-8;
      REQUIRE_NOTHROW(requireSeparateAtoms(pos.data(), n, box.data(), "x"));
    }
  }
}

TEST_CASE("The search for coincident atoms leaves the rest to the kernel",
          "[coincident]") {
  const double nan = std::numeric_limits<double>::quiet_NaN();
  const std::vector<double> lost{nan, 0.0, 0.0, nan, 0.0, 0.0};
  REQUIRE_NOTHROW(requireSeparateAtoms(lost.data(), 2, nullptr, "x"));
  REQUIRE_NOTHROW(requireSeparateAtoms(nullptr, 0, nullptr, "x"));
  const std::vector<double> together(6, 1.0e300);
  REQUIRE_NOTHROW(requireSeparateAtoms(together.data(), 1, nullptr, "x"));
  // Rows in one plane hold no lattice, so only equal positions coincide.
  const double flat[9] = {5.0, 0.0, 0.0, 0.0, 5.0, 0.0, 5.0, 5.0, 0.0};
  const std::vector<double> image{0.0, 0.0, 0.0, 5.0, 0.0, 0.0};
  REQUIRE_NOTHROW(requireSeparateAtoms(image.data(), 2, flat, "x"));
  const std::vector<double> equal{1.0, 2.0, 3.0, 1.0, 2.0, 3.0};
  REQUIRE_THROWS_AS(requireSeparateAtoms(equal.data(), 2, flat, "x"),
                    std::domain_error);
}

#if defined(__GNUC__) || defined(__clang__)
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wdeprecated-declarations"
#endif

TEST_CASE("The deprecated pair sum gives the sums of the new one",
          "[coincident]") {
  using rgpot::nlist::Overlap;
  const Overlap overlap = GENERATE(Overlap::Skip, Overlap::Poison);
  // One thread without rows, and the rows of an atom each.
  const std::size_t from = GENERATE(std::size_t{100}, std::size_t{1});
  const double box[9] = {20.0, 0.0, 0.0, 0.0, 20.0, 0.0, 0.0, 0.0, 20.0};
  std::vector<double> pos{1.0, 1.0, 1.0, 2.5, 1.0, 1.0, 1.0, 3.0, 19.5};
  const auto term = [](std::int32_t, std::int32_t, double r2, double &energy,
                       double &fscale) {
    energy = 1.0 / r2;
    fscale = 2.0 / (r2 * r2);
  };
  rgpot::nlist::Spec spec;
  spec.cutoff = 6.0;
  rgpot::nlist::Neighbours cells;
  const auto sum = [&](auto last, std::vector<double> &out) {
    out.assign(16, 0.0);
    cells.update(pos.data(), 3, box, spec);
    rgpot::nlist::sumPairs(cells, 3, from, {}, 36.0, last, term, out.data(),
                           out[9], out.data() + 10, nullptr);
  };
  std::vector<double> want;
  std::vector<double> got;
  sum("x", want);
  sum(overlap, got);
  REQUIRE(want[9] > 0.0);
  REQUIRE(got == want);

  pos[3] = 1.0;
  REQUIRE_THROWS_AS(sum(overlap, got), std::domain_error);
}

#if defined(__GNUC__) || defined(__clang__)
#pragma GCC diagnostic pop
#endif
