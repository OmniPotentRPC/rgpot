// MIT License
// Copyright 2023--present rgpot developers
//
// The long-range sums in a lattice written with slanted vectors.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <functional>
#include <memory>
#include <random>
#include <stdexcept>
#include <vector>

#include <catch2/catch_all.hpp>

#include "ImageSums.hpp"
#include "rgpot/LongRange/Dispersion.hpp"
#include "rgpot/LongRange/Electro.hpp"
#include "rgpot/LongRange/FastD4.hpp"
#include "rgpot/LongRange/Lattice.hpp"

namespace {

using Catch::Matchers::WithinAbs;
using image_sums::Form;
using image_sums::kSlantedForms;
using image_sums::Result;
using image_sums::written;
using rgpot::lr::CoulombConfig;
using rgpot::lr::CoulombMethod;
using rgpot::lr::CoulombPot;
using rgpot::lr::DispersionConfig;
using rgpot::lr::DispersionKind;
using rgpot::lr::DispersionPot;
using rgpot::lr::FixedCharges;

using Cell = std::array<double, 9>;
using Kernel =
    std::function<Result(const std::vector<double> &, const Cell &)>;

const std::vector<double> kFractions{0.02, 0.03, 0.05, 0.51, 0.47, 0.03,
                                     0.48, 0.01, 0.46, 0.04, 0.45, 0.52};

std::vector<double> atomsOf(const Cell &cell) {
  std::vector<double> pos(kFractions.size());
  for (std::size_t a = 0; a < pos.size(); ++a) {
    for (std::size_t k = 0; k < 3; ++k) {
      pos[a] += kFractions[3 * (a / 3) + k] * cell[3 * k + a % 3];
    }
  }
  return pos;
}

Kernel coulomb(CoulombMethod method, const std::array<int, 3> &grid) {
  return [=](const std::vector<double> &pos, const Cell &cell) {
    CoulombConfig config;
    config.method = method;
    config.cutoff = 9.0;
    config.alpha = 0.35;
    config.kmax = 8;
    std::copy(grid.begin(), grid.end(), config.grid);
    CoulombPot pot(config, std::make_shared<FixedCharges>(
                               std::vector<double>{1, -1, -1, 1}, 0.0));
    return image_sums::evaluate(pot, {11, 17, 17, 11}, pos, cell, true);
  };
}

Kernel dispersion(DispersionKind kind) {
  return [=](const std::vector<double> &pos, const Cell &cell) {
    DispersionConfig config;
    config.kind = kind;
    config.periodic = true;
    config.mbd_gamma = true;
    DispersionPot pot(config);
    return image_sums::evaluate(pot, {6, 6, 8, 8}, pos, cell,
                                pot.caps().stress);
  };
}

Result d4(const std::vector<double> &pos, const Cell &cell) {
  const int numbers[] = {11, 17, 17, 11};
  Result out;
  out.forces.assign(pos.size(), 0.0);
  double strain[6]{};
  rgpot::lr::d4_evaluate(pos.data(), numbers, 4, cell.data(), true, 0.0,
                         rgpot::lr::D4BjParam{}, 20.0, 12.0, 15.0, &out.energy,
                         out.forces.data(), strain);
  return out;
}

void requireSame(const Result &got, const Result &want, double tolerance) {
  REQUIRE_THAT(got.energy, WithinAbs(want.energy, tolerance));
  for (std::size_t k = 0; k < want.forces.size(); ++k) {
    INFO("force component " << k);
    REQUIRE_THAT(got.forces[k], WithinAbs(want.forces[k], tolerance));
  }
  for (std::size_t k = 0; k < 9; ++k) {
    INFO("stress component " << k);
    REQUIRE_THAT(got.stress[k], WithinAbs(want.stress[k], tolerance));
  }
}

void requireForms(const Kernel &kernel, double tolerance, int lattices) {
  std::mt19937 rng(11);
  std::uniform_real_distribution<double> edge(5.6, 7.2);
  std::uniform_real_distribution<double> tilt(-0.8, 0.8);
  for (int trial = 0; trial < lattices; ++trial) {
    Cell cell{};
    for (std::size_t k = 0; k < 9; ++k) {
      cell[k] = k % 4 == 0 ? edge(rng) : tilt(rng);
    }
    const std::vector<double> pos = atomsOf(cell);
    const Result want = kernel(pos, cell);
    for (std::size_t f = 0; f < kSlantedForms.size(); ++f) {
      INFO("lattice " << trial << ", slanted form " << f);
      requireSame(kernel(pos, written(kSlantedForms[f], cell)), want,
                  tolerance);
    }
  }
}

} // namespace

TEST_CASE("Ewald sums do not depend on the slant of the cell",
          "[longrange][slanted]") {
  requireForms(coulomb(CoulombMethod::Ewald, {32, 32, 32}), 1e-7, 4);
  requireForms(coulomb(CoulombMethod::SPME, {40, 40, 40}), 1e-6, 4);
}

TEST_CASE("Dispersion does not depend on the slant of the cell",
          "[longrange][slanted]") {
  requireForms(dispersion(DispersionKind::QDO), 1e-8, 4);
  requireForms(d4, 1e-6, 4);
  requireForms(dispersion(DispersionKind::MBD), 1e-7, 1);
}

TEST_CASE("A mesh follows the vectors it was given for",
          "[longrange][slanted]") {
  const Cell cell{6, 0, 0, 0, 12, 0, 0, 0, 24};
  const std::vector<double> pos = atomsOf(cell);
  const Result want =
      coulomb(CoulombMethod::SPME, {24, 48, 96})(pos, cell);
  // c, a and b + 3 a, each with the count of its own length.
  const Cell turned{0, 0, 24, 6, 0, 0, 18, 12, 0};
  requireSame(coulomb(CoulombMethod::SPME, {96, 24, 48})(pos, turned), want,
              1e-9);
  // a and b keep their order here, and the longest vector is not theirs.
  const Cell long_first{6, 24, 24, 6, 0, 0, 0, 12, 0};
  requireSame(coulomb(CoulombMethod::SPME, {96, 24, 48})(pos, long_first),
              want, 1e-9);
}

TEST_CASE("The vectors of a reciprocal sum never get longer",
          "[longrange][slanted]") {
  const Cell cell{6, 0, 0, 0.4, 6.5, 0, -0.3, 0.5, 7};
  const rgpot::lr::ShortCell same = rgpot::lr::short_cell(cell.data());
  REQUIRE(same.box == cell);
  REQUIRE(same.partner == std::array<int, 3>{0, 1, 2});
  const Cell flat{6, 0, 0, 12, 0, 0, 0, 0, 7};
  REQUIRE_THROWS_AS(rgpot::lr::short_cell(flat.data()), std::invalid_argument);
  REQUIRE_THROWS_AS(rgpot::lr::short_cell(nullptr), std::invalid_argument);
}

TEST_CASE("Coulomb sums take a cutoff past the shortest vector",
          "[longrange][images]") {
  // Eight ions of rock salt. The Madelung constant gives the energy.
  const double a = 5.64;
  const Cell cell{a, 0, 0, 0, a, 0, 0, 0, a};
  std::vector<double> pos;
  std::vector<double> charges;
  for (int i = 0; i < 8; ++i) {
    const int x = i & 1;
    const int y = (i >> 1) & 1;
    const int z = (i >> 2) & 1;
    pos.insert(pos.end(), {0.5 * a * x, 0.5 * a * y, 0.5 * a * z});
    charges.push_back((x + y + z) % 2 == 0 ? 1.0 : -1.0);
  }
  CoulombConfig config;
  config.alpha = 0.30;
  config.cutoff = 18.0;
  config.kmax = 12;
  CoulombPot pot(config, std::make_shared<FixedCharges>(charges, 0.0));
  const Result got = image_sums::evaluate(
      pot, {11, 17, 17, 11, 17, 11, 11, 17}, pos, cell, false);
  constexpr double kMadelung = 1.747564594633182;
  constexpr double kCoulomb = 14.399645;
  REQUIRE_THAT(got.energy,
               WithinAbs(-4.0 * kMadelung * kCoulomb / (0.5 * a), 1e-4));
}
