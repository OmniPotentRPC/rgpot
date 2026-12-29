// MIT License
// Copyright 2023--present rgpot developers
//
// Slabs and wires given as a cell with one or two rows of zeros. The cells are
// short compared with the cutoffs, so a kernel that takes the nearest image
// along the other rows gives another energy.

#include <array>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <string>
#include <vector>

#include <catch2/catch_all.hpp>

#include "OpenRows.hpp"
#include "rgpot/Born/BornPot.hpp"
#include "rgpot/Buckingham/BuckinghamPot.hpp"
#include "rgpot/D2Pot/D2CpmdPot.hpp"
#include "rgpot/D2Pot/D2Pot.hpp"
#include "rgpot/EMT/EMTPot.hpp"
#include "rgpot/ExternalPot/ExternalPot.hpp"
#include "rgpot/LennardJones/LJPot.hpp"
#include "rgpot/MEAM/MEAMPot.hpp"
#include "rgpot/Mie/MiePot.hpp"
#include "rgpot/Morse/MorsePot.hpp"
#include "rgpot/nlist/ClosedInput.hpp"

using Catch::Matchers::WithinAbs;
using open_rows::Cell;

namespace {

const Cell kCube{6.2, 0, 0, 0, 5.8, 0, 0, 0, 6.5};
const Cell kSlanted{5.9, 0.8, -0.3, 1.9, 5.6, 0.7, -1.2, 1.4, 6.1};
const std::vector<double> kPositions{0.2, 0.1, 0.3, 3.1, 0.4, 2.9,
                                     0.5, 3.0, 3.3, 2.8, 3.2, 0.1};

template <typename Pot>
void requireShortCells(Pot &&pot, int number, double force_bound = 1e-9) {
  const std::vector<int> numbers(kPositions.size() / 3, number);
  for (const Cell &cell : {kCube, kSlanted}) {
    open_rows::requireOpen(pot, numbers, kPositions, cell, 1e-9, force_bound);
  }
}

/// The product with a vector and the dense matrix, from each function that
/// `ad` names.
template <typename Pot> void requireHessians(const Pot &pot, bool ad) {
  const std::vector<int> numbers(kPositions.size() / 3, 18);
  const std::size_t dim = kPositions.size();
  std::vector<double> v(dim);
  for (std::size_t k = 0; k < dim; ++k) {
    v[k] = std::cos(1.7 * static_cast<double>(k) + 0.4);
  }
  const auto all = [&](const Cell &cell) {
    const rgpot::ForceInput in{numbers.size(), kPositions.data(),
                               numbers.data(), cell.data()};
    std::vector<double> values((ad ? 2 : 1) * dim * (dim + 1));
    double *out = values.data();
    pot.hessianVectorImpl(in, v.data(), out);
    pot.hessianImpl(in, out + dim);
    if (ad) {
      out += dim * (dim + 1);
      pot.hessianVectorAdImpl(in, v.data(), out);
      pot.hessianAdImpl(in, out + dim);
    }
    return values;
  };
  for (const Cell &cell : {kCube, kSlanted}) {
    for (const open_rows::Open &open : open_rows::openings(cell)) {
      INFO(open.name);
      const std::vector<double> got = all(open.zero);
      const std::vector<double> want = all(open.wide);
      for (std::size_t k = 0; k < got.size(); ++k) {
        INFO("value " << k);
        REQUIRE_THAT(got[k], WithinAbs(want[k], 1e-8));
      }
    }
  }
}

} // namespace

TEST_CASE("Pair potentials sum every image of a slab and a wire",
          "[images][open-rows]") {
  requireShortCells(rgpot::LJPot(), 18);
  requireShortCells(
      rgpot::LJPot(rgpot::LJConfig{.cutoff = 7.0, .switch_width = 1.0}), 18);
  requireShortCells(rgpot::MorsePot(), 78);
  requireShortCells(rgpot::BornPot(), 11);
  rgpot::BuckinghamConfig exp6;
  exp6.A = 1000.0;
  exp6.rho = 0.3;
  exp6.C = 10.0;
  requireShortCells(rgpot::BuckinghamPot(exp6), 18);
  requireShortCells(rgpot::MiePot(), 18);
}

TEST_CASE("Hessians sum every image of a slab and a wire",
          "[images][open-rows][hessian]") {
  requireHessians(rgpot::LJPot(), true);
  requireHessians(rgpot::MorsePot(), false);
}

TEST_CASE("MEAM, D2 and EMT take a slab and a wire", "[images][open-rows]") {
  const std::string data = "CppCore/tests/data/meam/";
  rgpot::MEAMConfig nickel;
  nickel.library = data + "library.meam";
  nickel.parameters = data + "Ni.meam";
  nickel.elements = {"Ni"};
  // The configured stress is written without a request.
  nickel.stress = true;
  // Its forces reach 500 eV/Angstrom here.
  requireShortCells(rgpot::MEAMPot(nickel), 28, 1e-7);

  // The sum to 50 Angstrom has millions of terms.
  rgpot::D2Config grimme;
  grimme.cutoff = 20.0;
  requireShortCells(rgpot::D2Pot(grimme), 14);

  // EMT needs faces 10.965 Angstrom apart.
  const std::vector<int> copper(kPositions.size() / 3, 29);
  Cell wide = kSlanted;
  for (double &x : wide) {
    x *= 2.2;
  }
  std::vector<double> positions = kPositions;
  positions[3] = 11.4; // Bound to the first atom across the first row.
  open_rows::requireOpen(rgpot::EMTPot(), copper, positions, wide, 1e-9, 1e-9);
}

TEST_CASE("CPMD's D2 takes a slab and a wire", "[images][open-rows]") {
  // One image of a pair counts in any cell.
  requireShortCells(rgpot::D2CpmdPot(), 14);
}

TEST_CASE("The GROMACS and OpenMM backends take a slab and a wire",
          "[images][open-rows]") {
  const rgpot::ExternalLjConfig config;
  requireShortCells(rgpot::GromacsPot(config), 18);
  requireShortCells(rgpot::OpenMMPot(config), 18);
}

TEST_CASE("Only a cell with one or two rows of zeros is changed",
          "[images][open-rows]") {
  const std::vector<int> numbers(kPositions.size() / 3, 18);
  rgpot::ForceInput in{numbers.size(), kPositions.data(), numbers.data(),
                       kSlanted.data()};
  in.compute_stress = true;
  const rgpot::nlist::ClosedInput whole(in, 5.0);
  REQUIRE_FALSE(whole.changed());
  REQUIRE(whole.get().box == kSlanted.data());
  REQUIRE(whole.get().compute_stress);

  const Cell none{};
  in.box = none.data();
  REQUIRE_FALSE(rgpot::nlist::ClosedInput(in, 5.0).changed());
  in.box = nullptr;
  REQUIRE_FALSE(rgpot::nlist::ClosedInput(in, 5.0).changed());

  Cell slab = kSlanted;
  slab[3] = slab[4] = slab[5] = 0.0;
  in.box = slab.data();
  const rgpot::nlist::ClosedInput closed(in, 5.0);
  REQUIRE(closed.changed());
  REQUIRE_FALSE(closed.get().compute_stress);
  for (std::size_t k : {0, 1, 2, 6, 7, 8}) {
    REQUIRE(closed.get().box[k] == slab[k]);
  }

  // Two rows along one line span no plane, so there is no open direction.
  const Cell line{6.0, 0, 0, 12.0, 0, 0, 0, 0, 0};
  in.box = line.data();
  REQUIRE_THROWS_AS(rgpot::nlist::ClosedInput(in, 5.0), std::invalid_argument);
}
