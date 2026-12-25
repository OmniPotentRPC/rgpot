// MIT License
// Copyright 2023--present rgpot developers
//
// The Fortran kernels in cells that are short compared with their cutoff.

#include <array>
#include <cmath>
#include <cstddef>
#include <string>
#include <vector>

#include <catch2/catch_all.hpp>

#include "ImageSums.hpp"
#include "rgpot/fortran/FortranPots.hpp"

using namespace rgpot::fortranpots;

TEST_CASE("Fortran silicon kernels sum every periodic image",
          "[fortran][images]") {
  image_sums::requireFrames(SWPot{}, "sw_eon");
  image_sums::requireFrames(TersoffPot{}, "tersoff_si");
  // Cells with carbon go to TersoffSiC.
  image_sums::requireFrames(TersoffPot{}, "tersoff_sic");
  image_sums::requireFrames(EDIPPot{}, "edip");
  image_sums::requireFrames(LenoskyPot{}, "lenosky");
}

TEST_CASE("Fortran metal kernels sum every periodic image",
          "[fortran][images]") {
  image_sums::requireFrames(EAMAlPot{}, "eam_al");
  image_sums::requireFrames(CuH2Pot{}, "cuh2");
  image_sums::requireFrames(FeHePot{}, "fehe");
}

TEST_CASE("A Fortran kernel sums every image of a slab and a wire",
          "[fortran][images]") {
  image_sums::requireOpenRows(SWPot{}, "sw_eon");
  image_sums::requireOpenRows(TersoffPot{}, "tersoff_si");
  image_sums::requireOpenRows(TersoffPot{}, "tersoff_sic");
  image_sums::requireOpenRows(EDIPPot{}, "edip");
  image_sums::requireOpenRows(LenoskyPot{}, "lenosky");
  image_sums::requireOpenRows(EAMAlPot{}, "eam_al");
  image_sums::requireOpenRows(CuH2Pot{}, "cuh2");
  image_sums::requireOpenRows(FeHePot{}, "fehe");
}

TEST_CASE("A batch of slabs is each slab", "[fortran][images]") {
  const auto batch = [](auto pot, const std::string &file) {
    const image_sums::Frame frame = image_sums::frameOf(file, "sheared");
    for (const open_rows::Open &open : open_rows::openings(frame.cell)) {
      INFO(file << ", " << open.name);
      const image_sums::Result many = image_sums::evaluate(
          pot, frame.numbers, frame.positions, open.zero, false);
      const open_rows::Terms one = open_rows::evaluate(
          pot, frame.numbers, frame.positions, open.zero, false);
      REQUIRE(many.energy == one.energy);
      REQUIRE(many.forces == one.forces);
    }
  };
  batch(SWPot{}, "sw_eon");
  batch(LenoskyPot{}, "lenosky");
}

TEST_CASE("Hydrogen in water folds along the rows of a slab and a wire",
          "[fortran][images]") {
  const std::vector<double> positions{0.76, 0.59, 1.40, -0.76, 0.59, 1.40,
                                      3.76, 2.59, 4.10, 2.24,  2.59, 4.10,
                                      0.00, 0.00, 1.40, 3.00,  2.00, 4.10,
                                      5.90, 5.30, 5.70};
  const std::vector<int> numbers{1, 1, 1, 1, 8, 8, 1};
  const std::array<double, 9> cell{6.5, 0.4, 0, 0.7, 6.1, 0.3, -0.5, 0.2, 6.8};
  open_rows::requireOpen(WaterHPot{}, numbers, positions, cell, 1e-9, 1e-9);
}

TEST_CASE("The Cu-H Hessian-vector product of a slab and a wire",
          "[fortran][images][hessian]") {
  const image_sums::Frame frame = image_sums::frameOf("cuh2", "sheared");
  const CuH2Pot pot;
  const std::vector<double> v(frame.positions.size(), 0.3);
  const auto product = [&](const std::array<double, 9> &cell) {
    std::vector<double> direction = v;
    direction[1] = -0.8;
    std::vector<double> hv(v.size());
    pot.hessianVectorImpl({.nAtoms = frame.numbers.size(),
                           .pos = frame.positions.data(),
                           .atmnrs = frame.numbers.data(),
                           .box = cell.data()},
                          direction.data(), hv.data());
    return hv;
  };
  for (const open_rows::Open &open : open_rows::openings(frame.cell)) {
    INFO(open.name);
    const std::vector<double> got = product(open.zero);
    const std::vector<double> want = product(open.wide);
    for (std::size_t k = 0; k < got.size(); ++k) {
      REQUIRE_THAT(got[k], Catch::Matchers::WithinAbs(want[k], 1e-8));
    }
  }
}

TEST_CASE("The Cu-H Hessian-vector product sums every periodic image",
          "[fortran][images][hessian]") {
  CuH2Pot pot;
  for (const image_sums::Frame &frame : image_sums::load("cuh2")) {
    DYNAMIC_SECTION(frame.name) {
      const std::size_t dim = frame.positions.size();
      std::vector<double> v(dim), hv(dim);
      for (std::size_t k = 0; k < dim; ++k) {
        v[k] = std::cos(1.7 * static_cast<double>(k) + 0.4);
      }
      pot.hessianVectorImpl({.nAtoms = frame.numbers.size(),
                             .pos = frame.positions.data(),
                             .atmnrs = frame.numbers.data(),
                             .box = frame.cell.data()},
                            v.data(), hv.data());
      for (std::size_t k = 0; k < dim; ++k) {
        INFO("component " << k);
        auto force = [&](double t) {
          std::vector<double> positions = frame.positions;
          for (std::size_t c = 0; c < dim; ++c) {
            positions[c] += t * v[c];
          }
          return image_sums::evaluate(pot, frame.numbers, positions, frame.cell,
                                      false)
              .forces[k];
        };
        image_sums::requireSlope(force, 1e-4, -hv[k],
                                 image_sums::forceBound(frame));
      }
    }
  }
}

TEST_CASE("Results cached before the Fortran kernels summed every image miss",
          "[fortran][images][cache]") {
  // Those kernels left the cache key of a parameter-free kernel at 0.
  CHECK(SWPot{}.paramsKey() != 0);
  CHECK(TersoffPot{}.paramsKey() != 0);
  CHECK(EDIPPot{}.paramsKey() != 0);
  CHECK(LenoskyPot{}.paramsKey() != 0);
  CHECK(EAMAlPot{}.paramsKey() != 0);
  CHECK(CuH2Pot{}.paramsKey() != 0);
  CHECK(FeHePot{}.paramsKey() != 0);
}
