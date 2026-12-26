// MIT License
// Copyright 2023--present rgpot developers
//
// The Fortran kernels in cells that are short compared with their cutoff.

#include <cmath>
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
