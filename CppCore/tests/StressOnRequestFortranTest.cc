// MIT License
// Copyright 2023--present rgpot developers

#include "rgpot/fortran/FortranPots.hpp"

#include "StressOnRequest.hpp"

TEST_CASE("Fortran Stillinger-Weber stress is the always-on tensor only on request",
          "[stress][fortran][sw]") {
  rgpot::fortranpots::SWPot pot;
  const std::array<double, 9> published = {
      1.8748758664755554e-05,   -2.2292808927570279e-17, -2.0558889947939942e-17,
      -2.2292808927570279e-17,  1.8748758664755554e-05,  -2.0558889947939942e-17,
      -2.0558889947939942e-17,  -2.0558889947939942e-17, 1.8748758664760758e-05};
  requireStressOnRequest(pot, diamondCell(5.431, 14), published, 1);
}

TEST_CASE("Fortran Tersoff stress is the always-on tensor only on request",
          "[stress][fortran][tersoff]") {
  rgpot::fortranpots::TersoffPot pot;
  const std::array<double, 9> published = {
      -0.00033918599737597064, -8.1001385111357362e-17, -7.7102922726318772e-17,
      -8.1001385111357362e-17, -0.00033918599737597167, -7.5543537772303341e-17,
      -7.7102922726318772e-17, -7.5543537772303341e-17, -0.00033918599737596745};
  requireStressOnRequest(pot, diamondCell(5.431, 14), published, 1);
}
