// MIT License
// Copyright 2023--present rgpot developers
//
// Standalone shared-library consumer of rgpot_xckernel_dep (zero librgpot,
// zero OpenMP). Built and inspected by XcKernelElfHermeticity.

#include "rgpot/XcKernel/XcKernel.hpp"

#include <cmath>
#include <map>
#include <string>
#include <vector>

extern "C" __attribute__((visibility("default"))) int xck_probe_lda_smoke(void) {
  rgpot::XcKernel kernel("xck_lda_r_o1");
  const std::vector<double> chi{0.5, 0.25, -0.5, 0.25, -0.5, 0.75};
  const std::vector<double> weights{0.5, 0.25, 0.75};
  const std::vector<double> vrho{0.25, -0.5, 0.75};
  rgpot::XcGrid grid{};
  grid.npts = 3;
  grid.nbf = 2;
  grid.chi = chi.data();
  const std::map<std::string, const double *> scal{
      {"w", weights.data()},
      {"vrho", vrho.data()},
  };
  std::vector<double> out(4, 0.0);
  const int rc = kernel.contract(grid, scal, out.data());
  if (rc != 0) {
    return rc;
  }
  double expected[4] = {0.0, 0.0, 0.0, 0.0};
  for (int u = 0; u < 2; ++u) {
    for (int v = 0; v < 2; ++v) {
      double s = 0.0;
      for (int g = 0; g < 3; ++g) {
        s += chi[static_cast<std::size_t>(u * 3 + g)] * weights[static_cast<std::size_t>(g)] *
             vrho[static_cast<std::size_t>(g)] * chi[static_cast<std::size_t>(v * 3 + g)];
      }
      expected[u * 2 + v] = s;
    }
  }
  for (int i = 0; i < 4; ++i) {
    if (!std::isfinite(out[static_cast<std::size_t>(i)]) ||
        std::fabs(out[static_cast<std::size_t>(i)] - expected[i]) > 1e-14) {
      return 10 + i;
    }
  }
  return 0;
}
