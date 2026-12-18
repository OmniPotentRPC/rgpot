// MIT License
// Copyright 2023--present rgpot developers
//
// rgpot::eam::exp, the exponential of the cell-list EAM kernel: a digest of
// 2^20 results that every instruction set and C library must reproduce, the
// special values, the error against long double, and the distance from the C
// library's exp. EAMCellVerletTest calls this function in its direct pair
// loop, so its accuracy is checked here.

#include "rgpot/EAM/arm_exp.hpp"

#include <algorithm>
#include <cfloat>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <iostream>
#include <limits>
#include <random>
#include <vector>

namespace {

std::uint64_t bits_of(double x) {
  std::uint64_t u = 0;
  std::memcpy(&u, &x, sizeof(u));
  return u;
}

int g_fail = 0;

void expect_bits(double x, double got, double want, const char *what) {
  if (bits_of(got) == bits_of(want)) {
    return;
  }
  if (g_fail < 8) {
    std::cerr << what << " x=" << x << " got=" << bits_of(got)
              << " want=" << bits_of(want) << '\n';
  }
  ++g_fail;
}

/// A double in [lo, hi) from the top 53 bits of one generator output, the
/// same on every C++ library.
double uniform(std::mt19937_64 &rng, double lo, double hi) {
  return lo + static_cast<double>(rng() >> 11) * 0x1p-53 * (hi - lo);
}

/// An integer in [lo, hi] from one generator output.
int uniform_int(std::mt19937_64 &rng, int lo, int hi) {
  const std::uint64_t span = static_cast<std::uint64_t>(hi - lo) + 1;
  return lo + static_cast<int>(rng() % span);
}

/// Inputs spread over the whole domain, the EAM arguments, the table
/// boundaries (k ln2 / 128 +- ln2 / 256), and the overflow and underflow
/// edges.
std::vector<double> inputs(std::size_t n) {
  std::mt19937_64 rng(7);
  std::vector<double> x;
  x.reserve(n);
  while (x.size() < n) {
    switch (x.size() % 4) {
    case 0:
      x.push_back(uniform(rng, -750.0, 712.0));
      break;
    case 1:
      x.push_back(uniform(rng, -40.0, 2.0));
      break;
    case 2: {
      const double mid = (uniform_int(rng, -137600, 131072) + 0.5) *
                         0x1.62e42fefa39efp-1 / 128.0;
      x.push_back(std::nextafter(mid, (rng() & 1) ? 1e300 : -1e300));
      break;
    }
    default: {
      std::uint64_t u = rng();
      double v = 0;
      std::memcpy(&v, &u, sizeof(v));
      x.push_back(v);
      break;
    }
    }
  }
  return x;
}

} // namespace

int main() {
  const std::vector<double> x = inputs(std::size_t{1} << 20);
  std::vector<double> y(x.size());
  for (std::size_t i = 0; i < x.size(); ++i) {
    y[i] = rgpot::eam::exp(x[i]);
  }

  // FNV-1a over the result bits, NaNs folded to one pattern. A change in it
  // means the function changed, on that platform or everywhere.
  std::uint64_t h = 1469598103934665603ULL;
  for (double v : y) {
    const std::uint64_t u = std::isnan(v) ? 0x7ff8000000000000ULL : bits_of(v);
    for (int b = 0; b < 8; ++b) {
      h ^= (u >> (8 * b)) & 0xffu;
      h *= 1099511628211ULL;
    }
  }
  const std::uint64_t kDigest = 0xc0eebfc4d101a74dULL;
  if (h != kDigest) {
    std::cerr << "digest " << std::hex << h << " expected " << kDigest
              << std::dec << '\n';
    ++g_fail;
  }

  // Special values.
  using rgpot::eam::exp;
  const double inf = std::numeric_limits<double>::infinity();
  expect_bits(0.0, exp(0.0), 1.0, "exp(0)");
  expect_bits(-0.0, exp(-0.0), 1.0, "exp(-0)");
  expect_bits(inf, exp(inf), inf, "exp(inf)");
  expect_bits(-inf, exp(-inf), 0.0, "exp(-inf)");
  expect_bits(710.0, exp(710.0), inf, "overflow");
  expect_bits(-746.0, exp(-746.0), 0.0, "underflow");
  if (!std::isnan(exp(std::numeric_limits<double>::quiet_NaN()))) {
    std::cerr << "exp(NaN) is not NaN\n";
    ++g_fail;
  }
  if (!std::isfinite(exp(709.78)) || exp(709.79) != inf) {
    std::cerr << "overflow threshold\n";
    ++g_fail;
  }
  if (exp(-745.1) != std::numeric_limits<double>::denorm_min()) {
    std::cerr << "smallest subnormal result\n";
    ++g_fail;
  }

  // Error in ulps of the result for normal results. The worst over these
  // inputs is 0.505 ulp.
  // A faithfully rounded C library exp and this one are each one of the two
  // doubles around e^x, so they differ by at most one ulp. That half needs
  // no long double and runs where long double is double, as under MSVC.
  double worst_ref = 0.0;
  double worst_lib = 0.0;
  for (double v : x) {
    if (!(v > -708.0 && v < 709.0)) {
      continue;
    }
    const double got = exp(v);
    const double lib = std::exp(v);
    const double lib_ulp = std::ldexp(1.0, std::ilogb(lib) - 52);
    worst_lib = std::max(worst_lib, std::fabs(got - lib) / lib_ulp);
#if LDBL_MANT_DIG > DBL_MANT_DIG
    const long double ref = std::exp(static_cast<long double>(v));
    const double ulp =
        std::ldexp(1.0, std::ilogb(static_cast<double>(ref)) - 52);
    const double err = static_cast<double>(
        std::fabs(static_cast<long double>(got) - ref) / ulp);
    worst_ref = std::max(worst_ref, err);
#endif
  }
  std::cout << "max distance from the C library " << worst_lib << " ulp\n";
  if (!(worst_lib <= 1.0)) {
    std::cerr << "distance " << worst_lib << " ulp from the C library\n";
    ++g_fail;
  }
#if LDBL_MANT_DIG > DBL_MANT_DIG
  std::cout << "max error " << worst_ref << " ulp\n";
  if (!(worst_ref <= 0.52)) {
    std::cerr << "error " << worst_ref << " ulp exceeds the bound\n";
    ++g_fail;
  }
#endif

  if (g_fail != 0) {
    std::cerr << "fail " << g_fail << '\n';
    return 1;
  }
  std::cout << "ok digest " << std::hex << h << std::dec << '\n';
  return 0;
}
