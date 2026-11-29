#pragma once
// MIT License
// Copyright 2023--present rgpot developers

// Shared geometries for the on-request stress checks. A request must
// return the same energy and forces as a force-only call, and the same
// Cauchy stress the always-on kernels publish.

#include <array>
#include <cmath>
#include <tuple>
#include <vector>

#include <catch2/catch_all.hpp>

#include "rgpot/ForceStructs.hpp"

struct StressSys {
  std::vector<double> pos;
  std::vector<int> z;
  std::array<double, 9> box{};
};

inline StressSys cubePair(double sep, double side, int za, int zb) {
  StressSys s;
  s.pos = {0.0, 0.0, 0.0, sep, 0.0, 0.0};
  s.z = {za, zb};
  s.box = {side, 0, 0, 0, side, 0, 0, 0, side};
  return s;
}

inline StressSys diamondCell(double a0, int z) {
  StressSys s;
  const double basis[8][3] = {{0.0, 0.0, 0.0},    {0.5, 0.5, 0.0},
                               {0.5, 0.0, 0.5},    {0.0, 0.5, 0.5},
                               {0.25, 0.25, 0.25}, {0.75, 0.75, 0.25},
                               {0.75, 0.25, 0.75}, {0.25, 0.75, 0.75}};
  for (const auto &b : basis) {
    s.pos.push_back(b[0] * a0);
    s.pos.push_back(b[1] * a0);
    s.pos.push_back(b[2] * a0);
    s.z.push_back(z);
  }
  s.box = {a0, 0, 0, 0, a0, 0, 0, 0, a0};
  return s;
}

inline StressSys copperCluster() {
  StressSys s;
  const double xyz[4][3] = {{8.1925, 8.1925, 8.1925},
                             {10.0, 10.0, 8.1925},
                             {10.0, 8.1925, 10.0},
                             {8.1925, 10.0, 10.0}};
  for (const auto &p : xyz) {
    s.pos.insert(s.pos.end(), p, p + 3);
    s.z.push_back(29);
  }
  s.box = {20, 0, 0, 0, 20, 0, 0, 0, 20};
  return s;
}

// `published` is the Cauchy stress of a build that computed stress on
// every call, and `has_published` is that build's has_stress. Zero
// `has_published` means there is no tensor to compare: a request must
// set has_stress and store a finite tensor. A force-only call must
// clear has_stress and the tensor either way. The output starts with a
// sentinel tensor, so a call that skips the stress leaves that sentinel
// and the check sees it. `exact` compares the requested tensor to
// `published` bit for bit, for a kernel whose stress arithmetic did not
// change.
template <class Pot>
void requireStressOnRequest(Pot &pot, const StressSys &s,
                            const std::array<double, 9> &published,
                            int has_published, bool exact = false) {
  auto eval = [&](bool ask) {
    std::vector<double> forces(s.pos.size(), 0.0);
    rgpot::ForceInput in{s.pos.size() / 3, s.pos.data(), s.z.data(),
                         s.box.data(), ask};
    rgpot::ForceOut out{};
    out.F = forces.data();
    out.has_stress = 7;
    for (int k = 0; k < 9; ++k) {
      out.stress[k] = static_cast<double>(k + 1);
    }
    pot.forceImpl(in, &out);
    std::array<double, 9> stress{};
    for (int k = 0; k < 9; ++k) {
      stress[static_cast<std::size_t>(k)] = out.stress[k];
    }
    return std::tuple{out.energy, std::move(forces), out.has_stress, stress};
  };

  const auto off = eval(false);
  const auto on = eval(true);
  REQUIRE(std::get<0>(off) == std::get<0>(on));
  REQUIRE(std::get<1>(off) == std::get<1>(on));
  REQUIRE(std::get<2>(off) == 0);
  for (double v : std::get<3>(off)) {
    REQUIRE(v == 0.0);
  }
  if (has_published == 0) {
    REQUIRE(std::get<2>(on) == 1);
    for (double v : std::get<3>(on)) {
      REQUIRE(std::isfinite(v));
    }
    return;
  }
  REQUIRE(std::get<2>(on) == 1);
  for (int k = 0; k < 9; ++k) {
    const double got = std::get<3>(on)[static_cast<std::size_t>(k)];
    const double want = published[static_cast<std::size_t>(k)];
    if (exact) {
      REQUIRE(got == want);
    } else {
      REQUIRE_THAT(got, Catch::Matchers::WithinAbs(want, 1e-9));
    }
  }
}
