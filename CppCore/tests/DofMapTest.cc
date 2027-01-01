// MIT License
// Copyright 2023--present rgpot developers

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <vector>

#include "rgpot/DofMap.hpp"
#include "rgpot/LennardJones/LJClusterPot.hpp"
#include "rgpot/LennardJones/LJPot.hpp"
#include "rgpot/Models/ModelPots.hpp"
#include "rgpot/Morse/MorsePot.hpp"

using Catch::Matchers::WithinAbs;
using Catch::Matchers::WithinRel;
using rgpot::dof::DofEvaluation;
using rgpot::dof::FreeAtomsMap;
using rgpot::dof::FrozenAtomsMap;
using rgpot::dof::RigidBodiesMap;
using rgpot::dof::RigidBody;
using rgpot::dof::RigidBodyForces;
using rgpot::dof::SiteGeometry;
using rgpot::dof::VariableCellMap;
using rgpot::types::AtomMatrix;

namespace {

std::array<std::array<double, 3>, 3> cubicBox(double L) {
  return {{{L, 0.0, 0.0}, {0.0, L, 0.0}, {0.0, 0.0, L}}};
}

double dist3(const AtomMatrix &pos, std::size_t i, std::size_t j) {
  const double dx = pos(i, 0) - pos(j, 0);
  const double dy = pos(i, 1) - pos(j, 1);
  const double dz = pos(i, 2) - pos(j, 2);
  return std::sqrt(dx * dx + dy * dy + dz * dz);
}

template <typename EvalFn>
std::vector<double> centralDifference(const std::vector<double> &q, double h,
                                      EvalFn &&eval_energy) {
  std::vector<double> fd(q.size(), 0.0);
  std::vector<double> qp = q;
  for (std::size_t k = 0; k < q.size(); ++k) {
    qp[k] = q[k] + h;
    const double ep = eval_energy(qp);
    qp[k] = q[k] - h;
    const double em = eval_energy(qp);
    qp[k] = q[k];
    fd[k] = (ep - em) / (2.0 * h);
  }
  return fd;
}

AtomMatrix makeWaterAndSpectators() {
  // Triatomic water-like molecule (atoms 0, 1, 2) + 2 asymmetric spectator
  // atoms (3, 4) so net force and all 3 torque components are non-zero.
  AtomMatrix pos(5, 3);
  pos(0, 0) = 0.0;
  pos(0, 1) = 0.0;
  pos(0, 2) = 0.0;
  pos(1, 0) = 0.96;
  pos(1, 1) = 0.0;
  pos(1, 2) = 0.0;
  pos(2, 0) = -0.24;
  pos(2, 1) = 0.93;
  pos(2, 2) = 0.0;
  pos(3, 0) = 2.15;
  pos(3, 1) = 0.65;
  pos(3, 2) = 0.45;
  pos(4, 0) = -0.85;
  pos(4, 1) = 2.05;
  pos(4, 2) = -0.75;
  return pos;
}

} // namespace

TEST_CASE("FreeAtomsMap is identity and leaves direct callers unaffected",
          "[dof][free]") {
  rgpot::LJConfig cfg;
  cfg.u0 = 0.8;
  cfg.cutoff = 6.0;
  cfg.psi = 1.1;
  cfg.switch_width = 1.0;
  rgpot::LJPot pot(cfg);

  AtomMatrix pos(3, 3);
  pos(0, 0) = 0.0;
  pos(0, 1) = 0.0;
  pos(0, 2) = 0.0;
  pos(1, 0) = 1.35;
  pos(1, 1) = 0.2;
  pos(1, 2) = -0.1;
  pos(2, 0) = 0.4;
  pos(2, 1) = 1.45;
  pos(2, 2) = 0.35;
  const std::vector<int> z = {18, 18, 18};
  const auto box = cubicBox(20.0);

  const auto [e_before, f_before, v_before] = pot(pos, z, box);

  FreeAtomsMap map(3);
  REQUIRE(map.nAtoms() == 3);
  REQUIRE(map.nDof() == 9);

  const std::vector<double> q = map.pack(pos);
  REQUIRE(q.size() == 9);
  const AtomMatrix roundtrip = map.forward(q);
  for (std::size_t i = 0; i < 3; ++i) {
    for (std::size_t d = 0; d < 3; ++d) {
      CHECK(roundtrip(i, d) == pos(i, d));
    }
  }

  const DofEvaluation res = map.evaluate(pot, q, z, box, true);
  CHECK(res.energy == e_before);
  CHECK(res.variance == v_before);
  CHECK(res.has_stress);
  for (std::size_t i = 0; i < 3; ++i) {
    for (std::size_t d = 0; d < 3; ++d) {
      CHECK(res.site_forces(i, d) == f_before(i, d));
      CHECK(res.gradient[3 * i + d] == -f_before(i, d));
    }
  }

  const auto [e_after, f_after, v_after] = pot(pos, z, box);
  CHECK(e_after == e_before);
  CHECK(v_after == v_before);
  for (std::size_t i = 0; i < 3; ++i) {
    for (std::size_t d = 0; d < 3; ++d) {
      CHECK(f_after(i, d) == f_before(i, d));
    }
  }

  CHECK_THROWS_AS(map.forward({1.0, 2.0}), std::invalid_argument);
  std::vector<double> bad(9, 0.0);
  bad[4] = std::numeric_limits<double>::quiet_NaN();
  CHECK_THROWS_AS(map.forward(bad), std::invalid_argument);
}

TEST_CASE("FrozenAtomsMap zeroes frozen directions and preserves energy",
          "[dof][frozen]") {
  rgpot::LJConfig cfg;
  cfg.u0 = 0.6;
  cfg.cutoff = 6.0;
  cfg.psi = 1.15;
  cfg.switch_width = 1.0;
  rgpot::LJPot pot(cfg);

  AtomMatrix pos(4, 3);
  pos(0, 0) = 0.1;
  pos(0, 1) = -0.2;
  pos(0, 2) = 0.05;
  pos(1, 0) = 1.45;
  pos(1, 1) = 0.15;
  pos(1, 2) = -0.2;
  pos(2, 0) = 0.35;
  pos(2, 1) = 1.5;
  pos(2, 2) = 0.4;
  pos(3, 0) = -0.9;
  pos(3, 1) = 0.85;
  pos(3, 2) = 1.1;
  const std::vector<int> z = {18, 18, 18, 18};
  const auto box = cubicBox(20.0);

  const auto [e_ref, f_ref, v_ref] = pot(pos, z, box);
  (void)v_ref;

  SECTION("per-atom per-direction mask matching readcon fixed[3]") {
    const std::vector<std::array<std::uint8_t, 3>> mask = {
        {1, 1, 1}, {0, 1, 0}, {0, 0, 1}, {1, 0, 0}};
    FrozenAtomsMap map(pos, mask);
    REQUIRE(map.nAtoms() == 4);
    REQUIRE(map.nDof() == 6);

    const DofEvaluation proj = map.evaluateProjected(pot, pos, z, box);
    CHECK(proj.energy == e_ref);
    REQUIRE(proj.gradient.size() == 12);
    for (std::size_t i = 0; i < 4; ++i) {
      for (std::size_t d = 0; d < 3; ++d) {
        if (mask[i][d] != 0) {
          CHECK(proj.gradient[3 * i + d] == 0.0);
        } else {
          CHECK(proj.gradient[3 * i + d] == -f_ref(i, d));
        }
      }
    }

    const AtomMatrix pf = map.projectForces(f_ref);
    for (std::size_t i = 0; i < 4; ++i) {
      for (std::size_t d = 0; d < 3; ++d) {
        CHECK(pf(i, d) == (mask[i][d] != 0 ? 0.0 : f_ref(i, d)));
      }
    }

    const std::vector<double> q = map.pack(pos);
    const DofEvaluation reduced = map.evaluate(pot, q, z, box);
    CHECK(reduced.energy == e_ref);
    REQUIRE(reduced.gradient.size() == 6);

    const auto fd = centralDifference(q, 1.0e-6, [&](const auto &qv) {
      return map.evaluate(pot, qv, z, box).energy;
    });
    for (std::size_t k = 0; k < q.size(); ++k) {
      CHECK_THAT(reduced.gradient[k], WithinAbs(fd[k], 1.0e-7));
    }
  }

  SECTION("per-atom boolean mask and all-frozen edge case") {
    FrozenAtomsMap half(pos, std::vector<std::uint8_t>{1, 0, 1, 0});
    REQUIRE(half.nDof() == 6);
    const DofEvaluation proj = half.evaluateProjected(pot, pos, z, box);
    CHECK(proj.energy == e_ref);
    for (std::size_t d = 0; d < 3; ++d) {
      CHECK(proj.gradient[d] == 0.0);
      CHECK(proj.gradient[6 + d] == 0.0);
      CHECK(proj.gradient[3 + d] == -f_ref(1, d));
      CHECK(proj.gradient[9 + d] == -f_ref(3, d));
    }

    FrozenAtomsMap all_frozen(pos, std::vector<std::uint8_t>{1, 1, 1, 1});
    REQUIRE(all_frozen.nDof() == 0);
    const DofEvaluation res = all_frozen.evaluate(pot, {}, z, box);
    CHECK(res.energy == e_ref);
    CHECK(res.gradient.empty());
  }

  SECTION("validation errors") {
    CHECK_THROWS_AS(FrozenAtomsMap(pos, std::vector<std::uint8_t>{1, 0}),
                    std::invalid_argument);
    FrozenAtomsMap map(pos, std::vector<std::uint8_t>{1, 0, 0, 0});
    CHECK_THROWS_AS(map.forward({1.0}), std::invalid_argument);
  }
}

TEST_CASE("RigidBodiesMap triatomic force and torque match central differences",
          "[dof][rigid]") {
  rgpot::LJClusterConfig cfg;
  cfg.u0 = 0.5;
  cfg.cutoff = 8.0;
  cfg.psi = 1.3;
  cfg.switch_width = 1.5;
  rgpot::LJClusterPot pot(cfg);

  const AtomMatrix pos0 = makeWaterAndSpectators();
  const std::vector<int> z = {8, 1, 1, 18, 18};
  const auto box = cubicBox(30.0);

  const auto [water, com0] =
      RigidBody::fromPositions({0, 1, 2}, pos0, {15.999, 1.008, 1.008});

  // Spectators (atoms 3, 4) are frozen; only the rigid triatomic moves (6 DoF).
  const std::vector<std::array<std::uint8_t, 3>> fixed_spectators = {
      {0, 0, 0}, {0, 0, 0}, {0, 0, 0}, {1, 1, 1}, {1, 1, 1}};
  RigidBodiesMap map(pos0, {water}, fixed_spectators);
  REQUIRE(map.nAtoms() == 5);
  REQUIRE(map.nBodies() == 1);
  REQUIRE(map.nFreeUngrouped() == 0);
  REQUIRE(map.nDof() == 6);

  const double d01_ref = dist3(pos0, 0, 1);
  const double d02_ref = dist3(pos0, 0, 2);
  const double d12_ref = dist3(pos0, 1, 2);

  const std::vector<std::array<double, 3>> orientations = {
      {0.0, 0.0, 0.0},          // exact identity (J_L = I)
      {3.0e-6, -2.0e-6, 4.0e-6}, // Taylor series regime (phi^2 < 1e-8)
      {0.7, -1.1, 0.4},         // general large angle (J_L != I)
      {2.1, -1.8, 1.4},         // large angle near pi (~3.10 rad)
  };

  for (const auto &theta : orientations) {
    const std::array<double, 3> centre = {com0[0] + 0.15, com0[1] - 0.12,
                                          com0[2] + 0.08};
    const std::vector<double> q = map.pack({centre}, {theta});

    const auto [eval, bf] = map.evaluateBodies(pot, q, z, box);
    REQUIRE(bf.forces.size() == 1);
    REQUIRE(bf.torques.size() == 1);
    REQUIRE(bf.rotvec_gradients.size() == 1);
    REQUIRE(eval.gradient.size() == 6);

    // Rigid geometry is preserved exactly.
    CHECK_THAT(dist3(eval.site_positions, 0, 1), WithinAbs(d01_ref, 1.0e-13));
    CHECK_THAT(dist3(eval.site_positions, 0, 2), WithinAbs(d02_ref, 1.0e-13));
    CHECK_THAT(dist3(eval.site_positions, 1, 2), WithinAbs(d12_ref, 1.0e-13));

    // Non-trivial net force and torque exist for the asymmetric configuration.
    const double f_norm = std::sqrt(bf.forces[0][0] * bf.forces[0][0] +
                                    bf.forces[0][1] * bf.forces[0][1] +
                                    bf.forces[0][2] * bf.forces[0][2]);
    const double tau_norm = std::sqrt(bf.torques[0][0] * bf.torques[0][0] +
                                      bf.torques[0][1] * bf.torques[0][1] +
                                      bf.torques[0][2] * bf.torques[0][2]);
    CHECK(f_norm > 1.0e-3);
    CHECK(tau_norm > 1.0e-3);

    // Central finite difference in the 6 rigid coordinates (c, theta).
    const auto fd = centralDifference(q, 1.0e-6, [&](const auto &qv) {
      return map.evaluate(pot, qv, z, box).energy;
    });
    for (std::size_t k = 0; k < 6; ++k) {
      CHECK_THAT(eval.gradient[k], WithinAbs(fd[k], 1.0e-7));
    }

    // Net force equals -dE/dc.
    for (std::size_t d = 0; d < 3; ++d) {
      CHECK_THAT(bf.forces[0][d], WithinAbs(-fd[d], 1.0e-7));
    }

    // Spatial torque equals -dE/d(omega) for an infinitesimal spatial rotation
    // r_a -> c + exp([h e_d]_x) (r_a - c).
    const double h = 1.0e-6;
    for (std::size_t d = 0; d < 3; ++d) {
      auto rotatedEnergy = [&](double angle) {
        std::array<double, 3> omega{0.0, 0.0, 0.0};
        omega[d] = angle;
        const auto dR = RigidBodiesMap::rotationMatrix(omega);
        AtomMatrix p = eval.site_positions;
        for (std::size_t idx : water.atom_indices) {
          const double rx = p(idx, 0) - centre[0];
          const double ry = p(idx, 1) - centre[1];
          const double rz = p(idx, 2) - centre[2];
          p(idx, 0) = centre[0] + dR[0] * rx + dR[1] * ry + dR[2] * rz;
          p(idx, 1) = centre[1] + dR[3] * rx + dR[4] * ry + dR[5] * rz;
          p(idx, 2) = centre[2] + dR[6] * rx + dR[7] * ry + dR[8] * rz;
        }
        return std::get<0>(pot(p, z, box));
      };
      const double tau_fd = -(rotatedEnergy(h) - rotatedEnergy(-h)) / (2.0 * h);
      CHECK_THAT(bf.torques[0][d], WithinAbs(tau_fd, 1.0e-7));
    }

    if (theta[0] == 0.0 && theta[1] == 0.0 && theta[2] == 0.0) {
      for (std::size_t d = 0; d < 3; ++d) {
        CHECK_THAT(bf.rotvec_gradients[0][d],
                   WithinAbs(-bf.torques[0][d], 1.0e-14));
      }
    }
  }
}

TEST_CASE("RigidBodiesMap mixes multiple bodies with free and frozen sites",
          "[dof][rigid]") {
  rgpot::MorseConfig cfg;
  cfg.De = 0.5;
  cfg.a = 1.4;
  cfg.re = 1.8;
  cfg.cutoff = 8.0;
  cfg.switch_width = 1.0;
  rgpot::MorsePot pot(cfg);

  AtomMatrix pos(7, 3);
  // Body 0 (triatomic)
  pos(0, 0) = 0.0;
  pos(0, 1) = 0.0;
  pos(0, 2) = 0.0;
  pos(1, 0) = 0.95;
  pos(1, 1) = 0.1;
  pos(1, 2) = 0.0;
  pos(2, 0) = -0.2;
  pos(2, 1) = 0.92;
  pos(2, 2) = 0.15;
  // Body 1 (diatomic)
  pos(3, 0) = 2.4;
  pos(3, 1) = 0.5;
  pos(3, 2) = 0.3;
  pos(4, 0) = 3.35;
  pos(4, 1) = 1.1;
  pos(4, 2) = -0.2;
  // Atom 5: partially frozen (z fixed), Atom 6: fully free
  pos(5, 0) = 1.2;
  pos(5, 1) = 2.1;
  pos(5, 2) = -0.8;
  pos(6, 0) = -1.1;
  pos(6, 1) = 1.7;
  pos(6, 2) = 0.9;

  const auto [b0, c0] = RigidBody::fromPositions({0, 1, 2}, pos);
  const auto [b1, c1] = RigidBody::fromPositions({3, 4}, pos);
  const std::vector<std::array<std::uint8_t, 3>> fixed = {
      {0, 0, 0}, {0, 0, 0}, {0, 0, 0}, {0, 0, 0},
      {0, 0, 0}, {0, 0, 1}, {0, 0, 0}};
  RigidBodiesMap map(pos, {b0, b1}, fixed);
  REQUIRE(map.nBodies() == 2);
  REQUIRE(map.nFreeUngrouped() == 5);
  REQUIRE(map.nDof() == 17);

  const std::vector<int> z(7, 78);
  const auto box = cubicBox(30.0);
  const std::vector<double> q =
      map.pack({c0, c1}, {{0.35, -0.5, 0.2}, {-0.6, 0.4, 0.85}}, &pos);
  const DofEvaluation eval = map.evaluate(pot, q, z, box);
  const auto fd = centralDifference(q, 1.0e-6, [&](const auto &qv) {
    return map.evaluate(pot, qv, z, box).energy;
  });
  for (std::size_t k = 0; k < q.size(); ++k) {
    CHECK_THAT(eval.gradient[k], WithinAbs(fd[k], 1.0e-7));
  }

  // Validation checks
  CHECK_THROWS_AS(RigidBody::fromPositions({0, 0}, pos), std::invalid_argument);
  CHECK_THROWS_AS(RigidBody::fromPositions({0, 1}, pos, {1.0, -1.0}),
                  std::invalid_argument);
  CHECK_THROWS_AS(RigidBodiesMap(pos, {b0, b0}), std::invalid_argument);
}

TEST_CASE("VariableCellMap gradients match central differences on orthorhombic "
          "and triclinic cells",
          "[dof][cell]") {
  rgpot::LJConfig cfg;
  cfg.u0 = 0.5;
  cfg.cutoff = 4.5;
  cfg.psi = 1.3;
  cfg.switch_width = 1.0;
  rgpot::LJPot pot(cfg);

  const std::vector<int> z = {18, 18, 18, 18};

  auto checkCell = [&](const std::array<std::array<double, 3>, 3> &box,
                       const AtomMatrix &pos) {
    VariableCellMap map(4);
    REQUIRE(map.nAtoms() == 4);
    REQUIRE(map.nFreeSiteDof() == 12);
    REQUIRE(map.nFreeCellDof() == 9);
    REQUIRE(map.nDof() == 21);

    const std::vector<double> q = map.pack(pos, box);
    const SiteGeometry rt = map.forward(q);
    for (std::size_t i = 0; i < 4; ++i) {
      for (std::size_t d = 0; d < 3; ++d) {
        CHECK_THAT(rt.positions(i, d), WithinAbs(pos(i, d), 1.0e-13));
      }
    }
    for (std::size_t i = 0; i < 3; ++i) {
      for (std::size_t j = 0; j < 3; ++j) {
        CHECK_THAT(rt.box[i][j], WithinAbs(box[i][j], 1.0e-13));
      }
    }

    const DofEvaluation eval = map.evaluate(pot, q, z);
    REQUIRE(eval.has_stress);
    REQUIRE(eval.gradient.size() == 21);

    const auto fd = centralDifference(q, 1.0e-6, [&](const auto &qv) {
      const SiteGeometry g = map.forward(qv);
      return std::get<0>(pot(g.positions, z, g.box));
    });
    for (std::size_t k = 0; k < q.size(); ++k) {
      CAPTURE(k, eval.gradient[k], fd[k]);
      CHECK_THAT(eval.gradient[k], WithinAbs(fd[k], 1.0e-6));
    }
  };

  SECTION("orthorhombic cell") {
    const std::array<std::array<double, 3>, 3> box = {
        {{6.2, 0.0, 0.0}, {0.0, 5.8, 0.0}, {0.0, 0.0, 6.5}}};
    AtomMatrix pos(4, 3);
    pos(0, 0) = 0.3;
    pos(0, 1) = 0.4;
    pos(0, 2) = 0.2;
    pos(1, 0) = 2.1;
    pos(1, 1) = 0.9;
    pos(1, 2) = 1.1;
    pos(2, 0) = 1.2;
    pos(2, 1) = 2.8;
    pos(2, 2) = 2.4;
    pos(3, 0) = 3.9;
    pos(3, 1) = 3.5;
    pos(3, 2) = 0.7;
    checkCell(box, pos);
  }

  SECTION("triclinic sheared cell") {
    const std::array<std::array<double, 3>, 3> box = {
        {{6.2, 0.7, -0.4}, {0.5, 5.9, 0.8}, {-0.3, 0.6, 6.4}}};
    AtomMatrix pos(4, 3);
    pos(0, 0) = 0.4;
    pos(0, 1) = 0.5;
    pos(0, 2) = 0.3;
    pos(1, 0) = 2.3;
    pos(1, 1) = 1.1;
    pos(1, 2) = 0.9;
    pos(2, 0) = 1.0;
    pos(2, 1) = 3.1;
    pos(2, 2) = 2.2;
    pos(3, 0) = 4.1;
    pos(3, 1) = 3.4;
    pos(3, 2) = 1.4;
    checkCell(box, pos);
  }

  SECTION("masked sites and cell entries") {
    const std::array<std::array<double, 3>, 3> box = {
        {{6.0, 0.4, 0.0}, {0.0, 5.9, 0.3}, {0.2, 0.0, 6.1}}};
    AtomMatrix pos(4, 3);
    pos(0, 0) = 0.2;
    pos(0, 1) = 0.3;
    pos(0, 2) = 0.4;
    pos(1, 0) = 2.0;
    pos(1, 1) = 0.8;
    pos(1, 2) = 1.2;
    pos(2, 0) = 1.1;
    pos(2, 1) = 2.7;
    pos(2, 2) = 2.3;
    pos(3, 0) = 3.6;
    pos(3, 1) = 3.2;
    pos(3, 2) = 0.8;

    const std::vector<std::array<std::uint8_t, 3>> fixed_sites = {
        {1, 1, 1}, {0, 1, 0}, {0, 0, 0}, {1, 0, 1}};
    // Keep only diagonal cell entries free (indices 0, 4, 8).
    const std::array<std::uint8_t, 9> fixed_cell = {0, 1, 1, 1, 0, 1, 1, 1, 0};
    VariableCellMap map(pos, box, fixed_sites, fixed_cell);
    REQUIRE(map.nFreeSiteDof() == 6);
    REQUIRE(map.nFreeCellDof() == 3);
    REQUIRE(map.nDof() == 9);

    const std::vector<double> q = map.pack(pos, box);
    const DofEvaluation eval = map.evaluate(pot, q, z);
    const auto fd = centralDifference(q, 1.0e-6, [&](const auto &qv) {
      const SiteGeometry g = map.forward(qv);
      return std::get<0>(pot(g.positions, z, g.box));
    });
    for (std::size_t k = 0; k < q.size(); ++k) {
      CHECK_THAT(eval.gradient[k], WithinAbs(fd[k], 1.0e-6));
    }
  }

  SECTION("error cases: singular cell and potential without stress") {
    const std::array<std::array<double, 3>, 3> singular = {
        {{5.0, 0.0, 0.0}, {10.0, 0.0, 0.0}, {0.0, 0.0, 5.0}}};
    AtomMatrix pos(1, 3);
    pos(0, 0) = 0.0;
    pos(0, 1) = 0.0;
    pos(0, 2) = 0.0;
    CHECK_THROWS_AS(VariableCellMap(pos, singular), std::invalid_argument);

    rgpot::MullerBrownPot mb;
    VariableCellMap map(1);
    const auto box = cubicBox(10.0);
    const std::vector<double> q = map.pack(pos, box);
    CHECK_THROWS_AS(map.evaluate(mb, q, {1}), std::runtime_error);

    // With all cell entries fixed, a non-stress potential still works.
    const std::array<std::uint8_t, 9> all_fixed = {1, 1, 1, 1, 1, 1, 1, 1, 1};
    VariableCellMap fixed_cell_map(pos, box, {}, all_fixed);
    const std::vector<double> qf = fixed_cell_map.pack(pos, box);
    const DofEvaluation res = fixed_cell_map.evaluate(mb, qf, {1});
    REQUIRE(res.gradient.size() == 3);
  }
}
