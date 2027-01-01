// MIT License
// Copyright 2023--present rgpot developers
//
// libxtb is Fortran with an ISO_C_BINDING C API (xtb.h). Unit tests exercise
// that C contract carefully:
//   - opaque handle create / destroy (xtb_new* / xtb_del*)
//   - xtb_releaseOutput on each environment
//   - first force: xtb_newMolecule + loadGFN*; later: xtb_updateMolecule
//   - serial multi-handle lifecycle (independent ISO_C handle sets)
//   - method switch only after full destroy of previous handles
//   - linked XTBPot vs dlopen libxtb_engine (same C semantics)
// Tags: [xtb][capi] [xtb][linked] [xtb][dlopen]

#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <cstdlib>
#include <exception>
#include <stdexcept>
#include <limits>
#include <memory>
#include <string>
#include <utility>
#include <vector>

#include "rgpot/XTBPot/XTBDlopen.hpp"
#include "rgpot/XTBPot/XTBPot.hpp"
#include "rgpot/types/AtomMatrix.hpp"

#include "CoincidentAtoms.hpp"
#include "XtbHotClusters.hpp"

#ifdef RGPOT_HAS_CACHE
#include "TestTempDir.hpp"
#include "rgpot/PotentialCache.hpp"
#endif

using rgpot::types::AtomMatrix;
using Catch::Matchers::WithinAbs;

// Water (Å): O + 2H
static const double kWaterPos[] = {
    0.00000000, 0.00000000,  0.11779000,  // O
    0.00000000, 0.75545000,  -0.47116000, // H
    0.00000000, -0.75545000, -0.47116000  // H
};
static const int kWaterZ[] = {8, 1, 1};

static void fill_water(AtomMatrix &positions, std::vector<int> &atmtypes,
                       std::array<std::array<double, 3>, 3> &box) {
  // Caller constructs positions(3,3).
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j)
      positions(static_cast<size_t>(i), static_cast<size_t>(j)) =
          kWaterPos[i * 3 + j];
  atmtypes.assign(kWaterZ, kWaterZ + 3);
  box = {{{100.0, 0.0, 0.0}, {0.0, 100.0, 0.0}, {0.0, 0.0, 100.0}}};
}

static void displace_water(AtomMatrix &positions, double delta) {
  // Break exact symmetry slightly; still a valid bound geometry.
  positions(1, 1) += delta;
  positions(2, 1) -= delta;
}

static void require_finite_forces(const AtomMatrix &forces, size_t n) {
  REQUIRE(forces.rows() == n);
  REQUIRE(forces.cols() == 3);
  for (size_t i = 0; i < n; ++i)
    for (size_t j = 0; j < 3; ++j)
      REQUIRE(std::isfinite(forces(i, j)));
}

static void require_zero_net_force(const AtomMatrix &forces, double tol) {
  double fx = 0, fy = 0, fz = 0;
  for (size_t i = 0; i < forces.rows(); ++i) {
    fx += forces(i, 0);
    fy += forces(i, 1);
    fz += forces(i, 2);
  }
  REQUIRE_THAT(fx, WithinAbs(0.0, tol));
  REQUIRE_THAT(fy, WithinAbs(0.0, tol));
  REQUIRE_THAT(fz, WithinAbs(0.0, tol));
}

static rgpot::XTBDlopenConfig dlopen_cfg(const rgpot::XTBConfig &xtb) {
  rgpot::XTBDlopenConfig c;
  c.xtb = xtb;
  if (const char *eng = std::getenv("RGPOT_XTB_ENGINE"))
    if (eng && *eng)
      c.engine_path = eng;
  return c;
}

// ---------------------------------------------------------------------------
// Linked XTBPot (build-time libxtb)
// ---------------------------------------------------------------------------

TEST_CASE("XTBPot GFN2 water energy and force conservation", "[xtb][linked]") {
  rgpot::XTBPot pot;
  AtomMatrix positions(3, 3);
  std::vector<int> atmtypes;
  std::array<std::array<double, 3>, 3> box{};
  fill_water(positions, atmtypes, box);

  auto [energy, forces, variance] = pot(positions, atmtypes, box);
  (void)variance;

  REQUIRE(std::isfinite(energy));
  // GFN2-xTB water ≈ -5.07 Ha ≈ -137.9 eV
  REQUIRE(energy < 0.0);
  REQUIRE_THAT(energy, WithinAbs(-137.9, 1.0));
  require_finite_forces(forces, 3);
  require_zero_net_force(forces, 1e-6);
}

TEST_CASE("XTBPot does not advertise stress and refuses a request for it",
          "[xtb][linked][stress]") {
  rgpot::XTBPot pot;
  CHECK_FALSE(pot.caps().periodic);
  CHECK_FALSE(pot.caps().stress);

  std::array<double, 9> cell = {100.0, 0.0, 0.0, 0.0, 100.0, 0.0, 0.0, 0.0, 100.0};
  std::array<double, 9> pos{};
  std::copy(std::begin(kWaterPos), std::end(kWaterPos), pos.begin());
  std::array<double, 9> forces{};
  rgpot::ForceOut out{};
  out.F = forces.data();
  rgpot::ForceInput in{3, pos.data(), kWaterZ, cell.data()};

  rgpot::ForceOut plain{};
  std::array<double, 9> plain_forces{};
  plain.F = plain_forces.data();
  plain.has_stress = 7;
  for (int i = 0; i < 9; ++i) {
    plain.stress[i] = static_cast<double>(i + 1);
  }
  pot.forceImpl(in, &plain);
  CHECK(plain.has_stress == 0);
  for (double component : plain.stress) {
    CHECK(component == 0.0);
  }

  in.compute_stress = true;
  out.has_stress = 7;
  for (int i = 0; i < 9; ++i) {
    out.stress[i] = static_cast<double>(i + 1);
  }
  CHECK_THROWS_AS(pot.forceImpl(in, &out), std::invalid_argument);
  CHECK(out.has_stress == 0);
  for (double component : out.stress) {
    CHECK(component == 0.0);
  }
}

TEST_CASE("XTBPot GFNFF water finite energy", "[xtb][linked][gfnff]") {
  rgpot::XTBConfig cfg;
  cfg.method = rgpot::GFNMethod::GFNFF;
  rgpot::XTBPot pot(cfg);
  AtomMatrix positions(3, 3);
  std::vector<int> atmtypes;
  std::array<std::array<double, 3>, 3> box{};
  fill_water(positions, atmtypes, box);

  auto [energy, forces, variance] = pot(positions, atmtypes, box);
  (void)variance;
  REQUIRE(std::isfinite(energy));
  REQUIRE(energy < 0.0);
  require_finite_forces(forces, 3);
}

TEST_CASE("XTBPot warm updateMolecule path is stable", "[xtb][linked][capi]") {
  // ISO_C: after first force, molecule handle is updated via xtb_updateMolecule.
  rgpot::XTBPot pot;
  AtomMatrix positions(3, 3);
  std::vector<int> atmtypes;
  std::array<std::array<double, 3>, 3> box{};
  fill_water(positions, atmtypes, box);

  auto [e0, f0, v0] = pot(positions, atmtypes, box);
  (void)v0;
  REQUIRE(std::isfinite(e0));

  AtomMatrix moved(3, 3);
  for (size_t i = 0; i < 3; ++i)
    for (size_t j = 0; j < 3; ++j)
      moved(i, j) = positions(i, j);
  displace_water(moved, 0.02);
  auto [e1, f1, v1] = pot(moved, atmtypes, box);
  (void)v1;
  REQUIRE(std::isfinite(e1));
  REQUIRE(std::abs(e1 - e0) > 1e-6); // geometry change must move energy
  require_finite_forces(f1, 3);

  // Return to original geometry: energy must recover (warm SCF state).
  auto [e2, f2, v2] = pot(positions, atmtypes, box);
  (void)f0;
  (void)f2;
  (void)v2;
  REQUIRE_THAT(e2, WithinAbs(e0, 1e-8));
}

TEST_CASE("XTBPot serial multi-instance lifecycle (ISO_C handles)",
          "[xtb][linked][capi]") {
  // Serial multi-handle lifecycle (independent ISO_C environments).
  AtomMatrix positions(3, 3);
  std::vector<int> atmtypes;
  std::array<std::array<double, 3>, 3> box{};
  fill_water(positions, atmtypes, box);

  double e_ref = 0.0;
  {
    rgpot::XTBPot pot;
    auto [e, f, v] = pot(positions, atmtypes, box);
    (void)f;
    (void)v;
    e_ref = e;
  }

  constexpr int kRounds = 8;
  for (int r = 0; r < kRounds; ++r) {
    rgpot::XTBPot pot;
    auto [e, f, v] = pot(positions, atmtypes, box);
    (void)v;
    REQUIRE(std::isfinite(e));
    REQUIRE_THAT(e, WithinAbs(e_ref, 1e-8));
    require_finite_forces(f, 3);
    require_zero_net_force(f, 1e-5);
  } // destructor: xtb_del* for this handle set
}

TEST_CASE("XTBPot sequential method switch after destroy",
          "[xtb][linked][capi]") {
  AtomMatrix positions(3, 3);
  std::vector<int> atmtypes;
  std::array<std::array<double, 3>, 3> box{};
  fill_water(positions, atmtypes, box);

  const rgpot::GFNMethod methods[] = {
      rgpot::GFNMethod::GFN2xTB,
      rgpot::GFNMethod::GFNFF,
      rgpot::GFNMethod::GFN1xTB,
      rgpot::GFNMethod::GFN2xTB,
  };
  for (auto m : methods) {
    rgpot::XTBConfig cfg;
    cfg.method = m;
    rgpot::XTBPot pot(cfg);
    auto [e, f, v] = pot(positions, atmtypes, box);
    (void)v;
    REQUIRE(std::isfinite(e));
    REQUIRE(e < 0.0);
    require_finite_forces(f, 3);
  }
}

// ---------------------------------------------------------------------------
// dlopen libxtb_engine.so (Fortran still inside the plugin)
// ---------------------------------------------------------------------------

TEST_CASE("XTBDlopen matches linked GFN2 water", "[xtb][dlopen][capi]") {
  const char *eng = std::getenv("RGPOT_XTB_ENGINE");
  if (!eng || !*eng) {
    WARN("RGPOT_XTB_ENGINE unset; attempting bare libxtb_engine.so");
  }

  rgpot::XTBConfig cfg;
  cfg.method = rgpot::GFNMethod::GFN2xTB;

  AtomMatrix positions(3, 3);
  std::vector<int> atmtypes;
  std::array<std::array<double, 3>, 3> box{};
  fill_water(positions, atmtypes, box);

  // Parity: evaluate linked to completion (destroy handles), then dlopen engine.
  // The first call of each starts from xtb's guess and the second from the
  // first one's wavefunction. At accuracy 1 the two differ by the residual
  // of the SCC, so each is compared with its counterpart.
  double e_l = 0.0;
  AtomMatrix f_l(3, 3);
  AtomMatrix f_l_again(3, 3);
  {
    rgpot::XTBPot linked(cfg);
    auto [e, f, v] = linked(positions, atmtypes, box);
    (void)v;
    e_l = e;
    for (size_t i = 0; i < 3; ++i)
      for (size_t j = 0; j < 3; ++j)
        f_l(i, j) = f(i, j);
    auto [e2, f2, v2] = linked(positions, atmtypes, box);
    (void)v2;
    f_l_again = f2;
    REQUIRE_THAT(e2, WithinAbs(e_l, 1e-8));
  } // linked Fortran env destroyed

  std::unique_ptr<rgpot::XTBDlopen> dl;
  try {
    dl = std::make_unique<rgpot::XTBDlopen>(dlopen_cfg(cfg));
  } catch (const std::exception &ex) {
    FAIL("XTBDlopen construct failed: " << ex.what());
  }
  REQUIRE(dl->available());

  std::array<double, 9> flat{};
  std::array<double, 9> boxflat{};
  for (size_t i = 0; i < 3; ++i) {
    for (size_t j = 0; j < 3; ++j) {
      flat[3 * i + j] = positions(i, j);
      boxflat[3 * i + j] = box[i][j];
    }
  }
  std::array<double, 9> direct_forces{};
  rgpot::ForceOut direct{};
  direct.F = direct_forces.data();
  direct.has_stress = 7;
  for (int i = 0; i < 9; ++i) {
    direct.stress[i] = static_cast<double>(i + 1);
  }
  const rgpot::ForceInput direct_in{3, flat.data(), atmtypes.data(), boxflat.data()};
  dl->forceImpl(direct_in, &direct);
  CHECK(direct.has_stress == 0);
  for (double component : direct.stress) {
    CHECK(component == 0.0);
  }

  auto [e_d, f_d, v_d] = (*dl)(positions, atmtypes, box);
  (void)v_d;
  REQUIRE(std::isfinite(e_d));
  REQUIRE_THAT(e_d, WithinAbs(e_l, 1e-8));
  require_finite_forces(f_d, 3);
  for (size_t i = 0; i < 3; ++i) {
    for (size_t j = 0; j < 3; ++j) {
      REQUIRE_THAT(direct_forces[3 * i + j], WithinAbs(f_l(i, j), 1e-6));
      REQUIRE_THAT(f_d(i, j), WithinAbs(f_l_again(i, j), 1e-6));
    }
  }

  // Warm update path inside the engine (xtb_updateMolecule)
  AtomMatrix moved(3, 3);
  for (size_t i = 0; i < 3; ++i)
    for (size_t j = 0; j < 3; ++j)
      moved(i, j) = positions(i, j);
  displace_water(moved, 0.015);
  auto [e_m, f_m, v_m] = (*dl)(moved, atmtypes, box);
  (void)f_m;
  (void)v_m;
  REQUIRE(std::isfinite(e_m));
  auto [e_back, f_back, v_back] = (*dl)(positions, atmtypes, box);
  (void)f_back;
  (void)v_back;
  REQUIRE_THAT(e_back, WithinAbs(e_d, 1e-8));
}

TEST_CASE("XTBDlopen serial multi-instance via recreate",
          "[xtb][dlopen][capi]") {
  // Destroy and recreate plugin pot (new C ABI pot → new ISO_C handle set).
  rgpot::XTBConfig cfg;
  AtomMatrix positions(3, 3);
  std::vector<int> atmtypes;
  std::array<std::array<double, 3>, 3> box{};
  fill_water(positions, atmtypes, box);

  double e_ref = 0.0;
  {
    rgpot::XTBDlopen dl(dlopen_cfg(cfg));
    auto [e, f, v] = dl(positions, atmtypes, box);
    (void)f;
    (void)v;
    e_ref = e;
  }

  for (int r = 0; r < 4; ++r) {
    rgpot::XTBDlopen dl(dlopen_cfg(cfg));
    auto [e, f, v] = dl(positions, atmtypes, box);
    (void)v;
    REQUIRE_THAT(e, WithinAbs(e_ref, 1e-8));
    require_finite_forces(f, 3);
  }
}

// A reused SCC wavefunction has to land on the same GFN2 energy and forces
// as a fresh results object. 1e-8 Hartree is the energy agreement. Forces
// at accuracy 0.01 are compared in eV/Angstrom; accuracy 1 stops earlier
// and is checked against its own residual below.
static constexpr double kWarmEnergyTol = 1e-8 * 27.211386245988;
// Measured warm-versus-cold gap on this water: 6.5e-8 eV/Angstrom with xtb
// 6.7.1 and 6e-7 with 6.8.0, which ends at the first converged iteration
// instead of adding one more.
static constexpr double kWarmForceTol = 2e-6;

static void shift_all(AtomMatrix &positions, size_t axis, double delta) {
  for (size_t i = 0; i < positions.rows(); ++i)
    positions(i, axis) += delta;
}

static void require_close_forces(const AtomMatrix &got, const AtomMatrix &ref,
                                 double tol) {
  REQUIRE(got.rows() == ref.rows());
  REQUIRE(got.cols() == ref.cols());
  double worst = 0.0;
  size_t worst_i = 0;
  size_t worst_j = 0;
  for (size_t i = 0; i < got.rows(); ++i) {
    for (size_t j = 0; j < got.cols(); ++j) {
      const double delta = std::abs(got(i, j) - ref(i, j));
      if (delta > worst) {
        worst = delta;
        worst_i = i;
        worst_j = j;
      }
    }
  }
  UNSCOPED_INFO("worst |dF| " << worst << " at " << worst_i << "," << worst_j
                              << " got " << got(worst_i, worst_j) << " ref "
                              << ref(worst_i, worst_j));
  REQUIRE(worst <= tol);
}

static rgpot::XTBConfig converged_gfn2() {
  rgpot::XTBConfig cfg;
  cfg.accuracy = 0.01;
  cfg.max_iterations = 500;
  return cfg;
}

template <typename Factory>
static void check_wavefunction_reuse(Factory make) {
  AtomMatrix positions(3, 3);
  std::vector<int> atmtypes;
  std::array<std::array<double, 3>, 3> box{};
  fill_water(positions, atmtypes, box);

  auto cold_of = [&](const rgpot::XTBConfig &cfg, const AtomMatrix &geo) {
    auto pot = make(cfg);
    auto [energy, forces, variance] = (*pot)(geo, atmtypes, box);
    (void)variance;
    REQUIRE_FALSE(pot->reusedWavefunction());
    return std::pair<double, AtomMatrix>{energy, forces};
  };

  const rgpot::XTBConfig cfg = converged_gfn2();
  auto session = make(cfg);
  REQUIRE(session->warmMove() == 1.0);
  auto [e0, f0, v0] = (*session)(positions, atmtypes, box);
  (void)f0;
  (void)v0;
  REQUIRE_FALSE(session->reusedWavefunction());

  AtomMatrix nudged = positions;
  nudged(1, 1) += 0.0625;
  auto [e_warm, f_warm, v_warm] = (*session)(nudged, atmtypes, box);
  (void)v_warm;
  REQUIRE(session->reusedWavefunction());
  {
    auto [e_cold, f_cold] = cold_of(cfg, nudged);
    REQUIRE_THAT(e_warm, WithinAbs(e_cold, kWarmEnergyTol));
    require_close_forces(f_warm, f_cold, kWarmForceTol);
  }

  // Exactly the guard, measured from the geometry just stored.
  AtomMatrix edge = nudged;
  shift_all(edge, 0, 1.0);
  auto [e_edge, f_edge, v_edge] = (*session)(edge, atmtypes, box);
  (void)v_edge;
  REQUIRE(session->reusedWavefunction());
  {
    auto [e_cold, f_cold] = cold_of(cfg, edge);
    REQUIRE_THAT(e_edge, WithinAbs(e_cold, kWarmEnergyTol));
    require_close_forces(f_edge, f_cold, kWarmForceTol);
  }

  AtomMatrix far = edge;
  shift_all(far, 0, 1.25);
  auto [e_far, f_far, v_far] = (*session)(far, atmtypes, box);
  (void)v_far;
  REQUIRE_FALSE(session->reusedWavefunction());
  {
    auto [e_cold, f_cold] = cold_of(cfg, far);
    REQUIRE_THAT(e_far, WithinAbs(e_cold, kWarmEnergyTol));
    require_close_forces(f_far, f_cold, kWarmForceTol);
  }
  AtomMatrix after = far;
  shift_all(after, 1, 0.0625);
  auto [e_after, f_after, v_after] = (*session)(after, atmtypes, box);
  (void)v_after;
  REQUIRE(session->reusedWavefunction());
  {
    auto [e_cold, f_cold] = cold_of(cfg, after);
    REQUIRE_THAT(e_after, WithinAbs(e_cold, kWarmEnergyTol));
    require_close_forces(f_after, f_cold, kWarmForceTol);
  }

  session->reset();
  REQUIRE_FALSE(session->reusedWavefunction());
  auto [e_reset, f_reset, v_reset] = (*session)(after, atmtypes, box);
  (void)v_reset;
  REQUIRE_FALSE(session->reusedWavefunction());
  {
    auto [e_cold, f_cold] = cold_of(cfg, after);
    REQUIRE_THAT(e_reset, WithinAbs(e_cold, kWarmEnergyTol));
    require_close_forces(f_reset, f_cold, kWarmForceTol);
  }

  rgpot::XTBConfig tight = cfg;
  tight.warm_move = 0.01;
  auto guarded = make(tight);
  REQUIRE(guarded->warmMove() == 0.01);
  auto [e_g0, f_g0, v_g0] = (*guarded)(positions, atmtypes, box);
  (void)f_g0;
  (void)v_g0;
  REQUIRE_FALSE(guarded->reusedWavefunction());
  auto [e_g1, f_g1, v_g1] = (*guarded)(nudged, atmtypes, box);
  (void)v_g1;
  REQUIRE_FALSE(guarded->reusedWavefunction());
  {
    auto [e_cold, f_cold] = cold_of(tight, nudged);
    REQUIRE_THAT(e_g1, WithinAbs(e_cold, kWarmEnergyTol));
    require_close_forces(f_g1, f_cold, kWarmForceTol);
  }
  guarded->setWarmMove(2.0);
  REQUIRE(guarded->warmMove() == 2.0);
  AtomMatrix wide = nudged;
  shift_all(wide, 0, 1.5);
  auto [e_wide, f_wide, v_wide] = (*guarded)(wide, atmtypes, box);
  (void)v_wide;
  REQUIRE(guarded->reusedWavefunction());
  {
    auto [e_cold, f_cold] = cold_of(cfg, wide);
    REQUIRE_THAT(e_wide, WithinAbs(e_cold, kWarmEnergyTol));
    require_close_forces(f_wide, f_cold, kWarmForceTol);
  }

  rgpot::XTBConfig off = cfg;
  off.warm_move = 0.0;
  auto disabled = make(off);
  auto [e_off, f_off, v_off] = (*disabled)(positions, atmtypes, box);
  (void)f_off;
  (void)v_off;
  auto [e_off2, f_off2, v_off2] = (*disabled)(nudged, atmtypes, box);
  (void)f_off2;
  (void)v_off2;
  REQUIRE_FALSE(disabled->reusedWavefunction());
  REQUIRE_THAT(e_off2, WithinAbs(e_warm, kWarmEnergyTol));
  (void)e_off;
}

TEST_CASE("XTBPot reuses the GFN2 wavefunction inside the move guard",
          "[xtb][linked][warm]") {
  check_wavefunction_reuse([](const rgpot::XTBConfig &cfg) {
    return std::make_unique<rgpot::XTBPot>(cfg);
  });
}

TEST_CASE("XTBDlopen reuses the GFN2 wavefunction inside the move guard",
          "[xtb][dlopen][warm]") {
  check_wavefunction_reuse([](const rgpot::XTBConfig &cfg) {
    return std::make_unique<rgpot::XTBDlopen>(dlopen_cfg(cfg));
  });
}

// A dissociated ammonia tetramer. One nitrogen has no hydrogen inside
// 1.3 Å. GFN2 at 300 K needs about 110 iterations to converge the SCC,
// so a budget of 48 leaves it unconverged and the rescue has to finish it.
struct AmmoniaTetramer {
  AtomMatrix positions{16, 3};
  std::vector<int> atmtypes;
  std::array<std::array<double, 3>, 3> box{};
};

static AmmoniaTetramer ammonia_tetramer() {
  const int z[16] = {7, 1, 1, 1, 7, 1, 1, 1, 7, 1, 1, 1, 7, 1, 1, 1};
  const double xyz[16][3] = {
      {-1.66532428, 0.54889027, -2.03940010},
      {0.11165024, 2.04946110, 1.43904553},
      {-0.42884806, 2.72524649, 0.30972045},
      {1.43338889, 2.19082068, 0.90531718},
      {0.53411760, 1.59058476, -4.48817656},
      {-0.62302497, 2.69900828, -3.26741719},
      {1.34429373, 3.32407404, -1.22950979},
      {-0.35527480, 1.88804157, -4.87298828},
      {1.47996713, 0.55484625, 3.71752121},
      {1.28956128, -0.72444169, 2.95951158},
      {-0.20031872, 0.12475055, 3.35919321},
      {1.70295493, -0.38386526, 4.03334277},
      {-2.71341888, -5.98849237, 1.22333256},
      {-1.72758892, -6.21046903, 1.63826395},
      {-1.69113306, -6.08127583, -0.32892162},
      {-2.20633610, -6.61433582, 0.61469530},
  };
  AmmoniaTetramer out;
  out.atmtypes.assign(z, z + 16);
  for (int i = 0; i < 16; ++i)
    for (int j = 0; j < 3; ++j)
      out.positions(i, j) = xyz[i][j];
  out.box[0][0] = out.box[1][1] = out.box[2][2] = 60.0;
  return out;
}

static rgpot::XTBConfig ammonia_cfg() {
  rgpot::XTBConfig cfg;
  cfg.method = rgpot::GFNMethod::GFN2xTB;
  cfg.accuracy = 0.01;
  cfg.electronic_temperature = 300.0;
  cfg.max_iterations = 48;
  return cfg;
}

// Cooled 300 K result, not the 1000 K single point (−448.36 eV).
static constexpr double kAmmoniaRescued = -447.8814;

// The rescue smears the occupation and returns the cooled 300 K energy.
TEST_CASE("XTBPot cools a nonconverged SCC back to the configured temperature",
          "[xtb][linked][scc]") {
  const auto system = ammonia_tetramer();
  rgpot::XTBPot pot(ammonia_cfg());
  auto [energy, forces, variance] =
      pot(system.positions, system.atmtypes, system.box);
  (void)variance;
  REQUIRE_THAT(energy, WithinAbs(kAmmoniaRescued, 1.0e-3));
  require_finite_forces(forces, 16);
}

// Each evaluation says whether the rescue produced it, and with the
// rescue off the same geometry is a typed SCC failure.
template <typename Factory> static void check_scc_rescue_flag(Factory make) {
  const auto system = ammonia_tetramer();
  AtomMatrix water(3, 3);
  std::vector<int> water_z;
  std::array<std::array<double, 3>, 3> water_box{};
  fill_water(water, water_z, water_box);

  auto pot = make(ammonia_cfg());
  REQUIRE(pot->sccRescue());
  REQUIRE(pot->lastEvalFlags() == 0);
  auto [energy, forces, variance] =
      (*pot)(system.positions, system.atmtypes, system.box);
  (void)variance;
  REQUIRE_THAT(energy, WithinAbs(kAmmoniaRescued, 1.0e-3));
  require_finite_forces(forces, 16);
  REQUIRE(pot->lastEvalFlags() == rgpot::eval_flags::SccRescued);

  auto [e_water, f_water, v_water] = (*pot)(water, water_z, water_box);
  (void)f_water;
  (void)v_water;
  REQUIRE(std::isfinite(e_water));
  REQUIRE(pot->lastEvalFlags() == 0);

  pot->setSccRescue(false);
  REQUIRE_FALSE(pot->sccRescue());
  REQUIRE_THROWS_AS((*pot)(system.positions, system.atmtypes, system.box),
                    rgpot::SccNotConverged);
  // A converging geometry is unaffected by the switch.
  auto [e_again, f_again, v_again] = (*pot)(water, water_z, water_box);
  (void)f_again;
  (void)v_again;
  REQUIRE_THAT(e_again, WithinAbs(e_water, 1.0e-8));
  REQUIRE(pot->lastEvalFlags() == 0);

  pot->setSccRescue(true);
  auto [e_back, f_back, v_back] =
      (*pot)(system.positions, system.atmtypes, system.box);
  (void)f_back;
  (void)v_back;
  REQUIRE_THAT(e_back, WithinAbs(kAmmoniaRescued, 1.0e-3));
  REQUIRE(pot->lastEvalFlags() == rgpot::eval_flags::SccRescued);
  pot->reset();
  REQUIRE(pot->lastEvalFlags() == 0);

  rgpot::XTBConfig off = ammonia_cfg();
  off.scc_rescue = false;
  auto strict = make(off);
  REQUIRE_FALSE(strict->sccRescue());
  REQUIRE(strict->fusedSettings().engineBuild.ends_with("-scc-rescue-off"));
  REQUIRE_FALSE(pot->fusedSettings().engineBuild.ends_with("-scc-rescue-off"));
  try {
    (void)(*strict)(system.positions, system.atmtypes, system.box);
    FAIL("a nonconverged SCC with the rescue off must throw");
  } catch (const rgpot::SccNotConverged &ex) {
    UNSCOPED_INFO(ex.what());
    REQUIRE(std::string(ex.what()).find("SCC") != std::string::npos);
  }
  REQUIRE(strict->lastEvalFlags() == 0);
}

TEST_CASE("XTBPot flags a rescued SCC and fails it with the rescue off",
          "[xtb][linked][scc]") {
  check_scc_rescue_flag([](const rgpot::XTBConfig &cfg) {
    return std::make_unique<rgpot::XTBPot>(cfg);
  });
  rgpot::XTBConfig off = ammonia_cfg();
  off.scc_rescue = false;
  rgpot::XTBPot strict(off);
  const auto system = ammonia_tetramer();
  try {
    (void)strict(system.positions, system.atmtypes, system.box);
    FAIL("a nonconverged SCC with the rescue off must throw");
  } catch (const rgpot::SccNotConverged &ex) {
    REQUIRE(std::string(ex.what()).find("SCC rescue disabled; 48 iterations "
                                        "at 300 K") != std::string::npos);
  }
}

// A result cached with one setting must not answer for another, so each
// setter that changes the answer changes the cache key.
TEST_CASE("XTBPot settings change the result-cache key",
          "[xtb][linked][scc][cache]") {
  rgpot::XTBPot pot(ammonia_cfg());
  const uint64_t key = pot.paramsKey();
  REQUIRE(key == rgpot::XTBPot(ammonia_cfg()).paramsKey());
  pot.setSccRescue(false);
  REQUIRE(pot.paramsKey() != key);
  pot.setSccRescue(true);
  REQUIRE(pot.paramsKey() == key);
  pot.setAccuracy(1.0);
  REQUIRE(pot.paramsKey() != key);
  pot.setAccuracy(0.01);
  pot.setElectronicTemperature(600.0);
  REQUIRE(pot.paramsKey() != key);
  pot.setElectronicTemperature(300.0);
  pot.setMaxIterations(250);
  REQUIRE(pot.paramsKey() != key);
  pot.setMaxIterations(48);
  REQUIRE(pot.paramsKey() == key);
}

// Compiled only with the cache. The cache-on xTB CI job selects [cache-db],
// and Catch2 fails a filter that matches no case.
#ifdef RGPOT_HAS_CACHE
TEST_CASE("XTBPot result cache never serves across an SCC rescue switch",
          "[xtb][linked][scc][cache][cache-db]") {
  rgpot::XTBPot pot(ammonia_cfg());
  const auto system = ammonia_tetramer();
  rgpot::tests::TestTempDir directory("rgpot-xtb-rescue-cache");
  {
    rgpot::cache::PotentialCache cache((directory.path() / "results").string());
    pot.setCache(&cache);
    auto [rescued, f_rescued, v_rescued] =
        pot(system.positions, system.atmtypes, system.box);
    (void)f_rescued;
    (void)v_rescued;
    REQUIRE_THAT(rescued, WithinAbs(kAmmoniaRescued, 1.0e-3));
    (void)pot(system.positions, system.atmtypes, system.box);
    REQUIRE(cache.counts().computed == 1);
    REQUIRE(cache.counts().served == 1);

    // A stale hit would answer the rescued energy here.
    pot.setSccRescue(false);
    REQUIRE_THROWS_AS(pot(system.positions, system.atmtypes, system.box),
                      rgpot::SccNotConverged);
    REQUIRE(cache.counts().served == 1);

    pot.setSccRescue(true);
    (void)pot(system.positions, system.atmtypes, system.box);
    REQUIRE(cache.counts().computed == 1);
    REQUIRE(cache.counts().served == 2);
    pot.setCache(nullptr);
  }
}
#endif

TEST_CASE("XTBPot clears the flags when xtb_newMolecule fails",
          "[xtb][linked][scc]") {
  const auto system = ammonia_tetramer();
  rgpot::XTBPot pot(ammonia_cfg());
  (void)pot(system.positions, system.atmtypes, system.box);
  REQUIRE(pot.lastEvalFlags() == rgpot::eval_flags::SccRescued);

  // xtb has no parameters for element 200, so the molecule is refused.
  AtomMatrix positions(1, 3);
  positions(0, 0) = positions(0, 1) = positions(0, 2) = 0.0;
  const std::vector<int> atmtypes = {200};
  try {
    (void)pot(positions, atmtypes, system.box);
    FAIL("an unknown element must throw");
  } catch (const std::runtime_error &ex) {
    REQUIRE(std::string(ex.what()).find("xtb_newMolecule") !=
            std::string::npos);
  }
  REQUIRE(pot.lastEvalFlags() == 0);
}

// A refused molecule leaves no molecule behind, so the next call must
// build one even when its composition matches the call before the failure.
template <class Make>
static void check_recreate_after_failed_molecule(Make make) {
  auto pot = make(rgpot::XTBConfig{});
  AtomMatrix positions(3, 3);
  std::vector<int> atmtypes;
  std::array<std::array<double, 3>, 3> box{};
  fill_water(positions, atmtypes, box);
  auto [before, f_before, v_before] = (*pot)(positions, atmtypes, box);
  (void)v_before;

  AtomMatrix unknown(1, 3);
  unknown(0, 0) = unknown(0, 1) = unknown(0, 2) = 0.0;
  const std::vector<int> refused = {200};
  REQUIRE_THROWS_AS((*pot)(unknown, refused, box), std::runtime_error);

  auto [after, f_after, v_after] = (*pot)(positions, atmtypes, box);
  (void)v_after;
  REQUIRE(std::isfinite(after));
  REQUIRE_THAT(after, WithinAbs(before, 1.0e-9));
  for (size_t i = 0; i < 3; ++i)
    for (size_t j = 0; j < 3; ++j)
      REQUIRE_THAT(f_after(i, j), WithinAbs(f_before(i, j), 1.0e-9));
}

TEST_CASE("XTBPot builds a new molecule after xtb_newMolecule fails",
          "[xtb][linked][capi]") {
  check_recreate_after_failed_molecule([](const rgpot::XTBConfig &cfg) {
    return std::make_unique<rgpot::XTBPot>(cfg);
  });
}

TEST_CASE("XTBDlopen builds a new molecule after xtb_newMolecule fails",
          "[xtb][dlopen][capi]") {
  check_recreate_after_failed_molecule([](const rgpot::XTBConfig &cfg) {
    return std::make_unique<rgpot::XTBDlopen>(dlopen_cfg(cfg));
  });
}

TEST_CASE("XTBDlopen flags a rescued SCC and fails it with the rescue off",
          "[xtb][dlopen][scc]") {
  check_scc_rescue_flag([](const rgpot::XTBConfig &cfg) {
    return std::make_unique<rgpot::XTBDlopen>(dlopen_cfg(cfg));
  });
  rgpot::XTBDlopen pot(dlopen_cfg(rgpot::XTBConfig{}));
  REQUIRE(pot.reportsEvalFlags());
  const std::string revision = pot.engineRevision();
  UNSCOPED_INFO("engine revision " << revision);
  for (char c : revision)
    REQUIRE(std::isalnum(static_cast<unsigned char>(c)));
}

// The wavefunction of equilibrium water is a worse guess for water with
// both bonds doubled than xtb's own guess: GFN2 at accuracy 1 converges
// from xtb's guess within 10 iterations but not from the carried-over one
// (the window is 8 to 11 with xtb 6.7.1). The fresh retry converges, so
// the call succeeds with SccRetried and the energy of a fresh start.
template <typename Factory> static void check_scc_retry_flag(Factory make) {
  AtomMatrix water(3, 3);
  std::vector<int> water_z;
  std::array<std::array<double, 3>, 3> box{};
  fill_water(water, water_z, box);
  AtomMatrix stretched = water;
  for (size_t i = 1; i < 3; ++i)
    for (size_t j = 0; j < 3; ++j)
      stretched(i, j) = water(0, j) + 2.0 * (water(i, j) - water(0, j));

  rgpot::XTBConfig cfg;
  cfg.accuracy = 1.0;
  cfg.electronic_temperature = 300.0;
  cfg.max_iterations = 10;
  cfg.warm_move = 100.0;
  cfg.warm_min_gap = 0.0;

  auto fresh = make(cfg);
  auto [e_fresh, f_fresh, v_fresh] = (*fresh)(stretched, water_z, box);
  (void)v_fresh;
  REQUIRE(fresh->lastEvalFlags() == 0);

  auto pot = make(cfg);
  (void)(*pot)(water, water_z, box);
  REQUIRE(pot->lastEvalFlags() == 0);
  auto [energy, forces, variance] = (*pot)(stretched, water_z, box);
  (void)variance;
  REQUIRE(pot->lastEvalFlags() == rgpot::eval_flags::SccRetried);
  REQUIRE_FALSE(pot->reusedWavefunction());
  REQUIRE_THAT(energy, WithinAbs(e_fresh, 1.0e-9));
  require_close_forces(forces, f_fresh, 1.0e-9);

  // The flag belongs to that call only.
  (void)(*pot)(stretched, water_z, box);
  REQUIRE(pot->lastEvalFlags() == 0);
}

TEST_CASE("XTBPot flags an SCC that converged only from a fresh guess",
          "[xtb][linked][scc][warm]") {
  check_scc_retry_flag([](const rgpot::XTBConfig &cfg) {
    return std::make_unique<rgpot::XTBPot>(cfg);
  });
}

TEST_CASE("XTBDlopen flags an SCC that converged only from a fresh guess",
          "[xtb][dlopen][scc][warm]") {
  check_scc_retry_flag([](const rgpot::XTBConfig &cfg) {
    return std::make_unique<rgpot::XTBDlopen>(dlopen_cfg(cfg));
  });
}

// ---------------------------------------------------------------------------
// Hot clusters: a session's energy must not depend on its call history
// ---------------------------------------------------------------------------

struct HotOutcome {
  bool ok = false;
  double energy = std::numeric_limits<double>::quiet_NaN();
  AtomMatrix forces;
  bool reused = false;
};

template <typename PotPtr, int N>
static HotOutcome evaluate_frame(PotPtr &pot, const double (&frame)[N][3],
                                 int z) {
  AtomMatrix positions(N, 3);
  for (int i = 0; i < N; ++i)
    for (int j = 0; j < 3; ++j)
      positions(static_cast<size_t>(i), static_cast<size_t>(j)) = frame[i][j];
  std::vector<int> atmtypes(N, z);
  std::array<std::array<double, 3>, 3> box{};
  box[0][0] = box[1][1] = box[2][2] = 60.0;
  HotOutcome out;
  try {
    auto [energy, forces, variance] = (*pot)(positions, atmtypes, box);
    (void)variance;
    out.ok = true;
    out.energy = energy;
    out.forces = forces;
    out.reused = pot->reusedWavefunction();
  } catch (const std::exception &ex) {
    UNSCOPED_INFO("throws: " << ex.what());
  }
  return out;
}

// One session walks the frames in order. Every frame is also evaluated by
// a new instance. Both must agree on success and on the energy, and the
// new instance must reproduce standalone xtb where its SCC converges.
// Returns how many frames the session evaluated from the previous
// wavefunction. No frame may come out below floor, in eV.
template <typename Factory, int F, int N>
static int check_session_matches_fresh(Factory make,
                                       const rgpot::XTBConfig &cfg,
                                       const double (&frames)[F][N][3], int z,
                                       const double (&xtb)[F],
                                       double energy_tol, double force_tol,
                                       double floor = -1e300) {
  auto session = make(cfg);
  int reused = 0;
  for (int f = 0; f < F; ++f) {
    auto warm = evaluate_frame(session, frames[f], z);
    auto cold_pot = make(cfg);
    auto cold = evaluate_frame(cold_pot, frames[f], z);
    INFO("frame " << f << " session " << warm.energy << " fresh " << cold.energy
                  << " xtb " << xtb[f]);
    REQUIRE(warm.ok == cold.ok);
    if (warm.ok) {
      REQUIRE(cold.energy > floor);
      REQUIRE_THAT(warm.energy, WithinAbs(cold.energy, energy_tol));
      require_close_forces(warm.forces, cold.forces, force_tol);
      reused += warm.reused ? 1 : 0;
    }
    if (!std::isnan(xtb[f])) {
      REQUIRE(cold.ok);
      REQUIRE_THAT(cold.energy, WithinAbs(xtb[f], 1e-4));
    }
  }
  return reused;
}

static auto make_linked = [](const rgpot::XTBConfig &cfg) {
  return std::make_unique<rgpot::XTBPot>(cfg);
};

static auto make_dlopen = [](const rgpot::XTBConfig &cfg) {
  return std::make_unique<rgpot::XTBDlopen>(dlopen_cfg(cfg));
};

// Si13 at 300 K has a HOMO-LUMO gap below 0.6 eV on every frame. The SCC
// of frame 1 does not converge at 300 K, and its last iterate holds charges
// of several electrons per atom. Seeded from it, the session used to land
// on a self-consistent state 25 to 40 eV below xtb (-627.44 eV against
// -584.39 eV on frame 5). From a converged frame, the session's guess can
// also reach a second physical solution about 5 eV below xtb's. The
// physical states of these frames lie between -591 and -584 eV, and the
// false ones start 40 eV below them.
static constexpr double kSi13Floor = -595.0;
template <typename Factory> static void check_hot_si13(Factory make) {
  using namespace rgpot_test_hot;
  const rgpot::XTBConfig cfg;
  const int reused = check_session_matches_fresh(make, cfg, kSi13Pos, kSi13Z,
                                                 kSi13Xtb, 1e-6, 1e-5,
                                                 kSi13Floor);
  REQUIRE(reused == 0);
}

TEST_CASE("XTBPot session matches a fresh start on hot Si13",
          "[xtb][linked][warm][hot]") {
  check_hot_si13(make_linked);
}

TEST_CASE("XTBDlopen session matches a fresh start on hot Si13",
          "[xtb][dlopen][warm][hot]") {
  check_hot_si13(make_dlopen);
}

// The charge iterator of xtb 6.8.0 gives the atomic quadrupoles another weight
// than that of 6.7.1. From its own guess it then stops at -631.8 eV, with
// -2.6 e on the central atom, for most copies of the Si13 minimum that are
// displaced by a thousandth of an Angstrom. The energy of the minimum is
// -587.054 eV.
TEST_CASE("XTBPot refuses the false state of displaced Si13",
          "[xtb][linked][scc][hot]") {
  using namespace rgpot_test_hot;
  for (int copy = 0; copy < 8; ++copy) {
    double frame[kSi13Atoms][3];
    for (int i = 0; i < kSi13Atoms; ++i) {
      for (int j = 0; j < 3; ++j) {
        frame[i][j] = kSi13Pos[0][i][j] +
                      1e-3 * std::sin(1.0 + 37.0 * copy + 5.0 * i + 2.0 * j);
      }
    }
    auto pot = make_linked(rgpot::XTBConfig{});
    const auto got = evaluate_frame(pot, frame, kSi13Z);
    INFO("copy " << copy << " energy " << got.energy);
    REQUIRE(got.ok);
    REQUIRE(got.energy > kSi13Floor);
    CHECK_THAT(got.energy, WithinAbs(-587.054, 1.0));
  }
}

// Magnesium atoms on the corners and in the centre of a cube, turned so that
// no bond lies along an axis. The false state puts 6.3 extra electrons on the
// central atom, 640 eV below the physical one, and has a gap of 2.7 eV.
TEST_CASE("XTBPot refuses a false state with a wide gap",
          "[xtb][linked][scc]") {
  const double c = std::cos(0.4), s = std::sin(0.4), h = 1.8;
  AtomMatrix positions(9, 3);
  for (int i = 0; i < 9; ++i) {
    const double x = i == 8 ? 0.0 : (i & 1 ? h : -h);
    const double y = i == 8 ? 0.0 : (i & 2 ? h : -h);
    const double z = i == 8 ? 0.0 : (i & 4 ? h : -h);
    const double y1 = c * y - s * z, z1 = s * y + c * z;
    const size_t row = static_cast<size_t>(i);
    positions(row, 0) = c * x - s * y1;
    positions(row, 1) = s * x + c * y1;
    positions(row, 2) = z1;
  }
  const std::vector<int> atmtypes(9, 12);
  std::array<std::array<double, 3>, 3> box{};
  box[0][0] = box[1][1] = box[2][2] = 60.0;
  rgpot::XTBPot pot;
  for (double turn : {0.0, 0.3}) {
    AtomMatrix turned = positions;
    for (size_t i = 0; i < 9; ++i) {
      turned(i, 0) = std::cos(turn) * positions(i, 0) -
                     std::sin(turn) * positions(i, 2);
      turned(i, 2) = std::sin(turn) * positions(i, 0) +
                     std::cos(turn) * positions(i, 2);
    }
    pot.reset();
    auto [energy, forces, variance] = pot(turned, atmtypes, box);
    (void)variance;
    INFO("turned by " << turn);
    CHECK_THAT(energy, WithinAbs(-120.093, 0.01));
    require_finite_forces(forces, 9);
  }
}

// GFN1 has no other state for this molecule than one with 15 extra electrons
// on lanthanum.
TEST_CASE("XTBPot gives no energy for impossible charges",
          "[xtb][linked][scc]") {
  const double r = 2.2, half = 0.5 * r, y = 0.75 * r;
  AtomMatrix positions(4, 3);
  const double frame[4][3] = {
      {0, 0, 0}, {r, 0, 0.1}, {-half, y, 0.1}, {-half, -y, 0.1}};
  for (int i = 0; i < 4; ++i)
    for (int j = 0; j < 3; ++j)
      positions(static_cast<size_t>(i), static_cast<size_t>(j)) = frame[i][j];
  const std::vector<int> atmtypes = {57, 9, 9, 9};
  // An all-zero box evaluates the isolated molecule; a nonzero box enables
  // 3D periodic GFN1-xTB on xtb < 6.8.0 where the periodic Ewald state is ionic.
  std::array<std::array<double, 3>, 3> box{};
  rgpot::XTBConfig cfg;
  cfg.method = rgpot::GFNMethod::GFN1xTB;
  rgpot::XTBPot pot(cfg);
  REQUIRE_THROWS_AS(pot(positions, atmtypes, box), rgpot::SccNotConverged);
}

// The charge check must leave compounds with highly charged atoms alone.
// GFN2 puts 2.5 e on the sulfur of SF6.
TEST_CASE("XTBPot keeps the charges of SF6", "[xtb][linked][scc]") {
  const double r = 1.56;
  const double frame[7][3] = {{0, 0, 0},  {r, 0.1, 0},  {-r, -0.1, 0},
                              {-0.1, r, 0}, {0.1, -r, 0}, {0, 0, r},
                              {0, 0, -r}};
  AtomMatrix positions(7, 3);
  for (int i = 0; i < 7; ++i)
    for (int j = 0; j < 3; ++j)
      positions(static_cast<size_t>(i), static_cast<size_t>(j)) = frame[i][j];
  const std::vector<int> atmtypes = {16, 9, 9, 9, 9, 9, 9};
  std::array<std::array<double, 3>, 3> box{};
  box[0][0] = box[1][1] = box[2][2] = 60.0;
  rgpot::XTBPot pot;
  auto [energy, forces, variance] = pot(positions, atmtypes, box);
  (void)variance;
  REQUIRE_THAT(energy, WithinAbs(-864.0, 0.5));
  require_finite_forces(forces, 7);
}

// xtb 6.7.1 and older give a wrong GFN1 and GFN2 gradient when a bond lies
// along an axis. The energy is right, so its slope is the reference.
TEST_CASE("XTBPot forces are the slope of the energy for bonds on an axis",
          "[xtb][linked][axis]") {
  // Methanol with C-O along y, and a planar Si-O ring with d functions.
  struct Molecule {
    std::vector<int> z;
    std::vector<double> x;
  };
  const Molecule molecules[] = {
      {{6, 8, 1, 1, 1, 1},
       {-0.0465, 0.6625,  0.0,    -0.0465, -0.7573, 0.0,
        -1.0861, 0.9753,  0.0,    0.4389,  1.0712,  0.89,
        0.4389,  1.0712,  -0.89,  0.8654,  -1.0579, 0.0}},
      {{14, 8, 14, 8, 1, 1, 1},
       {0.0,  0.0,  0.0, 1.6, 0.0, 0.0, 1.6, 1.7,  0.0, 0.0, 1.7,
        0.0,  -0.9, -0.9, 0.7, 2.6, 2.4, 0.7, 2.4, -0.3, 0.1}},
  };
  // GFN0 has no such fault, and it stays out of this process: with an xtb
  // before 6.8.0 no GFN2 can be loaded after it. XTBAfterGfn0Test covers that.
  const auto method =
      GENERATE(rgpot::GFNMethod::GFN1xTB, rgpot::GFNMethod::GFN2xTB);
  // GFN2-xTB is always non-periodic, so a 2 A box narrower than the molecule
  // must not matter. GFN1-xTB is periodic on xtb < 6.8.0 (so 0 A tests the
  // isolated molecule and 60 A tests a periodic cell) and non-periodic on
  // xtb >= 6.8.0 (where both run isolated).
  const double edge = method == rgpot::GFNMethod::GFN2xTB
                          ? GENERATE(60.0, 2.0)
                          : GENERATE(60.0, 0.0);
  rgpot::XTBConfig cfg;
  cfg.method = method;
  cfg.accuracy = 0.01;
  const double cell[9] = {edge, 0.0, 0.0, 0.0, edge, 0.0, 0.0, 0.0, edge};
  for (const Molecule &m : molecules) {
    rgpot::XTBPot pot(cfg);
    std::vector<double> x = m.x;
    std::vector<double> forces(x.size());
    std::vector<double> unused(x.size());
    const auto energy = [&](double *f) {
      rgpot::ForceOut out{};
      out.F = f;
      pot.forceImpl({m.z.size(), x.data(), m.z.data(), cell}, &out);
      return out.energy;
    };
    energy(forces.data());
    const double h = 1e-3;
    for (size_t i = 0; i < x.size(); ++i) {
      const double at = x[i];
      x[i] = at + h;
      const double up = energy(unused.data());
      x[i] = at - h;
      const double down = energy(unused.data());
      x[i] = at;
      INFO("method " << static_cast<int>(method) << " cell " << edge
                     << " atoms " << m.z.size() << " component " << i);
      CHECK_THAT(forces[i], WithinAbs(-(up - down) / (2.0 * h), 1e-3));
    }
  }
}

TEST_CASE("XTBPot hot Si10 and C10 agree with a fresh start",
          "[xtb][linked][warm][hot]") {
  using namespace rgpot_test_hot;
  SECTION("Si10 with the gap guard") {
    const rgpot::XTBConfig cfg;
    check_session_matches_fresh(make_linked, cfg, kSi10Pos, kSi10Z, kSi10Xtb,
                                1e-6, 1e-5);
  }
  SECTION("Si10 reusing the wavefunction at any gap") {
    rgpot::XTBConfig cfg;
    cfg.warm_min_gap = 0.0;
    const int reused = check_session_matches_fresh(
        make_linked, cfg, kSi10Pos, kSi10Z, kSi10Xtb, 1e-5, 1e-3);
    REQUIRE(reused > 0);
  }
  SECTION("C10 keeps the wavefunction above the gap guard") {
    const rgpot::XTBConfig cfg;
    const int reused = check_session_matches_fresh(make_linked, cfg, kC10Pos,
                                                   kC10Z, kC10Xtb, 1e-5, 1e-3);
    REQUIRE(reused == kC10Frames - 1);
  }
}

TEST_CASE("XTBPot gap guard is adjustable on a live handle",
          "[xtb][linked][warm]") {
  rgpot::XTBPot pot;
  REQUIRE(pot.warmMinGap() == 1.0);
  pot.setWarmMinGap(0.25);
  REQUIRE(pot.warmMinGap() == 0.25);

  rgpot::XTBConfig cfg;
  cfg.warm_min_gap = 0.5;
  auto dl = make_dlopen(cfg);
  REQUIRE(dl->warmMinGap() == 0.5);
  dl->setWarmMinGap(2.0);
  REQUIRE(dl->warmMinGap() == 2.0);
}

TEST_CASE("XTBPot keys its results by every setting", "[xtb][linked][cache]") {
  const rgpot::XTBConfig base;
  const auto key = [](const rgpot::XTBConfig &config) {
    return rgpot::XTBPot(config).paramsKey();
  };
  REQUIRE(key(base) == key(base));
  REQUIRE(key(base) != 0);
  auto other = base;
  other.method = rgpot::GFNMethod::GFN1xTB;
  CHECK(key(other) != key(base));
  other = base;
  other.charge = 1.0;
  CHECK(key(other) != key(base));
  other = base;
  other.uhf = 2;
  CHECK(key(other) != key(base));
  other = base;
  other.accuracy = 0.1;
  CHECK(key(other) != key(base));

  rgpot::XTBPot pot(base);
  const auto before = pot.paramsKey();
  pot.setElectronicTemperature(5000.0);
  const auto hot = pot.paramsKey();
  CHECK(hot != before);
  pot.setMaxIterations(100);
  CHECK(pot.paramsKey() != hot);
  pot.setElectronicTemperature(base.electronic_temperature);
  pot.setMaxIterations(base.max_iterations);
  CHECK(pot.paramsKey() == before);
}

TEST_CASE("XTBPot refuses two atoms on one point", "[xtb][linked][coincident]") {
  coincident::System water;
  water.positions = {0.0, 0.0, 0.0, 0.96, 0.0, 0.0, -0.24, 0.93, 0.0};
  water.numbers = {8, 1, 1};
  water.box = {20.0, 0.0, 0.0, 0.0, 20.0, 0.0, 0.0, 0.0, 20.0};
  coincident::System together = water;
  together.positions[3] = 0.0;
  rgpot::XTBPot pot(rgpot::XTBConfig{});
  coincident::requireRefused(pot, together, 0, 1);
  REQUIRE(std::isfinite(coincident::evaluate(pot, water).energy));
  coincident::requireRefused(pot, together, 0, 1);
}

// ---------------------------------------------------------------------------
// Periodic boundary conditions derived from the box
// ---------------------------------------------------------------------------

namespace {

constexpr double kPeriodicEdge = 6.0;

struct PeriodicFixture {
  std::array<double, 9> box{kPeriodicEdge, 0.0, 0.0, 0.0, kPeriodicEdge,
                            0.0,           0.0, 0.0, kPeriodicEdge};
  std::array<double, 9> pos{1.0, 1.0, 1.1177,  1.0, 1.75545, 0.52884,
                            1.0, 0.24455, 0.52884};
  std::array<int, 3> z{8, 1, 1};
};

struct PeriodicEval {
  double energy = 0.0;
  std::array<double, 9> forces{};
  int has_stress = 0;
  std::array<double, 9> stress{};
};

template <typename Pot>
PeriodicEval eval_periodic(const Pot &pot, const std::array<double, 9> &pos,
                           const std::array<int, 3> &z, const double *box) {
  PeriodicEval res;
  rgpot::ForceOut out{};
  out.F = res.forces.data();
  pot.forceImpl({3, pos.data(), z.data(), box}, &out);
  res.energy = out.energy;
  res.has_stress = out.has_stress;
  std::copy(out.stress, out.stress + 9, res.stress.begin());
  return res;
}

} // namespace

TEST_CASE("XTBPot and XTBDlopen advertise periodicity per method",
          "[xtb][linked][dlopen][periodic]") {
  const bool gfn1_periodic = xtb_getAPIVersion() < 20000;
  const std::pair<rgpot::GFNMethod, bool> cases[] = {
      {rgpot::GFNMethod::GFN2xTB, false},
      {rgpot::GFNMethod::GFN1xTB, gfn1_periodic},
      {rgpot::GFNMethod::GFNFF, true},
  };
  for (const auto &[method, expect_periodic] : cases) {
    rgpot::XTBConfig cfg;
    cfg.method = method;
    rgpot::XTBPot linked(cfg);
    CHECK(linked.caps().periodic == expect_periodic);
    CHECK_FALSE(linked.caps().stress);
    CHECK(linked.fusedSettings().periodic == (expect_periodic ? 7u : 0u));
    rgpot::XTBDlopen dl(dlopen_cfg(cfg));
    CHECK(dl.caps().periodic == expect_periodic);
    CHECK_FALSE(dl.caps().stress);
    CHECK(dl.fusedSettings().periodic == (expect_periodic ? 7u : 0u));
  }
}

TEST_CASE("XTBPot and XTBDlopen treat a nonzero box as periodic",
          "[xtb][linked][dlopen][periodic]") {
  const auto method =
      GENERATE(rgpot::GFNMethod::GFN1xTB, rgpot::GFNMethod::GFNFF);
  PeriodicFixture fx;
  const std::array<double, 9> zero{};
  rgpot::XTBConfig cfg;
  cfg.method = method;
  cfg.accuracy = 0.01;

  auto imaged = fx.pos;
  imaged[6] += kPeriodicEdge; // second H, one lattice vector along +x
  imaged[8] -= kPeriodicEdge; // and one lattice vector along -z

  rgpot::XTBPot pot(cfg);
  rgpot::XTBDlopen dl(dlopen_cfg(cfg));
  if (!pot.caps().periodic) {
    // xtb >= 6.8.0 removed native periodic GFN1-xTB: both zero and nonzero
    // boxes evaluate the isolated molecule.
    const auto iso = eval_periodic(pot, fx.pos, fx.z, zero.data());
    const auto boxed = eval_periodic(pot, fx.pos, fx.z, fx.box.data());
    const auto dl_boxed = eval_periodic(dl, fx.pos, fx.z, fx.box.data());
    CHECK_THAT(boxed.energy, WithinAbs(iso.energy, 1e-6));
    CHECK_THAT(dl_boxed.energy, WithinAbs(iso.energy, 1e-6));
    return;
  }

  const auto base = eval_periodic(pot, fx.pos, fx.z, fx.box.data());
  const auto shifted = eval_periodic(pot, imaged, fx.z, fx.box.data());
  CHECK(base.has_stress == 0);
  CHECK_THAT(shifted.energy, WithinAbs(base.energy, 1e-6));
  for (size_t i = 0; i < 9; ++i) {
    CHECK_THAT(shifted.forces[i], WithinAbs(base.forces[i], 1e-5));
  }

  // dlopen engine matches linked XTBPot on both original and shifted images.
  const auto dl_base = eval_periodic(dl, fx.pos, fx.z, fx.box.data());
  const auto dl_shifted = eval_periodic(dl, imaged, fx.z, fx.box.data());
  CHECK(dl_base.has_stress == 0);
  CHECK_THAT(dl_base.energy, WithinAbs(base.energy, 1e-6));
  CHECK_THAT(dl_shifted.energy, WithinAbs(base.energy, 1e-6));
  for (size_t i = 0; i < 9; ++i) {
    CHECK_THAT(dl_base.forces[i], WithinAbs(base.forces[i], 1e-5));
    CHECK_THAT(dl_shifted.forces[i], WithinAbs(base.forces[i], 1e-5));
  }
}

TEST_CASE("XTBPot periodic forces match central differences on axis bonds",
          "[xtb][linked][periodic][axis]") {
  // Water with one O-H bond along +x inside a 6 A periodic cell: verifies
  // periodic gradients on GFN-FF and, on xtb < 6.8.0, that GFN1-xTB rotates
  // both coordinates and lattice vectors cleanly.
  const auto method =
      GENERATE(rgpot::GFNMethod::GFNFF, rgpot::GFNMethod::GFN1xTB);
  rgpot::XTBConfig cfg;
  cfg.method = method;
  cfg.accuracy = 0.01;
  rgpot::XTBPot pot(cfg);
  if (!pot.caps().periodic)
    return;

  const std::array<double, 9> box{kPeriodicEdge, 0.0, 0.0, 0.0, kPeriodicEdge,
                                  0.0,           0.0, 0.0, kPeriodicEdge};
  std::array<double, 9> pos{1.0, 1.0, 1.0, 1.96, 1.0, 1.0, 0.76, 1.93, 1.0};
  const std::array<int, 3> z{8, 1, 1};

  const auto base = eval_periodic(pot, pos, z, box.data());
  const double h = 1e-3;
  for (size_t i = 0; i < 9; ++i) {
    const double orig = pos[i];
    pos[i] = orig + h;
    const double up = eval_periodic(pot, pos, z, box.data()).energy;
    pos[i] = orig - h;
    const double down = eval_periodic(pot, pos, z, box.data()).energy;
    pos[i] = orig;
    INFO("method " << static_cast<int>(method) << " component " << i);
    CHECK_THAT(base.forces[i], WithinAbs(-(up - down) / (2.0 * h), 1e-3));
  }
}

TEST_CASE("XTBPot switches between periodic, resized, and isolated boxes",
          "[xtb][linked][periodic]") {
  const auto method =
      GENERATE(rgpot::GFNMethod::GFNFF, rgpot::GFNMethod::GFN1xTB);
  PeriodicFixture fx;
  const std::array<double, 9> zero{};
  const std::array<double, 9> wider{8.0, 0.0, 0.0, 0.0, 8.0,
                                    0.0, 0.0, 0.0, 8.0};

  rgpot::XTBConfig cfg;
  cfg.method = method;
  cfg.accuracy = 0.01;
  rgpot::XTBPot session(cfg);
  if (!session.caps().periodic)
    return;

  const auto eval_fresh = [&](const double *box) {
    rgpot::XTBPot fresh(cfg);
    return eval_periodic(fresh, fx.pos, fx.z, box);
  };

  const auto iso0 = eval_periodic(session, fx.pos, fx.z, zero.data());
  const auto per6 = eval_periodic(session, fx.pos, fx.z, fx.box.data());
  const auto per8 = eval_periodic(session, fx.pos, fx.z, wider.data());
  const auto iso_null = eval_periodic(session, fx.pos, fx.z, nullptr);
  const auto per6_again = eval_periodic(session, fx.pos, fx.z, fx.box.data());
  const auto iso_again = eval_periodic(session, fx.pos, fx.z, zero.data());

  const auto want_iso = eval_fresh(zero.data());
  const auto want_per6 = eval_fresh(fx.box.data());
  const auto want_per8 = eval_fresh(wider.data());

  CHECK_THAT(iso0.energy, WithinAbs(want_iso.energy, 1e-6));
  CHECK_THAT(iso_null.energy, WithinAbs(want_iso.energy, 1e-6));
  CHECK_THAT(iso_again.energy, WithinAbs(want_iso.energy, 1e-6));
  CHECK_THAT(per6.energy, WithinAbs(want_per6.energy, 1e-6));
  CHECK_THAT(per8.energy, WithinAbs(want_per8.energy, 1e-6));
  CHECK_THAT(per6_again.energy, WithinAbs(want_per6.energy, 1e-6));
  CHECK(std::abs(per6.energy - iso0.energy) > 1e-4);
  for (size_t i = 0; i < 9; ++i) {
    CHECK_THAT(per6.forces[i], WithinAbs(want_per6.forces[i], 1e-5));
    CHECK_THAT(per8.forces[i], WithinAbs(want_per8.forces[i], 1e-5));
    CHECK_THAT(per6_again.forces[i], WithinAbs(want_per6.forces[i], 1e-5));
  }
}

TEST_CASE("XTBPot and XTBDlopen refuse singular, non-finite, stress, and coincident periodic inputs",
          "[xtb][linked][dlopen][periodic][stress]") {
  const auto method =
      GENERATE(rgpot::GFNMethod::GFNFF, rgpot::GFNMethod::GFN1xTB);
  PeriodicFixture fx;
  rgpot::XTBConfig cfg;
  cfg.method = method;
  rgpot::XTBPot linked(cfg);
  if (!linked.caps().periodic)
    return;
  rgpot::XTBDlopen dl(dlopen_cfg(cfg));

  auto check_all_refusals = [&](const auto &pot) {
    auto check_refused_invalid = [&](const std::array<double, 9> &box,
                                     bool stress) {
      std::array<double, 9> forces{};
      rgpot::ForceOut out{};
      out.F = forces.data();
      out.has_stress = 7;
      std::fill(out.stress, out.stress + 9, 3.0);
      rgpot::ForceInput in{3, fx.pos.data(), fx.z.data(), box.data()};
      in.compute_stress = stress;
      CHECK_THROWS_AS(pot.forceImpl(in, &out), std::invalid_argument);
      CHECK(out.has_stress == 0);
      for (double s : out.stress)
        CHECK(s == 0.0);
    };

    // Singular 3D box (repeated row)
    check_refused_invalid({6.0, 0.0, 0.0, 6.0, 0.0, 0.0, 0.0, 0.0, 6.0}, false);
    // Partial 2D box (zero third row)
    check_refused_invalid({6.0, 0.0, 0.0, 0.0, 6.0, 0.0, 0.0, 0.0, 0.0}, false);
    // Partial 1D box (two zero rows)
    check_refused_invalid({6.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0}, false);
    // Collinear 2D box
    check_refused_invalid({6.0, 0.0, 0.0, 6.0, 0.0, 0.0, 0.0, 0.0, 0.0}, false);
    // Non-finite box entry
    check_refused_invalid({std::numeric_limits<double>::quiet_NaN(), 0.0, 0.0,
                           0.0, 6.0, 0.0, 0.0, 0.0, 6.0},
                          false);
    // Stress requested on periodic box
    check_refused_invalid(fx.box, true);

    // Coincident periodic image (second atom shifted onto first atom's image)
    auto overlap = fx.pos;
    overlap[3] = fx.pos[0] + kPeriodicEdge;
    overlap[4] = fx.pos[1];
    overlap[5] = fx.pos[2];
    std::array<double, 9> forces{};
    rgpot::ForceOut out{};
    out.F = forces.data();
    CHECK_THROWS_AS(
        pot.forceImpl({3, overlap.data(), fx.z.data(), fx.box.data()}, &out),
        std::domain_error);

    // Instance remains usable after every refusal.
    const auto valid = eval_periodic(pot, fx.pos, fx.z, fx.box.data());
    CHECK(std::isfinite(valid.energy));
  };

  check_all_refusals(linked);
  check_all_refusals(dl);
}
