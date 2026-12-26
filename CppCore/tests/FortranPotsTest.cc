// MIT License
// Copyright 2023--present rgpot developers

/**
 * @brief The Fortran 2018 potential kernels behind their C++ classes.
 *
 * The energies and forces of a kernel are those of a sum that
 * scripts/validation/image_sums.py writes from the published form.
 * FortranMultiImageTest.cc has the same for short cells, and compares the
 * forces and the stress with differences of the energy.
 *
 * Physics-level checks (translation invariance, vanishing net force,
 * analytic forces against central differences) live in the Fortran test
 * programs beside the kernels, where a failure points at the kernel
 * rather than the bindings.
 */

#include "rgpot/ForceStructs.hpp"
#include <algorithm>
#include <atomic>
#include <barrier>
#include <catch2/catch_all.hpp>
#include <cmath>
#include <functional>
#include <random>
#include <thread>
#include <vector>

#include "ImageSums.hpp"
#include "TestFixtures.hpp"
#include "rgpot/StillingerWeber/SWSi.hpp"
#include "rgpot/Tersoff/TersoffSiC.hpp"
#include "rgpot/fortran/FortranPots.hpp"
#include "rgpot/stress.hpp"
#include "rgpot/types/AtomMatrix.hpp"

#include <cstdio>
#include <cstring>
#include <stdexcept>
#ifdef _OPENMP
#include <omp.h>
#endif

using Catch::Matchers::ContainsSubstring;
using Catch::Matchers::WithinAbs;
using Catch::Matchers::WithinRel;
using rgpot::test_fixtures::maxForceNorm;
using rgpot::types::AtomMatrix;

namespace {

/// The 20 Angstrom cube of the clusters below.
std::array<std::array<double, 3>, 3> cube20() {
  return rgpot::test_fixtures::cubicCell(20.0);
}

/// The atoms of the frame `cluster` in the reference @p file, a piece of
/// crystal in the middle of that cube.
AtomMatrix clusterOf(const std::string &file) {
  const image_sums::Frame frame = image_sums::frameOf(file, "cluster");
  AtomMatrix pos(frame.numbers.size(), 3);
  std::copy(frame.positions.begin(), frame.positions.end(), pos.data());
  return pos;
}

/// Eight silicon atoms, four aluminium atoms and sixteen iron atoms.
AtomMatrix siDiamond() { return clusterOf("sw_eon"); }
AtomMatrix alFcc() { return clusterOf("eam_al"); }
AtomMatrix feBcc() { return clusterOf("fehe"); }

/// The call operator gives the energy and the forces of the reference.
template <typename Pot>
void requireReference(Pot &&pot, const std::string &file) {
  const image_sums::Frame frame = image_sums::frameOf(file, "cluster");
  const auto [energy, forces, variance] =
      pot(clusterOf(file), frame.numbers, cube20());
  (void)variance;
  REQUIRE_THAT(energy, WithinAbs(frame.energy, image_sums::energyBound(frame)));
  for (std::size_t k = 0; k < frame.forces.size(); ++k) {
    INFO("force component " << k);
    REQUIRE_THAT(forces.data()[k],
                 WithinAbs(frame.forces[k], image_sums::forceBound(frame)));
  }
}

void requireNoNetForce(const AtomMatrix &forces) {
  double sums[3] = {0.0, 0.0, 0.0};
  for (std::size_t i = 0; i < forces.rows(); ++i) {
    for (std::size_t d = 0; d < 3; ++d) {
      sums[d] += forces(i, d);
    }
  }
  for (const double s : sums) {
    REQUIRE(std::abs(s) < 1e-6);
  }
}

} // namespace

TEST_CASE("Fortran kernels give the energy and forces of the references",
          "[fortran][reference]") {
  SECTION("Stillinger-Weber silicon") {
    requireReference(rgpot::fortranpots::SWPot{}, "sw_eon");
  }
  SECTION("Tersoff silicon") {
    requireReference(rgpot::fortranpots::TersoffPot{}, "tersoff_si");
  }
  SECTION("EDIP silicon") {
    requireReference(rgpot::fortranpots::EDIPPot{}, "edip");
  }
  SECTION("Lenosky silicon") {
    requireReference(rgpot::fortranpots::LenoskyPot{}, "lenosky");
  }
  SECTION("EAM aluminium") {
    requireReference(rgpot::fortranpots::EAMAlPot{}, "eam_al");
  }
  SECTION("Fe-He iron") {
    requireReference(rgpot::fortranpots::FeHePot{}, "fehe");
  }
}

namespace {

struct SwStress {
  double energy = 0.0;
  std::array<double, 9> stress{};
};

template <typename Pot>
SwStress swStress(const Pot &pot, const std::vector<double> &R,
                  const std::array<double, 9> &box) {
  std::vector<double> F(R.size(), 0.0);
  const std::vector<int> types(R.size() / 3, 14);
  rgpot::ForceInput in{.nAtoms = R.size() / 3,
                       .pos = R.data(),
                       .atmnrs = types.data(),
                       .box = box.data(),
                       .compute_stress = true};
  rgpot::ForceOut fo{.F = F.data(),
                     .energy = 0.0,
                     .variance = 0.0,
                     .stress = {},
                     .has_stress = 0};
  pot.forceImpl(in, &fo);
  REQUIRE(fo.has_stress == 1);
  SwStress out{fo.energy, {}};
  std::copy(fo.stress, fo.stress + 9, out.stress.begin());
  return out;
}

/// 216 diamond silicon atoms at fractions of `box`, moved by up to
/// `wobble` Angstrom along each Cartesian direction.
std::vector<double> siBlock(const std::array<double, 9> &box, double wobble) {
  static const double basis[8][3] = {{0.00, 0.00, 0.00}, {0.00, 0.50, 0.50},
                                     {0.50, 0.00, 0.50}, {0.50, 0.50, 0.00},
                                     {0.25, 0.25, 0.25}, {0.25, 0.75, 0.75},
                                     {0.75, 0.25, 0.75}, {0.75, 0.75, 0.25}};
  std::vector<double> R;
  for (int ix = 0; ix < 3; ++ix)
    for (int iy = 0; iy < 3; ++iy)
      for (int iz = 0; iz < 3; ++iz)
        for (const auto &b : basis) {
          const double f[3] = {(ix + b[0]) / 3, (iy + b[1]) / 3,
                               (iz + b[2]) / 3};
          const auto k = static_cast<double>(R.size() / 3);
          for (int c = 0; c < 3; ++c) {
            R.push_back(f[0] * box[c] + f[1] * box[3 + c] + f[2] * box[6 + c] +
                        wobble * std::sin((1.3 + 0.4 * c) * k + c));
          }
        }
  return R;
}

/// (1/V) dE/d(eps_row,col) by the fourth-order central difference, step
/// 2e-4. The strain maps every position and cell row r to r (I + eps).
double swStrainDifference(const std::vector<double> &R,
                          const std::array<double, 9> &box, int row, int col) {
  constexpr double h = 2e-4;
  const rgpot::fortranpots::SWPot pot;
  auto energyAt = [&](double eps) {
    std::vector<double> p = R;
    std::array<double, 9> cell = box;
    for (std::size_t a = 0; a < R.size() / 3; ++a) {
      p[3 * a + col] += eps * R[3 * a + row];
    }
    for (int k = 0; k < 3; ++k) {
      cell[3 * k + col] += eps * box[3 * k + row];
    }
    return swStress(pot, p, cell).energy;
  };
  return (8.0 * (energyAt(h) - energyAt(-h)) -
          (energyAt(2 * h) - energyAt(-2 * h))) /
         (12.0 * h * rgpot::cellVolume(box.data()));
}

} // namespace

TEST_CASE("SW stress matches a strain difference and the 1985 kernel",
          "[fortran][sw][stress]") {
  rgpot::fortranpots::SWPot pot;
  REQUIRE(pot.caps().stress);
  // Both kernels are linear in epsilon and share every other parameter.
  const double ratio =
      2.16826 * 1.06767385 / rgpot::StillingerWeberSi::kEpsilon;
  const double l = 3 * 5.431;
  const std::array<double, 9> compressed{0.98 * l, 0, 0, 0,       0.98 * l,
                                         0,        0, 0, 0.98 * l};
  const std::array<double, 9> sheared{l, 0,        0,         0.10 * l, l,
                                      0, 0.05 * l, -0.07 * l, l};
  for (const auto &[box, wobble] :
       {std::pair{compressed, 0.0}, std::pair{sheared, 0.1}}) {
    const std::vector<double> R = siBlock(box, wobble);
    const SwStress got = swStress(pot, R, box);
    const SwStress ref = swStress(rgpot::StillingerWeberSi{}, R, box);
    REQUIRE_THAT(got.energy, WithinRel(ratio * ref.energy, 1e-13));
    for (int k = 0; k < 9; ++k) {
      CAPTURE(wobble, k, got.stress[k], ref.stress[k]);
      REQUIRE_THAT(got.stress[k], WithinAbs(ratio * ref.stress[k], 1e-14));
      REQUIRE_THAT(got.stress[k],
                   WithinAbs(swStrainDifference(R, box, k / 3, k % 3), 5e-10));
    }
    if (wobble == 0.0) {
      for (int k : {0, 4, 8}) {
        REQUIRE(got.stress[k] < -1e-2);
      }
    } else {
      for (int k : {1, 2, 5}) {
        REQUIRE(std::abs(got.stress[k]) > 1e-3);
      }
    }
  }
}

TEST_CASE("SW batch returns the forceImpl energies and forces without stress",
          "[fortran][sw][stress]") {
  rgpot::fortranpots::SWPot pot;
  const double l = 3 * 5.431;
  const std::array<double, 9> compressed{0.98 * l, 0, 0, 0,       0.98 * l,
                                         0,        0, 0, 0.98 * l};
  const std::array<double, 9> sheared{l, 0,        0,         0.10 * l, l,
                                      0, 0.05 * l, -0.07 * l, l};
  const std::array<std::array<double, 9>, 2> boxes{compressed, sheared};
  const std::array<std::vector<double>, 2> R{siBlock(compressed, 0.0),
                                             siBlock(sheared, 0.1)};
  const std::vector<int> types(R[0].size() / 3, 14);

  std::array<std::vector<double>, 2> refF, gotF;
  std::vector<rgpot::ForceInput> in;
  std::array<rgpot::ForceOut, 2> ref{}, got{};
  for (std::size_t s = 0; s < 2; ++s) {
    refF[s].assign(R[s].size(), 0.0);
    gotF[s].assign(R[s].size(), 0.0);
    in.push_back({.nAtoms = R[s].size() / 3,
                  .pos = R[s].data(),
                  .atmnrs = types.data(),
                  .box = boxes[s].data()});
    ref[s].F = refF[s].data();
    got[s].F = gotF[s].data();
    std::fill(got[s].stress, got[s].stress + 9, 1.0);
    got[s].has_stress = 1;
    auto stress_in = in[s];
    stress_in.compute_stress = true;
    pot.forceImpl(stress_in, &ref[s]);
    REQUIRE(ref[s].has_stress == 1);
  }

  pot.forceBatch({.nSystems = 2, .in = in.data(), .out = got.data()});
  for (std::size_t s = 0; s < 2; ++s) {
    CAPTURE(s);
    REQUIRE(got[s].energy == ref[s].energy);
    REQUIRE(gotF[s] == refF[s]);
    REQUIRE(got[s].variance == 0.0);
    REQUIRE(got[s].has_stress == 0);
    for (const double v : got[s].stress) {
      REQUIRE(v == 0.0);
    }
  }
}

TEST_CASE("Tersoff dispatches silicon-carbide to the 1989 kernel",
          "[fortran][tersoff]") {
  const AtomMatrix pos{{0.0, 0.0, 0.0},
                       {2.30, 0.15, 0.05},
                       {0.40, 2.25, 0.20},
                       {1.15, 0.90, 1.40}};
  const std::vector<int> sic{14, 14, 14, 6};
  rgpot::fortranpots::TersoffPot face;
  rgpot::TersoffSiC kernel;
  auto [e_face, f_face, v_face] = face(pos, sic, cube20());
  auto [e_kern, f_kern, v_kern] = kernel(pos, sic, cube20());
  (void)v_face;
  (void)v_kern;
  REQUIRE_THAT(e_face, WithinAbs(-6.437125564429529, 1e-12));
  REQUIRE(e_face == e_kern);
  REQUIRE(f_face.size() == f_kern.size());
  for (size_t i = 0; i < f_face.size(); ++i) {
    REQUIRE(f_face.data()[i] == f_kern.data()[i]);
  }

  // The same coordinates with every Z = 14 stay on the silicon gather,
  // which does not reproduce the carbide energy.
  const std::vector<int> silicon(4, 14);
  auto [e_si, f_si, v_si] = face(pos, silicon, cube20());
  (void)f_si;
  (void)v_si;
  REQUIRE(e_si != e_face);

  std::vector<int> oxygen = silicon;
  oxygen[3] = 8;
  REQUIRE_THROWS_AS(face(pos, oxygen, cube20()), std::invalid_argument);
}

TEST_CASE("Tersoff null species stays on the silicon kernel",
          "[fortran][tersoff]") {
  rgpot::fortranpots::TersoffPot pot;
  const AtomMatrix pos = siDiamond();
  const std::vector<int> types(8, 14);
  auto [energy, forces, variance] = pot(pos, types, cube20());
  (void)variance;

  std::vector<double> got(pos.size(), 0.0);
  const double box[9] = {20, 0, 0, 0, 20, 0, 0, 0, 20};
  rgpot::ForceInput in{
      .nAtoms = pos.rows(), .pos = pos.data(), .atmnrs = nullptr, .box = box};
  rgpot::ForceOut fo{.F = got.data(),
                     .energy = 0.0,
                     .variance = 0.0,
                     .stress = {},
                     .has_stress = 0};
  pot.forceImpl(in, &fo);
  REQUIRE(fo.energy == energy);
  for (size_t i = 0; i < got.size(); ++i) {
    REQUIRE(got[i] == forces.data()[i]);
  }
}

TEST_CASE("Tersoff held skin reaches the 1989 kernel only",
          "[fortran][tersoff]") {
  AtomMatrix pos{{0.0, 0.0, 0.0},
                 {2.30, 0.15, 0.05},
                 {0.40, 2.25, 0.20},
                 {1.15, 0.90, 1.40}};
  const std::vector<int> sic{14, 14, 14, 6};
  rgpot::fortranpots::TersoffPot plain;
  rgpot::fortranpots::TersoffPot held;
  held.setHeldSkin(0.4);
  REQUIRE(held.caps().reentrancy == rgpot::Reentrancy::PerInstance);
  for (int step = 0; step < 3; ++step) {
    auto [e_plain, f_plain, v_plain] = plain(pos, sic, cube20());
    auto [e_held, f_held, v_held] = held(pos, sic, cube20());
    (void)v_plain;
    (void)v_held;
    REQUIRE(e_held == e_plain);
    for (size_t i = 0; i < f_plain.size(); ++i) {
      REQUIRE(f_held.data()[i] == f_plain.data()[i]);
    }
    pos(1, 0) += 0.05;
  }

  const std::vector<int> silicon(8, 14);
  auto [e_plain, f_plain, v_plain] = plain(siDiamond(), silicon, cube20());
  auto [e_held, f_held, v_held] = held(siDiamond(), silicon, cube20());
  (void)v_plain;
  (void)v_held;
  REQUIRE(e_held == e_plain);
  for (size_t i = 0; i < f_plain.size(); ++i) {
    REQUIRE(f_held.data()[i] == f_plain.data()[i]);
  }
  REQUIRE_THROWS_AS(held.setHeldSkin(-1.0), std::invalid_argument);
}

namespace {

struct TersoffStress {
  double energy = 0.0;
  std::array<double, 9> stress{};
  std::vector<double> force;
};

TersoffStress tersoffStress(const rgpot::fortranpots::TersoffPot &pot,
                            const std::vector<double> &R,
                            const std::vector<int> &types,
                            const std::array<double, 9> &box) {
  TersoffStress out;
  out.force.assign(R.size(), 0.0);
  rgpot::ForceInput in{.nAtoms = R.size() / 3,
                       .pos = R.data(),
                       .atmnrs = types.data(),
                       .box = box.data(),
                       .compute_stress = true};
  rgpot::ForceOut fo{.F = out.force.data(),
                     .energy = 0.0,
                     .variance = 0.0,
                     .stress = {},
                     .has_stress = 0};
  pot.forceImpl(in, &fo);
  REQUIRE(fo.has_stress == 1);
  out.energy = fo.energy;
  std::copy(fo.stress, fo.stress + 9, out.stress.begin());
  return out;
}

double tersoffStrainDifference(const std::vector<double> &R,
                               const std::vector<int> &types,
                               const std::array<double, 9> &box, int row,
                               int col) {
  constexpr double h = 2e-4;
  const rgpot::fortranpots::TersoffPot pot;
  auto energyAt = [&](double eps) {
    std::vector<double> p = R;
    std::array<double, 9> cell = box;
    for (std::size_t a = 0; a < R.size() / 3; ++a) {
      p[3 * a + col] += eps * R[3 * a + row];
    }
    for (int k = 0; k < 3; ++k) {
      cell[3 * k + col] += eps * box[3 * k + row];
    }
    return tersoffStress(pot, p, types, cell).energy;
  };
  return (8.0 * (energyAt(h) - energyAt(-h)) -
          (energyAt(2 * h) - energyAt(-2 * h))) /
         (12.0 * h * rgpot::cellVolume(box.data()));
}

void checkSymmetric(const std::array<double, 9> &s) {
  REQUIRE(s[1] == s[3]);
  REQUIRE(s[2] == s[6]);
  REQUIRE(s[5] == s[7]);
}

} // namespace

TEST_CASE("Tersoff wrapper stress matches a strain difference on gather path",
          "[fortran][tersoff][stress]") {
  rgpot::fortranpots::TersoffPot pot;
  REQUIRE(pot.caps().stress);
  const double a = 5.432;
  std::vector<double> diamond;
  rgpot::test_fixtures::appendDiamond(diamond, 2, a);
  const std::vector<int> si(diamond.size() / 3, 14);

  SECTION("periodic diamond") {
    const std::array<double, 9> box{2 * a, 0, 0, 0, 2 * a, 0, 0, 0, 2 * a};
    const TersoffStress got = tersoffStress(pot, diamond, si, box);
    checkSymmetric(got.stress);
    for (int k = 0; k < 9; ++k) {
      CAPTURE(k, got.stress[k]);
      REQUIRE_THAT(got.stress[k], WithinAbs(tersoffStrainDifference(
                                                diamond, si, box, k / 3, k % 3),
                                            5e-10));
    }
  }

  SECTION("strained rattled silicon cell") {
    const std::array<double, 9> box{2 * a, 0,         0,        0.06 * a, 2 * a,
                                    0,     -0.03 * a, 0.04 * a, 2 * a};
    std::vector<double> rattled = diamond;
    std::mt19937_64 gen(20261123);
    for (double &x : rattled) {
      x += 0.3 * (static_cast<double>(gen() >> 11) * 0x1.0p-53 - 0.5);
    }
    const TersoffStress got = tersoffStress(pot, rattled, si, box);
    checkSymmetric(got.stress);
    for (int k = 0; k < 9; ++k) {
      CAPTURE(k, got.stress[k]);
      REQUIRE_THAT(got.stress[k], WithinAbs(tersoffStrainDifference(
                                                rattled, si, box, k / 3, k % 3),
                                            5e-10));
    }
  }
}

TEST_CASE("Tersoff writes no stress into a reused output",
          "[fortran][tersoff][stress]") {
  const double pos[6] = {0.0, 0.0, 0.0, 2.0, 0.0, 0.0};
  const double box[9] = {20, 0, 0, 0, 20, 0, 0, 0, 20};
  const int sic[2] = {14, 6};
  const int si[2] = {14, 14};
  const rgpot::ForceInput in_sic{
      .nAtoms = 2, .pos = pos, .atmnrs = sic, .box = box};
  const rgpot::ForceInput in_si{
      .nAtoms = 2, .pos = pos, .atmnrs = si, .box = box};

  // Fresh outputs give the reference energies and forces of each call.
  auto fresh = [](const auto &pot, const rgpot::ForceInput &in, double *f) {
    rgpot::ForceOut o{
        .F = f, .energy = 0.0, .variance = 0.0, .stress = {}, .has_stress = 0};
    pot.forceImpl(in, &o);
    return o.energy;
  };
  double f_sic[6];
  double f_si[6];
  rgpot::TersoffSiC kernel;
  const double e_sic = fresh(kernel, in_sic, f_sic);
  const double e_si = fresh(rgpot::fortranpots::TersoffPot{}, in_si, f_si);
  REQUIRE_THAT(e_sic, WithinAbs(-3.565, 1e-3));
  REQUIRE_THAT(e_si, WithinAbs(-1.902, 1e-3));

  auto check = [](const rgpot::ForceOut &o, const double *f, double e) {
    REQUIRE(o.has_stress == 0);
    for (const double s : o.stress) {
      REQUIRE(s == 0.0);
    }
    REQUIRE(o.energy == e);
    for (int i = 0; i < 6; ++i) {
      REQUIRE(o.F[i] == f[i]);
    }
  };

  rgpot::fortranpots::TersoffPot pot;
  REQUIRE(pot.caps().stress);
  const rgpot::ForceInput *order[2][2] = {{&in_sic, &in_si}, {&in_si, &in_sic}};
  for (const auto &seq : order) {
    double got[6];
    rgpot::ForceOut out{.F = got,
                        .energy = 0.0,
                        .variance = 0.0,
                        .stress = {},
                        .has_stress = 0};
    for (const rgpot::ForceInput *in : seq) {
      pot.forceImpl(*in, &out);
      const bool carbide = in == &in_sic;
      check(out, carbide ? f_sic : f_si, carbide ? e_sic : e_si);
    }
  }
}

TEST_CASE("Tersoff wrapper stress matches SiC kernel on mixed species path",
          "[fortran][tersoff][stress]") {
  std::vector<double> pos;
  rgpot::test_fixtures::appendDiamond(pos, 2, 4.03);
  std::vector<int> types(pos.size() / 3, 14);
  for (std::size_t a = 0; a < types.size(); ++a) {
    if (a % 8 < 4) {
      types[a] = 6;
    }
  }
  std::mt19937_64 gen(20261123);
  for (double &x : pos) {
    x += 0.05 * (static_cast<double>(gen() >> 11) * 0x1.0p-53 - 0.5);
  }
  const std::array<double, 9> box{8.06, 0, 0, 0.18, 8.06, 0, 0, -0.11, 8.06};
  rgpot::fortranpots::TersoffPot face;
  rgpot::TersoffSiC kernel;
  std::vector<double> ff(pos.size(), 0.0);
  std::vector<double> fk(pos.size(), 0.0);
  rgpot::ForceInput in{.nAtoms = pos.size() / 3,
                       .pos = pos.data(),
                       .atmnrs = types.data(),
                       .box = box.data(),
                       .compute_stress = true};
  rgpot::ForceOut of{.F = ff.data(),
                     .energy = 0.0,
                     .variance = 0.0,
                     .stress = {},
                     .has_stress = 0};
  rgpot::ForceOut ok{.F = fk.data(),
                     .energy = 0.0,
                     .variance = 0.0,
                     .stress = {},
                     .has_stress = 0};
  face.forceImpl(in, &of);
  kernel.forceImpl(in, &ok);
  REQUIRE(of.has_stress == 1);
  REQUIRE(ok.has_stress == 1);
  REQUIRE(of.energy == ok.energy);
  REQUIRE(of.variance == ok.variance);
  REQUIRE(ff == fk);
  for (int k = 0; k < 9; ++k) {
    REQUIRE(of.stress[k] == ok.stress[k]);
  }
  checkSymmetric({of.stress[0], of.stress[1], of.stress[2], of.stress[3],
                  of.stress[4], of.stress[5], of.stress[6], of.stress[7],
                  of.stress[8]});
}

TEST_CASE("Tersoff gather stress is invariant across thread counts",
          "[fortran][tersoff][stress]") {
#ifdef _OPENMP
  std::vector<double> pos;
  rgpot::test_fixtures::appendDiamond(pos, 2, 5.432);
  std::vector<int> types(pos.size() / 3, 14);
  const std::array<double, 9> box{10.864, 0, 0,    0.2,   10.864,
                                  0,      0, 0.15, 10.864};
  rgpot::fortranpots::TersoffPot pot;
  const int saved = omp_get_max_threads();
  omp_set_num_threads(1);
  const TersoffStress one = tersoffStress(pot, pos, types, box);
  const int more = std::min(saved > 1 ? saved : 2, 4);
  omp_set_num_threads(more);
  const TersoffStress many = tersoffStress(pot, pos, types, box);
  omp_set_num_threads(saved);
  REQUIRE(one.energy == many.energy);
  REQUIRE(one.force == many.force);
  REQUIRE(one.stress == many.stress);
#else
  SUCCEED("OpenMP not enabled in this build");
#endif
}

TEST_CASE("Tersoff no-box zero-atom call keeps has_stress clear",
          "[fortran][tersoff][stress]") {
  rgpot::fortranpots::TersoffPot pot;
  double force = 1.0;
  rgpot::ForceInput in{
      .nAtoms = 0, .pos = nullptr, .atmnrs = nullptr, .box = nullptr};
  rgpot::ForceOut out{.F = &force,
                      .energy = 1.0,
                      .variance = 1.0,
                      .stress = {1, 2, 3, 4, 5, 6, 7, 8, 9},
                      .has_stress = 1};
  pot.forceImpl(in, &out);
  REQUIRE(out.energy == 0.0);
  REQUIRE(out.variance == 0.0);
  REQUIRE(out.has_stress == 0);
  for (double c : out.stress) {
    REQUIRE(c == 0.0);
  }

  const AtomMatrix pos = siDiamond();
  const std::vector<int> types(pos.rows(), 14);
  std::vector<double> force_buf(pos.size(), 0.0);
  rgpot::ForceInput atom_in{.nAtoms = pos.rows(),
                            .pos = pos.data(),
                            .atmnrs = types.data(),
                            .box = nullptr};
  rgpot::ForceOut atom_out{.F = force_buf.data(),
                           .energy = 1.0,
                           .variance = 1.0,
                           .stress = {1, 2, 3, 4, 5, 6, 7, 8, 9},
                           .has_stress = 1};
  REQUIRE_THROWS_WITH(pot.forceImpl(atom_in, &atom_out),
                      ContainsSubstring("required neighbour pointer is null"));
}

TEST_CASE("Tersoff negative-determinant box matches right-handed mirror",
          "[fortran][tersoff][stress]") {
  rgpot::fortranpots::TersoffPot pot;
  const double a = 5.432;
  std::vector<double> diamond;
  rgpot::test_fixtures::appendDiamond(diamond, 2, a);
  std::mt19937_64 gen(20261124);
  for (double &x : diamond) {
    x += 0.08 * (static_cast<double>(gen() >> 11) * 0x1.0p-53 - 0.5);
  }
  const std::array<double, 9> box_rh{
      2 * a, 0, 0, 0.06 * a, 2 * a, 0, -0.03 * a, 0.04 * a, 2 * a};

  auto checkMirror = [&](const std::vector<int> &types) {
    const TersoffStress rh = tersoffStress(pot, diamond, types, box_rh);

    // Negating one lattice vector flips det(box) < 0 without changing the
    // Bravais lattice or atomic positions.
    std::array<double, 9> box_flip_a = box_rh;
    box_flip_a[0] = -box_flip_a[0];
    box_flip_a[1] = -box_flip_a[1];
    box_flip_a[2] = -box_flip_a[2];
    const TersoffStress lh_vec = tersoffStress(pot, diamond, types, box_flip_a);
    REQUIRE_THAT(lh_vec.energy, WithinAbs(rh.energy, 1e-12));
    for (std::size_t i = 0; i < rh.force.size(); ++i) {
      REQUIRE_THAT(lh_vec.force[i], WithinAbs(rh.force[i], 1e-12));
    }
    for (int k = 0; k < 9; ++k) {
      REQUIRE_THAT(lh_vec.stress[k], WithinAbs(rh.stress[k], 1e-12));
    }

    // Spatial inversion (pos, box) -> (-pos, -box) has det < 0 and keeps
    // energy and the entire stress tensor invariant.
    std::vector<double> pos_inv(diamond.size());
    for (std::size_t i = 0; i < diamond.size(); ++i) {
      pos_inv[i] = -diamond[i];
    }
    std::array<double, 9> box_inv{};
    for (int k = 0; k < 9; ++k) {
      box_inv[k] = -box_rh[k];
    }
    const TersoffStress lh_inv = tersoffStress(pot, pos_inv, types, box_inv);
    REQUIRE_THAT(lh_inv.energy, WithinAbs(rh.energy, 1e-12));
    for (std::size_t i = 0; i < rh.force.size(); ++i) {
      REQUIRE_THAT(lh_inv.force[i], WithinAbs(-rh.force[i], 1e-12));
    }
    for (int k = 0; k < 9; ++k) {
      REQUIRE_THAT(lh_inv.stress[k], WithinAbs(rh.stress[k], 1e-12));
    }

    // Single-axis mirror z -> -z (det < 0) keeps energy invariant and
    // transforms forces as P*f and stress as P*sigma*P^T.
    std::vector<double> pos_z(diamond);
    for (std::size_t i = 2; i < pos_z.size(); i += 3) {
      pos_z[i] = -pos_z[i];
    }
    std::array<double, 9> box_z = box_rh;
    for (int k = 2; k < 9; k += 3) {
      box_z[k] = -box_z[k];
    }
    const TersoffStress lh_z = tersoffStress(pot, pos_z, types, box_z);
    REQUIRE_THAT(lh_z.energy, WithinAbs(rh.energy, 1e-12));
    for (std::size_t i = 0; i < rh.force.size(); ++i) {
      const double sign = (i % 3 == 2) ? -1.0 : 1.0;
      REQUIRE_THAT(lh_z.force[i], WithinAbs(sign * rh.force[i], 1e-12));
    }
    for (int r = 0; r < 3; ++r) {
      for (int c = 0; c < 3; ++c) {
        const double sr = (r == 2) ? -1.0 : 1.0;
        const double sc = (c == 2) ? -1.0 : 1.0;
        REQUIRE_THAT(lh_z.stress[3 * r + c],
                     WithinAbs(sr * sc * rh.stress[3 * r + c], 1e-12));
      }
    }
  };

  SECTION("all-silicon gather path") {
    const std::vector<int> si(diamond.size() / 3, 14);
    checkMirror(si);
  }

  SECTION("mixed-species SiC path") {
    std::vector<int> sic(diamond.size() / 3, 14);
    for (std::size_t i = 0; i < sic.size(); ++i) {
      if (i % 8 < 4) {
        sic[i] = 6;
      }
    }
    checkMirror(sic);
  }

  SECTION("zero-volume orthorhombic box") {
    const std::array<double, 9> zero_ortho{10.0, 0, 0, 0, 0.0, 0, 0, 0, 10.0};
    const std::vector<int> si(diamond.size() / 3, 14);
    std::vector<double> force_buf(diamond.size(), 0.0);
    rgpot::ForceInput si_in{.nAtoms = si.size(),
                            .pos = diamond.data(),
                            .atmnrs = si.data(),
                            .box = zero_ortho.data(),
                            .compute_stress = true};
    rgpot::ForceOut si_out{.F = force_buf.data(),
                           .energy = 0.0,
                           .variance = 0.0,
                           .stress = {},
                           .has_stress = 0};
    pot.forceImpl(si_in, &si_out);
    REQUIRE(si_out.has_stress == 0);
    const std::array<double, 9> all_zero{};
    si_in.box = all_zero.data();
    REQUIRE_THROWS_WITH(pot.forceImpl(si_in, &si_out),
                        ContainsSubstring("positive volume"));

    std::vector<int> sic(si);
    sic[0] = 6;
    rgpot::ForceInput sic_in{.nAtoms = sic.size(),
                             .pos = diamond.data(),
                             .atmnrs = sic.data(),
                             .box = zero_ortho.data(),
                             .compute_stress = true};
    rgpot::ForceOut sic_out{.F = force_buf.data(),
                            .energy = 0.0,
                            .variance = 0.0,
                            .stress = {1, 2, 3, 4, 5, 6, 7, 8, 9},
                            .has_stress = 1};
    pot.forceImpl(sic_in, &sic_out);
    REQUIRE(sic_out.has_stress == 0);
    for (double c : sic_out.stress) {
      REQUIRE(c == 0.0);
    }
  }
}

TEST_CASE("Tersoff concurrent errors keep complete messages",
          "[fortran][tersoff][threads]") {
  constexpr int threadCount = 16;
  constexpr int iterations = 100;
  const AtomMatrix pos = siDiamond();
  const std::vector<int> types(pos.rows(), 14);
  const std::array<double, 9> zeroBox{};
  const std::string expected =
      "Tersoff potential failed (status 4): rgpot_neighbors: box must be "
      "finite, and a periodic box must have positive volume and vectors that "
      "are not slanted beyond the precision of a double";
  std::barrier<> ready(threadCount);
  std::atomic<int> failures{0};
  std::vector<std::thread> threads;
  threads.reserve(threadCount);

  for (int worker = 0; worker < threadCount; ++worker) {
    threads.emplace_back([&] {
      rgpot::fortranpots::TersoffPot pot;
      std::vector<double> force(pos.size(), 0.0);
      rgpot::ForceInput in{.nAtoms = pos.rows(),
                           .pos = pos.data(),
                           .atmnrs = types.data(),
                           .box = zeroBox.data()};
      for (int attempt = 0; attempt < iterations; ++attempt) {
        rgpot::ForceOut out{.F = force.data(),
                            .energy = 0.0,
                            .variance = 0.0,
                            .stress = {},
                            .has_stress = 0};
        ready.arrive_and_wait();
        try {
          pot.forceImpl(in, &out);
          ++failures;
        } catch (const std::runtime_error &error) {
          if (error.what() != expected) {
            ++failures;
          }
        } catch (...) {
          ++failures;
        }
      }
    });
  }
  for (auto &thread : threads) {
    thread.join();
  }
  REQUIRE(failures.load() == 0);
}

TEST_CASE("Tersoff stress path from many threads matches one thread",
          "[fortran][tersoff][stress][threads]") {
  constexpr int threadCount = 12;
  constexpr int rounds = 20;
  struct Frame {
    std::vector<double> pos;
    std::vector<int> types;
    std::array<double, 9> box{};
  };
  std::vector<Frame> frames(threadCount);
  for (int k = 0; k < threadCount; ++k) {
    Frame &frame = frames[static_cast<std::size_t>(k)];
    const bool silicon = k % 2 == 0;
    const double a = silicon ? 5.432 : 4.03;
    rgpot::test_fixtures::appendDiamond(frame.pos, 2, a);
    frame.types.assign(frame.pos.size() / 3, 14);
    if (!silicon) {
      for (std::size_t i = 0; i < frame.types.size(); ++i) {
        if (i % 8 < 4) {
          frame.types[i] = 6;
        }
      }
    }
    std::mt19937_64 gen(20261125 + static_cast<unsigned>(k));
    for (double &x : frame.pos) {
      x += 0.08 * (static_cast<double>(gen() >> 11) * 0x1.0p-53 - 0.5);
    }
    frame.box = {2 * a, 0, 0, 0.03 * k, 2 * a, 0, 0, -0.02 * k, 2 * a};
  }
  const std::array<double, 9> zeroBox{};
  const std::string expected =
      "Tersoff potential failed (status 4): rgpot_neighbors: box must be "
      "finite, and a periodic box must have positive volume and vectors that "
      "are not slanted beyond the precision of a double";

  std::vector<TersoffStress> refs;
  {
    rgpot::fortranpots::TersoffPot pot;
    for (const Frame &frame : frames) {
      refs.push_back(tersoffStress(pot, frame.pos, frame.types, frame.box));
    }
  }

  std::barrier<> ready(threadCount);
  std::atomic<int> failures{0};
  std::vector<std::thread> threads;
  threads.reserve(threadCount);
  for (int worker = 0; worker < threadCount; ++worker) {
    threads.emplace_back([&, worker] {
      const Frame &frame = frames[static_cast<std::size_t>(worker)];
      const Frame &silicon =
          frames[static_cast<std::size_t>(worker - worker % 2)];
      const TersoffStress &ref = refs[static_cast<std::size_t>(worker)];
      rgpot::fortranpots::TersoffPot pot;
      std::vector<double> force(frame.pos.size(), 0.0);
      rgpot::ForceInput in{.nAtoms = frame.pos.size() / 3,
                           .pos = frame.pos.data(),
                           .atmnrs = frame.types.data(),
                           .box = frame.box.data(),
                           .compute_stress = true};
      rgpot::ForceInput bad{.nAtoms = silicon.pos.size() / 3,
                            .pos = silicon.pos.data(),
                            .atmnrs = silicon.types.data(),
                            .box = zeroBox.data()};
      for (int round = 0; round < rounds; ++round) {
        rgpot::ForceOut out{.F = force.data(),
                            .energy = 0.0,
                            .variance = 0.0,
                            .stress = {},
                            .has_stress = 0};
        ready.arrive_and_wait();
        try {
          pot.forceImpl(in, &out);
          if (out.has_stress != 1 || out.energy != ref.energy ||
              force != ref.force ||
              !std::equal(ref.stress.begin(), ref.stress.end(), out.stress)) {
            ++failures;
          }
        } catch (...) {
          ++failures;
        }
        ready.arrive_and_wait();
        try {
          pot.forceImpl(bad, &out);
          ++failures;
        } catch (const std::runtime_error &error) {
          if (error.what() != expected) {
            ++failures;
          }
        } catch (...) {
          ++failures;
        }
      }
    });
  }
  for (auto &thread : threads) {
    thread.join();
  }
  REQUIRE(failures.load() == 0);
}

TEST_CASE("Tersoff stress with null atomic numbers is the silicon gather",
          "[fortran][tersoff][stress]") {
  const double pos[6] = {0.0, 0.0, 0.0, 2.0, 0.0, 0.0};
  const double box[9] = {20, 0, 0, 0, 20, 0, 0, 0, 20};
  const int si[2] = {14, 14};
  rgpot::fortranpots::TersoffPot pot;
  double f[6] = {};
  rgpot::ForceOut out{
      .F = f, .energy = 0.0, .variance = 0.0, .stress = {}, .has_stress = 0};

  const rgpot::ForceInput no_species{.nAtoms = 2,
                                     .pos = pos,
                                     .atmnrs = nullptr,
                                     .box = box,
                                     .compute_stress = true};
  pot.forceImpl(no_species, &out);
  const double e_null = out.energy;
  REQUIRE(out.has_stress == 1);
  double stress_null[9];
  std::copy(out.stress, out.stress + 9, stress_null);

  const rgpot::ForceInput gather{
      .nAtoms = 2, .pos = pos, .atmnrs = nullptr, .box = box};
  pot.forceImpl(gather, &out);
  REQUIRE(out.energy == e_null);
  REQUIRE(out.has_stress == 0);

  const rgpot::ForceInput named{
      .nAtoms = 2, .pos = pos, .atmnrs = si, .box = box};
  pot.forceImpl(named, &out);
  REQUIRE(e_null == out.energy);
  REQUIRE(out.has_stress == 0);

  const rgpot::ForceInput stressed{.nAtoms = 2,
                                   .pos = pos,
                                   .atmnrs = si,
                                   .box = box,
                                   .compute_stress = true};
  pot.forceImpl(stressed, &out);
  REQUIRE(out.has_stress == 1);
  REQUIRE(out.energy == e_null);
  REQUIRE(std::equal(stress_null, stress_null + 9, out.stress));
}

TEST_CASE("EDIP silicon matches the eOn reference", "[fortran][edip]") {
  rgpot::fortranpots::EDIPPot pot;
  const std::vector<int> types(8, 14);
  auto [energy, forces, variance] = pot(siDiamond(), types, cube20());
  (void)variance;

  REQUIRE_THAT(energy, WithinRel(-18.838135, 1e-4));
  REQUIRE_THAT(maxForceNorm(forces), WithinRel(0.730971, 1e-3));
  requireNoNetForce(forces);
}

namespace {

struct EdipEval {
  double energy = 0.0;
  std::vector<double> force;
  std::array<double, 9> stress{};
  int has_stress = 0;
};

EdipEval edipEval(const std::vector<double> &R, const std::array<double, 9> &box,
                  bool ask) {
  std::vector<double> F(R.size(), 0.0);
  const std::vector<int> types(R.size() / 3, 14);
  rgpot::ForceInput in{.nAtoms = R.size() / 3,
                       .pos = R.data(),
                       .atmnrs = types.data(),
                       .box = box.data(),
                       .compute_stress = ask};
  rgpot::ForceOut fo{.F = F.data(),
                     .energy = 0.0,
                     .variance = 0.0,
                     .stress = {1, 2, 3, 4, 5, 6, 7, 8, 9},
                     .has_stress = 7};
  rgpot::fortranpots::EDIPPot{}.forceImpl(in, &fo);
  EdipEval out;
  out.energy = fo.energy;
  out.force = std::move(F);
  out.has_stress = fo.has_stress;
  std::copy(fo.stress, fo.stress + 9, out.stress.begin());
  return out;
}

/// Symmetric right strain of Voigt amplitude `eps`.
/// Off-diagonal entries are eps/2 in both triangles, so dE/d(eps) / V
/// is the Cauchy component rather than twice it.
void applySymmetricStrain(const std::vector<double> &R,
                          const std::array<double, 9> &box, int comp, double eps,
                          std::vector<double> &p, std::array<double, 9> &cell) {
  static constexpr int kA[6] = {0, 1, 2, 1, 0, 0};
  static constexpr int kB[6] = {0, 1, 2, 2, 2, 1};
  p = R;
  cell = box;
  const int a = kA[comp];
  const int b = kB[comp];
  if (a == b) {
    for (std::size_t i = 0; i < R.size() / 3; ++i) {
      p[3 * i + static_cast<std::size_t>(a)] += eps * R[3 * i + static_cast<std::size_t>(a)];
    }
    for (int k = 0; k < 3; ++k) {
      cell[static_cast<std::size_t>(3 * k + a)] +=
          eps * box[static_cast<std::size_t>(3 * k + a)];
    }
    return;
  }
  const double s = 0.5 * eps;
  for (std::size_t i = 0; i < R.size() / 3; ++i) {
    const double ra = R[3 * i + static_cast<std::size_t>(a)];
    const double rb = R[3 * i + static_cast<std::size_t>(b)];
    p[3 * i + static_cast<std::size_t>(a)] += s * rb;
    p[3 * i + static_cast<std::size_t>(b)] += s * ra;
  }
  for (int k = 0; k < 3; ++k) {
    const double ca = box[static_cast<std::size_t>(3 * k + a)];
    const double cb = box[static_cast<std::size_t>(3 * k + b)];
    cell[static_cast<std::size_t>(3 * k + a)] += s * cb;
    cell[static_cast<std::size_t>(3 * k + b)] += s * ca;
  }
}

/// Fourth-order central difference of the energy under that symmetric
/// strain, divided by the cell volume. Step 1e-4. EDIP is a composition
/// of exponentials with no spline kink, so the h^4 truncation sits under
/// roundoff of an energy of a few hundred eV once it is divided by h*V.
double edipStrainDifference(const std::vector<double> &R,
                            const std::array<double, 9> &box, int comp) {
  constexpr double h = 1e-4;
  auto energyAt = [&](double eps) {
    std::vector<double> p;
    std::array<double, 9> cell{};
    applySymmetricStrain(R, box, comp, eps, p, cell);
    return edipEval(p, cell, false).energy;
  };
  return (8.0 * (energyAt(h) - energyAt(-h)) -
          (energyAt(2.0 * h) - energyAt(-2.0 * h))) /
         (12.0 * h * rgpot::cellVolume(box.data()));
}

void requireEdipStress(const std::vector<double> &R,
                       const std::array<double, 9> &box, double &worst) {
  const EdipEval bare = edipEval(R, box, false);
  REQUIRE(bare.has_stress == 0);
  for (const double v : bare.stress) {
    REQUIRE(v == 0.0);
  }
  const EdipEval got = edipEval(R, box, true);
  REQUIRE(got.has_stress == 1);
  REQUIRE(std::memcmp(&got.energy, &bare.energy, sizeof(double)) == 0);
  REQUIRE(got.force.size() == bare.force.size());
  REQUIRE(std::memcmp(got.force.data(), bare.force.data(),
                      got.force.size() * sizeof(double)) == 0);
  REQUIRE(got.stress[1] == got.stress[3]);
  REQUIRE(got.stress[2] == got.stress[6]);
  REQUIRE(got.stress[5] == got.stress[7]);
  // Tensor slots of the six Voigt components xx yy zz yz xz xy.
  static constexpr int kSlot[6] = {0, 4, 8, 5, 2, 1};
  for (int comp = 0; comp < 6; ++comp) {
    const double fd = edipStrainDifference(R, box, comp);
    const double err = std::abs(got.stress[static_cast<std::size_t>(kSlot[comp])] - fd);
    INFO("voigt " << comp << " analytic "
                  << got.stress[static_cast<std::size_t>(kSlot[comp])] << " fd "
                  << fd << " abs " << err);
    if (err > worst) {
      worst = err;
    }
    // On these cells the discrepancy is a few times 1e-13 eV/A^3.
    // 1e-8 stays above that floor on another libm and below a percent
    // of the diagonal stress (several 1e-3 eV/A^3).
    REQUIRE(err <= 1e-8);
  }
}

std::vector<double> rattledDiamond(const std::array<double, 9> &box) {
  std::vector<double> cubic;
  const double a = 5.431;
  rgpot::test_fixtures::appendDiamond(cubic, 2, a);
  const double side = 2.0 * a;
  std::vector<double> pos;
  pos.reserve(cubic.size());
  for (std::size_t i = 0; i < cubic.size() / 3; ++i) {
    const double fx = cubic[3 * i] / side;
    const double fy = cubic[3 * i + 1] / side;
    const double fz = cubic[3 * i + 2] / side;
    const double k = static_cast<double>(i);
    pos.push_back(fx * box[0] + fy * box[3] + fz * box[6] + 0.04 * std::sin(1.3 * k));
    pos.push_back(fx * box[1] + fy * box[4] + fz * box[7] +
                  0.04 * std::sin(1.7 * k + 0.4));
    pos.push_back(fx * box[2] + fy * box[5] + fz * box[8] +
                  0.04 * std::sin(2.1 * k + 0.8));
  }
  return pos;
}

} // namespace

TEST_CASE("EDIP stress matches a symmetric strain difference",
          "[fortran][edip][stress]") {
  rgpot::fortranpots::EDIPPot pot;
  REQUIRE(pot.caps().stress);
  double worst = 0.0;
  const double a = 5.431;
  const double side = 2.0 * a;

  SECTION("orthorhombic cell") {
    const std::array<double, 9> box{side, 0, 0, 0, side * 1.04, 0, 0, 0,
                                    side * 0.93};
    const std::vector<double> pos = rattledDiamond(box);
    requireEdipStress(pos, box, worst);
  }

  SECTION("triclinic cell") {
    const std::array<double, 9> box{side,       0,         0,        0.11 * side,
                                    side * 1.02, 0,        0.05 * side, -0.07 * side,
                                    side * 0.96};
    const std::vector<double> pos = rattledDiamond(box);
    requireEdipStress(pos, box, worst);
  }

  INFO("max abs fd error " << worst);
}

TEST_CASE("Lenosky silicon matches the eOn reference", "[fortran][lenosky]") {
  rgpot::fortranpots::LenoskyPot pot;
  const std::vector<int> types(8, 14);
  auto [energy, forces, variance] = pot(siDiamond(), types, cube20());
  (void)variance;

  REQUIRE_THAT(energy, WithinRel(-17.284558, 1e-4));
  REQUIRE_THAT(maxForceNorm(forces), WithinRel(0.456933, 1e-3));
  requireNoNetForce(forces);
}

namespace {

struct LenoskyStress {
  double energy = 0.0;
  std::array<double, 9> stress{};
};

LenoskyStress lenoskyStress(const std::vector<double> &R,
                            const std::array<double, 9> &box) {
  std::vector<double> F(R.size(), 0.0);
  const std::vector<int> types(R.size() / 3, 14);
  rgpot::ForceInput in{.nAtoms = R.size() / 3,
                       .pos = R.data(),
                       .atmnrs = types.data(),
                       .box = box.data(),
                       .compute_stress = true};
  rgpot::ForceOut fo{.F = F.data(),
                     .energy = 0.0,
                     .variance = 0.0,
                     .stress = {},
                     .has_stress = 0};
  const rgpot::fortranpots::LenoskyPot pot;
  pot.forceImpl(in, &fo);
  REQUIRE(fo.has_stress == 1);
  LenoskyStress out{fo.energy, {}};
  std::copy(fo.stress, fo.stress + 9, out.stress.begin());
  return out;
}

/// (1/V) dE/d(eps_row,col) by the fourth-order central difference, step
/// 2e-5. The strain maps every position and cell row r to r (I + eps).
/// The spline is only C2, so the larger step used for the analytic
/// kernels sits on the jump in the third derivative.
double lenoskyStrainDifference(const std::vector<double> &R,
                               const std::array<double, 9> &box, int row,
                               int col) {
  constexpr double h = 2e-5;
  auto energyAt = [&](double eps) {
    std::vector<double> p = R;
    std::array<double, 9> cell = box;
    for (std::size_t a = 0; a < R.size() / 3; ++a) {
      p[3 * a + col] += eps * R[3 * a + row];
    }
    for (int k = 0; k < 3; ++k) {
      cell[3 * k + col] += eps * box[3 * k + row];
    }
    return lenoskyStress(p, cell).energy;
  };
  return (8.0 * (energyAt(h) - energyAt(-h)) -
          (energyAt(2 * h) - energyAt(-2 * h))) /
         (12.0 * h * rgpot::cellVolume(box.data()));
}

} // namespace

TEST_CASE("Lenosky silicon stress matches a strain difference",
          "[fortran][lenosky][stress]") {
  rgpot::fortranpots::LenoskyPot pot;
  REQUIRE(pot.caps().stress);
  const double a = 5.431;
  std::vector<double> diamond;
  rgpot::test_fixtures::appendDiamond(diamond, 2, a);

  SECTION("periodic diamond") {
    const std::array<double, 9> box{2 * a, 0, 0, 0, 2 * a, 0, 0, 0, 2 * a};
    const LenoskyStress got = lenoskyStress(diamond, box);
    REQUIRE(got.stress[1] == got.stress[3]);
    REQUIRE(got.stress[2] == got.stress[6]);
    REQUIRE(got.stress[5] == got.stress[7]);
    for (int k = 0; k < 9; ++k) {
      CAPTURE(k, got.stress[k]);
      REQUIRE_THAT(got.stress[k], WithinAbs(lenoskyStrainDifference(
                                                diamond, box, k / 3, k % 3),
                                            5e-10));
    }
  }

  SECTION("strained rattled silicon cell") {
    const std::array<double, 9> box{2 * a, 0,        0,         0.12 * a, 2 * a,
                                    0,     0.05 * a, -0.08 * a, 2 * a};
    std::vector<double> rattled = diamond;
    for (std::size_t i = 0; i < rattled.size(); i += 3) {
      const double k = static_cast<double>(i / 3);
      rattled[i] += 0.08 * std::sin(1.3 * k);
      rattled[i + 1] += 0.08 * std::sin(1.7 * k + 0.4);
      rattled[i + 2] += 0.08 * std::sin(2.1 * k + 0.8);
    }
    const LenoskyStress got = lenoskyStress(rattled, box);
    REQUIRE(got.stress[1] == got.stress[3]);
    REQUIRE(got.stress[2] == got.stress[6]);
    REQUIRE(got.stress[5] == got.stress[7]);
    for (int k = 0; k < 9; ++k) {
      CAPTURE(k, got.stress[k]);
      REQUIRE_THAT(got.stress[k], WithinAbs(lenoskyStrainDifference(
                                                rattled, box, k / 3, k % 3),
                                            5e-10));
    }
  }
}

TEST_CASE(
    "Lenosky batch returns the forceImpl energies and forces without stress",
    "[fortran][lenosky][stress]") {
  rgpot::fortranpots::LenoskyPot pot;
  const double l = 3 * 5.431;
  const std::array<double, 9> compressed{0.98 * l, 0, 0, 0,       0.98 * l,
                                         0,        0, 0, 0.98 * l};
  const std::array<double, 9> sheared{l, 0,        0,         0.10 * l, l,
                                      0, 0.05 * l, -0.07 * l, l};
  const std::array<std::array<double, 9>, 2> boxes{compressed, sheared};
  const std::array<std::vector<double>, 2> R{siBlock(compressed, 0.0),
                                             siBlock(sheared, 0.1)};
  const std::vector<int> types(R[0].size() / 3, 14);

  std::array<std::vector<double>, 2> refF, gotF;
  std::vector<rgpot::ForceInput> in;
  std::array<rgpot::ForceOut, 2> ref{}, got{};
  for (std::size_t s = 0; s < 2; ++s) {
    refF[s].assign(R[s].size(), 0.0);
    gotF[s].assign(R[s].size(), 0.0);
    in.push_back({.nAtoms = R[s].size() / 3,
                  .pos = R[s].data(),
                  .atmnrs = types.data(),
                  .box = boxes[s].data()});
    ref[s].F = refF[s].data();
    got[s].F = gotF[s].data();
    std::fill(got[s].stress, got[s].stress + 9, 1.0);
    got[s].has_stress = 1;
    pot.forceImpl(in[s], &ref[s]);
    REQUIRE(ref[s].has_stress == 0);
    const double bareEnergy = ref[s].energy;
    const std::vector<double> bareF = refF[s];
    in[s].compute_stress = true;
    pot.forceImpl(in[s], &ref[s]);
    REQUIRE(ref[s].has_stress == 1);
    REQUIRE(ref[s].energy == bareEnergy);
    REQUIRE(refF[s] == bareF);
    in[s].compute_stress = false;
  }

  pot.forceBatch({.nSystems = 2, .in = in.data(), .out = got.data()});
  for (std::size_t s = 0; s < 2; ++s) {
    CAPTURE(s);
    REQUIRE(got[s].energy == ref[s].energy);
    REQUIRE(gotF[s] == refF[s]);
    REQUIRE(got[s].variance == 0.0);
    REQUIRE(got[s].has_stress == 0);
    for (const double v : got[s].stress) {
      REQUIRE(v == 0.0);
    }
  }

  for (std::size_t s = 0; s < 2; ++s) {
    in[s].compute_stress = true;
    std::fill(got[s].stress, got[s].stress + 9, 1.0);
    got[s].has_stress = 0;
  }
  pot.forceBatch({.nSystems = 2, .in = in.data(), .out = got.data()});
  for (std::size_t s = 0; s < 2; ++s) {
    CAPTURE(s);
    REQUIRE(got[s].has_stress == 1);
    REQUIRE(got[s].energy == ref[s].energy);
    REQUIRE(gotF[s] == refF[s]);
    for (int k = 0; k < 9; ++k) {
      REQUIRE(got[s].stress[k] == ref[s].stress[k]);
    }
  }
}

TEST_CASE("A force-only Lenosky call clears a stale stress",
          "[fortran][lenosky][stress]") {
  // forceImpl and forceBatchImpl are the kernel entries. The public
  // forceBatch zeros the output first, so it cannot see a constructor
  // that stops clearing.
  rgpot::fortranpots::LenoskyPot pot;
  const AtomMatrix diamond = siDiamond();
  const std::vector<int> types(diamond.rows(), 14);
  const double box[9] = {20, 0, 0, 0, 20, 0, 0, 0, 20};
  std::vector<double> forces(static_cast<std::size_t>(diamond.size()), 0.0);
  rgpot::ForceInput in{.nAtoms = diamond.rows(),
                       .pos = diamond.data(),
                       .atmnrs = types.data(),
                       .box = box};
  rgpot::ForceOut out{.F = forces.data(),
                      .energy = 0.0,
                      .variance = 0.0,
                      .stress = {1, 2, 3, 4, 5, 6, 7, 8, 9},
                      .has_stress = 1};
  pot.forceImpl(in, &out);
  REQUIRE(out.has_stress == 0);
  for (const double v : out.stress) {
    REQUIRE(v == 0.0);
  }

  std::fill(out.stress, out.stress + 9, 1.0);
  out.has_stress = 1;
  pot.forceBatchImpl({.nSystems = 1, .in = &in, .out = &out});
  REQUIRE(out.has_stress == 0);
  for (const double v : out.stress) {
    REQUIRE(v == 0.0);
  }
}

namespace {

/// forceImpl is the kernel entry. The public call zeros ForceOut first, so
/// it cannot see a body that leaves a stale tensor in place.
template <typename Pot>
void requireStaleStressCleared(const Pot &pot, rgpot::ForceInput in,
                               double *forces) {
  auto once = [&](bool ask) {
    in.compute_stress = ask;
    rgpot::ForceOut out{.F = forces,
                        .energy = 0.0,
                        .variance = 0.0,
                        .stress = {1, 2, 3, 4, 5, 6, 7, 8, 9},
                        .has_stress = 7};
    pot.forceImpl(in, &out);
    REQUIRE(out.has_stress == 0);
    for (const double v : out.stress) {
      REQUIRE(v == 0.0);
    }
    REQUIRE(std::isfinite(out.energy));
  };
  once(false);
  once(true);
}

} // namespace

TEST_CASE("Geometry Fortran kernels clear a stale stress",
          "[fortran][stress]") {
  const double box[9] = {20, 0, 0, 0, 20, 0, 0, 0, 20};
  const AtomMatrix silicon = siDiamond();
  const std::vector<int> si(static_cast<std::size_t>(silicon.rows()), 14);
  std::vector<double> fsi(static_cast<std::size_t>(silicon.size()), 0.0);
  rgpot::ForceInput inSi{.nAtoms = silicon.rows(),
                         .pos = silicon.data(),
                         .atmnrs = si.data(),
                         .box = box,
                         .compute_stress = false};
  rgpot::ForceOut out{.F = fsi.data(),
                      .energy = 0.0,
                      .variance = 0.0,
                      .stress = {1, 2, 3, 4, 5, 6, 7, 8, 9},
                      .has_stress = 7};
  rgpot::fortranpots::EDIPPot{}.forceImpl(inSi, &out);
  REQUIRE(out.has_stress == 0);
  for (const double v : out.stress) {
    REQUIRE(v == 0.0);
  }
  REQUIRE(std::isfinite(out.energy));
}

TEST_CASE("Species Fortran kernels clear a stale stress", "[fortran][stress]") {
  const double box[9] = {20, 0, 0, 0, 20, 0, 0, 0, 20};
  const AtomMatrix iron = feBcc();
  const std::vector<int> fe(static_cast<std::size_t>(iron.rows()), 26);
  std::vector<double> ffe(static_cast<std::size_t>(iron.size()), 0.0);
  const rgpot::ForceInput inFe{.nAtoms = iron.rows(),
                               .pos = iron.data(),
                               .atmnrs = fe.data(),
                               .box = box};
  // A force-only call clears a stale tensor. A stress request
  // replaces it with the published Cauchy stress.
  {
    rgpot::ForceInput plain = inFe;
    rgpot::ForceOut out{.F = ffe.data(),
                        .energy = 0.0,
                        .variance = 0.0,
                        .stress = {1, 2, 3, 4, 5, 6, 7, 8, 9},
                        .has_stress = 7};
    rgpot::fortranpots::FeHePot{}.forceImpl(plain, &out);
    REQUIRE(out.has_stress == 0);
    for (const double v : out.stress) {
      REQUIRE(v == 0.0);
    }
    rgpot::ForceInput asked = inFe;
    asked.compute_stress = true;
    out.has_stress = 7;
    for (int i = 0; i < 9; ++i) {
      out.stress[i] = static_cast<double>(i + 1);
    }
    rgpot::fortranpots::FeHePot{}.forceImpl(asked, &out);
    REQUIRE(out.has_stress == 1);
    REQUIRE(out.stress[0] != 1.0);
    REQUIRE(out.stress[1] == out.stress[3]);
    REQUIRE(out.stress[2] == out.stress[6]);
    REQUIRE(out.stress[5] == out.stress[7]);
    REQUIRE(std::isfinite(out.energy));
  }

  const double cuPos[12] = {
      0.63940268750835, 0.90484742551374, 6.97516498544584, 3.19652040936288,
      0.90417430354811, 6.97547796369474, 8.98363230369760, 9.94703496017833,
      7.83556854923689, 7.64080177576300, 9.94703114803832, 7.83556986121272};
  const int cuZ[4] = {29, 29, 1, 1};
  const double cuBox[9] = {
      15.345599999999999, 0, 0, 0, 21.702000000000002, 0, 0, 0, 100.0};
  double fcu[12] = {};
  const rgpot::ForceInput inCu{
      .nAtoms = 4, .pos = cuPos, .atmnrs = cuZ, .box = cuBox};
  // A force-only call clears a stale tensor. A stress request
  // replaces it with the published Cauchy stress.
  {
    rgpot::ForceInput plain = inCu;
    rgpot::ForceOut out{.F = fcu,
                        .energy = 0.0,
                        .variance = 0.0,
                        .stress = {1, 2, 3, 4, 5, 6, 7, 8, 9},
                        .has_stress = 7};
    rgpot::fortranpots::CuH2Pot{}.forceImpl(plain, &out);
    REQUIRE(out.has_stress == 0);
    for (const double v : out.stress) {
      REQUIRE(v == 0.0);
    }
    rgpot::ForceInput asked = inCu;
    asked.compute_stress = true;
    out.has_stress = 7;
    for (int i = 0; i < 9; ++i) {
      out.stress[i] = static_cast<double>(i + 1);
    }
    rgpot::fortranpots::CuH2Pot{}.forceImpl(asked, &out);
    REQUIRE(out.has_stress == 1);
    REQUIRE(out.stress[0] != 1.0);
    REQUIRE(out.stress[1] == out.stress[3]);
    REQUIRE(out.stress[2] == out.stress[6]);
    REQUIRE(out.stress[5] == out.stress[7]);
    REQUIRE(std::isfinite(out.energy));
  }

  constexpr int nmol = 2;
  constexpr int nat = 3 * nmol + 1;
  std::vector<double> water(static_cast<std::size_t>(3 * nat), 0.0);
  std::vector<int> wz(static_cast<std::size_t>(nat), 1);
  const double roh = 0.9572;
  const double half = 0.5 * 104.52 * std::acos(-1.0) / 180.0;
  const double armx = roh * std::sin(half);
  const double army = roh * std::cos(half);
  for (int m = 0; m < nmol; ++m) {
    const double ox = 3.0 + m * 3.2;
    const int h1 = 2 * m;
    const int h2 = 2 * m + 1;
    const int o = 2 * nmol + m;
    water[static_cast<std::size_t>(3 * h1)] = ox + armx;
    water[static_cast<std::size_t>(3 * h1 + 1)] = 3.0 + army;
    water[static_cast<std::size_t>(3 * h1 + 2)] = 3.0;
    water[static_cast<std::size_t>(3 * h2)] = ox - armx;
    water[static_cast<std::size_t>(3 * h2 + 1)] = 3.0 + army;
    water[static_cast<std::size_t>(3 * h2 + 2)] = 3.0;
    water[static_cast<std::size_t>(3 * o)] = ox;
    water[static_cast<std::size_t>(3 * o + 1)] = 3.0;
    water[static_cast<std::size_t>(3 * o + 2)] = 3.0;
    wz[static_cast<std::size_t>(o)] = 8;
  }
  water[static_cast<std::size_t>(3 * (nat - 1))] = 8.0;
  water[static_cast<std::size_t>(3 * (nat - 1) + 1)] = 4.0;
  water[static_cast<std::size_t>(3 * (nat - 1) + 2)] = 3.2;
  std::vector<double> fw(water.size(), 0.0);
  const rgpot::ForceInput inW{
      .nAtoms = nat, .pos = water.data(), .atmnrs = wz.data(), .box = box};
  requireStaleStressCleared(rgpot::fortranpots::WaterHPot{}, inW, fw.data());
}

TEST_CASE("A failing Fortran call clears a stale stress", "[fortran][stress]") {
  auto expect_cleared = [](const auto &call) {
    double forces[12];
    std::fill(forces, forces + 12, 3.0);
    rgpot::ForceOut out{};
    out.F = forces;
    out.has_stress = 7;
    for (int i = 0; i < 9; ++i) {
      out.stress[i] = static_cast<double>(i + 1);
    }
    REQUIRE_THROWS(call(out));
    REQUIRE(out.has_stress == 0);
    for (const double v : out.stress) {
      REQUIRE(v == 0.0);
    }
  };

  const double zero_box[9] = {};
  const double pair[6] = {0, 0, 0, 0.2, 0, 0};
  const int silicon[2] = {14, 14};
  const rgpot::fortranpots::EDIPPot edip;
  expect_cleared([&](rgpot::ForceOut &out) {
    rgpot::ForceInput in{.nAtoms = 2,
                         .pos = pair,
                         .atmnrs = silicon,
                         .box = zero_box,
                         .compute_stress = true};
    edip.forceImpl(in, &out);
  });

  const int aluminium[2] = {13, 13};
  const rgpot::fortranpots::EAMAlPot eamal;
  expect_cleared([&](rgpot::ForceOut &out) {
    rgpot::ForceInput in{.nAtoms = 2,
                         .pos = pair,
                         .atmnrs = aluminium,
                         .box = zero_box,
                         .compute_stress = true};
    eamal.forceImpl(in, &out);
  });

  const double one[3] = {0, 0, 0};
  const double box[9] = {20, 0, 0, 0, 20, 0, 0, 0, 20};
  const int not_iron = 1;
  const rgpot::fortranpots::FeHePot fehe;
  expect_cleared([&](rgpot::ForceOut &out) {
    rgpot::ForceInput in{.nAtoms = 1,
                         .pos = one,
                         .atmnrs = &not_iron,
                         .box = box,
                         .compute_stress = true};
    fehe.forceImpl(in, &out);
  });

  const int not_copper = 2;
  const rgpot::fortranpots::CuH2Pot cuh2;
  expect_cleared([&](rgpot::ForceOut &out) {
    rgpot::ForceInput in{.nAtoms = 1,
                         .pos = one,
                         .atmnrs = &not_copper,
                         .box = box,
                         .compute_stress = true};
    cuh2.forceImpl(in, &out);
  });

  const int hydrogen = 1;
  const rgpot::fortranpots::WaterHPot water;
  expect_cleared([&](rgpot::ForceOut &out) {
    rgpot::ForceInput in{.nAtoms = 1,
                         .pos = one,
                         .atmnrs = &hydrogen,
                         .box = box,
                         .compute_stress = true};
    water.forceImpl(in, &out);
  });
}

namespace {

struct ElementCall {
  std::vector<double> forces;
  rgpot::ForceOut out{};
};

/// One call of @p pot in the 20 Angstrom cube, with a stress asked for.
/// @p z may be null.
template <typename Pot>
ElementCall elementCall(const Pot &pot, const AtomMatrix &pos, const int *z) {
  const double box[9] = {20, 0, 0, 0, 20, 0, 0, 0, 20};
  ElementCall r;
  r.forces.assign(3 * pos.rows(), 0.0);
  r.out.F = r.forces.data();
  const rgpot::ForceInput in{.nAtoms = pos.rows(),
                             .pos = pos.data(),
                             .atmnrs = z,
                             .box = box,
                             .compute_stress = true};
  pot.forceImpl(in, &r.out);
  return r;
}

/// The kernel answers for atoms of element @p own and for a caller that names
/// no element. Every other atomic number is refused, in a single call and in
/// a batch.
template <typename Pot>
void requireOneElement(const AtomMatrix &pos, int own,
                       const std::string &symbol) {
  Pot pot;
  const std::size_t n = pos.rows();
  const double box[9] = {20, 0, 0, 0, 20, 0, 0, 0, 20};
  const std::vector<int> right(n, own);
  const ElementCall named = elementCall(pot, pos, right.data());
  const ElementCall unnamed = elementCall(pot, pos, nullptr);
  REQUIRE(named.out.energy < -1.0);
  REQUIRE(unnamed.out.energy == named.out.energy);
  REQUIRE(unnamed.forces == named.forces);

  for (int z = -1; z <= 119; ++z) {
    if (z == own) {
      continue;
    }
    INFO("atomic number " << z);
    const std::vector<int> all(n, z);
    CHECK_THROWS_AS(elementCall(pot, pos, all.data()), std::invalid_argument);
  }

  for (std::size_t i = 0; i < n; ++i) {
    INFO("the atom of another element is " << i);
    std::vector<int> mixed = right;
    mixed[i] = 29;
    CHECK_THROWS_WITH(elementCall(pot, pos, mixed.data()),
                      ContainsSubstring("atom " + std::to_string(i) +
                                        " is Cu (29), not " + symbol + " (" +
                                        std::to_string(own) + ")"));
    // The second of two systems is refused, whatever the first one holds.
    std::vector<double> forces(6 * n, 0.0);
    const rgpot::ForceInput in[2] = {
        {.nAtoms = n, .pos = pos.data(), .atmnrs = right.data(), .box = box},
        {.nAtoms = n, .pos = pos.data(), .atmnrs = mixed.data(), .box = box}};
    rgpot::ForceOut out[2] = {};
    out[0].F = forces.data();
    out[1].F = forces.data() + 3 * n;
    CHECK_THROWS_AS(pot.forceBatch({.nSystems = 2, .in = in, .out = out}),
                    std::invalid_argument);
  }

  // A refusal leaves the kernel ready for the next call.
  const ElementCall again = elementCall(pot, pos, right.data());
  REQUIRE(again.out.energy == named.out.energy);
  REQUIRE(again.forces == named.forces);
}

} // namespace

TEST_CASE("A kernel made for one element refuses every other one",
          "[fortran][elements]") {
  SECTION("Stillinger-Weber silicon") {
    requireOneElement<rgpot::fortranpots::SWPot>(siDiamond(), 14, "Si");
  }
  SECTION("EDIP silicon") {
    requireOneElement<rgpot::fortranpots::EDIPPot>(siDiamond(), 14, "Si");
  }
  SECTION("Lenosky silicon") {
    requireOneElement<rgpot::fortranpots::LenoskyPot>(siDiamond(), 14, "Si");
  }
  SECTION("Stillinger-Weber silicon of 1985") {
    requireOneElement<rgpot::StillingerWeberSi>(siDiamond(), 14, "Si");
  }
  SECTION("EAM aluminium") {
    requireOneElement<rgpot::fortranpots::EAMAlPot>(alFcc(), 13, "Al");
  }
}

TEST_CASE("EAM aluminium matches the EON r2549 Fortran energy",
          "[fortran][eamal]") {
  rgpot::fortranpots::EAMAlPot pot;
  const std::vector<int> types(4, 13);
  // The same four atoms are eOn client/unit_tests/data/systems/al_fcc/pos.con.
  // EON r2549 `eonclient` point job, potential eam_al, prints
  // UTOT -5.217864006173226. Parameters that keep the printed digits a
  // single-precision literal drops lower this energy by 1.76e-6 eV.
  auto [energy, forces, variance] = pot(alFcc(), types, cube20());
  (void)forces;
  (void)variance;
  REQUIRE(energy == Catch::Approx(-5.217864006173226).margin(1e-12));
}

TEST_CASE("Fortran potentials report per-instance reentrancy",
          "[fortran][caps]") {
  // Each instance owns its neighbour table, so separate instances evaluate
  // concurrently and multi-image callers keep one per image.
  for (const rgpot::PotCaps caps : {rgpot::fortranpots::SWPot{}.caps(),
                                    rgpot::fortranpots::EAMAlPot{}.caps(),
                                    rgpot::fortranpots::FeHePot{}.caps(),
                                    rgpot::fortranpots::CuH2Pot{}.caps()}) {
    REQUIRE(caps.reentrancy == rgpot::Reentrancy::PerInstance);
    REQUIRE(caps.perImageInstances);
  }
}

namespace {

/// 4 x 4 x 4 fcc aluminium cells (256 atoms) with a deterministic wobble,
/// periodic in a cube of 4 lattice constants.
std::vector<double> alBlock(double phase) {
  const double a = 4.05;
  static const double basis[4][3] = {
      {0.0, 0.0, 0.0}, {0.0, 0.5, 0.5}, {0.5, 0.0, 0.5}, {0.5, 0.5, 0.0}};
  std::vector<double> R;
  for (int ix = 0; ix < 4; ++ix)
    for (int iy = 0; iy < 4; ++iy)
      for (int iz = 0; iz < 4; ++iz)
        for (const auto &b : basis) {
          const auto k = static_cast<double>(R.size());
          R.push_back((ix + b[0]) * a + 0.08 * std::sin(1.3 * k + phase));
          R.push_back((iy + b[1]) * a + 0.08 * std::sin(1.7 * k + phase));
          R.push_back((iz + b[2]) * a + 0.08 * std::sin(2.9 * k + phase));
        }
  return R;
}

struct Result {
  double energy = 0.0;
  std::vector<double> F;
};

Result evalEam(const rgpot::fortranpots::EAMAlPot &pot,
               const std::vector<double> &R) {
  static const double box[9] = {16.2, 0, 0, 0, 16.2, 0, 0, 0, 16.2};
  const std::vector<int> types(R.size() / 3, 13);
  Result out;
  out.F.assign(R.size(), 0.0);
  rgpot::ForceInput in{.nAtoms = R.size() / 3,
                       .pos = R.data(),
                       .atmnrs = types.data(),
                       .box = box};
  rgpot::ForceOut fo{.F = out.F.data(),
                     .energy = 0.0,
                     .variance = 0.0,
                     .stress = {},
                     .has_stress = 0};
  pot.forceImpl(in, &fo);
  out.energy = fo.energy;
  return out;
}

} // namespace

TEST_CASE("EAM aluminium instances evaluate concurrently", "[fortran][eamal]") {
  // Serial reference for two geometry families.
  const auto ra = alBlock(0.0);
  const auto rb = alBlock(1.0);
  rgpot::fortranpots::EAMAlPot ref;
  const Result wantA = evalEam(ref, ra);
  const Result wantB = evalEam(ref, rb);

  // Two instances, one per family, on two threads at once, many times;
  // each table follows its own family. Results agree to the bit with the
  // serial ones: rows are ordered by partner whatever the table's history.
  rgpot::fortranpots::EAMAlPot potA;
  rgpot::fortranpots::EAMAlPot potB;
  std::atomic<int> mismatches{0};
  auto worker = [&](const rgpot::fortranpots::EAMAlPot &pot,
                    const std::vector<double> &R, const Result &want) {
    for (int k = 0; k < 40; ++k) {
      const Result got = evalEam(pot, R);
      if (got.energy != want.energy || got.F != want.F) {
        ++mismatches;
      }
    }
  };
  std::thread ta(worker, std::cref(potA), std::cref(ra), std::cref(wantA));
  std::thread tb(worker, std::cref(potB), std::cref(rb), std::cref(wantB));
  ta.join();
  tb.join();
  REQUIRE(mismatches.load() == 0);
}

TEST_CASE("EAM aluminium forces equal minus the energy gradient",
          "[fortran][eamal]") {
  rgpot::fortranpots::EAMAlPot pot;
  auto R = alBlock(0.4);
  const Result base = evalEam(pot, R);
  const double h = 1e-5;
  // Every coordinate of the first eight atoms, against central differences.
  for (std::size_t k = 0; k < 24; ++k) {
    const double x0 = R[k];
    R[k] = x0 + h;
    const double ep = evalEam(pot, R).energy;
    R[k] = x0 - h;
    const double em = evalEam(pot, R).energy;
    R[k] = x0;
    const double fd = -(ep - em) / (2.0 * h);
    REQUIRE_THAT(base.F[k], Catch::Matchers::WithinAbs(
                                fd, 1e-6 * std::max(1.0, std::abs(fd))));
  }
}

namespace {

struct EamStress {
  double energy = 0.0;
  std::array<double, 9> stress{};
  std::vector<double> force;
  int has_stress = 0;
};

/// One EAMAl forceImpl. The output stress starts dirty so a force-only
/// call has to clear it.
EamStress eamStress(const rgpot::fortranpots::EAMAlPot &pot,
                    const std::vector<double> &R,
                    const std::array<double, 9> &box, bool ask) {
  EamStress out;
  out.force.assign(R.size(), 0.0);
  const std::vector<int> types(R.size() / 3, 13);
  rgpot::ForceInput in{.nAtoms = R.size() / 3,
                       .pos = R.data(),
                       .atmnrs = types.data(),
                       .box = box.data(),
                       .compute_stress = ask};
  rgpot::ForceOut fo{.F = out.force.data(),
                     .energy = 0.0,
                     .variance = 0.0,
                     .stress = {1, 2, 3, 4, 5, 6, 7, 8, 9},
                     .has_stress = 7};
  pot.forceImpl(in, &fo);
  out.energy = fo.energy;
  out.has_stress = fo.has_stress;
  std::copy(fo.stress, fo.stress + 9, out.stress.begin());
  return out;
}

/// n x n x n conventional FCC cells at fractional sites of `box`, moved by
/// up to `wobble` Angstrom along each Cartesian direction.
std::vector<double> alFccSites(const std::array<double, 9> &box, int n,
                               double wobble) {
  static const double basis[4][3] = {
      {0.0, 0.0, 0.0}, {0.0, 0.5, 0.5}, {0.5, 0.0, 0.5}, {0.5, 0.5, 0.0}};
  std::vector<double> R;
  const double inv = 1.0 / static_cast<double>(n);
  for (int ix = 0; ix < n; ++ix) {
    for (int iy = 0; iy < n; ++iy) {
      for (int iz = 0; iz < n; ++iz) {
        for (const auto &b : basis) {
          const double f[3] = {(ix + b[0]) * inv, (iy + b[1]) * inv,
                               (iz + b[2]) * inv};
          const auto k = static_cast<double>(R.size() / 3);
          for (int c = 0; c < 3; ++c) {
            R.push_back(f[0] * box[c] + f[1] * box[3 + c] + f[2] * box[6 + c] +
                        wobble * std::sin((1.3 + 0.4 * c) * k + c));
          }
        }
      }
    }
  }
  return R;
}

/// (1/V) dE/d(eps_row,col) by the fourth-order central difference, step
/// 2e-4. The strain maps every position and cell row r to r (I + eps).
double eamStrainDifference(const rgpot::fortranpots::EAMAlPot &pot,
                           const std::vector<double> &R,
                           const std::array<double, 9> &box, int row, int col) {
  constexpr double h = 2e-4;
  auto energyAt = [&](double eps) {
    std::vector<double> p = R;
    std::array<double, 9> cell = box;
    for (std::size_t a = 0; a < R.size() / 3; ++a) {
      p[3 * a + col] += eps * R[3 * a + row];
    }
    for (int k = 0; k < 3; ++k) {
      cell[3 * k + col] += eps * box[3 * k + row];
    }
    return eamStress(pot, p, cell, false).energy;
  };
  return (8.0 * (energyAt(h) - energyAt(-h)) -
          (energyAt(2 * h) - energyAt(-2 * h))) /
         (12.0 * h * rgpot::cellVolume(box.data()));
}

/// Force-only call clears a dirty tensor. The stress call matches the
/// strain derivative and leaves energy and forces bit-identical.
EamStress requireEamStress(const std::vector<double> &R,
                           const std::array<double, 9> &box, double &worst) {
  const rgpot::fortranpots::EAMAlPot pot;
  const EamStress bare = eamStress(pot, R, box, false);
  REQUIRE(bare.has_stress == 0);
  for (const double v : bare.stress) {
    REQUIRE(v == 0.0);
  }
  REQUIRE(std::isfinite(bare.energy));

  const EamStress got = eamStress(pot, R, box, true);
  REQUIRE(got.has_stress == 1);
  REQUIRE(std::memcmp(&got.energy, &bare.energy, sizeof(double)) == 0);
  REQUIRE(got.force.size() == bare.force.size());
  REQUIRE(std::memcmp(got.force.data(), bare.force.data(),
                      got.force.size() * sizeof(double)) == 0);
  REQUIRE(got.stress[1] == got.stress[3]);
  REQUIRE(got.stress[2] == got.stress[6]);
  REQUIRE(got.stress[5] == got.stress[7]);
  for (int k = 0; k < 9; ++k) {
    const double fd = eamStrainDifference(pot, R, box, k / 3, k % 3);
    const double err = std::abs(got.stress[k] - fd);
    INFO("row " << (k / 3) << " col " << (k % 3) << " analytic "
                << got.stress[k] << " fd " << fd << " abs " << err);
    if (err > worst) {
      worst = err;
    }
    REQUIRE(err <= 5e-9);
  }
  return got;
}

} // namespace

TEST_CASE("EAM aluminium stress matches a strain difference",
          "[fortran][eamal][stress]") {
  rgpot::fortranpots::EAMAlPot pot;
  REQUIRE(pot.caps().stress);
  double worst = 0.0;

  SECTION("compressed cell") {
    const double a = 0.97 * 4.05;
    const double side = 2.0 * a;
    const std::array<double, 9> box{side, 0, 0, 0, side, 0, 0, 0, side};
    const EamStress got = requireEamStress(alFccSites(box, 2, 0.0), box, worst);
    REQUIRE(got.stress[0] < -1e-3);
    REQUIRE(got.stress[4] < -1e-3);
    REQUIRE(got.stress[8] < -1e-3);
  }

  SECTION("sheared cell") {
    // Short of 4.05 Angstrom so the outer shell stays inside the
    // truncation when the cell is sheared.
    const double side = 2.0 * 3.70;
    const std::array<double, 9> box{
        side, 0, 0, 0.06 * side, side, 0, 0.03 * side, -0.04 * side, side};
    const EamStress got = requireEamStress(alFccSites(box, 2, 0.0), box, worst);
    REQUIRE(std::abs(got.stress[1]) > 1e-4);
  }

  SECTION("rattled cell") {
    const double side = 2.0 * 4.05;
    const std::array<double, 9> box{side, 0, 0, 0, side, 0, 0, 0, side};
    const EamStress got =
        requireEamStress(alFccSites(box, 2, 0.012), box, worst);
    REQUIRE(std::abs(got.stress[1]) + std::abs(got.stress[2]) +
                std::abs(got.stress[5]) >
            1e-5);
  }

  SECTION("bond across a periodic face") {
    // The primary separation is far outside the cutoff. The minimum image
    // crosses the a face and sits inside it.
    const std::array<double, 9> box{30.0, 0.0, 0.0,  1.2, 30.0,
                                    0.0,  0.4, -0.7, 30.0};
    const std::vector<double> R{0.4, 10.0, 12.0, 28.0, 10.2, 12.1};
    const double dx = R[3] - R[0];
    const double dy = R[4] - R[1];
    const double dz = R[5] - R[2];
    const double primary = std::sqrt(dx * dx + dy * dy + dz * dz);
    REQUIRE(primary > 7.1);
    const EamStress got = requireEamStress(R, box, worst);
    REQUIRE(std::abs(got.energy) > 1.0);
  }

  INFO("max abs fd error " << worst);
}

namespace {

struct FeheStress {
  double energy = 0.0;
  std::array<double, 9> stress{};
  std::vector<double> force;
  int has_stress = 0;
};

/// One FeHe forceImpl. The output stress starts dirty so a force-only
/// call has to clear it.
FeheStress feheStress(const rgpot::fortranpots::FeHePot &pot,
                      const std::vector<double> &R, const std::vector<int> &z,
                      const std::array<double, 9> &box, bool ask) {
  FeheStress out;
  out.force.assign(R.size(), 0.0);
  rgpot::ForceInput in{.nAtoms = R.size() / 3,
                       .pos = R.data(),
                       .atmnrs = z.data(),
                       .box = box.data(),
                       .compute_stress = ask};
  rgpot::ForceOut fo{.F = out.force.data(),
                     .energy = 0.0,
                     .variance = 0.0,
                     .stress = {1, 2, 3, 4, 5, 6, 7, 8, 9},
                     .has_stress = 7};
  pot.forceImpl(in, &fo);
  out.energy = fo.energy;
  out.has_stress = fo.has_stress;
  std::copy(fo.stress, fo.stress + 9, out.stress.begin());
  return out;
}

/// n x n x n conventional BCC cells at fractional sites of `box`.
/// The corner and the body centre of the first cell are helium, so the
/// Fe-Fe, Fe-He and He-He channels and both densities are live.
void feheBcc(const std::array<double, 9> &box, int n, std::vector<double> &R,
             std::vector<int> &z) {
  static const double basis[2][3] = {{0.0, 0.0, 0.0}, {0.5, 0.5, 0.5}};
  R.clear();
  z.clear();
  const double inv = 1.0 / static_cast<double>(n);
  for (int ix = 0; ix < n; ++ix) {
    for (int iy = 0; iy < n; ++iy) {
      for (int iz = 0; iz < n; ++iz) {
        for (const auto &b : basis) {
          const double f[3] = {(ix + b[0]) * inv, (iy + b[1]) * inv,
                               (iz + b[2]) * inv};
          for (int c = 0; c < 3; ++c) {
            R.push_back(f[0] * box[c] + f[1] * box[3 + c] + f[2] * box[6 + c]);
          }
          z.push_back(z.size() < 2 ? 2 : 26);
        }
      }
    }
  }
}

/// (1/V) dE/d(eps_row,col) by the fourth-order central difference, step
/// 2e-4. The strain maps every position and cell row r to r (I + eps).
double feheStrainDifference(const rgpot::fortranpots::FeHePot &pot,
                            const std::vector<double> &R,
                            const std::vector<int> &z,
                            const std::array<double, 9> &box, int row,
                            int col) {
  constexpr double h = 2e-4;
  auto energyAt = [&](double eps) {
    std::vector<double> p = R;
    std::array<double, 9> cell = box;
    for (std::size_t a = 0; a < R.size() / 3; ++a) {
      p[3 * a + col] += eps * R[3 * a + row];
    }
    for (int k = 0; k < 3; ++k) {
      cell[3 * k + col] += eps * box[3 * k + row];
    }
    return feheStress(pot, p, z, cell, false).energy;
  };
  return (8.0 * (energyAt(h) - energyAt(-h)) -
          (energyAt(2 * h) - energyAt(-2 * h))) /
         (12.0 * h * rgpot::cellVolume(box.data()));
}

/// Force-only call clears a dirty tensor. The stress call matches the
/// strain derivative and leaves energy and forces bit-identical.
FeheStress requireFeheStress(const std::vector<double> &R,
                             const std::vector<int> &z,
                             const std::array<double, 9> &box, double &worst) {
  const rgpot::fortranpots::FeHePot pot;
  const FeheStress bare = feheStress(pot, R, z, box, false);
  REQUIRE(bare.has_stress == 0);
  for (const double v : bare.stress) {
    REQUIRE(v == 0.0);
  }
  REQUIRE(std::isfinite(bare.energy));

  const FeheStress got = feheStress(pot, R, z, box, true);
  REQUIRE(got.has_stress == 1);
  REQUIRE(std::memcmp(&got.energy, &bare.energy, sizeof(double)) == 0);
  REQUIRE(got.force.size() == bare.force.size());
  REQUIRE(std::memcmp(got.force.data(), bare.force.data(),
                      got.force.size() * sizeof(double)) == 0);
  REQUIRE(got.stress[1] == got.stress[3]);
  REQUIRE(got.stress[2] == got.stress[6]);
  REQUIRE(got.stress[5] == got.stress[7]);
  for (int k = 0; k < 9; ++k) {
    const double fd = feheStrainDifference(pot, R, z, box, k / 3, k % 3);
    const double err = std::abs(got.stress[k] - fd);
    INFO("row " << (k / 3) << " col " << (k % 3) << " analytic "
                << got.stress[k] << " fd " << fd << " abs " << err);
    if (err > worst) {
      worst = err;
    }
    REQUIRE(err <= 5e-9);
  }
  return got;
}

} // namespace

TEST_CASE("FeHe stress matches a strain difference",
          "[fortran][fehe][stress]") {
  rgpot::fortranpots::FeHePot pot;
  REQUIRE(pot.caps().stress);
  double worst = 0.0;
  // Four conventional cells a side. Half of the shortest edge stays above
  // the 5.4 Angstrom He-He cutoff, so each pair has one periodic image.
  const double a = 2.8553;
  const double lx = 4.0 * a;
  const double ly = 4.0 * a * 1.05;
  const double lz = 4.0 * a * 0.96;

  SECTION("orthorhombic cell") {
    const std::array<double, 9> box{lx, 0, 0, 0, ly, 0, 0, 0, lz};
    std::vector<double> R;
    std::vector<int> z;
    feheBcc(box, 4, R, z);
    const FeheStress got = requireFeheStress(R, z, box, worst);
    REQUIRE(std::abs(got.stress[0]) > 1e-6);
    REQUIRE(got.stress[0] != got.stress[4]);
  }

  SECTION("triclinic cell") {
    // y gains 0.03 x, and z gains 0.02 x minus 0.025 y.
    const std::array<double, 9> box{lx,          0.03 * lx, 0.02 * lx, 0.0, ly,
                                    -0.025 * ly, 0.0,       0.0,       lz};
    std::vector<double> R;
    std::vector<int> z;
    feheBcc(box, 4, R, z);
    const FeheStress got = requireFeheStress(R, z, box, worst);
    REQUIRE(std::abs(got.stress[1]) > 1e-6);
  }

  INFO("max abs fd error " << worst);
  std::printf("FeHe stress max abs fd error %.6e\n", worst);
}
