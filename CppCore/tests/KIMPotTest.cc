// MIT License
// Copyright 2023--present rgpot developers
//
// OpenKIM portable model backend (KIMPot) verification:
// - Real installed OpenKIM portable models (portable LJ, Fortran modified LJ,
//   and multi-cutoff Morse/SLJ models).
// - Analytic forces vs central finite differences on open clusters, 2D slabs,
//   1D wires, orthogonal crystals, sheared triclinic cells and narrow cells
//   where L < 2 * influenceDistance (multi-image periodic wrapping).
// - Exact Cauchy stress from ghost-atom virial identity vs finite strain
//   differences, plus stress-clear contract when compute_stress is false or
//   the system is open/slab/wire.
// - Wales and Doye, J. Phys. Chem. A 101, 5111 (1997), doi:10.1021/jp970984n
//   LJ13 icosahedral global minimum (-44.326801419 reduced units) scaled into
//   ex_model_Ar_P_LJ units (sigma = 3.40 Angstrom, epsilon = 0.0104 eV).
// - Multi-cutoff neighbor lists, ComputeArguments reuse across changing atom
//   counts and species, move semantics, paramsKey, and error paths.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

#include <catch2/catch_all.hpp>

#include "rgpot/KIMPot/KIMPot.hpp"
#include "rgpot/nlist/MultiImage.hpp"
#include "rgpot/stress.hpp"

using Catch::Matchers::WithinAbs;
using Catch::Matchers::WithinRel;

namespace {

constexpr const char *kLjShiftedModel =
    "LennardJones612_UniversalShifted__MO_959249795837_003";
constexpr const char *kLjArModel = "ex_model_Ar_P_LJ";
constexpr const char *kLjArDriverModel = "LennardJones_Ar";
constexpr const char *kMorseMultiCutoffModel =
    "ex_model_Ar_P_Morse_MultiCutoff";
constexpr const char *kSljMultiCutoffModel = "ex_model_Ar_SLJ_MultiCutoff";
constexpr const char *kFortranMljModel = "ex_model_Ar_P_MLJ_Fortran";

constexpr int kAr = 18;
constexpr int kCu = 29;
constexpr double kFdStep = 1.0e-5;
constexpr double kStrainStep = 1.0e-5;
constexpr double kForceFdTol = 1.0e-6;
constexpr double kStressFdTol = 1.0e-6;

struct EvalResult {
  double energy = 0.0;
  std::vector<double> forces;
  std::array<double, 9> stress{};
  int hasStress = 0;
};

EvalResult evalSystem(const rgpot::KIMPot &pot, const std::vector<double> &pos,
                      const std::vector<int> &atmnrs, const double *box,
                      bool computeStress = false, bool poisonStress = false) {
  EvalResult r;
  r.forces.assign(pos.size(), 0.0);
  rgpot::ForceOut out{};
  out.F = r.forces.data();
  if (poisonStress) {
    out.has_stress = 1;
    std::fill(out.stress, out.stress + 9, 99.0);
  }
  rgpot::ForceInput in{atmnrs.size(), pos.data(), atmnrs.data(), box,
                       computeStress};
  pot.forceImpl(in, &out);
  r.energy = out.energy;
  r.hasStress = out.has_stress;
  std::copy(out.stress, out.stress + 9, r.stress.begin());
  return r;
}

void checkForcesAgainstFd(const rgpot::KIMPot &pot,
                          const std::vector<double> &pos,
                          const std::vector<int> &atmnrs, const double *box,
                          double tol = kForceFdTol) {
  const EvalResult base = evalSystem(pot, pos, atmnrs, box, false);
  std::vector<double> work = pos;
  for (std::size_t k = 0; k < pos.size(); ++k) {
    work[k] = pos[k] + kFdStep;
    const double ePlus = evalSystem(pot, work, atmnrs, box, false).energy;
    work[k] = pos[k] - kFdStep;
    const double eMinus = evalSystem(pot, work, atmnrs, box, false).energy;
    work[k] = pos[k];
    const double fFd = -(ePlus - eMinus) / (2.0 * kFdStep);
    INFO("coord index " << k << " analytic=" << base.forces[k]
                        << " fd=" << fFd);
    REQUIRE_THAT(base.forces[k], WithinAbs(fFd, tol));
  }
}

void checkStressAgainstFd(const rgpot::KIMPot &pot,
                          const std::vector<double> &pos,
                          const std::vector<int> &atmnrs,
                          const std::array<double, 9> &box,
                          double tol = kStressFdTol) {
  const EvalResult base = evalSystem(pot, pos, atmnrs, box.data(), true);
  REQUIRE(base.hasStress == 1);
  const double vol = rgpot::cellVolume(box.data());
  REQUIRE(vol > 0.0);

  // Symmetric Cauchy stress check.
  REQUIRE_THAT(base.stress[1], WithinAbs(base.stress[3], 1.0e-13));
  REQUIRE_THAT(base.stress[2], WithinAbs(base.stress[6], 1.0e-13));
  REQUIRE_THAT(base.stress[5], WithinAbs(base.stress[7], 1.0e-13));

  constexpr int kVoigt[6][2] = {{0, 0}, {1, 1}, {2, 2}, {1, 2}, {0, 2}, {0, 1}};
  constexpr int kIdx[6] = {0, 4, 8, 5, 2, 1};

  auto applyStrain = [&](int a, int b, double eps) {
    double s[3][3] = {{1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}};
    if (a == b) {
      s[a][a] += eps;
    } else {
      s[a][b] += 0.5 * eps;
      s[b][a] += 0.5 * eps;
    }
    std::array<double, 9> bOut{};
    for (int r = 0; r < 3; ++r) {
      for (int c = 0; c < 3; ++c) {
        bOut[3 * r + c] = box[3 * r] * s[0][c] + box[3 * r + 1] * s[1][c] +
                          box[3 * r + 2] * s[2][c];
      }
    }
    std::vector<double> pOut(pos.size(), 0.0);
    for (std::size_t i = 0; i < atmnrs.size(); ++i) {
      for (int c = 0; c < 3; ++c) {
        pOut[3 * i + c] = pos[3 * i] * s[0][c] + pos[3 * i + 1] * s[1][c] +
                          pos[3 * i + 2] * s[2][c];
      }
    }
    return std::make_pair(std::move(pOut), bOut);
  };

  for (int v = 0; v < 6; ++v) {
    const int a = kVoigt[v][0];
    const int b = kVoigt[v][1];
    const auto [pPlus, bPlus] = applyStrain(a, b, kStrainStep);
    const auto [pMinus, bMinus] = applyStrain(a, b, -kStrainStep);
    const double ePlus =
        evalSystem(pot, pPlus, atmnrs, bPlus.data(), false).energy;
    const double eMinus =
        evalSystem(pot, pMinus, atmnrs, bMinus.data(), false).energy;
    const double sigmaFd = (ePlus - eMinus) / (2.0 * kStrainStep * vol);
    const double sigmaAnalytic = base.stress[kIdx[v]];
    INFO("voigt " << v << " analytic=" << sigmaAnalytic << " fd=" << sigmaFd);
    REQUIRE_THAT(sigmaAnalytic, WithinAbs(sigmaFd, tol));
  }
}

} // namespace

TEST_CASE("KIMPot metadata, caps, move semantics and paramsKey", "[kim]") {
  rgpot::KIMPot pot(kLjShiftedModel);
  REQUIRE(pot.getType() == rgpot::PotType::KIM);
  REQUIRE(pot.modelName() == kLjShiftedModel);
  REQUIRE(pot.config().model_name == kLjShiftedModel);
  REQUIRE(pot.influenceDistance() > 0.0);
  REQUIRE(!pot.cutoffs().empty());
  for (const double c : pot.cutoffs()) {
    REQUIRE(c > 0.0);
  }

  const rgpot::PotCaps caps = pot.caps();
  REQUIRE(caps.reentrancy == rgpot::Reentrancy::PerInstance);
  REQUIRE(caps.periodic);
  REQUIRE(caps.stress);

  const uint64_t key1 = pot.paramsKey();
  REQUIRE(key1 != 0);
  rgpot::KIMPot potSame(rgpot::KIMConfig{kLjShiftedModel});
  REQUIRE(potSame.paramsKey() == key1);

  rgpot::KIMPot potOther(kLjArModel);
  REQUIRE(potOther.paramsKey() != key1);

  // Move preserves the GetNeighborList callback target without dangling.
  const std::vector<double> dimer = {0.0, 0.0, 0.0, 3.8, 0.0, 0.0};
  const std::vector<int> species = {kAr, kAr};
  const EvalResult beforeMove = evalSystem(pot, dimer, species, nullptr);

  rgpot::KIMPot moved(std::move(pot));
  REQUIRE(moved.paramsKey() == key1);
  REQUIRE(pot.paramsKey() == 0);
  REQUIRE(pot.modelName().empty());
  REQUIRE(pot.influenceDistance() == 0.0);
  REQUIRE(pot.cutoffs().empty());

  const EvalResult afterMove = evalSystem(moved, dimer, species, nullptr);
  REQUIRE_THAT(afterMove.energy, WithinRel(beforeMove.energy, 1.0e-14));
  REQUIRE_THAT(afterMove.forces[0], WithinRel(beforeMove.forces[0], 1.0e-14));
  REQUIRE_THROWS_AS(evalSystem(pot, dimer, species, nullptr),
                    std::runtime_error);
}

TEST_CASE("KIMPot cluster, slab, wire and periodic force FD parity", "[kim]") {
  rgpot::KIMPot pot(kLjShiftedModel);

  SECTION("open cluster with null box and zero box") {
    const std::vector<double> pos = {0.0, 0.0, 0.0, 3.7, 0.2, -0.1,
                                     1.6, 3.3, 0.4, 2.0, 1.2, 3.1};
    const std::vector<int> z = {kAr, kAr, kAr, kAr};
    checkForcesAgainstFd(pot, pos, z, nullptr);

    const std::array<double, 9> zeroBox{};
    const EvalResult rNull = evalSystem(pot, pos, z, nullptr, true, true);
    const EvalResult rZero =
        evalSystem(pot, pos, z, zeroBox.data(), true, true);
    REQUIRE(rNull.hasStress == 0);
    REQUIRE(rZero.hasStress == 0);
    for (double s : rNull.stress) {
      REQUIRE(s == 0.0);
    }
    REQUIRE_THAT(rNull.energy, WithinAbs(rZero.energy, 1.0e-14));
  }

  SECTION("2D periodic slab clears stress and matches FD forces") {
    const std::array<double, 9> slabBox = {7.4, 0.0, 0.0, 0.6, 7.2,
                                           0.0, 0.0, 0.0, 0.0};
    const std::vector<double> pos = {0.5, 0.4, -1.2, 4.1, 0.6, 0.3,
                                     2.2, 3.9, 1.5,  5.7, 4.2, -0.4};
    const std::vector<int> z = {kAr, kAr, kAr, kAr};
    const EvalResult r = evalSystem(pot, pos, z, slabBox.data(), true, true);
    REQUIRE(r.hasStress == 0);
    for (double s : r.stress) {
      REQUIRE(s == 0.0);
    }
    checkForcesAgainstFd(pot, pos, z, slabBox.data());
  }

  SECTION("1D periodic wire clears stress and matches FD forces") {
    const std::array<double, 9> wireBox = {4.2, 0.0, 0.0, 0.0, 0.0,
                                           0.0, 0.0, 0.0, 0.0};
    const std::vector<double> pos = {0.3, 0.0, 0.0, 2.1, 2.8, 0.5};
    const std::vector<int> z = {kAr, kAr};
    const EvalResult r = evalSystem(pot, pos, z, wireBox.data(), true, true);
    REQUIRE(r.hasStress == 0);
    checkForcesAgainstFd(pot, pos, z, wireBox.data());
  }

  SECTION("3D orthogonal and sheared triclinic periodic cells with stress FD") {
    // Orthogonal fcc-like 4-atom cell (perturbed to break symmetry).
    const std::array<double, 9> orthoBox = {5.4, 0.0, 0.0, 0.0, 5.5,
                                            0.0, 0.0, 0.0, 5.3};
    const std::vector<double> pos = {0.10, 0.05,  -0.04, 2.75, 2.68, 0.12,
                                     2.62, -0.08, 2.70,  0.04, 2.80, 2.59};
    const std::vector<int> z = {kAr, kAr, kAr, kAr};
    checkForcesAgainstFd(pot, pos, z, orthoBox.data());
    checkStressAgainstFd(pot, pos, z, orthoBox);

    // Force-only call must clear a previously populated stress buffer.
    const EvalResult rNoStress =
        evalSystem(pot, pos, z, orthoBox.data(), false, true);
    REQUIRE(rNoStress.hasStress == 0);
    for (double s : rNoStress.stress) {
      REQUIRE(s == 0.0);
    }

    // Strongly sheared triclinic cell with L < 2 * influenceDistance.
    const std::array<double, 9> triclinic = {5.2, 0.9,  -0.4, 1.4, 5.1,
                                             0.7, -0.6, 1.1,  5.3};
    checkForcesAgainstFd(pot, pos, z, triclinic.data());
    checkStressAgainstFd(pot, pos, z, triclinic);
  }

  SECTION("narrow single-atom primitive fcc cell (L < 2 * influenceDistance)") {
    const double a = 5.26;
    const std::array<double, 9> fccPrim = {
        0.0, 0.5 * a, 0.5 * a, 0.5 * a, 0.0, 0.5 * a, 0.5 * a, 0.5 * a, 0.0};
    const std::vector<double> pos = {0.0, 0.0, 0.0};
    const std::vector<int> z = {kAr};
    REQUIRE(rgpot::nlist::faceSpacing(fccPrim.data(), 0) <
            2.0 * pot.influenceDistance());

    const EvalResult r = evalSystem(pot, pos, z, fccPrim.data(), true);
    REQUIRE(r.energy < 0.0);
    for (double f : r.forces) {
      REQUIRE_THAT(f, WithinAbs(0.0, 1.0e-13));
    }
    checkStressAgainstFd(pot, pos, z, fccPrim);
  }
}

TEST_CASE("KIMPot Wales-Doye LJ13 icosahedral global minimum", "[kim]") {
  // ex_model_Ar_P_LJ uses shifted 12-6 LJ with sigma = 3.40 A,
  // epsilon = 0.0104 eV and cutoff = 8.15 A (2.397 sigma), which encloses
  // every pair of the LJ13 icosahedron (max pair distance 2.135 sigma).
  // Adding back the 78 pair cutoff shifts recovers the unshifted Wales-Doye
  // global minimum (-44.326801419 reduced units) while leaving forces zero.
  rgpot::KIMPot pot(kLjArModel);
  constexpr double kSigma = 3.40;
  constexpr double kEpsilon = 0.0104;
  constexpr double kWalesDoyeLj13 = -44.326801419;
  constexpr double kPairCount = 78.0;

  // Regular icosahedron of 12 vertices + 1 central atom; exact radial distance
  // from centre to vertex minimizing 12-6 LJ on the Mackay icosahedron.
  const double phi = 0.5 * (1.0 + std::sqrt(5.0));
  const double norm = std::sqrt(1.0 + phi * phi);
  // Minimise radial scale r_0 analytically for the 13-atom icosahedron:
  // E(r) = 4 eps [ A (sigma/r)^12 - B (sigma/r)^6 ], minimum at
  // (r/sigma)^6 = 2 A / B, where A and B sum over all 78 pairs.
  std::vector<std::array<double, 3>> unitVerts = {{0.0, 0.0, 0.0}};
  for (double s1 : {-1.0, 1.0}) {
    for (double s2 : {-1.0, 1.0}) {
      unitVerts.push_back({0.0, s1 / norm, s2 * phi / norm});
      unitVerts.push_back({s1 / norm, s2 * phi / norm, 0.0});
      unitVerts.push_back({s2 * phi / norm, 0.0, s1 / norm});
    }
  }
  REQUIRE(unitVerts.size() == 13);

  double sumA = 0.0;
  double sumB = 0.0;
  for (std::size_t i = 0; i < 13; ++i) {
    for (std::size_t j = i + 1; j < 13; ++j) {
      const double dx = unitVerts[i][0] - unitVerts[j][0];
      const double dy = unitVerts[i][1] - unitVerts[j][1];
      const double dz = unitVerts[i][2] - unitVerts[j][2];
      const double d2 = dx * dx + dy * dy + dz * dz;
      const double inv6 = 1.0 / (d2 * d2 * d2);
      sumB += inv6;
      sumA += inv6 * inv6;
    }
  }
  const double rOpt = kSigma * std::pow(2.0 * sumA / sumB, 1.0 / 6.0);

  std::vector<double> pos(39, 0.0);
  for (std::size_t i = 0; i < 13; ++i) {
    pos[3 * i] = unitVerts[i][0] * rOpt;
    pos[3 * i + 1] = unitVerts[i][1] * rOpt;
    pos[3 * i + 2] = unitVerts[i][2] * rOpt;
  }
  const std::vector<int> z(13, kAr);

  REQUIRE(pot.cutoffs().size() == 1);
  const double rc = pot.cutoffs()[0];
  const double xCut = kSigma / rc;
  const double vCutReduced = 4.0 * (std::pow(xCut, 12) - std::pow(xCut, 6));

  const EvalResult res = evalSystem(pot, pos, z, nullptr);
  const double unshiftedReduced =
      (res.energy / kEpsilon) + kPairCount * vCutReduced;
  REQUIRE_THAT(unshiftedReduced, WithinAbs(kWalesDoyeLj13, 1.0e-8));
  for (double f : res.forces) {
    REQUIRE_THAT(f, WithinAbs(0.0, 1.0e-12));
  }
}

TEST_CASE("KIMPot multi-cutoff and Fortran portable models", "[kim]") {
  const std::array<double, 9> box = {5.5, 0.4, 0.0, 0.2, 5.4,
                                     0.3, 0.0, 0.1, 5.6};
  const std::vector<double> pos = {0.1, 0.2, 0.0, 2.8, 2.6, 0.3,
                                   2.6, 0.1, 2.9, 0.3, 2.7, 2.7};
  const std::vector<int> z = {kAr, kAr, kAr, kAr};

  SECTION("ex_model_Ar_P_Morse_MultiCutoff") {
    rgpot::KIMPot pot(kMorseMultiCutoffModel);
    REQUIRE(pot.cutoffs().size() >= 2);
    checkForcesAgainstFd(pot, pos, z, box.data());
    checkStressAgainstFd(pot, pos, z, box);
  }

  SECTION("ex_model_Ar_SLJ_MultiCutoff") {
    rgpot::KIMPot pot(kSljMultiCutoffModel);
    REQUIRE(pot.cutoffs().size() >= 2);
    checkForcesAgainstFd(pot, pos, z, box.data());
    checkStressAgainstFd(pot, pos, z, box);
  }

  SECTION("ex_model_Ar_P_MLJ_Fortran") {
    rgpot::KIMPot pot(kFortranMljModel);
    checkForcesAgainstFd(pot, pos, z, box.data());
    checkStressAgainstFd(pot, pos, z, box);
  }

  SECTION("LennardJones_Ar model driver") {
    rgpot::KIMPot pot(kLjArDriverModel);
    checkForcesAgainstFd(pot, pos, z, box.data());
    checkStressAgainstFd(pot, pos, z, box);
  }
}

TEST_CASE("KIMPot ComputeArguments reuse and spatial hash parity", "[kim]") {
  rgpot::KIMPot pot(kLjShiftedModel);

  // Build a 5x5x5 = 125-atom cell and a 6x6x6 = 216-atom cell to exercise the
  // spatial hash path (> 128 particles including ghosts) and reuse across
  // changing atom counts.
  auto makeCubicGrid = [](int nSide, double spacing) {
    std::vector<double> pos;
    pos.reserve(static_cast<std::size_t>(nSide * nSide * nSide) * 3);
    for (int ix = 0; ix < nSide; ++ix) {
      for (int iy = 0; iy < nSide; ++iy) {
        for (int iz = 0; iz < nSide; ++iz) {
          pos.push_back((ix + 0.05 * ((iy + iz) % 2)) * spacing);
          pos.push_back((iy + 0.03 * ((ix + iz) % 2)) * spacing);
          pos.push_back((iz - 0.04 * ((ix + iy) % 2)) * spacing);
        }
      }
    }
    const double L = nSide * spacing;
    std::array<double, 9> box = {L, 0.0, 0.0, 0.0, L, 0.0, 0.0, 0.0, L};
    return std::make_pair(std::move(pos), box);
  };

  const auto [posSmall, boxSmall] = makeCubicGrid(2, 4.1);
  const std::vector<int> zSmall(8, kAr);
  const EvalResult rSmall1 =
      evalSystem(pot, posSmall, zSmall, boxSmall.data(), true);

  // Evaluate large cell (216 atoms -> well above kBruteForceThreshold).
  const auto [posLarge, boxLarge] = makeCubicGrid(6, 4.1);
  const std::vector<int> zLarge(216, kAr);
  const EvalResult rLarge =
      evalSystem(pot, posLarge, zLarge, boxLarge.data(), true);
  REQUIRE(std::isfinite(rLarge.energy));
  REQUIRE(rLarge.energy < 0.0);
  REQUIRE(rLarge.hasStress == 1);

  // Check FD on one coordinate of the large hashed cell to confirm exact parity
  // of the spatial hash neighbour builder.
  std::vector<double> work = posLarge;
  work[3 * 17 + 1] += kFdStep;
  const double ePlus =
      evalSystem(pot, work, zLarge, boxLarge.data(), false).energy;
  work[3 * 17 + 1] = posLarge[3 * 17 + 1] - kFdStep;
  const double eMinus =
      evalSystem(pot, work, zLarge, boxLarge.data(), false).energy;
  const double fFd = -(ePlus - eMinus) / (2.0 * kFdStep);
  REQUIRE_THAT(rLarge.forces[3 * 17 + 1], WithinAbs(fFd, kForceFdTol));

  // Evaluate single atom cluster (0 neighbors) then return to small cell.
  const std::vector<double> onePos = {1.0, 2.0, 3.0};
  const std::vector<int> oneZ = {kAr};
  const EvalResult rOne = evalSystem(pot, onePos, oneZ, nullptr);
  REQUIRE_THAT(rOne.energy, WithinAbs(0.0, 1.0e-14));
  for (double f : rOne.forces) {
    REQUIRE_THAT(f, WithinAbs(0.0, 1.0e-14));
  }

  const EvalResult rSmall2 =
      evalSystem(pot, posSmall, zSmall, boxSmall.data(), true);
  REQUIRE_THAT(rSmall2.energy, WithinAbs(rSmall1.energy, 1.0e-14));
  for (std::size_t k = 0; k < rSmall1.forces.size(); ++k) {
    REQUIRE_THAT(rSmall2.forces[k], WithinAbs(rSmall1.forces[k], 1.0e-14));
  }
}

TEST_CASE("KIMPot error paths", "[kim]") {
  REQUIRE_THROWS_AS(rgpot::KIMPot(""), std::invalid_argument);
  REQUIRE_THROWS_AS(rgpot::KIMPot("Nonexistent_Model__MO_000000000000_000"),
                    std::runtime_error);

  rgpot::KIMPot pot(kLjArModel);
  const std::vector<double> pos = {0.0, 0.0, 0.0, 3.8, 0.0, 0.0};
  const std::vector<int> zAr = {kAr, kAr};
  const std::vector<int> zCu = {kCu, kCu};
  const std::vector<int> zBad = {0, kAr};

  // Unsupported species for an Ar-only model.
  REQUIRE_THROWS_AS(evalSystem(pot, pos, zCu, nullptr), std::invalid_argument);
  REQUIRE_THROWS_AS(evalSystem(pot, pos, zBad, nullptr), std::invalid_argument);

  // Coincident atoms.
  const std::vector<double> coinc = {1.0, 2.0, 3.0, 1.0, 2.0, 3.0};
  REQUIRE_THROWS_AS(evalSystem(pot, coinc, zAr, nullptr), std::domain_error);

  // Non-finite position and non-finite box.
  const std::vector<double> nanPos = {
      std::numeric_limits<double>::quiet_NaN(), 0.0, 0.0, 3.8, 0.0, 0.0};
  REQUIRE_THROWS_AS(evalSystem(pot, nanPos, zAr, nullptr),
                    std::invalid_argument);

  const std::array<double, 9> nanBox = {
      10.0, 0.0, 0.0, 0.0, std::numeric_limits<double>::infinity(),
      0.0,  0.0, 0.0, 10.0};
  REQUIRE_THROWS_AS(evalSystem(pot, pos, zAr, nanBox.data()),
                    std::invalid_argument);

  // Singular 3D box (two identical rows).
  const std::array<double, 9> singularBox = {10.0, 0.0, 0.0, 10.0, 0.0,
                                             0.0,  0.0, 0.0, 10.0};
  REQUIRE_THROWS_AS(evalSystem(pot, pos, zAr, singularBox.data()),
                    std::invalid_argument);

  // Zero atoms and null output.
  std::vector<double> emptyPos;
  std::vector<int> emptyZ;
  rgpot::ForceOut out{};
  rgpot::ForceInput emptyIn{0, nullptr, nullptr, nullptr, false};
  REQUIRE_THROWS_AS(pot.forceImpl(emptyIn, &out), std::invalid_argument);
}
