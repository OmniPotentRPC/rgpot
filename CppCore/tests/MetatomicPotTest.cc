// MIT License
// Copyright 2023--present rgpot developers

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <iterator>
#include <string>
#include <vector>

#ifdef RGPOT_HAS_CACHE
#include "TestTempDir.hpp"
#include "rgpot/PotentialCache.hpp"
#endif
#include "rgpot/HessianVector.hpp"
#include "rgpot/MetatomicPot/MetatomicPot.hpp"
#include "rgpot/types/AtomMatrix.hpp"

using Catch::Matchers::WithinAbs;
using rgpot::types::AtomMatrix;

// 13 hydrogen atoms from eOn lj38 test (pos.con), positions in Angstrom
// Cell: 101.9424 x 103.1426 x 102.6055 (orthogonal, 90 deg)
// clang-format off
static const double lj13_pos[] = {
    50.594227, 52.017165, 52.277482,
    51.578540, 52.642148, 51.195222,
    51.243758, 52.919086, 52.218383,
    50.490127, 52.736378, 51.417663,
    51.522643, 50.884535, 51.656125,
    50.927263, 51.743087, 51.272643,
    51.240676, 50.960436, 50.573042,
    51.275727, 52.061877, 50.284160,
    50.434110, 50.976423, 51.879062,
    51.695007, 51.919472, 52.038680,
    51.363596, 52.199101, 53.064923,
    52.017483, 51.639074, 51.008389,
    51.187843, 51.165217, 52.678225,
};
// clang-format on
static const int lj13_atmnrs[] = {1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1};
static constexpr int N_ATOMS = 13;

TEST_CASE("MetatomicPot LJ energy and forces", "[metatomic]") {
  rgpot::MetatomicConfig cfg;
  cfg.model_path = "data/lj38/lennard-jones.pt";
  cfg.device = "cpu";
  cfg.length_unit = "angstrom";
  rgpot::MetatomicPot pot(cfg);

  AtomMatrix positions(N_ATOMS, 3);
  for (int i = 0; i < N_ATOMS; ++i)
    for (int j = 0; j < 3; ++j)
      positions(i, j) = lj13_pos[i * 3 + j];

  std::vector<int> atmtypes(lj13_atmnrs, lj13_atmnrs + N_ATOMS);
  std::array<std::array<double, 3>, 3> box = {
      {{101.9424, 0.0, 0.0}, {0.0, 103.1426, 0.0}, {0.0, 0.0, 102.6055}}};

  auto [energy, forces, variance] = pot(positions, atmtypes, box);
  (void)variance;

  // Reference values from eOn MetatomicTest (lennard-jones.pt model)
  double expected_energy = 98374.87753058573;
  REQUIRE_THAT(energy, WithinAbs(expected_energy, 1e-2));

  // clang-format off
  double expected_forces_flat[] = {
      -90017.67874663,  14048.63238980,  42667.56998833,
       51715.62564964,  81020.09231365, -33288.72879168,
       13893.56176940,  89793.76258628,  33937.11367155,
      -71755.76235155,  52324.79462503, -32402.45955531,
       46268.61994191, -89837.93451292,  11509.42733453,
      -67770.69814970,  -6678.90441423, -33619.79643378,
      -17329.67691782, -68054.08864133, -59929.39232182,
      -14176.97088206,  30833.36510504, -85864.44933633,
      -75239.50566824, -57104.74927750,  -3715.98865599,
       90169.57785920,   5214.90295971,  30786.57650636,
       20281.84422414,  21840.57389606,  85752.46910389,
      104913.11853287, -11120.68664665, -29664.02315515,
        9047.94473885, -62279.76038293,  73831.68164540,
  };
  // clang-format on

  for (int i = 0; i < N_ATOMS; ++i) {
    for (int j = 0; j < 3; ++j) {
      REQUIRE_THAT(forces(i, j),
                   WithinAbs(expected_forces_flat[i * 3 + j], 1e-2));
    }
  }
}

TEST_CASE("MetatomicPot takes a zero box row as an open axis", "[metatomic]") {
  rgpot::MetatomicConfig cfg;
  cfg.model_path = "data/lj38/lennard-jones.pt";
  cfg.device = "cpu";
  cfg.length_unit = "angstrom";
  rgpot::MetatomicPot pot(cfg);

  using Box = std::array<std::array<double, 3>, 3>;
  const Box full{{{{8.0, 0.0, 0.0}}, {{1.1, 3.0, 0.0}}, {{-0.8, 0.9, 3.1}}}};
  AtomMatrix positions(4, 3);
  const double pos[] = {0.1, 0.0,  0.2, 2.0, 0.3, 0.1,
                        4.1, -0.2, 0.4, 5.9, 0.1, 1.9};
  std::copy(std::begin(pos), std::end(pos), positions.data());
  const std::vector<int> types(4, 1);
  const auto open = pot(positions, types, Box{});

  for (int mask = 1; mask < 7; ++mask) {
    CAPTURE(mask);
    Box zero_rows{};
    // The reference repeats every axis and puts the images across an open one
    // out of reach.
    Box far = full;
    for (int k = 0; k < 3; ++k) {
      if ((mask >> k & 1) != 0) {
        zero_rows[k] = full[k];
        continue;
      }
      const auto &a = far[(k + 1) % 3];
      const auto &b = far[(k + 2) % 3];
      std::array<double, 3> n{a[1] * b[2] - a[2] * b[1],
                              a[2] * b[0] - a[0] * b[2],
                              a[0] * b[1] - a[1] * b[0]};
      const double scale = 80.0 / std::hypot(n[0], n[1], n[2]);
      far[k] = {n[0] * scale, n[1] * scale, n[2] * scale};
    }
    const auto [energy, forces, variance] = pot(positions, types, zero_rows);
    const auto [want, want_forces, want_variance] = pot(positions, types, far);
    REQUIRE_THAT(energy, WithinAbs(want, 1e-10));
    REQUIRE(std::abs(energy - std::get<0>(open)) > 1e-6);
    for (int i = 0; i < 4; ++i) {
      for (int j = 0; j < 3; ++j) {
        REQUIRE_THAT(forces(i, j), WithinAbs(want_forces(i, j), 1e-10));
      }
    }
  }
}

TEST_CASE("MetatomicPot forces sum to zero", "[metatomic]") {
  rgpot::MetatomicConfig cfg;
  cfg.model_path = "data/lj38/lennard-jones.pt";
  cfg.device = "cpu";
  cfg.length_unit = "angstrom";
  rgpot::MetatomicPot pot(cfg);

  AtomMatrix positions(N_ATOMS, 3);
  for (int i = 0; i < N_ATOMS; ++i)
    for (int j = 0; j < 3; ++j)
      positions(i, j) = lj13_pos[i * 3 + j];

  std::vector<int> atmtypes(lj13_atmnrs, lj13_atmnrs + N_ATOMS);
  std::array<std::array<double, 3>, 3> box = {
      {{101.9424, 0.0, 0.0}, {0.0, 103.1426, 0.0}, {0.0, 0.0, 102.6055}}};

  auto [energy, forces, variance] = pot(positions, atmtypes, box);
  (void)energy;
  (void)variance;

  // Newton's third law: force sum should be near zero
  double fx_sum = 0.0, fy_sum = 0.0, fz_sum = 0.0;
  for (int i = 0; i < N_ATOMS; ++i) {
    fx_sum += forces(i, 0);
    fy_sum += forces(i, 1);
    fz_sum += forces(i, 2);
  }
  REQUIRE_THAT(fx_sum, WithinAbs(0.0, 1.0));
  REQUIRE_THAT(fy_sum, WithinAbs(0.0, 1.0));
  REQUIRE_THAT(fz_sum, WithinAbs(0.0, 1.0));
}

TEST_CASE("MetatomicPot is deterministic across repeated calls",
          "[metatomic]") {
  rgpot::MetatomicConfig cfg;
  cfg.model_path = "data/lj38/lennard-jones.pt";
  cfg.device = "cpu";
  cfg.length_unit = "angstrom";
  rgpot::MetatomicPot pot(cfg);

  AtomMatrix positions(N_ATOMS, 3);
  for (int i = 0; i < N_ATOMS; ++i)
    for (int j = 0; j < 3; ++j)
      positions(i, j) = lj13_pos[i * 3 + j];

  std::vector<int> atmtypes(lj13_atmnrs, lj13_atmnrs + N_ATOMS);
  std::array<std::array<double, 3>, 3> box = {
      {{101.9424, 0.0, 0.0}, {0.0, 103.1426, 0.0}, {0.0, 0.0, 102.6055}}};

  // Second call exercises the cached atomic_types tensor path
  auto [e1, f1, v1] = pot(positions, atmtypes, box);
  auto [e2, f2, v2] = pot(positions, atmtypes, box);
  (void)v1;
  (void)v2;

  REQUIRE_THAT(e1, WithinAbs(e2, 1e-8));
  for (int i = 0; i < N_ATOMS; ++i) {
    for (int j = 0; j < 3; ++j) {
      REQUIRE_THAT(f1(i, j), WithinAbs(f2(i, j), 1e-6));
    }
  }
}

TEST_CASE("MetatomicPot missing model path throws", "[metatomic]") {
  rgpot::MetatomicConfig cfg;
  cfg.model_path = "data/lj38/does-not-exist.pt";
  cfg.device = "cpu";
  REQUIRE_THROWS(rgpot::MetatomicPot(cfg));
}

namespace {

// RAII snapshot of process-global LibTorch flags. Captures on construction
// and restores on destruction so REQUIRE failures, constructor throws, and
// early returns cannot leak deterministic/SDP/TF32/cuDNN settings into later
// cases.
struct TorchContextSnapshot {
  TorchContextSnapshot() {
    auto &ctx = at::globalContext();
    deterministic = ctx.deterministicAlgorithms();
    deterministic_warn_only = ctx.deterministicAlgorithmsWarnOnly();
    fill_uninit = ctx.deterministicFillUninitializedMemory();
    det_cudnn = ctx.deterministicCuDNN();
    benchmark_cudnn = ctx.benchmarkCuDNN();
    flash_sdp = ctx.userEnabledFlashSDP();
    mem_efficient_sdp = ctx.userEnabledMemEfficientSDP();
    math_sdp = ctx.userEnabledMathSDP();
    cudnn_sdp = ctx.userEnabledCuDNNSDP();
    tf32_cublas = ctx.allowTF32CuBLAS();
    tf32_cudnn = ctx.allowTF32CuDNN();
  }

  ~TorchContextSnapshot() { restore(); }

  TorchContextSnapshot(const TorchContextSnapshot &) = delete;
  TorchContextSnapshot &operator=(const TorchContextSnapshot &) = delete;

private:
  void restore() const {
    auto &ctx = at::globalContext();
    ctx.setDeterministicAlgorithms(deterministic, deterministic_warn_only);
    ctx.setDeterministicFillUninitializedMemory(fill_uninit);
    ctx.setDeterministicCuDNN(det_cudnn);
    ctx.setBenchmarkCuDNN(benchmark_cudnn);
    ctx.setSDPUseFlash(flash_sdp);
    ctx.setSDPUseMemEfficient(mem_efficient_sdp);
    ctx.setSDPUseMath(math_sdp);
    ctx.setSDPUseCuDNN(cudnn_sdp);
    ctx.setAllowTF32CuBLAS(tf32_cublas);
    ctx.setAllowTF32CuDNN(tf32_cudnn);
  }

  bool deterministic = false;
  bool deterministic_warn_only = false;
  bool fill_uninit = false;
  bool det_cudnn = false;
  bool benchmark_cudnn = false;
  bool flash_sdp = true;
  bool mem_efficient_sdp = true;
  bool math_sdp = true;
  bool cudnn_sdp = true;
  bool tf32_cublas = true;
  bool tf32_cudnn = true;
};

void seed_nonstrict_torch_context() {
  auto &ctx = at::globalContext();
  ctx.setDeterministicAlgorithms(false, /*warn_only=*/false);
  ctx.setDeterministicFillUninitializedMemory(false);
  ctx.setDeterministicCuDNN(false);
  ctx.setBenchmarkCuDNN(true);
  ctx.setSDPUseFlash(true);
  ctx.setSDPUseMemEfficient(true);
  ctx.setSDPUseCuDNN(true);
  ctx.setSDPUseMath(true);
  // Enable TF32 so Strict must clearly clear both cuBLAS and cuDNN flags.
  ctx.setAllowTF32CuBLAS(true);
  ctx.setAllowTF32CuDNN(true);
}

} // namespace

TEST_CASE(
    "strict torch determinism policy enables det algorithms and math-only SDP",
    "[metatomic][determinism]") {
  TorchContextSnapshot snap;
  seed_nonstrict_torch_context();

  rgpot::apply_torch_determinism_policy(rgpot::TorchDeterminismPolicy::Strict);

  auto &ctx = at::globalContext();
  REQUIRE(ctx.deterministicAlgorithms());
  REQUIRE_FALSE(ctx.deterministicAlgorithmsWarnOnly());
  REQUIRE(ctx.deterministicFillUninitializedMemory());
  REQUIRE(ctx.deterministicCuDNN());
  REQUIRE_FALSE(ctx.benchmarkCuDNN());
  REQUIRE_FALSE(ctx.userEnabledFlashSDP());
  REQUIRE_FALSE(ctx.userEnabledMemEfficientSDP());
  REQUIRE_FALSE(ctx.userEnabledCuDNNSDP());
  REQUIRE(ctx.userEnabledMathSDP());
  REQUIRE_FALSE(ctx.allowTF32CuBLAS());
  REQUIRE_FALSE(ctx.allowTF32CuDNN());
}

TEST_CASE("fast torch determinism policy leaves process-global state alone",
          "[metatomic][determinism]") {
  TorchContextSnapshot snap;
  seed_nonstrict_torch_context();

  // Poison one flag so a no-op Fast path is distinguishable from a restore.
  at::globalContext().setSDPUseFlash(false);
  REQUIRE_FALSE(at::globalContext().userEnabledFlashSDP());
  REQUIRE(at::globalContext().allowTF32CuBLAS());
  REQUIRE(at::globalContext().allowTF32CuDNN());

  rgpot::apply_torch_determinism_policy(rgpot::TorchDeterminismPolicy::Fast);

  auto &ctx = at::globalContext();
  REQUIRE_FALSE(ctx.deterministicAlgorithms());
  REQUIRE_FALSE(ctx.userEnabledFlashSDP());
  REQUIRE(ctx.userEnabledMemEfficientSDP());
  REQUIRE(ctx.userEnabledMathSDP());
  // Fast must not clear TF32 either (still the seeded-true values).
  REQUIRE(ctx.allowTF32CuBLAS());
  REQUIRE(ctx.allowTF32CuDNN());
}

TEST_CASE("MetatomicConfig defaults to Fast torch determinism",
          "[metatomic][determinism]") {
  rgpot::MetatomicConfig cfg;
  REQUIRE(cfg.torch_determinism == rgpot::TorchDeterminismPolicy::Fast);
}

TEST_CASE(
    "MetatomicPot construction applies configured torch determinism policy",
    "[metatomic][determinism]") {
  TorchContextSnapshot snap;
  seed_nonstrict_torch_context();

  rgpot::MetatomicConfig cfg;
  cfg.model_path = "data/lj38/lennard-jones.pt";
  cfg.device = "cpu";
  cfg.length_unit = "angstrom";
  cfg.torch_determinism = rgpot::TorchDeterminismPolicy::Strict;
  rgpot::MetatomicPot pot(cfg);

  auto &ctx = at::globalContext();
  REQUIRE(ctx.deterministicAlgorithms());
  REQUIRE_FALSE(ctx.deterministicAlgorithmsWarnOnly());
  REQUIRE(ctx.deterministicFillUninitializedMemory());
  REQUIRE(ctx.deterministicCuDNN());
  REQUIRE_FALSE(ctx.benchmarkCuDNN());
  REQUIRE_FALSE(ctx.userEnabledFlashSDP());
  REQUIRE_FALSE(ctx.userEnabledMemEfficientSDP());
  REQUIRE_FALSE(ctx.userEnabledCuDNNSDP());
  REQUIRE(ctx.userEnabledMathSDP());
  REQUIRE_FALSE(ctx.allowTF32CuBLAS());
  REQUIRE_FALSE(ctx.allowTF32CuDNN());
}

// Matched provider-level reproducer: same MetatomicConfig (Strict, fixed SO3
// Monte-Carlo set n=4), same geometry, two successive force evaluations on one
// pot. Seeds are pass-index based (0x50333A5EED + i_rot), so the orientation
// set is identical call-to-call. Any force/energy drift is provider
// nondeterminism, not SO3 RNG. Do NOT cite mismatched CLI (different
// n_symmetry_rotations or torch_determinism) as provider nondeterminism.
//
// The bound is a few ulp rather than equality because that is the guarantee
// the provider actually offers. Instrumenting this path shows rgpot handing
// the model bit-identical inputs -- the positions, cell, and neighbour list
// hash the same on every pass of both calls -- and getting energies back that
// differ by one to two ulp on a call chosen at random. It reproduces with
// OMP_NUM_THREADS=1, with the profiling executor frozen, and with the pair
// vectors copied into torch-owned storage, so it is neither thread-count
// reassociation, nor graph specialization, nor alignment of our buffers; what
// remains is reassociation inside the model evaluation, below
// setDeterministicAlgorithms. Tighten this back to equality if metatensor or
// torch ever grow that guarantee; widening it further would instead be a
// regression worth investigating.
TEST_CASE("Strict MetatomicPot SO3 n=4 holds to a few ulp across matched "
          "force calls",
          "[metatomic][determinism][provider]") {
  TorchContextSnapshot snap;

  rgpot::MetatomicConfig cfg;
  cfg.model_path = "data/lj38/lennard-jones.pt";
  cfg.device = "cpu";
  cfg.length_unit = "angstrom";
  cfg.torch_determinism = rgpot::TorchDeterminismPolicy::Strict;
  cfg.n_symmetry_rotations = 4;
  cfg.random_rotation = true;
  cfg.so3_probe_scatter = false;
  rgpot::MetatomicPot pot(cfg);

  AtomMatrix positions(N_ATOMS, 3);
  for (int i = 0; i < N_ATOMS; ++i)
    for (int j = 0; j < 3; ++j)
      positions(i, j) = lj13_pos[i * 3 + j];

  std::vector<int> atmtypes(lj13_atmnrs, lj13_atmnrs + N_ATOMS);
  std::array<std::array<double, 3>, 3> box = {
      {{101.9424, 0.0, 0.0}, {0.0, 103.1426, 0.0}, {0.0, 0.0, 102.6055}}};

  auto [e1, f1, v1] = pot(positions, atmtypes, box);
  auto [e2, f2, v2] = pot(positions, atmtypes, box);
  (void)v2;

  // Stable to a few ulp on CPU under Strict. The energy is a sum over the
  // whole system, so it is compared in ulp of its own magnitude; the force
  // components straddle zero, where an ulp bound degenerates, so they take an
  // absolute floor scaled to the largest component instead.
  REQUIRE_THAT(e2, Catch::Matchers::WithinULP(e1, 4));

  double f_scale = 0.0;
  for (int i = 0; i < N_ATOMS; ++i) {
    for (int j = 0; j < 3; ++j) {
      f_scale = std::max(f_scale, std::abs(f1(i, j)));
    }
  }
  const double f_tol = std::max(1e-12, 1e-12 * f_scale);
  for (int i = 0; i < N_ATOMS; ++i) {
    for (int j = 0; j < 3; ++j) {
      REQUIRE_THAT(f2(i, j), Catch::Matchers::WithinAbs(f1(i, j), f_tol));
    }
  }

  // The variance slot holds the mean-square force deviation over the four
  // orientations. The Lennard-Jones model is rotation invariant, so that
  // deviation is rounding noise: an RMS no larger than f_tol, hence a variance
  // no larger than f_tol squared. Storing the RMS in the slot instead leaves
  // about 1.6e-9, five orders of magnitude above this bound.
  REQUIRE(std::isfinite(v1));
  REQUIRE(v1 >= 0.0);
  REQUIRE(v1 <= f_tol * f_tol);
}

TEST_CASE("Strict MetatomicPot SO3 n=4 CUDA matched forces when available",
          "[metatomic][determinism][provider][cuda]") {
  if (!torch::cuda::is_available()) {
    SKIP("CUDA not available");
  }

  TorchContextSnapshot snap;

  // Matched env requirement for cuBLAS bit-stability (CUDA >= 10.2).
  // Setting here only helps if no prior cuBLAS use in this process.
  // Catch tests that run before other CUDA cases can still validate.
  if (const char *existing = std::getenv("CUBLAS_WORKSPACE_CONFIG");
      existing == nullptr || (std::string(existing) != ":4096:8" &&
                              std::string(existing) != ":16:8")) {
    // Prefer the larger workspace; process-local for this test process.
    setenv("CUBLAS_WORKSPACE_CONFIG", ":4096:8", /*overwrite=*/1);
  }

  rgpot::MetatomicConfig cfg;
  cfg.model_path = "data/lj38/lennard-jones.pt";
  cfg.device = "cuda";
  cfg.length_unit = "angstrom";
  cfg.torch_determinism = rgpot::TorchDeterminismPolicy::Strict;
  cfg.n_symmetry_rotations = 4;
  cfg.random_rotation = true;
  cfg.so3_probe_scatter = false;

  // LJ TorchScript may be CPU-only; skip cleanly if device pick fails.
  try {
    rgpot::MetatomicPot pot(cfg);

    AtomMatrix positions(N_ATOMS, 3);
    for (int i = 0; i < N_ATOMS; ++i)
      for (int j = 0; j < 3; ++j)
        positions(i, j) = lj13_pos[i * 3 + j];

    std::vector<int> atmtypes(lj13_atmnrs, lj13_atmnrs + N_ATOMS);
    std::array<std::array<double, 3>, 3> box = {
        {{101.9424, 0.0, 0.0}, {0.0, 103.1426, 0.0}, {0.0, 0.0, 102.6055}}};

    auto [e1, f1, v1] = pot(positions, atmtypes, box);
    auto [e2, f2, v2] = pot(positions, atmtypes, box);
    (void)v1;
    (void)v2;

    REQUIRE(e1 == e2);
    for (int i = 0; i < N_ATOMS; ++i) {
      for (int j = 0; j < 3; ++j) {
        REQUIRE(f1(i, j) == f2(i, j));
      }
    }
  } catch (const c10::Error &) {
    SKIP("CUDA Metatomic load/eval not supported for this model/build");
  } catch (const std::exception &) {
    SKIP("CUDA Metatomic load/eval not supported for this model/build");
  }
}

#include "rgpot/MetatomicPot/MetatomicDlopen.hpp"
#include "rgpot/MetatomicPot/metatomic_c_abi.h"
#include <dlfcn.h>

TEST_CASE("MetatomicDlopen loads engine and matches linked pot energy",
          "[metatomic][dlopen]") {
  const char *eng = std::getenv("RGPOT_METATOMIC_ENGINE");
  if (!eng || !*eng) {
    WARN("RGPOT_METATOMIC_ENGINE unset; skip dlopen parity");
    return;
  }
  rgpot::MetatomicConfig cfg;
  cfg.model_path = "lennard-jones.pt";
  cfg.device = "cpu";
  cfg.engine_path = eng;

  rgpot::MetatomicPot linked(cfg);
  rgpot::MetatomicDlopen plugin(cfg);

  // 2-atom toy positions
  double pos[6] = {0, 0, 0, 1.5, 0, 0};
  int z[2] = {1, 1};
  double box[9] = {10, 0, 0, 0, 10, 0, 0, 0, 10};
  double F1[6]{}, F2[6]{};
  rgpot::ForceOut o1{F1, 0, 0}, o2{F2, 0, 0};
  rgpot::ForceInput in{2, pos, z, box};
  linked.forceImpl(in, &o1);
  plugin.forceImpl(in, &o2);
  REQUIRE(std::isfinite(o1.energy));
  REQUIRE(std::isfinite(o2.energy));
  REQUIRE(o1.energy == Catch::Approx(o2.energy).margin(1e-5));
}

#ifdef RGPOT_HAS_CACHE
TEST_CASE("MetatomicPot cache key follows charge and spin",
          "[metatomic][cache]") {
  rgpot::MetatomicConfig cfg;
  cfg.model_path = "data/lj38/lennard-jones.pt";
  cfg.device = "cpu";
  cfg.length_unit = "angstrom";
  rgpot::MetatomicPot pot(cfg);

  AtomMatrix positions(N_ATOMS, 3);
  for (int i = 0; i < N_ATOMS; ++i)
    for (int j = 0; j < 3; ++j)
      positions(i, j) = lj13_pos[i * 3 + j];
  std::vector<int> atmtypes(lj13_atmnrs, lj13_atmnrs + N_ATOMS);
  std::array<std::array<double, 3>, 3> box = {
      {{101.9424, 0.0, 0.0}, {0.0, 103.1426, 0.0}, {0.0, 0.0, 102.6055}}};
  const rgpot::ForceInput input{static_cast<size_t>(N_ATOMS), positions.data(),
                                atmtypes.data(), box.front().data()};
  const auto key_for = [&] {
    return rgpot::cache::result_key(input, rgpot::PotType::Metatomic,
                                    pot.paramsKey())
        .hash;
  };

  const uint64_t first_params = pot.paramsKey();
  const uint64_t first_key = key_for();
  REQUIRE(first_params != 0);

  rgpot::tests::TestTempDir directory("rgpot-metatomic-key");
  rgpot::cache::PotentialCache cache((directory.path() / "results").string());
  pot.setCache(&cache);

  (void)pot(positions, atmtypes, box);
  REQUIRE(cache.counts().computed == 1);
  REQUIRE(cache.counts().served == 0);
  (void)pot(positions, atmtypes, box);
  REQUIRE(cache.counts().computed == 1);
  REQUIRE(cache.counts().served == 1);

  pot.setChargeSpin(-1, 3);
  REQUIRE(pot.paramsKey() != first_params);
  REQUIRE(key_for() != first_key);
  (void)pot(positions, atmtypes, box);
  REQUIRE(cache.counts().computed == 2);
  REQUIRE(cache.counts().served == 1);
  (void)pot(positions, atmtypes, box);
  REQUIRE(cache.counts().computed == 2);
  REQUIRE(cache.counts().served == 2);

  pot.setChargeSpin(-1, 1);
  const uint64_t charge_only = key_for();
  pot.setChargeSpin(0, 3);
  const uint64_t spin_only = key_for();
  REQUIRE(charge_only != first_key);
  REQUIRE(spin_only != first_key);
  REQUIRE(charge_only != spin_only);

  pot.setChargeSpin(0, 1);
  REQUIRE(pot.paramsKey() == first_params);
  REQUIRE(key_for() == first_key);
  (void)pot(positions, atmtypes, box);
  REQUIRE(cache.counts().computed == 2);
  REQUIRE(cache.counts().served == 3);
  pot.setCache(nullptr);
}

TEST_CASE("MetatomicPot cache key tells a model replaced at its path",
          "[metatomic][cache]") {
  const rgpot::tests::TestTempDir folder("rgpot-metatomic-model");
  const std::string original = "data/lj38/lennard-jones.pt";
  rgpot::MetatomicConfig cfg;
  cfg.model_path = (folder.path() / "model.pt").string();
  cfg.device = "cpu";
  cfg.length_unit = "angstrom";
  std::filesystem::copy_file(original, cfg.model_path);
  rgpot::MetatomicPot held(cfg);
  const uint64_t of_first = held.paramsKey();
  REQUIRE(rgpot::MetatomicPot(cfg).paramsKey() == of_first);

  std::filesystem::last_write_time(
      cfg.model_path, std::filesystem::last_write_time(cfg.model_path) +
                          std::chrono::hours(1));
  REQUIRE(rgpot::MetatomicPot(cfg).paramsKey() != of_first);
  held.setChargeSpin(-1, 3);
  held.setChargeSpin(cfg.charge, cfg.spin);
  REQUIRE(held.paramsKey() == of_first);
}
#endif

TEST_CASE("MetatomicPot analytic HVP matches centered FD and symmetries",
          "[metatomic][hvp]") {
  rgpot::MetatomicConfig cfg;
  cfg.model_path = "data/lj38/lennard-jones.pt";
  cfg.device = "cpu";
  cfg.length_unit = "angstrom";
  cfg.check_consistency = true;
  rgpot::MetatomicPot pot(cfg);

  REQUIRE(pot.caps().analyticHvp);

  std::vector<double> pos(lj13_pos, lj13_pos + N_ATOMS * 3);
  std::vector<int> z(lj13_atmnrs, lj13_atmnrs + N_ATOMS);
  const double box[9] = {101.9424, 0.0, 0.0, 0.0, 103.1426,
                         0.0,      0.0, 0.0, 102.6055};
  const rgpot::ForceInput in{static_cast<size_t>(N_ATOMS), pos.data(), z.data(),
                             box};

  constexpr size_t dim = static_cast<size_t>(N_ATOMS) * 3;
  std::vector<double> u(dim), v(dim), hv(dim, 0.0), hu(dim, 0.0);
  for (size_t i = 0; i < dim; ++i) {
    u[i] = std::sin(0.73 * static_cast<double>(i + 1));
    v[i] = std::cos(1.19 * static_cast<double>(i + 1));
  }

  // Analytic HVP via HessianVectorCache (Auto, Analytic, Exact -> 0 force calls)
  rgpot::HessianVectorCache cache;
  REQUIRE(cache.apply(pot, in, v.data(), hv.data(), 0.0,
                      rgpot::HvpScheme::Auto) == rgpot::HvpScheme::Analytic);
  REQUIRE(cache.apply(pot, in, u.data(), hu.data(), 0.0,
                      rgpot::HvpScheme::Exact) == rgpot::HvpScheme::Analytic);
  REQUIRE(cache.counts().forceCalls == 0);
  REQUIRE(cache.counts().analytic == 2);
  REQUIRE(cache.derivativeCounts().hvpAnalytic == 2);

  // Compare against centered FD of forces.
  const double h = 1e-6;
  double vnorm = 0.0;
  for (double x : v)
    vnorm += x * x;
  vnorm = std::sqrt(vnorm);
  std::vector<double> p_plus(pos), p_minus(pos), f_plus(dim), f_minus(dim);
  for (size_t i = 0; i < dim; ++i) {
    p_plus[i] += h * v[i] / vnorm;
    p_minus[i] -= h * v[i] / vnorm;
  }
  rgpot::ForceOut out_p{f_plus.data(), 0.0, 0.0};
  rgpot::ForceOut out_m{f_minus.data(), 0.0, 0.0};
  pot.forceImpl({static_cast<size_t>(N_ATOMS), p_plus.data(), z.data(), box},
                &out_p);
  pot.forceImpl({static_cast<size_t>(N_ATOMS), p_minus.data(), z.data(), box},
                &out_m);

  double scale = 1.0;
  for (size_t i = 0; i < dim; ++i) {
    const double fd = (f_minus[i] - f_plus[i]) * (vnorm / (2.0 * h));
    scale = std::max(scale, std::abs(fd));
  }
  for (size_t i = 0; i < dim; ++i) {
    const double fd = (f_minus[i] - f_plus[i]) * (vnorm / (2.0 * h));
    REQUIRE_THAT(hv[i], WithinAbs(fd, 1e-5 * scale));
  }

  // Symmetry: <u, H v> == <v, H u>
  double u_hv = 0.0, v_hu = 0.0;
  for (size_t i = 0; i < dim; ++i) {
    u_hv += u[i] * hv[i];
    v_hu += v[i] * hu[i];
  }
  REQUIRE_THAT(u_hv, WithinAbs(v_hu, 1e-8 * std::max(1.0, std::abs(u_hv))));

  // Linearity: H(2 u - 3 v) == 2 H u - 3 H v
  std::vector<double> lin(dim), h_lin(dim, 0.0);
  for (size_t i = 0; i < dim; ++i)
    lin[i] = 2.0 * u[i] - 3.0 * v[i];
  pot.hessianVectorImpl(in, lin.data(), h_lin.data());
  for (size_t i = 0; i < dim; ++i) {
    REQUIRE_THAT(h_lin[i], WithinAbs(2.0 * hu[i] - 3.0 * hv[i], 1e-7 * scale));
  }

  // Translation nullspace: H t == 0
  std::vector<double> tr(dim), h_tr(dim, 0.0);
  for (int i = 0; i < N_ATOMS; ++i) {
    tr[static_cast<size_t>(i) * 3 + 0] = 0.4;
    tr[static_cast<size_t>(i) * 3 + 1] = -0.7;
    tr[static_cast<size_t>(i) * 3 + 2] = 1.2;
  }
  pot.hessianVectorImpl(in, tr.data(), h_tr.data());
  for (size_t i = 0; i < dim; ++i) {
    REQUIRE_THAT(h_tr[i], WithinAbs(0.0, 1e-6));
  }

  // In-place v == hv_out safety
  std::vector<double> inplace = v;
  pot.hessianVectorImpl(in, inplace.data(), inplace.data());
  for (size_t i = 0; i < dim; ++i) {
    REQUIRE_THAT(inplace[i], WithinAbs(hv[i], 1e-9 * scale));
  }

  // Reject invalid arguments
  REQUIRE_THROWS_AS(pot.hessianVectorImpl(in, nullptr, hv.data()),
                    std::invalid_argument);
  REQUIRE_THROWS_AS(pot.hessianVectorImpl(in, v.data(), nullptr),
                    std::invalid_argument);
}

TEST_CASE("MetatomicPot analytic HVP matches FD under SO3 averaging and probe",
          "[metatomic][hvp][so3]") {
  TorchContextSnapshot snap;
  std::vector<double> pos(lj13_pos, lj13_pos + N_ATOMS * 3);
  std::vector<int> z(lj13_atmnrs, lj13_atmnrs + N_ATOMS);
  const double box[9] = {101.9424, 0.0, 0.0, 0.0, 103.1426,
                         0.0,      0.0, 0.0, 102.6055};
  const rgpot::ForceInput in{static_cast<size_t>(N_ATOMS), pos.data(), z.data(),
                             box};
  constexpr size_t dim = static_cast<size_t>(N_ATOMS) * 3;
  std::vector<double> v(dim);
  for (size_t i = 0; i < dim; ++i)
    v[i] = std::cos(0.91 * static_cast<double>(i + 1));

  for (const bool probe_scatter : {false, true}) {
    CAPTURE(probe_scatter);
    rgpot::MetatomicConfig cfg;
    cfg.model_path = "data/lj38/lennard-jones.pt";
    cfg.device = "cpu";
    cfg.length_unit = "angstrom";
    cfg.torch_determinism = rgpot::TorchDeterminismPolicy::Strict;
    cfg.n_symmetry_rotations = 4;
    cfg.random_rotation = true;
    cfg.so3_probe_scatter = probe_scatter;
    rgpot::MetatomicPot pot(cfg);

    std::vector<double> hv1(dim, 0.0), hv2(dim, 0.0);
    pot.hessianVectorImpl(in, v.data(), hv1.data());
    pot.hessianVectorImpl(in, v.data(), hv2.data());

    const double h = 1e-6;
    double vnorm = 0.0;
    for (double x : v)
      vnorm += x * x;
    vnorm = std::sqrt(vnorm);
    std::vector<double> p_plus(pos), p_minus(pos), f_plus(dim), f_minus(dim);
    for (size_t i = 0; i < dim; ++i) {
      p_plus[i] += h * v[i] / vnorm;
      p_minus[i] -= h * v[i] / vnorm;
    }
    rgpot::ForceOut out_p{f_plus.data(), 0.0, 0.0};
    rgpot::ForceOut out_m{f_minus.data(), 0.0, 0.0};
    pot.forceImpl({static_cast<size_t>(N_ATOMS), p_plus.data(), z.data(), box},
                  &out_p);
    pot.forceImpl({static_cast<size_t>(N_ATOMS), p_minus.data(), z.data(), box},
                  &out_m);

    double scale = 1.0;
    for (size_t i = 0; i < dim; ++i)
      scale = std::max(scale, std::abs(hv1[i]));
    for (size_t i = 0; i < dim; ++i) {
      const double fd = (f_minus[i] - f_plus[i]) * (vnorm / (2.0 * h));
      REQUIRE_THAT(hv1[i], WithinAbs(fd, 1e-5 * scale));
      REQUIRE_THAT(hv2[i], WithinAbs(hv1[i], 1e-10 * scale));
    }
  }
}
