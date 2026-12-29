// MIT License
// Copyright 2023--present rgpot developers
//
// The generic engine table (rgpot/engine/EngineTable.cc) over a stand-in
// backend: argument validation, the transform, batching, error text, identity
// queries, the optional hooks and the thread-safety policy. The engine is
// opened the way a host opens it: dlopen of RGPOT_ENGINE_STUB and dlsym of each
// symbol.

#include <array>
#include <atomic>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <dlfcn.h>
#include <fstream>
#include <string>
#include <thread>
#include <vector>

#include <catch2/catch_all.hpp>

#include "rgpot/engine/Sha256.hpp"
#include "rgpot/engine_c_abi.h"

namespace {

struct Stub {
  void *handle = nullptr;
  int (*abi_version)() = nullptr;
  const char *(*name)() = nullptr;
  const char *(*version)() = nullptr;
  RgpotEnginePot *(*create)(const void *, size_t, char *, size_t) = nullptr;
  void (*destroy)(RgpotEnginePot *) = nullptr;
  int (*force)(RgpotEnginePot *, long, const double *, const int *, double *,
               double *, double *, const double *,
               rgpot_engine_coord_transform, void *) = nullptr;
  int (*hvp)(RgpotEnginePot *, long, const double *, const int *,
             const double *, double *, const double *) = nullptr;
  int (*hessian)(RgpotEnginePot *, long, const double *, const int *, double *,
                 const double *) = nullptr;
  int (*force_batch)(RgpotEnginePot *, long, long, const double *, const int *,
                     double *, double *, double *, const double *,
                     rgpot_engine_coord_transform, void *) = nullptr;
  int (*taylor_jet)(RgpotEnginePot *, long, long, const double *, const int *,
                    const double *, long, double *,
                    RgpotEngineDerivativeReport *, const double *) = nullptr;
  RgpotEngineAbiStamp (*stamp)() = nullptr;
  int (*compatible)(const RgpotEngineAbiStamp *) = nullptr;
  int (*caps)(const RgpotEnginePot *, RgpotEngineCaps *) = nullptr;
  size_t (*last_error)(const RgpotEnginePot *, char *, size_t) = nullptr;
  size_t (*digest)(const RgpotEnginePot *, char *, size_t) = nullptr;
  int (*set_num_threads)(RgpotEnginePot *, int, int) = nullptr;
  int (*set_charge_spin)(RgpotEnginePot *, int, int) = nullptr;
  int (*set_periodic)(RgpotEnginePot *, const int *) = nullptr;
  int (*select_orbitals)(RgpotEnginePot *, long long) = nullptr;
  int (*copy_orbitals)(RgpotEnginePot *, long long, long long) = nullptr;
  long (*last_components)(const RgpotEnginePot *, RgpotEngineComponent *,
                          double *, long) = nullptr;
  size_t (*component_name)(const RgpotEnginePot *, long, char *,
                           size_t) = nullptr;
  long (*last_eval_flags)(const RgpotEnginePot *, uint64_t *, long) = nullptr;
  int (*set_scc_rescue)(RgpotEnginePot *, int) = nullptr;
  const char *(*source_revision)() = nullptr;
  long long (*orbital_key)() = nullptr;
  int (*max_concurrent)() = nullptr;
  void (*reset)() = nullptr;
  int (*charge)() = nullptr;
  int (*spin)() = nullptr;
  long long (*hessian_calls)() = nullptr;
  long long (*hvp_calls)() = nullptr;
};

template <typename Fn> Fn sym(void *h, const char *name) {
  auto fn = reinterpret_cast<Fn>(dlsym(h, name));
  REQUIRE(fn != nullptr);
  return fn;
}

Stub &stub() {
  static Stub s = [] {
    Stub out;
    const char *path = std::getenv("RGPOT_ENGINE_STUB");
    REQUIRE(path != nullptr);
    out.handle = dlopen(path, RTLD_NOW | RTLD_LOCAL);
    REQUIRE(out.handle != nullptr);
    auto h = out.handle;
    out.abi_version = sym<int (*)()>(h, "rgpot_engine_abi_version");
    out.name = sym<const char *(*)()>(h, "rgpot_engine_name");
    out.version = sym<const char *(*)()>(h, "rgpot_engine_version");
    out.create = sym<decltype(out.create)>(h, "rgpot_engine_create");
    out.destroy = sym<decltype(out.destroy)>(h, "rgpot_engine_destroy");
    out.force = sym<decltype(out.force)>(h, "rgpot_engine_force");
    out.hvp = sym<decltype(out.hvp)>(h, "rgpot_engine_hvp");
    out.hessian = sym<decltype(out.hessian)>(h, "rgpot_engine_hessian");
    out.force_batch = sym<decltype(out.force_batch)>(h, "rgpot_engine_force_batch");
    out.taylor_jet = sym<decltype(out.taylor_jet)>(h, "rgpot_engine_taylor_jet");
    out.stamp = sym<decltype(out.stamp)>(h, "rgpot_engine_abi_stamp");
    out.compatible =
        sym<decltype(out.compatible)>(h, "rgpot_engine_abi_compatible");
    out.caps = sym<decltype(out.caps)>(h, "rgpot_engine_caps");
    out.last_error = sym<decltype(out.last_error)>(h, "rgpot_engine_last_error");
    out.digest = sym<decltype(out.digest)>(h, "rgpot_engine_model_digest");
    out.set_num_threads =
        sym<decltype(out.set_num_threads)>(h, "rgpot_engine_set_num_threads");
    out.set_charge_spin =
        sym<decltype(out.set_charge_spin)>(h, "rgpot_engine_set_charge_spin");
    out.set_periodic =
        sym<decltype(out.set_periodic)>(h, "rgpot_engine_set_periodic");
    out.select_orbitals =
        sym<decltype(out.select_orbitals)>(h, "rgpot_engine_select_orbitals");
    out.copy_orbitals =
        sym<decltype(out.copy_orbitals)>(h, "rgpot_engine_copy_orbitals");
    out.last_components = sym<decltype(out.last_components)>(
        h, "rgpot_engine_last_components");
    out.component_name =
        sym<decltype(out.component_name)>(h, "rgpot_engine_component_name");
    out.last_eval_flags =
        sym<decltype(out.last_eval_flags)>(h, "rgpot_engine_last_eval_flags");
    out.set_scc_rescue =
        sym<decltype(out.set_scc_rescue)>(h, "rgpot_engine_set_scc_rescue");
    out.source_revision =
        sym<decltype(out.source_revision)>(h, "rgpot_engine_source_revision");
    out.orbital_key = sym<long long (*)()>(h, "stub_orbital_key");
    out.max_concurrent = sym<int (*)()>(h, "stub_max_concurrent");
    out.reset = sym<void (*)()>(h, "stub_reset");
    out.charge = sym<int (*)()>(h, "stub_charge");
    out.spin = sym<int (*)()>(h, "stub_spin");
    out.hessian_calls = sym<long long (*)()>(h, "stub_hessian_calls");
    out.hvp_calls = sym<long long (*)()>(h, "stub_hvp_calls");
    return out;
  }();
  return s;
}

/// A word-aligned configuration: reentrancy, hooks cleared, model named.
RgpotEnginePot *make(Stub &s, unsigned char reentrancy,
                     unsigned char no_hooks = 0, unsigned char model = 0,
                     unsigned char with_hvp = 1,
                     unsigned char partial_jet = 0) {
  alignas(8) unsigned char cfg[8] = {reentrancy, no_hooks, model, with_hvp,
                                     0, 0, partial_jet, 0};
  char err[256] = {0};
  RgpotEnginePot *pot = s.create(cfg, sizeof(cfg), err, sizeof(err));
  INFO(err);
  REQUIRE(pot != nullptr);
  return pot;
}

std::string error_of(Stub &s, const RgpotEnginePot *pot) {
  const size_t n = s.last_error(pot, nullptr, 0);
  std::string out(n + 1, '\0');
  s.last_error(pot, out.data(), out.size());
  out.resize(n);
  return out;
}

const std::vector<int> kZ = {1, 1};
const std::array<double, 9> kBox = {10, 0, 0, 0, 10, 0, 0, 0, 10};

/// Runs `threads` workers, each making `calls` force calls on `pots[w % n]`.
void hammer(Stub &s, const std::vector<RgpotEnginePot *> &pots, int threads,
            int calls) {
  std::vector<std::thread> workers;
  std::atomic<int> failures{0};
  for (int w = 0; w < threads; ++w) {
    workers.emplace_back([&, w] {
      const double pos[6] = {1, 2, 3, 4, 5, 6};
      double forces[6], energy = 0.0;
      for (int c = 0; c < calls; ++c) {
        if (s.force(pots[w % pots.size()], 2, pos, kZ.data(), forces, &energy,
                    nullptr, kBox.data(), nullptr, nullptr) != 0) {
          ++failures;
        }
      }
    });
  }
  for (auto &t : workers) {
    t.join();
  }
  REQUIRE(failures == 0);
}

constexpr unsigned char kDenseOnly = 1;
constexpr unsigned char kHvpOnly = 2;
constexpr unsigned char kDenseAndHvp = 3;
constexpr unsigned char kNoCurvature = 4;

/// The anharmonic stub backend with the curvature hooks `mode` names.
RgpotEnginePot *make_curved(Stub &s, unsigned char mode) {
  alignas(8) unsigned char cfg[8] = {1, 0, 0, 0, 0, 0, 0, mode};
  char err[256] = {0};
  RgpotEnginePot *pot = s.create(cfg, sizeof(cfg), err, sizeof(err));
  INFO(err);
  REQUIRE(pot != nullptr);
  return pot;
}

// Two atoms, Angstrom, away from the origin so the coupling term matters.
const std::array<double, 6> kCurvedPos = {0.3, -0.2, 0.5, -0.4, 0.1, 0.25};
constexpr std::size_t kCurvedDim = 6;

/// The Hessian of E = sum_k (1 + k/4) p_k^2 / 2 + 0.3 (sum_k p_k^2)^2 / 4,
/// worked out by hand rather than taken from the backend.
std::vector<double> curved_reference(const std::array<double, 6> &p) {
  constexpr double lambda = 0.3;
  double s = 0.0;
  for (double x : p) {
    s += x * x;
  }
  std::vector<double> h(kCurvedDim * kCurvedDim);
  for (std::size_t k = 0; k < kCurvedDim; ++k) {
    for (std::size_t l = 0; l < kCurvedDim; ++l) {
      const double diagonal =
          k == l ? 1.0 + 0.25 * static_cast<double>(k) + lambda * s : 0.0;
      h[k * kCurvedDim + l] = diagonal + 2.0 * lambda * p[k] * p[l];
    }
  }
  return h;
}

/// Checks a dense Hessian from the engine against the closed form and
/// against central differences of the engine's own forces.
void require_curved_hessian(Stub &s, RgpotEnginePot *pot,
                            const std::vector<double> &dense) {
  const std::vector<double> exact = curved_reference(kCurvedPos);
  for (std::size_t i = 0; i < dense.size(); ++i) {
    INFO("entry " << i);
    REQUIRE(dense[i] ==
            Catch::Approx(exact[i]).epsilon(1e-12).margin(1e-12));
  }
  const double h = 1.0e-5;
  for (std::size_t j = 0; j < kCurvedDim; ++j) {
    std::array<double, 6> plus = kCurvedPos, minus = kCurvedPos;
    plus[j] += h;
    minus[j] -= h;
    std::array<double, 6> f_plus{}, f_minus{};
    double energy = 0.0;
    REQUIRE(s.force(pot, 2, plus.data(), kZ.data(), f_plus.data(), &energy,
                    nullptr, kBox.data(), nullptr, nullptr) == 0);
    REQUIRE(s.force(pot, 2, minus.data(), kZ.data(), f_minus.data(), &energy,
                    nullptr, kBox.data(), nullptr, nullptr) == 0);
    for (std::size_t i = 0; i < kCurvedDim; ++i) {
      INFO("row " << i << " column " << j);
      const double numeric = -(f_plus[i] - f_minus[i]) / (2.0 * h);
      REQUIRE(dense[i * kCurvedDim + j] ==
              Catch::Approx(numeric).epsilon(1e-6).margin(1e-6));
    }
  }
}

std::vector<double> curved_hessian(Stub &s, RgpotEnginePot *pot) {
  std::vector<double> dense(kCurvedDim * kCurvedDim, -7.0);
  REQUIRE(s.hessian(pot, 2, kCurvedPos.data(), kZ.data(), dense.data(),
                    kBox.data()) == RGPOT_ENGINE_OK);
  REQUIRE(error_of(s, pot).empty());
  return dense;
}

RgpotEngineCaps caps_of(Stub &s, RgpotEnginePot *pot) {
  RgpotEngineCaps caps{};
  caps.size = sizeof(caps);
  REQUIRE(s.caps(pot, &caps) == 0);
  return caps;
}

} // namespace

TEST_CASE("the table identifies the engine", "[engine][adapter]") {
  Stub &s = stub();
  REQUIRE(s.abi_version() == RGPOT_ENGINE_ABI_VERSION);
  REQUIRE(std::string(s.name()) == "stub");
  const std::string version = s.version();
  REQUIRE(version.rfind("stub/", 0) == 0);
  REQUIRE(version.size() > 5);
  const RgpotEngineAbiStamp stamp = s.stamp();
  REQUIRE(stamp.abi_major == RGPOT_ENGINE_ABI_VERSION);
  REQUIRE(stamp.abi_minor == RGPOT_ENGINE_ABI_MINOR);
  REQUIRE(stamp.layout_revision == RGPOT_ENGINE_ABI_LAYOUT_REVISION);
  REQUIRE(RGPOT_ENGINE_ABI_MINOR >= 5);
}

TEST_CASE("the ABI check serves equal and older plugin minors",
          "[engine][adapter][abi]") {
  Stub &s = stub();
  const RgpotEngineAbiStamp plugin = s.stamp();
  RgpotEngineAbiStamp host = plugin;
  REQUIRE(s.compatible(&host) == 1);

  // The fixed plugin is one minor older than this host.
  ++host.abi_minor;
  REQUIRE(s.compatible(&host) == 1);

  // The fixed plugin is one minor newer than this host.
  host = plugin;
  --host.abi_minor;
  REQUIRE(s.compatible(&host) == 0);
}

TEST_CASE("create refuses a missing or ragged configuration",
          "[engine][adapter]") {
  Stub &s = stub();
  char err[256] = {0};
  REQUIRE(s.create(nullptr, 0, err, sizeof(err)) == nullptr);
  REQUIRE(std::string(err).find("params message") != std::string::npos);
  unsigned char ragged[7] = {0};
  std::memset(err, 0, sizeof(err));
  REQUIRE(s.create(ragged, sizeof(ragged), err, sizeof(err)) == nullptr);
  REQUIRE(!std::string(err).empty());
}

TEST_CASE("force returns the backend result and leaves the caller's buffers",
          "[engine][adapter]") {
  Stub &s = stub();
  RgpotEnginePot *pot = make(s, 0);
  const double pos[6] = {1, 2, 3, 4, 5, 6};
  double forces[6] = {0}, energy = 0.0, variance = 0.0;
  REQUIRE(s.force(pot, 2, pos, kZ.data(), forces, &energy, &variance,
                  kBox.data(), nullptr, nullptr) == 0);
  REQUIRE(energy == Catch::Approx(0.5 * (1 + 4 + 9 + 16 + 25 + 36)));
  REQUIRE(variance == 0.25);
  for (int k = 0; k < 6; ++k) {
    REQUIRE(forces[k] == -pos[k]);
  }

  // The transform edits a scratch copy: the energy follows it, the caller's
  // positions do not change.
  auto shift = [](void *, long n, double *p, double *) {
    for (long k = 0; k < 3 * n; ++k) {
      p[k] += 1.0;
    }
    return 0;
  };
  REQUIRE(s.force(pot, 2, pos, kZ.data(), forces, &energy, nullptr,
                  kBox.data(), shift, nullptr) == 0);
  REQUIRE(energy == Catch::Approx(0.5 * (4 + 9 + 16 + 25 + 36 + 49)));
  REQUIRE(pos[0] == 1.0);

  auto reject = [](void *, long, double *, double *) { return 9; };
  REQUIRE(s.force(pot, 2, pos, kZ.data(), forces, &energy, nullptr,
                  kBox.data(), reject, nullptr) == 9);
  REQUIRE(error_of(s, pot).find("9") != std::string::npos);

  REQUIRE(s.force(pot, 0, pos, kZ.data(), forces, &energy, nullptr, kBox.data(),
                  nullptr, nullptr) == 1);
  REQUIRE(error_of(s, pot).find("invalid argument") != std::string::npos);
  REQUIRE(s.force(pot, 2, pos, kZ.data(), forces, &energy, nullptr, kBox.data(),
                  nullptr, nullptr) == 0);
  REQUIRE(error_of(s, pot).empty());
  s.destroy(pot);
}

TEST_CASE("force_batch evaluates strided systems", "[engine][adapter]") {
  Stub &s = stub();
  RgpotEnginePot *pot = make(s, 0);
  const double pos[12] = {1, 0, 0, 0, 1, 0, 2, 0, 0, 0, 2, 0};
  std::vector<double> boxes;
  for (int i = 0; i < 2; ++i) {
    boxes.insert(boxes.end(), kBox.begin(), kBox.end());
  }
  double forces[12] = {0}, energies[2] = {0}, variances[2] = {0};
  REQUIRE(s.force_batch(pot, 2, 2, pos, kZ.data(), forces, energies, variances,
                        boxes.data(), nullptr, nullptr) == 0);
  REQUIRE(energies[0] == Catch::Approx(1.0));
  REQUIRE(energies[1] == Catch::Approx(4.0));
  REQUIRE(forces[6] == -2.0);
  REQUIRE(variances[1] == 0.25);
  s.destroy(pot);
}

TEST_CASE("analytic HVP passes through the engine ABI", "[engine][adapter]") {
  Stub &s = stub();
  RgpotEnginePot *pot = make(s, 0);
  const double pos[6] = {1, 2, 3, 4, 5, 6};
  const double direction[6] = {0.2, -0.3, 0.4, 0.1, -0.5, 0.7};
  double product[6] = {};
  REQUIRE(s.hvp(pot, 2, pos, kZ.data(), direction, product, kBox.data()) ==
          RGPOT_ENGINE_OK);
  for (std::size_t i = 0; i < std::size(direction); ++i)
    REQUIRE(product[i] == Catch::Approx(direction[i]));
  RgpotEngineCaps caps{};
  caps.size = sizeof(caps);
  REQUIRE(s.caps(pot, &caps) == 0);
  REQUIRE(caps.analytic_hvp == 1);
  s.destroy(pot);
}

TEST_CASE("analytic HVP rejects overlapping direction and output buffers",
          "[engine][adapter]") {
  Stub &s = stub();
  RgpotEnginePot *pot = make(s, 0);
  const double pos[6] = {1, 2, 3, 4, 5, 6};
  const std::array<double, 7> initial = {0.2, -0.3, 0.4, 0.1, -0.5, 0.7, 0.9};
  std::array<double, 7> buf = initial;

  REQUIRE(s.hvp(pot, 2, pos, kZ.data(), buf.data(), buf.data(), kBox.data()) ==
          RGPOT_ENGINE_ERR_INVALID);
  REQUIRE(error_of(s, pot).find("overlap") != std::string::npos);
  REQUIRE(buf == initial);

  REQUIRE(s.hvp(pot, 2, pos, kZ.data(), buf.data(), buf.data() + 1,
                kBox.data()) == RGPOT_ENGINE_ERR_INVALID);
  REQUIRE(buf == initial);

  REQUIRE(s.hvp(pot, 2, pos, kZ.data(), buf.data() + 1, buf.data(),
                kBox.data()) == RGPOT_ENGINE_ERR_INVALID);
  REQUIRE(buf == initial);

  REQUIRE(s.hvp(pot, 2, pos, kZ.data(), buf.data(),
                const_cast<double *>(pos), kBox.data()) ==
          RGPOT_ENGINE_ERR_INVALID);
  REQUIRE(s.hvp(pot, 2, pos, kZ.data(), buf.data(),
                const_cast<double *>(kBox.data()),
                kBox.data()) == RGPOT_ENGINE_ERR_INVALID);
  REQUIRE(buf == initial);
  s.destroy(pot);
}

TEST_CASE("analytic HVP accepts adjacent buffers", "[engine][adapter]") {
  Stub &s = stub();
  RgpotEnginePot *pot = make(s, 0);
  const double pos[6] = {1, 2, 3, 4, 5, 6};
  std::array<double, 12> buffers = {0.2, -0.3, 0.4, 0.1, -0.5, 0.7};
  REQUIRE(s.hvp(pot, 2, pos, kZ.data(), buffers.data(), buffers.data() + 6,
                kBox.data()) == RGPOT_ENGINE_OK);
  s.destroy(pot);
}

TEST_CASE("analytic HVP is capability-gated", "[engine][adapter]") {
  Stub &s = stub();
  RgpotEnginePot *pot = make(s, 0, 0, 0, 0);
  RgpotEngineCaps caps{};
  caps.size = sizeof(caps);
  REQUIRE(s.caps(pot, &caps) == RGPOT_ENGINE_OK);
  REQUIRE(caps.analytic_hvp == 0);
  const double pos[6] = {1, 2, 3, 4, 5, 6};
  const double direction[6] = {0.2, -0.3, 0.4, 0.1, -0.5, 0.7};
  double product[6] = {};
  REQUIRE(s.hvp(pot, 2, pos, kZ.data(), direction, product, kBox.data()) ==
          RGPOT_ENGINE_ERR_UNSUPPORTED);
  REQUIRE(error_of(s, pot).find("analytic Hessian-vector") !=
          std::string::npos);
  s.destroy(pot);
}

TEST_CASE("a dense-only backend serves the Hessian from its dense hook",
          "[engine][adapter][hessian]") {
  Stub &s = stub();
  RgpotEnginePot *pot = make_curved(s, kDenseOnly);
  const RgpotEngineCaps caps = caps_of(s, pot);
  REQUIRE(caps.analytic_hessian == 1);
  REQUIRE(caps.analytic_hvp == 0);

  s.reset();
  const std::vector<double> dense = curved_hessian(s, pot);
  REQUIRE(s.hessian_calls() == 1);
  REQUIRE(s.hvp_calls() == 0);
  require_curved_hessian(s, pot, dense);

  const double direction[6] = {0.2, -0.3, 0.4, 0.1, -0.5, 0.7};
  double product[6] = {};
  REQUIRE(s.hvp(pot, 2, kCurvedPos.data(), kZ.data(), direction, product,
                kBox.data()) == RGPOT_ENGINE_ERR_UNSUPPORTED);
  REQUIRE(s.hvp_calls() == 0);
  s.destroy(pot);
}

TEST_CASE("an HVP-only backend serves the Hessian column by column",
          "[engine][adapter][hessian]") {
  Stub &s = stub();
  RgpotEnginePot *pot = make_curved(s, kHvpOnly);
  const RgpotEngineCaps caps = caps_of(s, pot);
  REQUIRE(caps.analytic_hessian == 0);
  REQUIRE(caps.analytic_hvp == 1);

  s.reset();
  const std::vector<double> dense = curved_hessian(s, pot);
  REQUIRE(s.hessian_calls() == 0);
  REQUIRE(s.hvp_calls() == static_cast<long long>(kCurvedDim));
  require_curved_hessian(s, pot, dense);
  s.destroy(pot);
}

TEST_CASE("a backend with both hooks serves the Hessian from the dense one",
          "[engine][adapter][hessian]") {
  Stub &s = stub();
  RgpotEnginePot *pot = make_curved(s, kDenseAndHvp);
  const RgpotEngineCaps caps = caps_of(s, pot);
  REQUIRE(caps.analytic_hessian == 1);
  REQUIRE(caps.analytic_hvp == 1);

  s.reset();
  const std::vector<double> dense = curved_hessian(s, pot);
  REQUIRE(s.hessian_calls() == 1);
  REQUIRE(s.hvp_calls() == 0);
  require_curved_hessian(s, pot, dense);

  // The two hooks are separate code; the product must match H v.
  const double direction[6] = {0.2, -0.3, 0.4, 0.1, -0.5, 0.7};
  double product[6] = {};
  REQUIRE(s.hvp(pot, 2, kCurvedPos.data(), kZ.data(), direction, product,
                kBox.data()) == RGPOT_ENGINE_OK);
  REQUIRE(s.hvp_calls() == 1);
  for (std::size_t i = 0; i < kCurvedDim; ++i) {
    double expected = 0.0;
    for (std::size_t j = 0; j < kCurvedDim; ++j) {
      expected += dense[i * kCurvedDim + j] * direction[j];
    }
    REQUIRE(product[i] == Catch::Approx(expected).epsilon(1e-12).margin(1e-12));
  }
  s.destroy(pot);
}

TEST_CASE("a backend with neither curvature hook refuses the Hessian",
          "[engine][adapter][hessian]") {
  Stub &s = stub();
  RgpotEnginePot *pot = make_curved(s, kNoCurvature);
  const RgpotEngineCaps caps = caps_of(s, pot);
  REQUIRE(caps.analytic_hessian == 0);
  REQUIRE(caps.analytic_hvp == 0);

  s.reset();
  std::vector<double> dense(kCurvedDim * kCurvedDim, -7.0);
  REQUIRE(s.hessian(pot, 2, kCurvedPos.data(), kZ.data(), dense.data(),
                    kBox.data()) == RGPOT_ENGINE_ERR_UNSUPPORTED);
  const std::string reason = error_of(s, pot);
  REQUIRE(reason.find("no analytic Hessian") != std::string::npos);
  REQUIRE(reason.find("Hessian-vector product") != std::string::npos);
  REQUIRE(dense == std::vector<double>(kCurvedDim * kCurvedDim, -7.0));
  REQUIRE(s.hessian_calls() == 0);
  REQUIRE(s.hvp_calls() == 0);
  s.destroy(pot);
}

TEST_CASE("the capabilities come from the backend", "[engine][adapter]") {
  Stub &s = stub();
  for (unsigned char r = 0; r < 3; ++r) {
    RgpotEnginePot *pot = make(s, r);
    RgpotEngineCaps caps;
    caps.size = sizeof(caps);
    REQUIRE(s.caps(pot, &caps) == 0);
    REQUIRE(caps.reentrancy == r);
    REQUIRE(caps.per_image_instances == 1);
    REQUIRE(caps.orbital_selection == 1);
    REQUIRE(caps.orbital_copy == 1);
    s.destroy(pot);
  }
}

TEST_CASE("the model digest is the SHA-256 of the model file",
          "[engine][adapter]") {
  Stub &s = stub();
  const std::string path = std::string(std::getenv("RGPOT_ENGINE_STUB_MODEL"));
  {
    std::ofstream out(path, std::ios::binary);
    out << "abc";
  }
  RgpotEnginePot *pot = make(s, 0, 0, 1);
  char buf[65] = {0};
  REQUIRE(s.digest(pot, buf, sizeof(buf)) == 64);
  REQUIRE(std::string(buf) ==
          "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad");
  char small[9];
  REQUIRE(s.digest(pot, small, sizeof(small)) == 64);
  REQUIRE(std::strlen(small) == 8);
  // The digest is computed once: a later change of the file does not move it.
  {
    std::ofstream out(path, std::ios::binary);
    out << "different";
  }
  REQUIRE(s.digest(pot, buf, sizeof(buf)) == 64);
  REQUIRE(std::string(buf).rfind("ba7816bf", 0) == 0);
  s.destroy(pot);

  RgpotEnginePot *none = make(s, 0, 0, 0);
  REQUIRE(s.digest(none, buf, sizeof(buf)) == 0);
  REQUIRE(buf[0] == '\0');
  s.destroy(none);
  std::remove(path.c_str());
  RgpotEnginePot *gone = make(s, 0, 0, 1);
  REQUIRE(s.digest(gone, buf, sizeof(buf)) == 0);
  s.destroy(gone);
}

TEST_CASE("charge, spin and thread settings reach the backend",
          "[engine][adapter]") {
  Stub &s = stub();
  s.reset();
  RgpotEnginePot *pot = make(s, 0);
  REQUIRE(s.set_charge_spin(pot, -1, 2) == 0);
  REQUIRE(s.charge() == -1);
  REQUIRE(s.spin() == 2);
  REQUIRE(s.set_charge_spin(pot, 0, -1) == 1);
  REQUIRE(s.set_charge_spin(pot, 0, 0) == 0);
  REQUIRE(s.charge() == 0);
  REQUIRE(s.spin() == 0);
  REQUIRE(s.set_charge_spin(pot, -1, 2) == 0);
  REQUIRE(s.set_charge_spin(pot, 99, 1) == 3);
  REQUIRE(error_of(s, pot).find("refused") != std::string::npos);
  REQUIRE(s.charge() == -1);
  REQUIRE(s.set_charge_spin(pot, 0, 101) == 3);
  REQUIRE(error_of(s, pot).find("refused") != std::string::npos);
  REQUIRE(s.spin() == 2);
  REQUIRE(s.set_num_threads(pot, 2, 1) == 0);
  REQUIRE(s.set_num_threads(pot, 2, 99) == 2);
  REQUIRE(error_of(s, pot).find("refused") != std::string::npos);
  s.destroy(pot);

  RgpotEnginePot *bare = make(s, 0, 1);
  REQUIRE(s.set_charge_spin(bare, 0, 1) == 3);
  REQUIRE(s.set_num_threads(bare, 1, 1) == 3);
  REQUIRE(!error_of(s, bare).empty());
  REQUIRE(s.select_orbitals(bare, 1) == 3);
  REQUIRE(error_of(s, bare) == "backend has no orbital selection");
  const std::array<int, 3> slab = {1, 1, 0};
  const std::array<int, 3> all = {1, 1, 1};
  REQUIRE(s.set_periodic(bare, slab.data()) == 3);
  REQUIRE(error_of(s, bare) == "backend cannot leave a cell direction open");
  REQUIRE(s.set_periodic(bare, all.data()) == 0);
  REQUIRE(s.copy_orbitals(bare, 1, 2) == 3);
  REQUIRE(error_of(s, bare) == "backend has no orbital copy");
  s.destroy(bare);
}

std::vector<uint64_t> flags_of(Stub &s, const RgpotEnginePot *pot) {
  const long n = s.last_eval_flags(pot, nullptr, 0);
  REQUIRE(n >= 0);
  std::vector<uint64_t> out(static_cast<size_t>(n), ~uint64_t{0});
  REQUIRE(s.last_eval_flags(pot, out.data(), n) == n);
  return out;
}

TEST_CASE("a rescued SCC is flagged per system and fails with the rescue off",
          "[engine][adapter][scc]") {
  Stub &s = stub();
  RgpotEnginePot *pot = make(s, 0);
  REQUIRE(s.last_eval_flags(nullptr, nullptr, 0) == -1);
  REQUIRE(flags_of(s, pot).empty());

  const double pos[6] = {1, 0, 0, 0, 1, 0};
  const std::vector<int> hard = {1000, 1};
  double forces[6], energy = 0.0;
  REQUIRE(s.force(pot, 2, pos, kZ.data(), forces, &energy, nullptr, kBox.data(),
                  nullptr, nullptr) == 0);
  REQUIRE(flags_of(s, pot) == std::vector<uint64_t>{0});
  REQUIRE(s.force(pot, 2, pos, hard.data(), forces, &energy, nullptr,
                  kBox.data(), nullptr, nullptr) == 0);
  REQUIRE(flags_of(s, pot) ==
          std::vector<uint64_t>{RGPOT_ENGINE_EVAL_SCC_RESCUED});

  // A batch reads the flags of each system: the second one alone needs it.
  const double two[12] = {1, 0, 0, 0, 1, 0, 2, 0, 0, 0, 2, 0};
  std::vector<double> boxes;
  for (int i = 0; i < 2; ++i) {
    boxes.insert(boxes.end(), kBox.begin(), kBox.end());
  }
  double bforces[12], energies[2];
  REQUIRE(s.force_batch(pot, 2, 2, two, hard.data(), bforces, energies, nullptr,
                        boxes.data(), nullptr, nullptr) == 0);
  REQUIRE(flags_of(s, pot) ==
          std::vector<uint64_t>{RGPOT_ENGINE_EVAL_SCC_RESCUED,
                                RGPOT_ENGINE_EVAL_SCC_RESCUED});
  REQUIRE(energies[1] == Catch::Approx(4.0));

  // A capacity smaller than the count copies a prefix and returns the total.
  uint64_t first = 7;
  REQUIRE(s.last_eval_flags(pot, &first, 1) == 2);
  REQUIRE(first == RGPOT_ENGINE_EVAL_SCC_RESCUED);

  REQUIRE(s.set_scc_rescue(pot, 0) == 0);
  REQUIRE(s.force(pot, 2, pos, hard.data(), forces, &energy, nullptr,
                  kBox.data(), nullptr, nullptr) == 2);
  REQUIRE(error_of(s, pot).find("SCC rescue disabled") != std::string::npos);
  REQUIRE(flags_of(s, pot).empty());
  REQUIRE(s.force_batch(pot, 2, 2, two, hard.data(), bforces, energies, nullptr,
                        boxes.data(), nullptr, nullptr) == 2);
  REQUIRE(flags_of(s, pot).empty());
  REQUIRE(s.force(pot, 2, pos, kZ.data(), forces, &energy, nullptr, kBox.data(),
                  nullptr, nullptr) == 0);
  REQUIRE(flags_of(s, pot) == std::vector<uint64_t>{0});

  REQUIRE(s.set_scc_rescue(pot, 1) == 0);
  REQUIRE(s.force(pot, 2, pos, hard.data(), forces, &energy, nullptr,
                  kBox.data(), nullptr, nullptr) == 0);
  REQUIRE(flags_of(s, pot) ==
          std::vector<uint64_t>{RGPOT_ENGINE_EVAL_SCC_RESCUED});
  REQUIRE(s.set_scc_rescue(nullptr, 0) == 1);
  s.destroy(pot);
}

TEST_CASE("a backend without the SCC hooks reports no flags",
          "[engine][adapter][scc]") {
  Stub &s = stub();
  RgpotEnginePot *bare = make(s, 0, 1);
  REQUIRE(s.set_scc_rescue(bare, 0) == 3);
  REQUIRE(error_of(s, bare) == "backend has no SCC rescue to switch");
  const double pos[6] = {1, 0, 0, 0, 1, 0};
  const std::vector<int> hard = {1000, 1};
  double forces[6], energy = 0.0;
  REQUIRE(s.force(bare, 2, pos, hard.data(), forces, &energy, nullptr,
                  kBox.data(), nullptr, nullptr) == 0);
  REQUIRE(flags_of(s, bare) == std::vector<uint64_t>{0});
  s.destroy(bare);
  REQUIRE(s.source_revision() != nullptr);
}

TEST_CASE("an orbital key reaches the backend that keeps one per call",
          "[engine][adapter]") {
  Stub &s = stub();
  RgpotEnginePot *pot = make(s, 0);
  REQUIRE(s.select_orbitals(pot, 17) == 0);
  REQUIRE(s.orbital_key() == 17);
  REQUIRE(s.select_orbitals(pot, -1) == 3);
  REQUIRE(error_of(s, pot).find("refused") != std::string::npos);
  REQUIRE(s.orbital_key() == 17);
  s.destroy(pot);

  RgpotEnginePot *bare = make(s, 0, 1);
  REQUIRE(s.select_orbitals(bare, 4) == 3);
  REQUIRE(error_of(s, bare) == "backend has no orbital selection");
  s.destroy(bare);
}

TEST_CASE("orbital hooks report success and adapter errors",
          "[engine][adapter]") {
  Stub &s = stub();
  RgpotEnginePot *pot = make(s, 0);

  REQUIRE(s.select_orbitals(pot, 7) == 0);
  REQUIRE(s.orbital_key() == 7);
  REQUIRE(s.copy_orbitals(pot, 7, 8) == 0);
  REQUIRE(s.select_orbitals(nullptr, 7) == 1);
  REQUIRE(s.copy_orbitals(nullptr, 7, 8) == 1);

  REQUIRE(s.select_orbitals(pot, -1) == 3);
  REQUIRE(error_of(s, pot).find("refused") != std::string::npos);
  REQUIRE(s.orbital_key() == 7);
  REQUIRE(s.copy_orbitals(pot, -1, 8) == 3);
  REQUIRE(error_of(s, pot).find("refused") != std::string::npos);

  REQUIRE(s.select_orbitals(pot, -2) == 2);
  REQUIRE(error_of(s, pot).find("failed") != std::string::npos);
  REQUIRE(s.select_orbitals(pot, 7) == 0);
  REQUIRE(error_of(s, pot).empty());
  REQUIRE(s.copy_orbitals(pot, 7, -2) == 2);
  REQUIRE(error_of(s, pot).find("failed") != std::string::npos);
  REQUIRE(s.copy_orbitals(pot, 7, 8) == 0);
  REQUIRE(error_of(s, pot).empty());
  s.destroy(pot);
}

TEST_CASE("a backend that is not a sum has no components",
          "[engine][adapter]") {
  Stub &s = stub();
  RgpotEnginePot *pot = make(s, 0);
  const double pos[6] = {1, 2, 3, 4, 5, 6};
  double forces[6], energy = 0.0;
  REQUIRE(s.force(pot, 2, pos, kZ.data(), forces, &energy, nullptr,
                  kBox.data(), nullptr, nullptr) == 0);
  RgpotEngineComponent rec[2];
  double term_forces[12];
  REQUIRE(s.last_components(pot, nullptr, nullptr, 0) == 0);
  REQUIRE(s.last_components(pot, rec, term_forces, 2) == 0);
  REQUIRE(s.last_components(nullptr, rec, term_forces, 2) == -1);
  char name[8] = {'x', 0};
  REQUIRE(s.component_name(pot, 0, name, sizeof(name)) == 0);
  REQUIRE(name[0] == '\0');
  REQUIRE(s.component_name(nullptr, 0, name, sizeof(name)) == 0);
  s.destroy(pot);
}

TEST_CASE("a shared instance runs calls concurrently",
          "[engine][adapter][threads]") {
  Stub &s = stub();
  s.reset();
  RgpotEnginePot *pot = make(s, 0);
  hammer(s, {pot}, 8, 8);
  REQUIRE(s.max_concurrent() > 1);
  s.destroy(pot);
}

TEST_CASE("a per-instance backend admits one call per handle",
          "[engine][adapter][threads]") {
  Stub &s = stub();
  s.reset();
  RgpotEnginePot *pot = make(s, 1);
  hammer(s, {pot}, 8, 8);
  REQUIRE(s.max_concurrent() == 1);

  // Separate handles do not wait for each other.
  s.reset();
  RgpotEnginePot *other = make(s, 1);
  hammer(s, {pot, other}, 8, 8);
  REQUIRE(s.max_concurrent() > 1);
  s.destroy(pot);
  s.destroy(other);
}

TEST_CASE("a process-serial backend admits one call across handles",
          "[engine][adapter][threads]") {
  Stub &s = stub();
  s.reset();
  RgpotEnginePot *a = make(s, 2);
  RgpotEnginePot *b = make(s, 2);
  hammer(s, {a, b}, 8, 8);
  REQUIRE(s.max_concurrent() == 1);
  s.destroy(a);
  s.destroy(b);
}

TEST_CASE("SHA-256 matches the published vectors", "[engine][sha256]") {
  using rgpot::engine::Sha256;
  Sha256 h;
  REQUIRE(h.hex_digest() ==
          "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855");
  h.update("abc", 3);
  REQUIRE(h.hex_digest() ==
          "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad");
  const std::string two_blocks =
      "abcdbcdecdefdefgefghfghighijhijkijkljklmklmnlmnomnopnopq";
  h.update(two_blocks.data(), two_blocks.size());
  REQUIRE(h.hex_digest() ==
          "248d6a61d20638b8e5c026930c3e6039a33ce45964ff2167f6ecedd419db06c1");
  // A million 'a' in uneven pieces.
  const std::string chunk(1000, 'a');
  for (int i = 0; i < 1000; ++i) {
    h.update(chunk.data(), (i % 2 == 0) ? 1000 : 999);
    if (i % 2 == 1) {
      h.update("a", 1);
    }
  }
  REQUIRE(h.hex_digest() ==
          "cdc76e5c9914fb9281a1c7e284d73e67f1809a48a497200e046d39ccc7112cd0");
  REQUIRE(Sha256::of_file("/nonexistent/file").empty());
}

TEST_CASE("a failed jet leaves the caller buffers byte-identical",
          "[engine][adapter][jet]") {
  Stub &s = stub();
  RgpotEnginePot *pot = make(s, 1, 0, 0, 0, 1);
  RgpotEngineCaps caps{};
  caps.size = sizeof(caps);
  REQUIRE(s.caps(pot, &caps) == 0);
  REQUIRE(caps.jet_order == 3);

  const double positions[3] = {1.0, 2.0, 3.0};
  const int z[1] = {1};
  const double direction[3] = {0.2, -0.3, 0.4};
  const double box[9] = {10, 0, 0, 0, 10, 0, 0, 0, 10};
  // Order 2, one atom: 2 * 3 doubles. The backend writes every entry, then
  // throws. The caller's jet and report must still match the bytes they had.
  std::array<double, 6> jet{};
  std::memset(jet.data(), 0xA5, sizeof(jet));
  std::array<unsigned char, sizeof(jet)> jet_before{};
  std::memcpy(jet_before.data(), jet.data(), sizeof(jet));
  RgpotEngineDerivativeReport report{};
  report.tracked = 4;
  report.operations = 11;
  report.scale = -2.5;
  std::array<unsigned char, sizeof(report)> report_before{};
  std::memcpy(report_before.data(), &report, sizeof(report));

  REQUIRE(s.taylor_jet(pot, 1, 1, positions, z, direction, 2, jet.data(),
                       &report, box) == RGPOT_ENGINE_ERR_EVAL);
  REQUIRE(std::memcmp(jet.data(), jet_before.data(), sizeof(jet)) == 0);
  REQUIRE(std::memcmp(&report, report_before.data(), sizeof(report)) == 0);
  REQUIRE(error_of(s, pot).find("after writing") != std::string::npos);
  s.destroy(pot);
}
