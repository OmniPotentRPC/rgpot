// MIT License
// Copyright 2023--present rgpot developers
//
// The generic engine table of each backend library this build produces:
// classical (lj, ljcluster, morse, zbl and the Fortran potentials), gpr_model,
// metatomic, mopac, nwchem, skala, xtb and dxtb. Each library is opened the way a
// host opens it: dlopen of the path in RGPOT_ENGINE_<NAME> and dlsym of each
// symbol. RGPOT_ENGINE_EXPECT lists the engines the build made; one of them
// without a path fails the test instead of skipping it. The metatomic cases
// load the models in MTA_<NAME>_PT, which
// scripts/export_tiny_metatomic_model.py writes, and the gpr_model cases load
// the stand-in for libgpridge in RGPOT_GPRIDGE_FAKE.

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <dlfcn.h>
#include <filesystem>
#include <functional>
#include <limits>
#include <memory>
#include <sstream>
#include <string>
#include <thread>
#include <tuple>
#include <utility>
#include <vector>

#ifndef _WIN32
// macOS unistd.h declares mkdtemp only at __DARWIN_C_LEVEL >= __DARWIN_C_FULL.
#include <stdlib.h>
#include <unistd.h>
#endif

#include <capnp/message.h>
#include <capnp/serialize.h>
#include <catch2/catch_all.hpp>

#include "rgpot/GPRPot/GPRPot.hpp"
#include "rgpot/LennardJones/LJClusterPot.hpp"
#include "rgpot/LennardJones/LJPot.hpp"
#include "rgpot/Morse/MorsePot.hpp"
#include "rgpot/Models/ModelPots.hpp"
#include "rgpot/QSC/QSCPot.hpp"
#include "rgpot/ZBL/ZBLPot.hpp"
#ifdef RGPOT_HAS_WATER
#include "rgpot/Water/WaterPots.hpp"
#endif
#include "rgpot/engine/Sha256.hpp"
#include "rgpot/engine_c_abi.h"
#include "TestTempDir.hpp"
#include "gpr_posterior.hpp"
#include "gpr_test_support.hpp"
#ifdef RGPOT_HAS_CBE
#include "fixtures/cbe_engine_goldens.hpp"
#endif
#include "rgpot/rpc/Potentials.capnp.h"
#include "rgpot/types/AtomMatrix.hpp"
#include "rgpot/units.hpp"

namespace {

struct Engine {
  void *handle = nullptr;
  int (*abi_version)() = nullptr;
  const char *(*name)() = nullptr;
  const char *(*version)() = nullptr;
  RgpotEnginePot *(*create)(const void *, size_t, char *, size_t) = nullptr;
  void (*destroy)(RgpotEnginePot *) = nullptr;
  int (*force)(RgpotEnginePot *, long, const double *, const int *, double *,
               double *, double *, const double *, rgpot_engine_coord_transform,
               void *) = nullptr;
  int (*hvp)(RgpotEnginePot *, long, const double *, const int *,
             const double *, double *, const double *) = nullptr;
  int (*hessian)(RgpotEnginePot *, long, const double *, const int *, double *,
                 const double *) = nullptr;
  int (*force_batch)(RgpotEnginePot *, long, long, const double *, const int *,
                     double *, double *, double *, const double *,
                     rgpot_engine_coord_transform, void *) = nullptr;
  RgpotEngineAbiStamp (*stamp)() = nullptr;
  int (*caps)(const RgpotEnginePot *, RgpotEngineCaps *) = nullptr;
  int (*taylor_jet)(RgpotEnginePot *, long, long, const double *, const int *,
                    const double *, long, double *,
                    RgpotEngineDerivativeReport *, const double *) = nullptr;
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
};

template <typename Fn> Fn sym(void *h, const char *name) {
  auto fn = reinterpret_cast<Fn>(dlsym(h, name));
  INFO(name);
  REQUIRE(fn != nullptr);
  return fn;
}

/// Opens the engine named `key` ("CLASSICAL"), or reports that the build has
/// none. A listed engine without a path fails.
bool open_engine(const std::string &key, Engine &out) {
  const char *path = std::getenv(("RGPOT_ENGINE_" + key).c_str());
  const char *expect = std::getenv("RGPOT_ENGINE_EXPECT");
  std::stringstream expected(expect ? expect : "");
  bool listed = false;
  for (std::string token; std::getline(expected, token, ',');) {
    listed = listed || token == key;
  }
  if (path == nullptr) {
    INFO(key << " is listed in RGPOT_ENGINE_EXPECT but has no path");
    REQUIRE(!listed);
    return false;
  }
  out.handle = dlopen(path, RTLD_NOW | RTLD_LOCAL);
  // dlerror() is null after a success, and streaming a null char pointer
  // crashes libc++.
  const char *load_error = out.handle ? nullptr : dlerror();
  const std::string load_message = load_error ? load_error : "";
  INFO(load_message);
  REQUIRE(out.handle != nullptr);
  auto h = out.handle;
  out.abi_version = sym<int (*)()>(h, "rgpot_engine_abi_version");
  out.name = sym<const char *(*)()>(h, "rgpot_engine_name");
  out.version = sym<const char *(*)()>(h, "rgpot_engine_version");
  out.create = sym<decltype(out.create)>(h, "rgpot_engine_create");
  out.destroy = sym<decltype(out.destroy)>(h, "rgpot_engine_destroy");
  out.force = sym<decltype(out.force)>(h, "rgpot_engine_force");
  out.hvp = sym<decltype(out.hvp)>(h, "rgpot_engine_hvp");
  out.taylor_jet = sym<decltype(out.taylor_jet)>(h, "rgpot_engine_taylor_jet");
  out.force_batch = sym<decltype(out.force_batch)>(h, "rgpot_engine_force_batch");
  out.stamp = sym<decltype(out.stamp)>(h, "rgpot_engine_abi_stamp");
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
  // Minor 5 and minor 6 symbols are optional: a host finds them with dlsym.
  out.hessian = reinterpret_cast<decltype(out.hessian)>(
      dlsym(h, "rgpot_engine_hessian"));
  out.last_components = reinterpret_cast<decltype(out.last_components)>(
      dlsym(h, "rgpot_engine_last_components"));
  out.component_name = reinterpret_cast<decltype(out.component_name)>(
      dlsym(h, "rgpot_engine_component_name"));
  return true;
}

kj::Array<capnp::word> builtin_params(const std::string &name) {
  capnp::MallocMessageBuilder msg;
  auto p = msg.initRoot<::BuiltinParams>();
  p.setName(name);
  return capnp::messageToFlatArray(msg);
}

kj::Array<capnp::word> xtb_params(const std::string &method,
                                  const std::string &name = "xtb") {
  capnp::MallocMessageBuilder msg;
  auto p = msg.initRoot<::BuiltinParams>();
  p.setName(name);
  auto x = p.initConfig().initXtb();
  x.setMethod(method);
  x.setAccuracy(0.1);
  x.setElectronicTemperature(100.0);
  x.setMaxIterations(300);
  return capnp::messageToFlatArray(msg);
}

kj::Array<capnp::word> xtb_hard_scc_params() {
  capnp::MallocMessageBuilder msg;
  auto p = msg.initRoot<::BuiltinParams>();
  p.setName("xtb");
  auto x = p.initConfig().initXtb();
  x.setMethod("gfn2");
  x.setAccuracy(0.01);
  x.setElectronicTemperature(300.0);
  x.setMaxIterations(48);
  return capnp::messageToFlatArray(msg);
}

kj::Array<capnp::word> muller_brown_params(double first_amplitude) {
  capnp::MallocMessageBuilder msg;
  auto params = msg.initRoot<::BuiltinParams>();
  params.setName("muller_brown");
  auto config = params.initConfig().initMullerBrown();
  const rgpot::MullerBrownConfig defaults;
  auto amplitude = config.initAmplitude(4);
  for (std::size_t i = 0; i < defaults.amplitude.size(); ++i)
    amplitude.set(i, i == 0 ? first_amplitude : defaults.amplitude[i]);
  return capnp::messageToFlatArray(msg);
}

kj::Array<capnp::word> muller_brown_empty_lists_params() {
  capnp::MallocMessageBuilder msg;
  auto params = msg.initRoot<::BuiltinParams>();
  params.setName("muller_brown");
  auto config = params.initConfig().initMullerBrown();
  config.initAmplitude(0);
  config.initA(0);
  config.initB(0);
  config.initC(0);
  config.initX0(0);
  config.initY0(0);
  return capnp::messageToFlatArray(msg);
}

RgpotEnginePot *create(const Engine &e, const kj::Array<capnp::word> &words,
                       std::string *error = nullptr) {
  auto bytes = words.asBytes();
  char err[512] = {0};
  RgpotEnginePot *pot = e.create(bytes.begin(), bytes.size(), err, sizeof(err));
  if (error) {
    *error = err;
  }
  return pot;
}

std::string error_of(const Engine &e, const RgpotEnginePot *pot) {
  const size_t n = e.last_error(pot, nullptr, 0);
  std::string out(n + 1, '\0');
  e.last_error(pot, out.data(), out.size());
  out.resize(n);
  return out;
}

void check_identity(const Engine &e, const std::string &name) {
  REQUIRE(e.abi_version() == RGPOT_ENGINE_ABI_VERSION);
  REQUIRE(std::string(e.name()) == name);
  REQUIRE(std::string(e.version()).rfind(name + "/", 0) == 0);
  const RgpotEngineAbiStamp stamp = e.stamp();
  REQUIRE(stamp.abi_minor == RGPOT_ENGINE_ABI_MINOR);
  REQUIRE(stamp.layout_revision == RGPOT_ENGINE_ABI_LAYOUT_REVISION);
}

// Five LJ atoms, Angstrom, reduced units.
const std::vector<double> kCluster = {0.0, 0.0, 0.0, 1.1, 0.0, 0.0, 0.0, 1.2,
                                      0.0, 0.0, 0.0, 1.3, 1.0, 1.0, 1.0};
const std::vector<int> kZ = {1, 1, 1, 1, 1};
const std::array<double, 9> kBox = {40, 0, 0, 0, 40, 0, 0, 0, 40};

} // namespace

namespace {

struct Answer {
  int code = -1;
  double energy = 0.0;
  std::vector<double> forces;
};

Answer evaluate(const Engine &e, RgpotEnginePot *pot,
                const std::vector<double> &x, const std::vector<int> &z,
                const std::array<double, 9> &box) {
  Answer out;
  out.forces.assign(x.size(), 0.0);
  out.code = e.force(pot, static_cast<long>(z.size()), x.data(), z.data(),
                     out.forces.data(), &out.energy, nullptr, box.data(),
                     nullptr, nullptr);
  return out;
}

void check_same(const Answer &got, const Answer &want, double tolerance) {
  REQUIRE(got.code == 0);
  REQUIRE(want.code == 0);
  CHECK_THAT(got.energy, Catch::Matchers::WithinAbs(want.energy, tolerance));
  for (std::size_t k = 0; k < want.forces.size(); ++k) {
    INFO("force component " << k);
    CHECK_THAT(got.forces[k],
               Catch::Matchers::WithinAbs(want.forces[k], tolerance));
  }
}

/// Two bent layers, 2.6 Angstrom apart, on the in-plane cell of kSlab.
const std::vector<double> kLayers = {
    0.10, 0.05, 2.00, 2.75, 0.10, 2.20, 1.60, 2.40, 1.90, 4.20, 2.50, 2.10,
    1.40, 1.10, 4.70, 4.10, 1.20, 4.50, 2.80, 3.60, 4.60, 5.50, 3.50, 4.80};
/// The third row is as short as the layers are high, so a kernel that is
/// periodic along it sees the layers of the next cell.
const std::array<double, 9> kSlab = {5.5, 0, 0, 1.3, 4.8, 0, 0.4, -0.3, 5.4};

struct Case {
  std::string name;
  std::vector<int> z;
  std::vector<double> x;
};

std::vector<Case> periodic_cases(const Engine &e) {
  // Two water molecules, hydrogens first, then oxygens.
  const std::vector<double> water = {0.76, 0.59, 1.40, -0.76, 0.59, 1.40,
                                     3.76, 2.59, 4.10, 2.24,  2.59, 4.10,
                                     0.00, 0.00, 1.40, 3.00,  2.00, 4.10};
  const std::vector<int> water_z = {1, 1, 1, 1, 8, 8};
  std::vector<double> water_h = water;
  water_h.insert(water_h.end(), {1.5, 3.4, 2.6});
  std::vector<double> water_pt = water;
  water_pt.insert(water_pt.end(), {0.1, 0.2, -1.2, 2.9, 0.2, -1.2, 1.6, 2.6,
                                   -1.2, 4.3, 2.5, -1.2});
  const std::vector<Case> all = {
      {"lj", std::vector<int>(8, 18), kLayers},
      {"morse", std::vector<int>(8, 78), kLayers},
      {"sw", std::vector<int>(8, 14), kLayers},
      {"edip", std::vector<int>(8, 14), kLayers},
      {"lenosky", std::vector<int>(8, 14), kLayers},
      {"tersoff", std::vector<int>(8, 14), kLayers},
      {"eamal", std::vector<int>(8, 13), kLayers},
      {"fehe", std::vector<int>(8, 26), kLayers},
      {"cuh2", {29, 29, 29, 29, 29, 29, 1, 1}, kLayers},
      {"tip4p", water_z, water},
      {"spce", water_z, water},
      {"tip4p_pt", {1, 1, 1, 1, 8, 8, 78, 78, 78, 78}, water_pt},
      {"waterh", {1, 1, 1, 1, 8, 8, 1}, water_h},
  };
  std::vector<Case> built;
  for (const Case &c : all) {
    RgpotEnginePot *pot = create(e, builtin_params(c.name));
    // A build without the water or Fortran kernels has fewer names.
    if (pot != nullptr) {
      e.destroy(pot);
      built.push_back(c);
    }
  }
  return built;
}

} // namespace

TEST_CASE("an open axis has no images", "[engine][classical][open-axes]") {
  Engine e;
  if (!open_engine("CLASSICAL", e)) {
    SKIP("no classical engine in this build");
  }
  const std::vector<Case> cases = periodic_cases(e);
  REQUIRE(cases.size() >= 2);
  for (const Case &c : cases) {
    INFO(c.name);
    RgpotEnginePot *pot = create(e, builtin_params(c.name));
    REQUIRE(pot != nullptr);
    std::array<double, 9> cell = kSlab;
    if (c.name == "tip4p_pt") {
      // The metal is a mirror in z, so the third row stands on it.
      cell[6] = cell[7] = 0.0;
      cell[8] = 9.0;
    }
    const Answer never_set = evaluate(e, pot, c.x, c.z, cell);
    REQUIRE(never_set.code == 0);

    // Slab: the third row is wide by hand on one side, open on the other.
    std::array<double, 9> wide = cell;
    wide[6] = wide[7] = 0.0;
    wide[8] = 300.0;
    const Answer by_hand = evaluate(e, pot, c.x, c.z, wide);
    const std::array<int, 3> slab = {1, 1, 0};
    REQUIRE(e.set_periodic(pot, slab.data()) == 0);
    check_same(evaluate(e, pot, c.x, c.z, cell), by_hand, 1e-9);
    // The row of an open direction is not read.
    std::array<double, 9> blank = cell;
    blank[6] = blank[7] = blank[8] = 0.0;
    const Answer from_blank = evaluate(e, pot, c.x, c.z, blank);
    CHECK(from_blank.energy == evaluate(e, pot, c.x, c.z, cell).energy);
    // A row of zeros says the same as the flag.
    const std::array<int, 3> all = {1, 1, 1};
    REQUIRE(e.set_periodic(pot, all.data()) == 0);
    check_same(evaluate(e, pot, c.x, c.z, blank), from_blank, 1e-9);

    // Wire along the first row.
    wide = {cell[0], 0, 0, 0, 300, 0, 0, 0, 300};
    const Answer wire_by_hand = evaluate(e, pot, c.x, c.z, wide);
    const std::array<int, 3> wire = {1, 0, 0};
    REQUIRE(e.set_periodic(pot, wire.data()) == 0);
    check_same(evaluate(e, pot, c.x, c.z, cell), wire_by_hand, 1e-9);
    REQUIRE(e.set_periodic(pot, all.data()) == 0);
    const std::array<double, 9> one_row = {cell[0], cell[1], cell[2]};
    check_same(evaluate(e, pot, c.x, c.z, one_row), wire_by_hand, 1e-9);

    // Cluster.
    wide = {300, 0, 0, 0, 300, 0, 0, 0, 300};
    REQUIRE(e.set_periodic(pot, all.data()) == 0);
    const Answer cluster_by_hand = evaluate(e, pot, c.x, c.z, wide);
    const std::array<int, 3> cluster = {0, 0, 0};
    REQUIRE(e.set_periodic(pot, cluster.data()) == 0);
    check_same(evaluate(e, pot, c.x, c.z, cell), cluster_by_hand, 1e-9);

    // Three set flags are the state of a new handle, to the last bit.
    REQUIRE(e.set_periodic(pot, all.data()) == 0);
    const Answer again = evaluate(e, pot, c.x, c.z, cell);
    CHECK(again.energy == never_set.energy);
    CHECK(again.forces == never_set.forces);
    e.destroy(pot);
  }
}

TEST_CASE("the dense Hessian leaves an open axis without images",
          "[engine][classical][open-axes][hessian]") {
  Engine e;
  if (!open_engine("CLASSICAL", e)) {
    SKIP("no classical engine in this build");
  }
  const std::vector<int> z(kLayers.size() / 3, 18);
  const std::size_t dim = kLayers.size();
  std::array<double, 9> wide = kSlab;
  wide[6] = wide[7] = 0.0;
  wide[8] = 300.0;
  for (const char *name : {"lj", "morse"}) {
    INFO(name);
    RgpotEnginePot *pot = create(e, builtin_params(name));
    REQUIRE(pot != nullptr);
    const auto hessian = [&](const std::array<double, 9> &cell) {
      std::vector<double> out(dim * dim);
      REQUIRE(e.hessian(pot, static_cast<long>(z.size()), kLayers.data(),
                        z.data(), out.data(), cell.data()) == 0);
      return out;
    };
    const auto furthest = [](const std::vector<double> &a,
                             const std::vector<double> &b) {
      double worst = 0.0;
      for (std::size_t i = 0; i < a.size(); ++i)
        worst = std::max(worst, std::abs(a[i] - b[i]));
      return worst;
    };
    const std::vector<double> repeated = hessian(kSlab);
    const std::vector<double> by_hand = hessian(wide);
    // The short cell has images across the slab that act.
    REQUIRE(furthest(repeated, by_hand) > 1e-4);
    const std::array<int, 3> slab = {1, 1, 0};
    REQUIRE(e.set_periodic(pot, slab.data()) == 0);
    CHECK(furthest(hessian(kSlab), by_hand) < 1e-9);
    e.destroy(pot);
  }
}

TEST_CASE("an LJ slab is the sum over its in-plane images",
          "[engine][classical][open-axes]") {
  Engine e;
  if (!open_engine("CLASSICAL", e)) {
    SKIP("no classical engine in this build");
  }
  const rgpot::LJConfig lj;
  const auto pair = [&](double r) {
    const double s6 = std::pow(lj.psi / r, 6);
    return 4.0 * lj.u0 * (s6 * s6 - s6);
  };
  const std::vector<int> z(kLayers.size() / 3, 18);
  double energy = 0.0;
  std::vector<double> forces(kLayers.size(), 0.0);
  for (std::size_t i = 0; i < z.size(); ++i) {
    for (std::size_t j = 0; j < z.size(); ++j) {
      for (int h = -6; h <= 6; ++h) {
        for (int k = -6; k <= 6; ++k) {
          std::array<double, 3> d{};
          for (std::size_t a = 0; a < 3; ++a) {
            d[a] = kLayers[3 * i + a] - kLayers[3 * j + a] - h * kSlab[a] -
                   k * kSlab[3 + a];
          }
          const double r = std::sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]);
          if (r == 0.0 || r > lj.cutoff) {
            continue;
          }
          energy += 0.5 * (pair(r) - pair(lj.cutoff));
          const double s6 = std::pow(lj.psi / r, 6);
          const double scale = 24.0 * lj.u0 * (2.0 * s6 * s6 - s6) / (r * r);
          for (std::size_t a = 0; a < 3; ++a) {
            forces[3 * i + a] += scale * d[a];
          }
        }
      }
    }
  }
  RgpotEnginePot *pot = create(e, builtin_params("lj"));
  REQUIRE(pot != nullptr);
  const std::array<int, 3> slab = {1, 1, 0};
  REQUIRE(e.set_periodic(pot, slab.data()) == 0);
  check_same(evaluate(e, pot, kLayers, z, kSlab), {0, energy, forces}, 1e-9);
  const std::array<int, 3> all = {1, 1, 1};
  REQUIRE(e.set_periodic(pot, all.data()) == 0);
  std::array<double, 9> zero_row = kSlab;
  zero_row[6] = zero_row[7] = zero_row[8] = 0.0;
  check_same(evaluate(e, pot, kLayers, z, zero_row), {0, energy, forces}, 1e-9);
  REQUIRE(e.set_periodic(pot, slab.data()) == 0);

  // A batch follows the flags too, one cell for each system.
  std::vector<double> x = kLayers;
  x.insert(x.end(), kLayers.begin(), kLayers.end());
  std::vector<double> boxes(kSlab.begin(), kSlab.end());
  boxes.insert(boxes.end(), kSlab.begin(), kSlab.end());
  boxes[17] = 0.0;
  std::vector<double> batch(x.size(), 0.0);
  std::array<double, 2> energies{};
  REQUIRE(e.force_batch(pot, 2, static_cast<long>(z.size()), x.data(),
                        z.data(), batch.data(), energies.data(), nullptr,
                        boxes.data(), nullptr, nullptr) == 0);
  CHECK_THAT(energies[0], Catch::Matchers::WithinAbs(energy, 1e-9));
  CHECK_THAT(energies[1], Catch::Matchers::WithinAbs(energy, 1e-9));

  // So does a Hessian-vector product: compare with the forces.
  std::vector<double> direction(kLayers.size()), product(kLayers.size());
  for (std::size_t k = 0; k < direction.size(); ++k) {
    direction[k] = std::sin(1.0 + static_cast<double>(k));
  }
  REQUIRE(e.hvp(pot, static_cast<long>(z.size()), kLayers.data(), z.data(),
                direction.data(), product.data(), kSlab.data()) == 0);
  constexpr double kStep = 1e-5;
  std::vector<double> ahead = kLayers;
  std::vector<double> behind = kLayers;
  for (std::size_t k = 0; k < direction.size(); ++k) {
    ahead[k] += kStep * direction[k];
    behind[k] -= kStep * direction[k];
  }
  const Answer plus = evaluate(e, pot, ahead, z, kSlab);
  const Answer minus = evaluate(e, pot, behind, z, kSlab);
  for (std::size_t k = 0; k < direction.size(); ++k) {
    CHECK_THAT(product[k],
               Catch::Matchers::WithinAbs(
                   -(plus.forces[k] - minus.forces[k]) / (2.0 * kStep), 1e-5));
  }
  e.destroy(pot);
}

TEST_CASE("the settings of an arm hold on a slab and for coincident atoms",
          "[engine][classical][open-axes]") {
  Engine e;
  if (!open_engine("CLASSICAL", e)) {
    SKIP("no classical engine in this build");
  }
  // 40 Angstrom is past the default cutoffs, so a slab that kept their range
  // would meet its own images.
  const auto made = [&e](const std::string &name) {
    capnp::MallocMessageBuilder msg;
    auto params = msg.initRoot<::BuiltinParams>();
    params.setName(name);
    auto config = params.initConfig();
    if (name == "morse") {
      auto p = config.initMorse();
      p.setDe(0.5);
      p.setA(0.3);
      p.setRe(3.0);
      p.setCutoff(40.0);
    } else if (name == "zbl") {
      auto p = config.initZbl();
      p.setCutInner(1.0);
      p.setCutGlobal(1.5);
    } else {
      auto p = config.initLj();
      p.setU0(0.5);
      p.setPsi(3.0);
      p.setCutoff(40.0);
    }
    std::string error;
    RgpotEnginePot *pot = create(e, capnp::messageToFlatArray(msg), &error);
    INFO(error);
    REQUIRE(pot != nullptr);
    return pot;
  };
  const std::array<int, 3> slab = {1, 1, 0};
  const std::vector<int> z(kLayers.size() / 3, 18);
  const std::vector<int> two = {18, 18};
  std::array<double, 9> wide = kSlab;
  wide[6] = wide[7] = 0.0;
  wide[8] = 300.0;

  for (const char *name : {"lj", "morse"}) {
    INFO(name);
    RgpotEnginePot *pot = made(name);
    const Answer by_hand = evaluate(e, pot, kLayers, z, wide);
    const Answer repeated = evaluate(e, pot, kLayers, z, kSlab);
    REQUIRE(repeated.code == 0);
    REQUIRE(std::abs(repeated.energy - by_hand.energy) > 1e-4);
    REQUIRE(e.set_periodic(pot, slab.data()) == 0);
    check_same(evaluate(e, pot, kLayers, z, kSlab), by_hand, 1e-9);

    // An image along the first row is an atom, one along the open row is not.
    const std::vector<double> in_plane = {1, 1, 1, 1 + kSlab[0], 1, 1};
    CHECK(evaluate(e, pot, in_plane, two, kSlab).code == RGPOT_ENGINE_ERR_EVAL);
    CHECK(error_of(e, pot).find("coincident atoms") != std::string::npos);
    const std::vector<double> across = {
        1, 1, 1, 1 + kSlab[6], 1 + kSlab[7], 1 + kSlab[8]};
    CHECK(evaluate(e, pot, across, two, kSlab).code == 0);
    e.destroy(pot);
  }

  const std::array<std::array<std::string, 2>, 2> refused = {{
      {"ljcluster", "potential is not periodic along any direction"},
      {"zbl", "backend cannot leave a cell direction open"},
  }};
  for (const auto &[name, why] : refused) {
    INFO(name);
    RgpotEnginePot *pot = made(name);
    CHECK(e.set_periodic(pot, slab.data()) == RGPOT_ENGINE_ERR_UNSUPPORTED);
    CHECK(error_of(e, pot) == why);
    e.destroy(pot);
  }

  for (const char *name : {"lj", "ljcluster", "morse", "zbl"}) {
    INFO(name);
    RgpotEnginePot *pot = made(name);
    const std::vector<double> same = {1, 1, 1, 1, 1, 1};
    CHECK(evaluate(e, pot, same, two, kBox).code == RGPOT_ENGINE_ERR_EVAL);
    CHECK(error_of(e, pot).find("coincident atoms") != std::string::npos);
    e.destroy(pot);
  }
}

TEST_CASE("flags a backend cannot follow are refused",
          "[engine][classical][open-axes]") {
  Engine e;
  if (!open_engine("CLASSICAL", e)) {
    SKIP("no classical engine in this build");
  }
  const std::array<int, 3> slab = {1, 1, 0};
  const std::array<int, 3> cluster = {0, 0, 0};
  const std::array<int, 3> all = {1, 1, 1};
  CHECK(e.set_periodic(nullptr, all.data()) == RGPOT_ENGINE_ERR_INVALID);

  RgpotEnginePot *open = create(e, builtin_params("muller_brown"));
  REQUIRE(open != nullptr);
  CHECK(e.set_periodic(open, slab.data()) == RGPOT_ENGINE_ERR_UNSUPPORTED);
  CHECK(error_of(e, open) ==
        "potential is not periodic along any direction");
  CHECK(e.set_periodic(open, cluster.data()) == 0);
  CHECK(e.set_periodic(open, all.data()) == 0);
  e.destroy(open);

  RgpotEnginePot *lj = create(e, builtin_params("lj"));
  REQUIRE(lj != nullptr);
  CHECK(e.set_periodic(lj, nullptr) == RGPOT_ENGINE_ERR_INVALID);
  REQUIRE(e.set_periodic(lj, slab.data()) == 0);
  const std::vector<int> z(kLayers.size() / 3, 18);
  std::array<double, 9> cell = kSlab;
  cell[3] = 2.0 * cell[0];
  cell[4] = cell[5] = 0.0;
  CHECK(evaluate(e, lj, kLayers, z, cell).code == RGPOT_ENGINE_ERR_EVAL);
  CHECK(error_of(e, lj) == "the periodic cell vectors are parallel");
  cell[3] = 0.0;
  CHECK(evaluate(e, lj, kLayers, z, cell).code == RGPOT_ENGINE_ERR_EVAL);
  CHECK(error_of(e, lj) == "a periodic cell vector is zero or not finite");
  CHECK(evaluate(e, lj, kLayers, z, kSlab).code == 0);
  e.destroy(lj);
}

TEST_CASE("classical engine matches the directly compiled LJPot",
          "[engine][classical]") {
  Engine e;
  if (!open_engine("CLASSICAL", e)) {
    SKIP("no classical engine in this build");
  }
  check_identity(e, "classical");
  std::string error;
  RgpotEnginePot *pot = create(e, builtin_params("lj"), &error);
  INFO(error);
  REQUIRE(pot != nullptr);

  RgpotEngineCaps caps;
  caps.size = sizeof(caps);
  REQUIRE(e.caps(pot, &caps) == 0);
  // Neighbour scratch is kept per thread, so one LJPot instance is shared.
  REQUIRE(caps.reentrancy == 0);

  const long n = 5;
  std::vector<double> forces(3 * n, 0.0);
  double energy = 0.0;
  REQUIRE(e.force(pot, n, kCluster.data(), kZ.data(), forces.data(), &energy,
                  nullptr, kBox.data(), nullptr, nullptr) == 0);

  rgpot::LJPot direct;
  rgpot::types::AtomMatrix positions(n, 3);
  for (long i = 0; i < n; ++i) {
    for (int d = 0; d < 3; ++d) {
      positions(i, d) = kCluster[3 * i + d];
    }
  }
  const std::array<std::array<double, 3>, 3> box = {
      {{40, 0, 0}, {0, 40, 0}, {0, 0, 40}}};
  auto [ref_e, ref_f, ref_v] = direct(positions, kZ, box);
  (void)ref_v;
  REQUIRE(energy == Catch::Approx(ref_e).margin(1e-12));
  for (long i = 0; i < n; ++i) {
    for (int d = 0; d < 3; ++d) {
      REQUIRE(forces[3 * i + d] == Catch::Approx(ref_f(i, d)).margin(1e-12));
    }
  }

  // A batch of three copies equals three single calls.
  std::vector<double> R, boxes, F(3 * n * 3, 0.0), U(3, 0.0);
  for (int s = 0; s < 3; ++s) {
    R.insert(R.end(), kCluster.begin(), kCluster.end());
    boxes.insert(boxes.end(), kBox.begin(), kBox.end());
  }
  REQUIRE(e.force_batch(pot, 3, n, R.data(), kZ.data(), F.data(), U.data(),
                        nullptr, boxes.data(), nullptr, nullptr) == 0);
  for (int s = 0; s < 3; ++s) {
    REQUIRE(U[s] == energy);
  }

  // No model, no charge, no tensor runtime.
  char buf[65] = {1};
  REQUIRE(e.digest(pot, buf, sizeof(buf)) == 0);
  REQUIRE(buf[0] == '\0');
  REQUIRE(e.set_charge_spin(pot, 0, 1) == 3);
  REQUIRE(e.set_num_threads(pot, 1, 1) == 3);
  REQUIRE(e.select_orbitals(pot, 1) == 3);
  REQUIRE(e.copy_orbitals(pot, 1, 2) == 3);
  e.destroy(pot);
}

TEST_CASE("classical engine reproduces Muller-Brown stationary energies",
          "[engine][classical][muller-brown]") {
  Engine e;
  if (!open_engine("CLASSICAL", e)) {
    SKIP("no classical engine in this build");
  }
  RgpotEnginePot *pot = create(e, builtin_params("muller_brown"));
  REQUIRE(pot != nullptr);
  struct Point {
    double x, y, energy;
  };
  constexpr std::array<Point, 5> points{{
      {-0.558, 1.442, -146.70},
      {0.623, 0.028, -108.17},
      {-0.050, 0.467, -80.77},
      {-0.822, 0.624, -40.66},
      {0.212, 0.293, -72.25},
  }};
  const std::array<int, 1> atomicNumbers{1};
  for (const Point &point : points) {
    const std::array<double, 3> position{point.x, point.y, 4.0};
    std::array<double, 3> force{};
    double energy = 0.0;
    REQUIRE(e.force(pot, 1, position.data(), atomicNumbers.data(), force.data(),
                    &energy, nullptr, kBox.data(), nullptr, nullptr) == 0);
    REQUIRE(energy == Catch::Approx(point.energy).margin(0.01));
    REQUIRE(force[2] == 0.0);
  }
  e.destroy(pot);
}

TEST_CASE("classical engine applies Muller-Brown constructor config",
          "[engine][classical][muller-brown]") {
  Engine e;
  if (!open_engine("CLASSICAL", e)) {
    SKIP("no classical engine in this build");
  }
  RgpotEnginePot *pot = create(e, muller_brown_params(-123.0));
  REQUIRE(pot != nullptr);
  const std::array<double, 3> position{0.23, -0.17, 4.0};
  const std::vector<int> atomicNumbers{1};
  std::array<double, 3> force{};
  double energy = 0.0;
  REQUIRE(e.force(pot, 1, position.data(), atomicNumbers.data(), force.data(),
                  &energy, nullptr, kBox.data(), nullptr, nullptr) == 0);
  rgpot::MullerBrownConfig config;
  config.amplitude[0] = -123.0;
  rgpot::MullerBrownPot direct(config);
  rgpot::types::AtomMatrix positions{{position[0], position[1], position[2]}};
  const std::array<std::array<double, 3>, 3> box = {
      {{40, 0, 0}, {0, 40, 0}, {0, 0, 40}}};
  auto [expectedEnergy, expectedForce, variance] =
      direct(positions, atomicNumbers, box);
  (void)variance;
  REQUIRE(energy == expectedEnergy);
  REQUIRE(force[0] == expectedForce(0, 0));
  REQUIRE(force[1] == expectedForce(0, 1));
  REQUIRE(force[2] == 0.0);
  e.destroy(pot);
}

TEST_CASE("classical engine reads empty Muller-Brown lists as the defaults",
          "[engine][classical][muller-brown]") {
  Engine e;
  if (!open_engine("CLASSICAL", e)) {
    SKIP("no classical engine in this build");
  }
  RgpotEnginePot *plain = create(e, builtin_params("muller_brown"));
  RgpotEnginePot *empty = create(e, muller_brown_empty_lists_params());
  REQUIRE(plain != nullptr);
  REQUIRE(empty != nullptr);
  const std::array<double, 3> position{0.23, -0.17, 4.0};
  const std::array<int, 1> atomicNumbers{1};
  std::array<double, 3> plainForce{};
  std::array<double, 3> emptyForce{};
  double plainEnergy = 0.0;
  double emptyEnergy = 0.0;
  REQUIRE(e.force(plain, 1, position.data(), atomicNumbers.data(),
                  plainForce.data(), &plainEnergy, nullptr, kBox.data(),
                  nullptr, nullptr) == 0);
  REQUIRE(e.force(empty, 1, position.data(), atomicNumbers.data(),
                  emptyForce.data(), &emptyEnergy, nullptr, kBox.data(),
                  nullptr, nullptr) == 0);
  REQUIRE(emptyEnergy == plainEnergy);
  REQUIRE(emptyForce == plainForce);
  e.destroy(plain);
  e.destroy(empty);
}

TEST_CASE("classical engine rejects a PotentialConfig arm that does not match",
          "[engine][classical][muller-brown]") {
  Engine e;
  if (!open_engine("CLASSICAL", e)) {
    SKIP("no classical engine in this build");
  }
  capnp::MallocMessageBuilder morseOnMuller;
  auto morse = morseOnMuller.initRoot<::BuiltinParams>();
  morse.setName("muller_brown");
  morse.initConfig().initMorse();
  std::string error;
  REQUIRE(create(e, capnp::messageToFlatArray(morseOnMuller), &error) ==
          nullptr);
  REQUIRE(error.find("morse") != std::string::npos);
  REQUIRE(error.find("does not match") != std::string::npos);

  capnp::MallocMessageBuilder mullerOnLj;
  auto lj = mullerOnLj.initRoot<::BuiltinParams>();
  lj.setName("lj");
  lj.initConfig().initMullerBrown();
  error.clear();
  REQUIRE(create(e, capnp::messageToFlatArray(mullerOnLj), &error) == nullptr);
  REQUIRE(error.find("mullerBrown") != std::string::npos);
  REQUIRE(error.find("lj") != std::string::npos);
}

namespace {

/// The energy of the cluster from the classical engine built for @p words.
double classical_energy(const Engine &e, const kj::Array<capnp::word> &words) {
  std::string error;
  RgpotEnginePot *pot = create(e, words, &error);
  INFO(error);
  REQUIRE(pot != nullptr);
  std::vector<double> forces(3 * kZ.size(), 0.0);
  double energy = 0.0;
  REQUIRE(e.force(pot, static_cast<long>(kZ.size()), kCluster.data(), kZ.data(),
                  forces.data(), &energy, nullptr, kBox.data(), nullptr,
                  nullptr) == 0);
  e.destroy(pot);
  return energy;
}

template <typename Pot> double direct_energy(const Pot &pot) {
  std::vector<double> forces(3 * kZ.size(), 0.0);
  rgpot::ForceInput in{kZ.size(), kCluster.data(), kZ.data(), kBox.data()};
  rgpot::ForceOut out{};
  out.F = forces.data();
  pot.forceImpl(in, &out);
  return out.energy;
}

} // namespace

TEST_CASE("classical engine takes the settings of the named potential's arm",
          "[engine][classical]") {
  Engine e;
  if (!open_engine("CLASSICAL", e)) {
    SKIP("no classical engine in this build");
  }
  const auto energy = [&e](const char *name, auto &&fill) {
    capnp::MallocMessageBuilder msg;
    auto params = msg.initRoot<::BuiltinParams>();
    params.setName(name);
    fill(params.initConfig());
    return classical_energy(e, capnp::messageToFlatArray(msg));
  };
  const auto lj = [](::PotentialConfig::Builder config) {
    auto p = config.initLj();
    p.setU0(0.5);
    p.setPsi(1.1);
    p.setCutoff(2.5);
    p.setSwitchWidth(1.5);
  };
  rgpot::LJPot ljDirect(
      rgpot::LJConfig{.u0 = 0.5, .cutoff = 2.5, .psi = 1.1, .switch_width = 1.5});
  REQUIRE(energy("lj", lj) == Catch::Approx(direct_energy(ljDirect)).margin(1e-12));
  rgpot::LJClusterPot clusterDirect(rgpot::LJClusterConfig{
      .u0 = 0.5, .cutoff = 2.5, .psi = 1.1, .switch_width = 1.5});
  REQUIRE(energy("ljcluster", lj) ==
          Catch::Approx(direct_energy(clusterDirect)).margin(1e-12));

  rgpot::MorsePot morseDirect(rgpot::MorseConfig{
      .De = 0.5, .a = 1.3, .re = 1.15, .cutoff = 7.0, .switch_width = 6.5});
  REQUIRE(energy("morse",
                 [](::PotentialConfig::Builder config) {
                   auto p = config.initMorse();
                   p.setDe(0.5);
                   p.setA(1.3);
                   p.setRe(1.15);
                   p.setCutoff(7.0);
                   p.setSwitchWidth(6.5);
                 }) == Catch::Approx(direct_energy(morseDirect)).margin(1e-12));

  rgpot::ZBLPot zblDirect(rgpot::ZBLConfig{.cut_inner = 1.0, .cut_global = 1.5});
  REQUIRE(energy("zbl",
                 [](::PotentialConfig::Builder config) {
                   auto p = config.initZbl();
                   p.setCutInner(1.0);
                   p.setCutGlobal(1.5);
                 }) == Catch::Approx(direct_energy(zblDirect)).margin(1e-12));

  // A potential without settings takes no arm.
  capnp::MallocMessageBuilder msg;
  auto params = msg.initRoot<::BuiltinParams>();
  params.setName("eckart");
  params.initConfig().initMorse();
  std::string error;
  REQUIRE(create(e, capnp::messageToFlatArray(msg), &error) == nullptr);
  REQUIRE(error.find("arm morse does not match potential 'eckart'") !=
          std::string::npos);
}

TEST_CASE("classical engine LJPot analytic HVP rejects in-place aliasing",
          "[engine][classical][hvp]") {
  Engine e;
  if (!open_engine("CLASSICAL", e)) {
    SKIP("no classical engine in this build");
  }
  RgpotEnginePot *pot = create(e, builtin_params("lj"));
  REQUIRE(pot != nullptr);

  const long n = 5;
  const std::vector<double> direction = {0.2,  -0.3, 0.4,  -0.1, 0.5,
                                         -0.2, 0.3,  0.1,  -0.4, 0.6,
                                         -0.5, 0.2,  -0.3, 0.4,  -0.1};
  std::vector<double> product(direction.size(), 0.0);
  REQUIRE(e.hvp(pot, n, kCluster.data(), kZ.data(), direction.data(),
                product.data(), kBox.data()) == RGPOT_ENGINE_OK);

  rgpot::LJPot direct;
  std::vector<double> ref_product(direction.size(), 0.0);
  const rgpot::ForceInput fi{.nAtoms = static_cast<size_t>(n),
                             .pos = kCluster.data(),
                             .atmnrs = kZ.data(),
                             .box = kBox.data()};
  direct.hessianVectorImpl(fi, direction.data(), ref_product.data());
  const double tol = 64.0 * std::numeric_limits<double>::epsilon();
  for (std::size_t k = 0; k < direction.size(); ++k) {
    REQUIRE(product[k] == Catch::Approx(ref_product[k]).margin(tol));
  }

  std::vector<double> aliased = direction;
  REQUIRE(e.hvp(pot, n, kCluster.data(), kZ.data(), aliased.data(),
                aliased.data(), kBox.data()) == RGPOT_ENGINE_ERR_INVALID);
  REQUIRE(error_of(e, pot).find("overlap") != std::string::npos);
  REQUIRE(aliased == direction);
  e.destroy(pot);
}

TEST_CASE("an engine without a gradient jet reports a typed absence",
          "[engine][classical][jet]") {
  Engine e;
  if (!open_engine("CLASSICAL", e)) {
    SKIP("no classical engine in this build");
  }
  RgpotEnginePot *pot = create(e, builtin_params("lj"));
  REQUIRE(pot != nullptr);

  RgpotEngineCaps caps;
  std::memset(&caps, 0xff, sizeof(caps));
  caps.size = sizeof(caps);
  REQUIRE(e.caps(pot, &caps) == 0);
  REQUIRE(caps.size == sizeof(caps));
  REQUIRE(caps.analytic_hvp == 1);
  REQUIRE(caps.jet_order == 0);

  const std::vector<double> direction(kCluster.size(), 0.25);
  std::vector<double> jet(kCluster.size(), -1.0);
  RgpotEngineDerivativeReport report{1, 7, 9.0};
  REQUIRE(e.taylor_jet(pot, 1, 5, kCluster.data(), kZ.data(), direction.data(), 1,
                       jet.data(), &report,
                       kBox.data()) == RGPOT_ENGINE_ERR_UNSUPPORTED);
  REQUIRE(error_of(e, pot).find("no gradient jet") != std::string::npos);
  REQUIRE(jet == std::vector<double>(kCluster.size(), -1.0));
  REQUIRE(report.tracked == 1);
  REQUIRE(report.operations == 7);

  std::vector<double> product(kCluster.size(), 0.0);
  REQUIRE(e.hvp(pot, 5, kCluster.data(), kZ.data(), direction.data(),
                product.data(), kBox.data()) == RGPOT_ENGINE_OK);
  e.destroy(pot);
}

#ifdef RGPOT_HAS_CBE
namespace {

bool same_bits(const double *a, const double *b, std::size_t n) {
  return std::memcmp(a, b, n * sizeof(double)) == 0;
}

/// Tolerance check of a pinned value. Bit identity is additionally required
/// on x86-64 with glibc, where the committed goldens were recorded.
void require_pinned(const double *got, const double *want, std::size_t n) {
  for (std::size_t i = 0; i < n; ++i) {
    INFO(i);
    const double scale = 1.0 + std::abs(want[i]);
    REQUIRE(std::isfinite(got[i]));
    REQUIRE(std::abs(got[i] - want[i]) <= 1e-6 * scale);
  }
#ifdef RGPOT_CBE_BIT_EXACT_HOST
  REQUIRE(same_bits(got, want, n));
#endif
}

struct CbeCase {
  const char *name;
  const std::array<double, 18> &positions;
  const std::array<double, 18> &direction;
  double energy;
  const std::array<double, 18> &force;
  const std::array<double, 18> &hvp;
  const std::array<double, 54> &jet;
  long long operations;
  double scale;
  double order_one_scale;
};

} // namespace

TEST_CASE("CBE engine energy, force, Hessian product and jet keep their bits",
          "[engine][classical][cbe][jet]") {
  Engine e;
  if (!open_engine("CLASSICAL", e)) {
    SKIP("no classical engine in this build");
  }
  RgpotEnginePot *pot = create(e, builtin_params("cbe"));
  REQUIRE(pot != nullptr);

  RgpotEngineCaps caps;
  std::memset(&caps, 0, sizeof(caps));
  caps.size = sizeof(caps);
  REQUIRE(e.caps(pot, &caps) == 0);
  REQUIRE(caps.analytic_hvp == 1);
  REQUIRE(caps.jet_order == 3);
  REQUIRE(caps.reentrancy == 1);

  using namespace cbe_goldens;
  const std::array<int, 6> z{1, 6, 1, 1, 1, 1};
  const CbeCase cases[] = {
      {"saddle", kSaddlePositions, kSaddleDirection, kSaddleEnergy,
       kSaddleForce, kSaddleHvp, kSaddleJet, kSaddleOperations, kSaddleScale,
       kSaddleOrderOneScale},
      {"displaced", kDisplacedPositions, kDisplacedDirection,
       kDisplacedEnergy, kDisplacedForce, kDisplacedHvp, kDisplacedJet,
       kDisplacedOperations, kDisplacedScale, kDisplacedOrderOneScale},
  };
  for (const CbeCase &c : cases) {
    INFO(c.name);
    std::array<double, 18> force{};
    double energy = 0.0;
    REQUIRE(e.force(pot, 6, c.positions.data(), z.data(), force.data(),
                    &energy, nullptr, kBox.data(), nullptr,
                    nullptr) == RGPOT_ENGINE_OK);
    require_pinned(&energy, &c.energy, 1);
    require_pinned(force.data(), c.force.data(), 18);

    std::array<double, 18> product{};
    REQUIRE(e.hvp(pot, 6, c.positions.data(), z.data(), c.direction.data(),
                  product.data(), kBox.data()) == RGPOT_ENGINE_OK);
    require_pinned(product.data(), c.hvp.data(), 18);

    std::array<double, 54> jet{};
    RgpotEngineDerivativeReport report{};
    REQUIRE(e.taylor_jet(pot, 1, 6, c.positions.data(), z.data(),
                         c.direction.data(), 3, jet.data(), &report,
                         kBox.data()) == RGPOT_ENGINE_OK);
    require_pinned(jet.data(), c.jet.data(), 54);
    REQUIRE(same_bits(jet.data(), product.data(), 18));
    REQUIRE(report.tracked == 1);
    REQUIRE(report.operations == c.operations);
    require_pinned(&report.scale, &c.scale, 1);

    std::array<double, 54> order_one{};
    RgpotEngineDerivativeReport one{};
    REQUIRE(e.taylor_jet(pot, 1, 6, c.positions.data(), z.data(),
                         c.direction.data(), 1, order_one.data(), &one,
                         kBox.data()) == RGPOT_ENGINE_OK);
    require_pinned(order_one.data(), c.hvp.data(), 18);
    REQUIRE(one.operations == c.operations);
    require_pinned(&one.scale, &c.order_one_scale, 1);

    REQUIRE(e.taylor_jet(pot, 1, 6, c.positions.data(), z.data(),
                         c.direction.data(), 2, order_one.data(), nullptr,
                         kBox.data()) == RGPOT_ENGINE_OK);
    require_pinned(order_one.data(), c.jet.data(), 36);
  }

  {
    std::array<double, 36> positions{}, directions{};
    std::copy(kSaddlePositions.begin(), kSaddlePositions.end(),
              positions.begin());
    std::copy(kDisplacedPositions.begin(), kDisplacedPositions.end(),
              positions.begin() + 18);
    std::copy(kSaddleDirection.begin(), kSaddleDirection.end(),
              directions.begin());
    std::copy(kDisplacedDirection.begin(), kDisplacedDirection.end(),
              directions.begin() + 18);
    std::array<double, 18> boxes{};
    std::copy(kBox.begin(), kBox.end(), boxes.begin());
    std::copy(kBox.begin(), kBox.end(), boxes.begin() + 9);
    std::array<double, 108> batch{};
    RgpotEngineDerivativeReport total{};
    REQUIRE(e.taylor_jet(pot, 2, 6, positions.data(), z.data(),
                         directions.data(), 3, batch.data(), &total,
                         boxes.data()) == RGPOT_ENGINE_OK);
    // [order][system][18]
    for (std::size_t k = 0; k < 3; ++k) {
      require_pinned(batch.data() + k * 36, kSaddleJet.data() + k * 18, 18);
      require_pinned(batch.data() + k * 36 + 18, kDisplacedJet.data() + k * 18,
                     18);
    }
    REQUIRE(total.tracked == 1);
    REQUIRE(total.operations == kSaddleOperations + kDisplacedOperations);
    const double larger = std::max(kSaddleScale, kDisplacedScale);
    require_pinned(&total.scale, &larger, 1);

    std::array<double, 36> forces{};
    std::array<double, 2> energies{};
    REQUIRE(e.force_batch(pot, 2, 6, positions.data(), z.data(),
                          forces.data(), energies.data(), nullptr,
                          boxes.data(), nullptr, nullptr) == RGPOT_ENGINE_OK);
    require_pinned(forces.data(), kSaddleForce.data(), 18);
    require_pinned(forces.data() + 18, kDisplacedForce.data(), 18);
    require_pinned(&energies[0], &kSaddleEnergy, 1);
    require_pinned(&energies[1], &kDisplacedEnergy, 1);
    RgpotEngineCaps batched{};
    batched.size = sizeof(batched);
    REQUIRE(e.caps(pot, &batched) == 0);
    REQUIRE(batched.batched == 1);
  }

  std::array<double, 54> jet{};
  std::memset(jet.data(), 0x5A, sizeof(jet));
  std::array<unsigned char, sizeof(jet)> jet_before{};
  std::memcpy(jet_before.data(), jet.data(), sizeof(jet));
  RgpotEngineDerivativeReport untouched{};
  untouched.tracked = 3;
  untouched.operations = 17;
  untouched.scale = -4.0;
  std::array<unsigned char, sizeof(untouched)> report_before{};
  std::memcpy(report_before.data(), &untouched, sizeof(untouched));
  const auto &p = kSaddlePositions;
  const auto &d = kSaddleDirection;
  REQUIRE(e.taylor_jet(pot, 1, 6, p.data(), z.data(), d.data(), 4, jet.data(),
                       &untouched, kBox.data()) == RGPOT_ENGINE_ERR_UNSUPPORTED);
  REQUIRE(error_of(e, pot).find("exceeds") != std::string::npos);
  REQUIRE(std::memcmp(jet.data(), jet_before.data(), sizeof(jet)) == 0);
  REQUIRE(std::memcmp(&untouched, report_before.data(), sizeof(untouched)) == 0);
  REQUIRE(e.taylor_jet(pot, 1, 6, p.data(), z.data(), d.data(), 0, jet.data(),
                       &untouched, kBox.data()) == RGPOT_ENGINE_ERR_INVALID);
  REQUIRE(std::memcmp(jet.data(), jet_before.data(), sizeof(jet)) == 0);
  REQUIRE(std::memcmp(&untouched, report_before.data(), sizeof(untouched)) == 0);
  REQUIRE(e.taylor_jet(pot, 1, 5, p.data(), z.data(), d.data(), 1, jet.data(),
                       &untouched, kBox.data()) == RGPOT_ENGINE_ERR_EVAL);
  REQUIRE(error_of(e, pot).find("six atoms") != std::string::npos);
  REQUIRE(std::memcmp(jet.data(), jet_before.data(), sizeof(jet)) == 0);
  REQUIRE(std::memcmp(&untouched, report_before.data(), sizeof(untouched)) == 0);
  REQUIRE(e.taylor_jet(pot, 1, 6, p.data(), z.data(), jet.data(), 1, jet.data(),
                       nullptr, kBox.data()) == RGPOT_ENGINE_ERR_INVALID);
  REQUIRE(error_of(e, pot).find("overlap") != std::string::npos);
  e.destroy(pot);
}

TEST_CASE("CBE bit-exact goldens run only on x86-64 with glibc",
          "[engine][classical][cbe][jet][golden]") {
#ifdef RGPOT_CBE_BIT_EXACT_HOST
  SUCCEED("this host compares the CBE engine to the committed bit goldens");
#else
  SKIP("bit-exact CBE goldens run only on x86-64 with glibc");
#endif
}

TEST_CASE("two CBE handles match their serial results",
          "[engine][classical][cbe][threads]") {
  Engine e;
  if (!open_engine("CLASSICAL", e)) {
    SKIP("no classical engine in this build");
  }
  RgpotEnginePot *first = create(e, builtin_params("cbe"));
  RgpotEnginePot *second = create(e, builtin_params("cbe"));
  REQUIRE(first != nullptr);
  REQUIRE(second != nullptr);
  RgpotEngineCaps caps{};
  caps.size = sizeof(caps);
  REQUIRE(e.caps(first, &caps) == 0);
  REQUIRE(caps.reentrancy == 1);
  REQUIRE(e.caps(second, &caps) == 0);
  REQUIRE(caps.reentrancy == 1);

  using namespace cbe_goldens;
  const std::array<int, 6> z{1, 6, 1, 1, 1, 1};
  struct Answer {
    int rc = 1;
    double energy = 0.0;
    std::array<double, 18> force{};
    std::array<double, 18> hvp{};
    std::array<double, 54> jet{};
    RgpotEngineDerivativeReport report{};
  };
  auto evaluate = [&](RgpotEnginePot *pot, const std::array<double, 18> &pos,
                      const std::array<double, 18> &dir) {
    Answer answer;
    answer.rc = e.force(pot, 6, pos.data(), z.data(), answer.force.data(),
                        &answer.energy, nullptr, kBox.data(), nullptr, nullptr);
    if (answer.rc != RGPOT_ENGINE_OK) {
      return answer;
    }
    answer.rc = e.hvp(pot, 6, pos.data(), z.data(), dir.data(),
                      answer.hvp.data(), kBox.data());
    if (answer.rc != RGPOT_ENGINE_OK) {
      return answer;
    }
    answer.rc = e.taylor_jet(pot, 1, 6, pos.data(), z.data(), dir.data(), 3,
                             answer.jet.data(), &answer.report, kBox.data());
    return answer;
  };
  const Answer serial_first =
      evaluate(first, kSaddlePositions, kSaddleDirection);
  const Answer serial_second =
      evaluate(second, kDisplacedPositions, kDisplacedDirection);
  REQUIRE(serial_first.rc == RGPOT_ENGINE_OK);
  REQUIRE(serial_second.rc == RGPOT_ENGINE_OK);

  Answer concurrent_first;
  Answer concurrent_second;
  std::thread left([&] {
    concurrent_first = evaluate(first, kSaddlePositions, kSaddleDirection);
  });
  std::thread right([&] {
    concurrent_second =
        evaluate(second, kDisplacedPositions, kDisplacedDirection);
  });
  left.join();
  right.join();
  REQUIRE(concurrent_first.rc == RGPOT_ENGINE_OK);
  REQUIRE(concurrent_second.rc == RGPOT_ENGINE_OK);
  REQUIRE(same_bits(&concurrent_first.energy, &serial_first.energy, 1));
  REQUIRE(same_bits(concurrent_first.force.data(), serial_first.force.data(),
                    18));
  REQUIRE(same_bits(concurrent_first.hvp.data(), serial_first.hvp.data(), 18));
  REQUIRE(same_bits(concurrent_first.jet.data(), serial_first.jet.data(), 54));
  REQUIRE(concurrent_first.report.tracked == serial_first.report.tracked);
  REQUIRE(concurrent_first.report.operations ==
          serial_first.report.operations);
  REQUIRE(same_bits(&concurrent_first.report.scale, &serial_first.report.scale,
                    1));
  REQUIRE(same_bits(&concurrent_second.energy, &serial_second.energy, 1));
  REQUIRE(same_bits(concurrent_second.force.data(),
                    serial_second.force.data(), 18));
  REQUIRE(same_bits(concurrent_second.hvp.data(), serial_second.hvp.data(),
                    18));
  REQUIRE(same_bits(concurrent_second.jet.data(), serial_second.jet.data(),
                    54));
  REQUIRE(concurrent_second.report.operations ==
          serial_second.report.operations);
  REQUIRE(same_bits(&concurrent_second.report.scale,
                    &serial_second.report.scale, 1));
  e.destroy(first);
  e.destroy(second);
}
#endif

TEST_CASE("classical engine LJPot reports coincident atoms as evaluation errors",
          "[engine][classical][lj]") {
  Engine e;
  if (!open_engine("CLASSICAL", e)) {
    SKIP("no classical engine in this build");
  }
  RgpotEnginePot *pot = create(e, builtin_params("lj"));
  REQUIRE(pot != nullptr);

  const std::array<double, 6> coincident{};
  const std::array<int, 2> z{1, 1};
  const std::array<double, 6> direction{0.2, -0.3, 0.4, -0.1, 0.5, -0.2};
  std::array<double, 6> forces{};
  std::array<double, 6> product{};
  double energy = 0.0;

  REQUIRE(e.force(pot, 2, coincident.data(), z.data(), forces.data(), &energy,
                  nullptr, kBox.data(), nullptr,
                  nullptr) == RGPOT_ENGINE_ERR_EVAL);
  REQUIRE(error_of(e, pot).find("coincident atoms") != std::string::npos);

  REQUIRE(e.force_batch(pot, 1, 2, coincident.data(), z.data(), forces.data(),
                        &energy, nullptr, kBox.data(), nullptr,
                        nullptr) == RGPOT_ENGINE_ERR_EVAL);
  REQUIRE(error_of(e, pot).find("coincident atoms") != std::string::npos);

  REQUIRE(e.hvp(pot, 2, coincident.data(), z.data(), direction.data(),
                product.data(), kBox.data()) == RGPOT_ENGINE_ERR_EVAL);
  REQUIRE(error_of(e, pot).find("coincident atoms") != std::string::npos);

  const std::array<double, 6> separated{0.0, 0.0, 0.0, 1.5, 0.0, 0.0};
  REQUIRE(e.force(pot, 2, separated.data(), z.data(), forces.data(), &energy,
                  nullptr, kBox.data(), nullptr, nullptr) == RGPOT_ENGINE_OK);
  REQUIRE(error_of(e, pot).empty());
  e.destroy(pot);
}

TEST_CASE("classical engine reports the origin of geometry results",
          "[engine][classical][cache]") {
  Engine e;
  REQUIRE(open_engine("CLASSICAL", e));
  auto set = sym<decltype(&rgpot_engine_set_cache)>(e.handle,
                                                    "rgpot_engine_set_cache");
  auto counts = sym<decltype(&rgpot_engine_cache_counts)>(
      e.handle, "rgpot_engine_cache_counts");
  auto make = [&] {
    return std::unique_ptr<RgpotEnginePot, decltype(e.destroy)>(
        create(e, builtin_params("lj")), e.destroy);
  };
  {
    auto pot = make();
    REQUIRE(pot);
    uint64_t computed = 0, served = 0;
    REQUIRE(counts(pot.get(), &computed, &served) == 3);
#ifdef RGPOT_HAS_CACHE
    auto dir = (std::filesystem::temp_directory_path() /
                "rgpot-engine-cache-XXXXXX").string();
    REQUIRE(mkdtemp(dir.data()));
    const auto db = dir + "/results";
    REQUIRE(set(pot.get(), db.c_str()) == 0);
    auto eval = [&](const std::vector<double> &positions) {
      std::vector<double> forces(positions.size());
      double energy = 0.;
      REQUIRE(e.force(pot.get(), kZ.size(), positions.data(), kZ.data(),
                      forces.data(), &energy, nullptr, kBox.data(), nullptr,
                      nullptr) == 0);
      return std::make_pair(energy, forces);
    };
    const auto reference = eval(kCluster);
    const auto locked = make();
    REQUIRE(locked);
    REQUIRE(set(locked.get(), db.c_str()) == 2);
    REQUIRE(set(pot.get(), db.c_str()) == 2);
    REQUIRE(eval(kCluster) == reference);
    auto moved = kCluster;
    moved[0] += 0.05;
    REQUIRE(eval(moved) != reference);
    REQUIRE(counts(pot.get(), &computed, &served) == 0);
    REQUIRE(computed == 2);
    REQUIRE(served == 1);
    pot.reset();
    pot = make();
    REQUIRE(pot);
    REQUIRE(set(pot.get(), db.c_str()) == 0);
    REQUIRE(eval(kCluster) == reference);
    REQUIRE(counts(pot.get(), &computed, &served) == 0);
    REQUIRE(computed == 0);
    REQUIRE(served == 1);
    REQUIRE(set(pot.get(), nullptr) == 0);
    REQUIRE(counts(pot.get(), &computed, &served) == 3);
    std::filesystem::remove_all(dir);
#else
    REQUIRE(set(pot.get(), "result-cache") == 3);
#endif
  }
  dlclose(e.handle);
}

TEST_CASE("one classical handle serves many threads", "[engine][classical][threads]") {
  Engine e;
  if (!open_engine("CLASSICAL", e)) {
    SKIP("no classical engine in this build");
  }
  RgpotEnginePot *pot = create(e, builtin_params("lj"));
  REQUIRE(pot != nullptr);
  const long n = 5;
  std::vector<double> ref(3 * n, 0.0);
  double ref_e = 0.0;
  REQUIRE(e.force(pot, n, kCluster.data(), kZ.data(), ref.data(), &ref_e,
                  nullptr, kBox.data(), nullptr, nullptr) == 0);
  std::vector<std::thread> workers;
  std::atomic<int> bad{0};
  for (int w = 0; w < 8; ++w) {
    workers.emplace_back([&] {
      std::vector<double> f(3 * n);
      double en = 0.0;
      for (int c = 0; c < 200; ++c) {
        if (e.force(pot, n, kCluster.data(), kZ.data(), f.data(), &en, nullptr,
                    kBox.data(), nullptr, nullptr) != 0 ||
            en != ref_e || f != ref) {
          ++bad;
        }
      }
    });
  }
  for (auto &t : workers) {
    t.join();
  }
  REQUIRE(bad == 0);
  e.destroy(pot);
}

TEST_CASE("classical engine names its potentials", "[engine][classical]") {
  Engine e;
  if (!open_engine("CLASSICAL", e)) {
    SKIP("no classical engine in this build");
  }
  for (const char *name : {"lj", "ljcluster", "morse", "zbl", "qsc"}) {
    INFO(name);
    RgpotEnginePot *pot = create(e, builtin_params(name));
    REQUIRE(pot != nullptr);
    e.destroy(pot);
  }
  {
    RgpotEnginePot *qpot = create(e, builtin_params("qsc"));
    REQUIRE(qpot != nullptr);
    const std::array<double, 6> dimer = {0.0, 0.0, 0.0, 3.52, 0.0, 0.0};
    const std::array<int, 2> z2 = {29, 29};
    std::vector<double> f(6, 0.0);
    double en = 0.0;
    REQUIRE(e.force(qpot, 2, dimer.data(), z2.data(), f.data(), &en, nullptr,
                    kBox.data(), nullptr, nullptr) == 0);
    rgpot::QSCPot direct;
    rgpot::types::AtomMatrix pos(2, 3);
    pos(0, 0) = 0.0;
    pos(0, 1) = 0.0;
    pos(0, 2) = 0.0;
    pos(1, 0) = 3.52;
    pos(1, 1) = 0.0;
    pos(1, 2) = 0.0;
    auto [ref_e, ref_f, ref_v] =
        direct(pos, {29, 29}, {{{40, 0, 0}, {0, 40, 0}, {0, 0, 40}}});
    (void)ref_v;
    constexpr double kEngineParityMargin = 1.0e-12;
    REQUIRE(en == Catch::Approx(ref_e).margin(kEngineParityMargin));
    for (int i = 0; i < 6; ++i) {
      REQUIRE(f[static_cast<std::size_t>(i)] ==
              Catch::Approx(ref_f.data()[i]).margin(kEngineParityMargin));
    }
    e.destroy(qpot);
  }
  std::string error;
  REQUIRE(create(e, builtin_params("nonesuch"), &error) == nullptr);
  REQUIRE(error.find("nonesuch") != std::string::npos);

  // BuiltinParams with PotentialConfig.lj threads tail_correction to LJPot and
  // refuses unsupported combinations (ljcluster with tail_correction, or lj arm
  // on a non-LJ potential).
  {
    capnp::MallocMessageBuilder msg_on;
    auto p_on = msg_on.initRoot<::BuiltinParams>();
    p_on.setName("lj");
    auto lj_on = p_on.initConfig().initLj();
    lj_on.setU0(0.8);
    lj_on.setPsi(1.2);
    lj_on.setCutoff(6.0);
    lj_on.setTailCorrection(true);
    auto bytes_on = capnp::messageToFlatArray(msg_on);
    RgpotEnginePot *pot_on = create(e, bytes_on, &error);
    INFO(error);
    REQUIRE(pot_on != nullptr);

    const long n = 5;
    std::vector<double> f_eng(3 * n, 0.0), f_dir(3 * n, 0.0);
    double e_eng = 0.0;
    REQUIRE(e.force(pot_on, n, kCluster.data(), kZ.data(), f_eng.data(), &e_eng,
                    nullptr, kBox.data(), nullptr, nullptr) == 0);
    e.destroy(pot_on);

    const rgpot::LJPot direct(rgpot::LJConfig{
        .u0 = 0.8, .cutoff = 6.0, .psi = 1.2, .tail_correction = true});
    rgpot::ForceOut out_dir{f_dir.data(), 0.0, 0.0, {}, 0};
    direct.forceImpl(
        {static_cast<std::size_t>(n), kCluster.data(), kZ.data(), kBox.data()},
        &out_dir);
    CHECK(e_eng == Catch::Approx(out_dir.energy).margin(1e-12));
    CHECK(f_eng == f_dir);

    capnp::MallocMessageBuilder msg_cluster_bad;
    auto p_cluster = msg_cluster_bad.initRoot<::BuiltinParams>();
    p_cluster.setName("ljcluster");
    p_cluster.initConfig().initLj().setTailCorrection(true);
    std::string cluster_err;
    CHECK(create(e, capnp::messageToFlatArray(msg_cluster_bad), &cluster_err) ==
          nullptr);
    CHECK(cluster_err.find("tail_correction") != std::string::npos);

    capnp::MallocMessageBuilder msg_morse_bad;
    auto p_morse = msg_morse_bad.initRoot<::BuiltinParams>();
    p_morse.setName("morse");
    p_morse.initConfig().initLj().setTailCorrection(true);
    std::string morse_err;
    CHECK(create(e, capnp::messageToFlatArray(msg_morse_bad), &morse_err) ==
          nullptr);
    CHECK(morse_err.find("only valid for 'lj' or 'ljcluster'") !=
          std::string::npos);
  }

  // The Fortran kernels, when built, report one instance per thread.
  std::string probe;
  RgpotEnginePot *sw = create(e, builtin_params("sw"), &probe);
  if (sw != nullptr) {
    RgpotEngineCaps caps;
    caps.size = sizeof(caps);
    REQUIRE(e.caps(sw, &caps) == 0);
    REQUIRE(caps.reentrancy == 1);
    e.destroy(sw);
    for (const char *name :
         {"edip", "lenosky", "tersoff", "eamal", "fehe", "cuh2", "waterh"}) {
      INFO(name);
      RgpotEnginePot *pot = create(e, builtin_params(name));
      REQUIRE(pot != nullptr);
      e.destroy(pot);
    }
  }
}

TEST_CASE("classical engine dense Hessian matches a finite difference of forces",
          "[engine][classical][hessian]") {
  Engine e;
  if (!open_engine("CLASSICAL", e)) {
    SKIP("no classical engine in this build");
  }
  REQUIRE(e.hessian != nullptr);
  const long n = 5;
  const std::size_t dim = 3 * static_cast<std::size_t>(n);

  for (const char *name : {"lj", "morse"}) {
    INFO(name);
    RgpotEnginePot *pot = create(e, builtin_params(name));
    REQUIRE(pot != nullptr);
    RgpotEngineCaps caps;
    caps.size = sizeof(caps);
    REQUIRE(e.caps(pot, &caps) == 0);
    REQUIRE(caps.analytic_hessian == 1);

    std::vector<double> dense(dim * dim, 0.0);
    REQUIRE(e.hessian(pot, n, kCluster.data(), kZ.data(), dense.data(),
                      kBox.data()) == RGPOT_ENGINE_OK);
    for (std::size_t row = 0; row < dim; ++row) {
      for (std::size_t col = row + 1; col < dim; ++col) {
        const double a = dense[row * dim + col];
        const double b = dense[col * dim + row];
        const double tol = 64.0 * std::numeric_limits<double>::epsilon() *
                           std::max({1.0, std::abs(a), std::abs(b)});
        REQUIRE(std::abs(a - b) <= tol);
      }
    }

    // H[i,j] = -(F_i(x + h e_j) - F_i(x - h e_j)) / (2 h)
    const double h = 1.0e-6;
    double largest = 0.0;
    double scale = 1.0;
    for (std::size_t j = 0; j < dim; ++j) {
      std::vector<double> plus = kCluster;
      std::vector<double> minus = kCluster;
      plus[j] += h;
      minus[j] -= h;
      std::vector<double> f_plus(dim, 0.0), f_minus(dim, 0.0);
      double energy = 0.0;
      REQUIRE(e.force(pot, n, plus.data(), kZ.data(), f_plus.data(), &energy,
                      nullptr, kBox.data(), nullptr, nullptr) == 0);
      REQUIRE(e.force(pot, n, minus.data(), kZ.data(), f_minus.data(), &energy,
                      nullptr, kBox.data(), nullptr, nullptr) == 0);
      for (std::size_t i = 0; i < dim; ++i) {
        const double numeric = -(f_plus[i] - f_minus[i]) / (2.0 * h);
        const double analytic = dense[i * dim + j];
        largest = std::max(largest, std::abs(numeric - analytic));
        scale = std::max(scale, std::abs(analytic));
      }
    }
    INFO("largest deviation " << largest << " at scale " << scale);
    REQUIRE(largest < 1.0e-6 * scale);

    // The dense hook and the product hook are separate code paths, so each
    // unit-direction product must agree with its column to rounding.
    for (std::size_t j = 0; j < dim; ++j) {
      std::vector<double> direction(dim, 0.0), column(dim, 0.0);
      direction[j] = 1.0;
      REQUIRE(e.hvp(pot, n, kCluster.data(), kZ.data(), direction.data(),
                    column.data(), kBox.data()) == RGPOT_ENGINE_OK);
      for (std::size_t i = 0; i < dim; ++i) {
        REQUIRE(std::abs(dense[i * dim + j] - column[i]) <= 1.0e-12 * scale);
      }
    }

    std::vector<double> aliased(dim * dim, 0.0);
    std::copy(kCluster.begin(), kCluster.end(), aliased.begin());
    REQUIRE(e.hessian(pot, n, aliased.data(), kZ.data(), aliased.data(),
                      kBox.data()) == RGPOT_ENGINE_ERR_INVALID);
    REQUIRE(error_of(e, pot).find("overlap") != std::string::npos);

    REQUIRE(e.hessian(pot, 0, kCluster.data(), kZ.data(), dense.data(),
                      kBox.data()) == RGPOT_ENGINE_ERR_INVALID);
    // dim * dim fits in size_t but dim * dim * sizeof(double) does not.
    const long wrapping_atoms = 715827883;
    REQUIRE(e.hessian(pot, wrapping_atoms, kCluster.data(), kZ.data(),
                      dense.data(), kBox.data()) == RGPOT_ENGINE_ERR_INVALID);
    REQUIRE(error_of(e, pot).find("byte count overflows") !=
            std::string::npos);
    REQUIRE(e.hessian(pot, n, kCluster.data(), kZ.data(), nullptr,
                      kBox.data()) == RGPOT_ENGINE_ERR_INVALID);
    e.destroy(pot);
  }
}

TEST_CASE("classical engine refuses a Hessian for a potential without one",
          "[engine][classical][hessian]") {
  Engine e;
  if (!open_engine("CLASSICAL", e)) {
    SKIP("no classical engine in this build");
  }
  REQUIRE(e.hessian != nullptr);
  RgpotEnginePot *pot = create(e, builtin_params("zbl"));
  REQUIRE(pot != nullptr);
  RgpotEngineCaps caps;
  caps.size = sizeof(caps);
  REQUIRE(e.caps(pot, &caps) == 0);
  REQUIRE(caps.analytic_hessian == 0);
  const std::array<double, 6> positions{0.0, 0.0, 0.0, 1.5, 0.0, 0.0};
  const std::array<int, 2> z{6, 6};
  std::array<double, 36> dense{};
  REQUIRE(e.hessian(pot, 2, positions.data(), z.data(), dense.data(),
                    kBox.data()) == RGPOT_ENGINE_ERR_UNSUPPORTED);
  REQUIRE(error_of(e, pot).find("no analytic Hessian") != std::string::npos);
  e.destroy(pot);
}

#ifdef RGPOT_HAS_WATER
namespace {

template <typename Pot>
void check_water(const Engine &e, const std::string &name,
                 const std::vector<double> &pos, const std::vector<int> &z) {
  INFO(name);
  std::string error;
  RgpotEnginePot *pot = create(e, builtin_params(name), &error);
  INFO(error);
  REQUIRE(pot != nullptr);
  const long n = static_cast<long>(z.size());
  std::vector<double> forces(3 * n, 0.0);
  double energy = 0.0;
  REQUIRE(e.force(pot, n, pos.data(), z.data(), forces.data(), &energy, nullptr,
                  kBox.data(), nullptr, nullptr) == 0);
  e.destroy(pot);

  Pot direct;
  rgpot::types::AtomMatrix positions(n, 3);
  for (long i = 0; i < n; ++i) {
    for (int d = 0; d < 3; ++d) {
      positions(i, d) = pos[3 * i + d];
    }
  }
  const std::array<std::array<double, 3>, 3> box = {
      {{40, 0, 0}, {0, 40, 0}, {0, 0, 40}}};
  auto [ref_e, ref_f, ref_v] = direct(positions, z, box);
  (void)ref_v;
  REQUIRE(energy == Catch::Approx(ref_e).margin(1e-12));
  for (long i = 0; i < n; ++i) {
    for (int d = 0; d < 3; ++d) {
      REQUIRE(forces[3 * i + d] == Catch::Approx(ref_f(i, d)).margin(1e-12));
    }
  }
}

} // namespace

TEST_CASE("classical engine serves the water potentials",
          "[engine][classical][water]") {
  Engine e;
  if (!open_engine("CLASSICAL", e)) {
    SKIP("no classical engine in this build");
  }
  // One distorted water, Angstrom. Order is H, H, O.
  const std::vector<double> water = {0.80, 0.10, 0.50, -0.70, 0.05,
                                     0.55, 0.0,  0.0,  0.0};
  check_water<rgpot::TIP4PPot>(e, "tip4p", water, {1, 1, 8});
  check_water<rgpot::SPCEPot>(e, "spce", water, {1, 1, 8});
  // TIP4P-Pt mirrors the charges in z = 0, so the water sits above the
  // platinum atom.
  const std::vector<double> on_pt = {0.80, 0.10, 2.50, -0.70, 0.05, 2.55,
                                     0.0,  0.0,  2.0,  0.0,   0.0,  0.0};
  check_water<rgpot::TIP4PPtPot>(e, "tip4p_pt", on_pt, {1, 1, 8, 78});
}
#endif

namespace {

/// A backend whose library is not installed: the engine is created and the
/// first evaluation fails with a reason.
void check_unavailable_engine(const std::string &key, const std::string &name,
                              const kj::Array<capnp::word> &params,
                              int reentrancy) {
  Engine e;
  if (!open_engine(key, e)) {
    SKIP("no " + name + " engine in this build");
  }
  check_identity(e, name);
  std::string error;
  RgpotEnginePot *pot = create(e, params, &error);
  INFO(error);
  REQUIRE(pot != nullptr);
  RgpotEngineCaps caps;
  caps.size = sizeof(caps);
  REQUIRE(e.caps(pot, &caps) == 0);
  REQUIRE(caps.reentrancy == reentrancy);
  REQUIRE(caps.periodic == 0);
  std::vector<double> forces(6, 0.0);
  double energy = 0.0;
  const double pos[6] = {0, 0, 0, 0, 0, 0.74};
  const int z[2] = {1, 1};
  const int rc = e.force(pot, 2, pos, z, forces.data(), &energy, nullptr,
                         kBox.data(), nullptr, nullptr);
  if (rc != 0) {
    REQUIRE(rc == 2);
    REQUIRE(!error_of(e, pot).empty());
  }
  char buf[65];
  REQUIRE(e.digest(pot, buf, sizeof(buf)) == 0);
  e.destroy(pot);
}

} // namespace

namespace {

struct TermSpec {
  std::string name;
  std::string builtin;
  double weight;
  bool enabled;
};

kj::Array<capnp::word> composite_params(const std::vector<TermSpec> &specs) {
  capnp::MallocMessageBuilder msg;
  auto p = msg.initRoot<::CompositeParams>();
  auto terms = p.initTerms(static_cast<unsigned>(specs.size()));
  for (unsigned i = 0; i < specs.size(); ++i) {
    terms[i].setName(specs[i].name);
    terms[i].setWeight(specs[i].weight);
    terms[i].setEnabled(specs[i].enabled);
    terms[i].initPot().initBuiltin().setName(specs[i].builtin);
  }
  return capnp::messageToFlatArray(msg);
}

} // namespace

TEST_CASE("composite engine sums weighted terms and reports each",
          "[engine][composite]") {
  Engine e;
  if (!open_engine("COMPOSITE", e)) {
    SKIP("no composite engine in this build");
  }
  check_identity(e, "composite");
  REQUIRE(e.last_components != nullptr);
  REQUIRE(e.component_name != nullptr);
  std::string error;
  RgpotEnginePot *pot = create(e,
                               composite_params({{"lj", "lj", 2.0, true},
                                                 {"morse", "morse", 1.0, false},
                                                 {"zbl", "zbl", -0.5, true}}),
                               &error);
  INFO(error);
  REQUIRE(pot != nullptr);
  auto set_cache = sym<decltype(&rgpot_engine_set_cache)>(
      e.handle, "rgpot_engine_set_cache");
  REQUIRE(set_cache(pot, "composite-cache") == RGPOT_ENGINE_ERR_UNSUPPORTED);
  RgpotEngineCaps caps;
  caps.size = sizeof(caps);
  REQUIRE(e.caps(pot, &caps) == 0);
  REQUIRE(caps.reentrancy >= 1);

  const long n = 5;
  REQUIRE(e.last_components(pot, nullptr, nullptr, 0) == 3);
  std::vector<double> forces(3 * n, 0.0);
  double energy = 0.0;
  REQUIRE(e.force(pot, n, kCluster.data(), kZ.data(), forces.data(), &energy,
                  nullptr, kBox.data(), nullptr, nullptr) == 0);

  rgpot::LJPot lj;
  rgpot::ZBLPot zbl;
  rgpot::types::AtomMatrix positions(n, 3);
  for (long i = 0; i < n; ++i) {
    for (int d = 0; d < 3; ++d) {
      positions(i, d) = kCluster[3 * i + d];
    }
  }
  const std::array<std::array<double, 3>, 3> box = {
      {{40, 0, 0}, {0, 40, 0}, {0, 0, 40}}};
  auto [lj_e, lj_f, lj_v] = lj(positions, kZ, box);
  auto [zbl_e, zbl_f, zbl_v] = zbl(positions, kZ, box);
  (void)lj_v;
  (void)zbl_v;
  const double tol = 1e-12 * (std::abs(lj_e) + std::abs(zbl_e) + 1.0);
  REQUIRE(energy == Catch::Approx(2.0 * lj_e - 0.5 * zbl_e).margin(tol));

  std::vector<RgpotEngineComponent> rec(3);
  std::vector<double> term_forces(3 * 3 * n, -1.0);
  REQUIRE(e.last_components(pot, rec.data(), term_forces.data(), 3) == 3);
  REQUIRE(rec[0].energy == Catch::Approx(lj_e).margin(tol));
  REQUIRE(rec[0].weight == 2.0);
  REQUIRE(rec[0].evaluated == 1);
  REQUIRE(rec[1].enabled == 0);
  REQUIRE(rec[1].evaluated == 0);
  REQUIRE(rec[1].energy == 0.0);
  REQUIRE(rec[2].energy == Catch::Approx(zbl_e).margin(tol));
  REQUIRE(rec[2].weight == -0.5);
  for (long i = 0; i < n; ++i) {
    for (int d = 0; d < 3; ++d) {
      const std::size_t k = static_cast<std::size_t>(3 * i + d);
      REQUIRE(term_forces[k] == Catch::Approx(lj_f(i, d)).margin(tol));
      REQUIRE(term_forces[3 * n + k] == 0.0);
      REQUIRE(term_forces[6 * n + k] == Catch::Approx(zbl_f(i, d)).margin(tol));
      REQUIRE(forces[k] ==
              Catch::Approx(2.0 * lj_f(i, d) - 0.5 * zbl_f(i, d)).margin(tol));
    }
  }
  // A short buffer gets the leading terms and the full count.
  RgpotEngineComponent first;
  REQUIRE(e.last_components(pot, &first, nullptr, 1) == 3);
  REQUIRE(first.energy == rec[0].energy);

  char name[4] = {0};
  REQUIRE(e.component_name(pot, 1, name, sizeof(name)) == 5);
  REQUIRE(std::string(name) == "mor");
  REQUIRE(e.component_name(pot, 3, name, sizeof(name)) == 0);
  REQUIRE(e.component_name(pot, -1, name, sizeof(name)) == 0);
  e.destroy(pot);

  REQUIRE(create(e, composite_params({{"x", "nonesuch", 1.0, true}}), &error) ==
          nullptr);
  REQUIRE(error.find("'x'") != std::string::npos);
  REQUIRE(error.find("nonesuch") != std::string::npos);
  // A disabled term is never built, so its backend need not exist.
  RgpotEnginePot *off =
      create(e, composite_params({{"lj", "lj", 1.0, true},
                                  {"x", "nonesuch", 1.0, false}}),
             &error);
  INFO(error);
  REQUIRE(off != nullptr);
  e.destroy(off);
}

TEST_CASE("composite engine takes D2 terms, force-only", "[engine][composite][d2]") {
  Engine e;
  if (!open_engine("COMPOSITE", e)) {
    SKIP("no composite engine in this build");
  }
  std::string error;
  RgpotEnginePot *pot = create(e,
                               composite_params({{"lj", "lj", 1.0, true},
                                                 {"d2", "d2", 1.0, true},
                                                 {"undo", "d2", -1.0, true}}),
                               &error);
  INFO(error);
  REQUIRE(pot != nullptr);
  const long n = 5;
  std::vector<double> forces(3 * n, 0.0);
  double energy = 0.0;
  REQUIRE(e.force(pot, n, kCluster.data(), kZ.data(), forces.data(), &energy,
                  nullptr, kBox.data(), nullptr, nullptr) == 0);
  std::vector<RgpotEngineComponent> rec(3);
  REQUIRE(e.last_components(pot, rec.data(), nullptr, 3) == 3);
  REQUIRE(rec[1].energy < 0.0);
  REQUIRE(rec[1].energy == rec[2].energy);
  // rgpot_engine_force requests no stress, so no term computes one.
  REQUIRE(rec[1].has_stress == 0);
  REQUIRE(rec[2].has_stress == 0);
  REQUIRE(energy == Catch::Approx(rec[0].energy).margin(1e-12));
  for (int k = 0; k < 9; ++k) {
    REQUIRE(rec[1].stress[k] == 0.0);
    REQUIRE(rec[2].stress[k] == 0.0);
  }
  e.destroy(pot);
}

#ifdef RGPOT_HAS_DFTD4
TEST_CASE("composite engine takes a D4 term", "[engine][composite][d4]") {
  Engine e;
  if (!open_engine("COMPOSITE", e)) {
    SKIP("no composite engine in this build");
  }
  std::string error;
  RgpotEnginePot *pot =
      create(e, composite_params({{"d4", "d4", 1.0, true}, {"d2", "d2", 0.0, false}}), &error);
  INFO(error);
  REQUIRE(pot != nullptr);
  const long n = 5;
  std::vector<double> forces(3 * n, 0.0);
  double energy = 0.0;
  REQUIRE(e.force(pot, n, kCluster.data(), kZ.data(), forces.data(), &energy,
                  nullptr, kBox.data(), nullptr, nullptr) == 0);
  std::vector<RgpotEngineComponent> rec(2);
  REQUIRE(e.last_components(pot, rec.data(), nullptr, 2) == 2);
  REQUIRE(rec[0].evaluated == 1);
  REQUIRE(rec[0].energy < 0.0);
  REQUIRE(rec[0].has_stress == 0);
  REQUIRE(rec[1].evaluated == 0);
  REQUIRE(energy == rec[0].energy);
  e.destroy(pot);
}
#endif

TEST_CASE("mopac engine", "[engine][mopac]") {
  check_unavailable_engine("MOPAC", "mopac", builtin_params("mopac"), 2);
}

TEST_CASE("mopac engine takes the settings of the mopac arm",
          "[engine][mopac]") {
  Engine e;
  if (!open_engine("MOPAC", e)) {
    SKIP("no mopac engine in this build");
  }
  const char *library = std::getenv("RGPOT_MOPACC_ENGINE");
  REQUIRE(library != nullptr);
  const std::string stand_in = library;

  // The stand-in returns 0.25 hartree, 0.01 for each unit of charge, 0.001
  // for each spin excitation and 0.0001 for each model above AM1.
  const auto energy = [&e](const std::string &path, const std::string &enginePath) {
    capnp::MallocMessageBuilder msg;
    auto params = msg.initRoot<::BuiltinParams>();
    params.setName("mopac");
    params.setLibrary(path);
    auto mopac = params.initConfig().initMopac();
    mopac.setCharge(1);
    mopac.setSpin(1);
    mopac.setModel(5);
    mopac.setEnginePath(enginePath);
    std::string error;
    RgpotEnginePot *pot = create(e, capnp::messageToFlatArray(msg), &error);
    INFO(error);
    REQUIRE(pot != nullptr);
    const double pos[6] = {0, 0, 0, 0, 0, 0.74};
    const int z[2] = {1, 1};
    std::vector<double> forces(6);
    double out = 0.0;
    const int rc = e.force(pot, 2, pos, z, forces.data(), &out, nullptr,
                           kBox.data(), nullptr, nullptr);
    INFO(error_of(e, pot));
    REQUIRE(rc == 0);
    e.destroy(pot);
    return out;
  };
  const auto expected = Catch::Approx(0.2611 * rgpot::units::HARTREE_TO_EV);
  REQUIRE(energy("", stand_in) == expected);
  REQUIRE(energy(stand_in, "/nonexistent/libmopacc.so") == expected);

  const auto refused = [&e](auto &&fill) {
    capnp::MallocMessageBuilder msg;
    auto params = msg.initRoot<::BuiltinParams>();
    params.setName("mopac");
    fill(params.initConfig());
    std::string error;
    REQUIRE(create(e, capnp::messageToFlatArray(msg), &error) == nullptr);
    return error;
  };
  REQUIRE(refused([](::PotentialConfig::Builder config) {
            config.initMopac().setEpsilon(78.4);
          }).find("epsilon") != std::string::npos);
  REQUIRE(refused([](::PotentialConfig::Builder config) {
            config.initXtb();
          }).find("arm xtb does not match potential 'mopac'") !=
          std::string::npos);
}

TEST_CASE("nwchem engine", "[engine][nwchem]") {
  capnp::MallocMessageBuilder msg;
  msg.initRoot<::NWChemParams>();
  check_unavailable_engine("NWCHEM", "nwchem", capnp::messageToFlatArray(msg),
                           2);
}

TEST_CASE("cpmd engine keeps orbitals separate by caller key",
          "[engine][cpmd][abi]") {
  Engine e;
  REQUIRE(open_engine("CPMD", e));
  check_identity(e, "cpmd");

  capnp::MallocMessageBuilder msg;
  auto p = msg.initRoot<::CPMDParams>();
  p.setFunctional("BLYP");
  p.setCutOffRy(70.0);
  RgpotEnginePot *pot = create(e, capnp::messageToFlatArray(msg));
  REQUIRE(pot != nullptr);

  RgpotEngineCaps caps{};
  caps.size = sizeof(caps);
  REQUIRE(e.caps(pot, &caps) == 0);
  REQUIRE(caps.orbital_selection == 1);

  const char *fake_path = std::getenv("RGPOT_CPMD_ENGINE");
  REQUIRE(fake_path != nullptr);
  void *fake = dlopen(fake_path, RTLD_NOW | RTLD_LOCAL);
  REQUIRE(fake != nullptr);
  auto last_key =
      sym<long long (*)()>(fake, "cpmdc_fake_last_orbital_key");
  auto generation =
      sym<long long (*)()>(fake, "cpmdc_fake_last_orbital_generation");

  const double pos[3] = {0.0, 0.0, 0.0};
  const int z[1] = {8};
  std::vector<double> forces(3);
  double energy = 0.0;
  auto evaluate = [&](long long key) {
    REQUIRE(e.select_orbitals(pot, key) == 0);
    REQUIRE(e.force(pot, 1, pos, z, forces.data(), &energy, nullptr,
                    kBox.data(), nullptr, nullptr) == 0);
    REQUIRE(last_key() == key);
    return generation();
  };

  REQUIRE(evaluate(7) == 1);
  REQUIRE(evaluate(19) == 1);
  REQUIRE(evaluate(7) == 2);

  dlclose(fake);
  e.destroy(pot);
}

TEST_CASE("cpmd engine omits orbital selection when the engine lacks it",
          "[engine][cpmd][abi]") {
  Engine e;
  REQUIRE(open_engine("CPMD", e));

  struct EnvRestore {
    const char *name;
    std::string value;
    bool had = false;
    explicit EnvRestore(const char *n) : name(n) {
      if (const char *v = std::getenv(n)) {
        had = true;
        value = v;
      }
      unsetenv(n);
    }
    ~EnvRestore() {
      if (had) {
        setenv(name, value.c_str(), 1);
      } else {
        unsetenv(name);
      }
    }
  };
  EnvRestore guard1("CPMDC_LIBRARY");
  EnvRestore guard2("RGPOT_CPMDC_ENGINE");
  EnvRestore guard3("RGPOT_CPMD_ENGINE");

  capnp::MallocMessageBuilder msg;
  auto p = msg.initRoot<::CPMDParams>();
  p.setFunctional("BLYP");
  p.setEnginePath("/nonexistent/libcpmdc.so");
  RgpotEnginePot *pot = create(e, capnp::messageToFlatArray(msg));
  REQUIRE(pot != nullptr);

  RgpotEngineCaps caps{};
  caps.size = sizeof(caps);
  REQUIRE(e.caps(pot, &caps) == 0);
  REQUIRE(caps.orbital_selection == 0);
  REQUIRE(e.select_orbitals(pot, 7) == RGPOT_ENGINE_ERR_UNSUPPORTED);
  REQUIRE(error_of(e, pot) == "backend has no orbital selection");
  e.destroy(pot);
}

TEST_CASE("engines show a message through the list of librgpot",
          "[engine][mopac][nwchem][cpmd][abi]") {
  const char *path = std::getenv("RGPOT_LIBRGPOT");
  if (path == nullptr) {
    SKIP("librgpot is a static archive");
  }
  // rgpot::abi::showEngineMessage(char const*, char const*). An engine that
  // defined it itself would repeat what librgpot has shown.
  const char *name = "_ZN5rgpot3abi17showEngineMessageEPKcS2_";
  void *rgpot = dlopen(path, RTLD_NOW | RTLD_LOCAL);
  REQUIRE(rgpot != nullptr);
  void *shared = dlsym(rgpot, name);
  REQUIRE(shared != nullptr);
  for (const char *key : {"MOPAC", "NWCHEM", "CPMD"}) {
    Engine e;
    INFO(key);
    REQUIRE(open_engine(key, e));
    REQUIRE(dlsym(e.handle, name) == shared);
  }
}

namespace testgpr = rgpot::testgpr;

namespace {

using GprFields = std::function<void(::GprModelParams::Builder)>;

/// A GprParams message with the fixed model that @p fill describes.
kj::Array<capnp::word> gpr_params(const GprFields &fill) {
  capnp::MallocMessageBuilder msg;
  fill(msg.initRoot<::GprParams>().initModel());
  return capnp::messageToFlatArray(msg);
}

/// One geometry of testgpr::kNumbers through rgpot_engine_force.
testgpr::Answer gpr_answer(const Engine &e, RgpotEnginePot *pot,
                           const std::vector<double> &x) {
  testgpr::Answer out;
  out.forces.assign(x.size(), 0.0);
  const int rc =
      e.force(pot, static_cast<long>(testgpr::kNumbers.size()), x.data(),
              testgpr::kNumbers.data(), out.forces.data(), &out.energy,
              &out.variance, kBox.data(), nullptr, nullptr);
  INFO(error_of(e, pot));
  REQUIRE(rc == RGPOT_ENGINE_OK);
  return out;
}

} // namespace

TEST_CASE("gpr_model engine serves the model of a GprParams message",
          "[engine][gpr]") {
  Engine e;
  if (!open_engine("GPR_MODEL", e)) {
    SKIP("no gpr_model engine in this build");
  }
  check_identity(e, "gpr_model");
  const testgpr::Scratch scratch;
  rgpot::GPRConfig config;
  config.library_path = testgpr::requiredEnv("RGPOT_GPRIDGE_FAKE");
  std::string source;
  SECTION("fitted to the rows of an archive") {
    source = config.training_path = scratch.file("rows.npz");
    rgpot::testio::save_npz(source, testgpr::archiveArrays(testgpr::rows(3)));
  }
  SECTION("restored from a trained state") {
    source = config.model_path = scratch.state("moving");
  }
  std::string error;
  RgpotEnginePot *pot =
      create(e, gpr_params([&](::GprModelParams::Builder model) {
               model.setLibraryPath(config.library_path);
               model.setTrainingPath(config.training_path);
               model.setModelPath(config.model_path);
             }),
             &error);
  INFO(error);
  REQUIRE(pot != nullptr);

  RgpotEngineCaps caps{};
  caps.size = sizeof(caps);
  REQUIRE(e.caps(pot, &caps) == 0);
  CHECK(caps.reentrancy == 1);
  CHECK(caps.batched == 1);
  CHECK(caps.analytic_hvp == 1);
  CHECK(caps.periodic == 0);
  CHECK(caps.stress == 0);
  CHECK(caps.jet_order == 0);

  // The answers are those of a GPRPot in this process, bit for bit.
  const rgpot::GPRPot direct(config);
  const long atoms = static_cast<long>(testgpr::kNumbers.size());
  const auto geometries = testgpr::queries(3);
  const auto want = testgpr::askAll(direct, testgpr::kNumbers, geometries);
  std::vector<double> places, cells, forces;
  for (std::size_t s = 0; s < geometries.size(); ++s) {
    INFO("geometry " << s);
    const auto got = gpr_answer(e, pot, geometries[s]);
    CHECK(got.energy == want[s].energy);
    CHECK(got.variance == want[s].variance);
    CHECK(got.forces == want[s].forces);
    places.insert(places.end(), geometries[s].begin(), geometries[s].end());
    cells.insert(cells.end(), kBox.begin(), kBox.end());
    forces.insert(forces.end(), want[s].forces.begin(), want[s].forces.end());
  }
  std::array<double, 3> energies{}, variances{};
  std::vector<double> batch(forces.size(), 0.0);
  REQUIRE(e.force_batch(pot, 3, atoms, places.data(), testgpr::kNumbers.data(),
                        batch.data(), energies.data(), variances.data(),
                        cells.data(), nullptr, nullptr) == RGPOT_ENGINE_OK);
  CHECK(batch == forces);
  for (std::size_t s = 0; s < geometries.size(); ++s) {
    CHECK(energies[s] == want[s].energy);
    CHECK(variances[s] == want[s].variance);
  }

  const std::vector<double> &x = geometries.front();
  std::vector<double> direction(x.size()), product(x.size()), action(x.size());
  for (std::size_t k = 0; k < x.size(); ++k) {
    direction[k] = std::sin(1.0 + static_cast<double>(k));
  }
  REQUIRE(e.hvp(pot, atoms, x.data(), testgpr::kNumbers.data(),
                direction.data(), product.data(),
                kBox.data()) == RGPOT_ENGINE_OK);
  direct.hessianVectorImpl({testgpr::kNumbers.size(), x.data(),
                            testgpr::kNumbers.data(), kBox.data()},
                           direction.data(), action.data());
  CHECK(product == action);

  char digest[65] = {0};
  CHECK(e.digest(pot, digest, sizeof(digest)) == 64);
  CHECK(std::string(digest) == rgpot::engine::Sha256::of_file(source));
  CHECK(e.set_charge_spin(pot, 0, 1) == RGPOT_ENGINE_ERR_UNSUPPORTED);

  // What the model does not know is an error with its reason and no number.
  const auto refused = [&](const std::vector<int> &numbers,
                           const std::vector<double> &where,
                           const std::string &why) {
    INFO(why);
    double energy = -1.0;
    std::vector<double> untouched(where.size(), -1.0);
    CHECK(e.force(pot, atoms, where.data(), numbers.data(), untouched.data(),
                  &energy, nullptr, kBox.data(), nullptr,
                  nullptr) == RGPOT_ENGINE_ERR_EVAL);
    CHECK_THAT(error_of(e, pot), Catch::Matchers::ContainsSubstring(why));
    CHECK(energy == -1.0);
    CHECK(untouched == std::vector<double>(where.size(), -1.0));
  };
  refused({8, 1, 1, 7, 8}, x, "atom 3 is N, which is not in the training set");
  auto far = x;
  far[0] -= 6.0;
  refused(testgpr::kNumbers, far, "no training row is close to the geometry");
  CHECK(gpr_answer(e, pot, x).energy == want.front().energy);
  e.destroy(pot);
}

TEST_CASE("gpr_model engine says why it serves no model", "[engine][gpr]") {
  Engine e;
  if (!open_engine("GPR_MODEL", e)) {
    SKIP("no gpr_model engine in this build");
  }
  const auto refused = [&](const kj::Array<capnp::word> &words,
                           const std::string &why) {
    INFO(why);
    std::string error;
    RgpotEnginePot *pot = create(e, words, &error);
    CHECK(pot == nullptr);
    CHECK_THAT(error, Catch::Matchers::ContainsSubstring(why));
    e.destroy(pot);
  };
  // gpridge's own engine reads the same message and learns from the oracle.
  capnp::MallocMessageBuilder learning;
  learning.initRoot<::GprParams>().initOracle().initBuiltin().setName("morse");
  refused(capnp::messageToFlatArray(learning),
          "the gpr arm sets oracle, and rgpot serves the fixed model");

  const testgpr::Scratch scratch;
  const std::string rows = scratch.file("rows.npz");
  rgpot::testio::save_npz(rows, testgpr::archiveArrays(testgpr::rows(3)));
  const std::string library = testgpr::requiredEnv("RGPOT_GPRIDGE_FAKE");
  const std::string older = testgpr::requiredEnv("RGPOT_GPRIDGE_FAKE_MINOR12");
  const std::vector<std::pair<GprFields, std::string>> cases = {
      {[](auto) {}, "set one of model_path and training_path"},
      {[&](auto model) {
         model.setTrainingPath(rows);
         model.setLibraryPath(library);
         model.setLikelihoodNoiseVariance(0.0);
       },
       "likelihood_noise_variance is 0"},
      {[&](auto model) {
         model.setTrainingPath(rows);
         model.setLibraryPath("/nonexistent/libgpridge.so");
       },
       "libgpridge not loaded (tried /nonexistent/libgpridge.so)"},
      {[&](auto model) {
         model.setTrainingPath(rows);
         model.setLibraryPath(older);
       },
       "gpridge C ABI 1.12, and this build needs 1.26 or a later 1.x"},
      {[&](auto model) {
         model.setModelPath("/nonexistent/state.npz");
         model.setLibraryPath(library);
       },
       "cannot read trained state /nonexistent/state.npz"},
  };
  for (const auto &[fill, why] : cases) {
    refused(gpr_params(fill), why);
  }
}

TEST_CASE("gpridge answers through the gpr_model engine",
          "[engine][gpr][gpridge]") {
  Engine e;
  if (!open_engine("GPR_MODEL", e)) {
    SKIP("no gpr_model engine in this build");
  }
  const std::string library = testgpr::gpridgeLibrary();
  const testgpr::Scratch scratch;
  const testgpr::StoredState state = testgpr::storedStates().front();
  REQUIRE(state.name == "moving");
  const std::string path = scratch.state(state.name);
  std::string error;
  RgpotEnginePot *pot =
      create(e, gpr_params([&](::GprModelParams::Builder model) {
               model.setLibraryPath(library);
               model.setModelPath(path);
             }),
             &error);
  INFO(error);
  REQUIRE(pot != nullptr);
  const testgpr::Posterior posterior(state, rgpot::GPRConfig{}.jitter_variance);
  for (const auto &[x, energy, gradient] : testgpr::predictionsOf(state.name)) {
    const auto got = gpr_answer(e, pot, x);
    const auto bound = posterior.at(x);
    CHECK(std::abs(got.energy - energy) <= bound.energy_error);
    REQUIRE(got.forces.size() == gradient.size());
    double miss = 0.0;
    for (std::size_t k = 0; k < gradient.size(); ++k) {
      miss = std::max(miss, std::abs(got.forces[k] + gradient[k]));
    }
    CHECK(miss <= bound.gradient_error);
    CHECK(got.variance > 0.0);
  }
  e.destroy(pot);
}

TEST_CASE("skala engine", "[engine][skala]") {
  capnp::MallocMessageBuilder msg;
  auto p = msg.initRoot<::NWChemParams>();
  p.setBasis("def2-svp");
  check_unavailable_engine("SKALA", "skala", capnp::messageToFlatArray(msg), 2);

  Engine e;
  REQUIRE(open_engine("SKALA", e));
  capnp::MallocMessageBuilder msg2;
  msg2.initRoot<::NWChemParams>();
  RgpotEnginePot *pot = create(e, capnp::messageToFlatArray(msg2));
  REQUIRE(pot != nullptr);
  REQUIRE(e.set_charge_spin(pot, 0, 0) == 3);
  REQUIRE(error_of(e, pot).find(">= 1") != std::string::npos);
  REQUIRE(e.set_charge_spin(pot, -1, 2) == 0);
  REQUIRE(e.set_num_threads(pot, 1, 1) == 3);
  e.destroy(pot);

  for (const int bad : {0, -1}) {
    INFO("multiplicity " << bad);
    capnp::MallocMessageBuilder invalid;
    auto params = invalid.initRoot<::NWChemParams>();
    params.setMultiplicity(bad);
    std::string error;
    pot = create(e, capnp::messageToFlatArray(invalid), &error);
    REQUIRE(pot == nullptr);
    REQUIRE(error.find(">= 1") != std::string::npos);
  }
}

TEST_CASE("skala engine refuses the NWChemParams fields it does not read",
          "[engine][skala]") {
  Engine e;
  if (!open_engine("SKALA", e)) {
    SKIP("no skala engine in this build");
  }
  const auto error = [&e](auto &&fill) {
    capnp::MallocMessageBuilder msg;
    fill(msg.initRoot<::NWChemParams>());
    std::string reason;
    RgpotEnginePot *pot = create(e, capnp::messageToFlatArray(msg), &reason);
    if (pot != nullptr) {
      e.destroy(pot);
    }
    REQUIRE((pot == nullptr) == !reason.empty());
    return reason;
  };
  const std::string all = error([](::NWChemParams::Builder p) {
    p.setTheory("mp2");
    p.setScfType("pbe0");
    p.setMemoryMb(4000);
    p.setScratchDir("/scratch");
    p.setPermanentDir("/permanent");
    p.initInputBlocks(1).set(0, "dft\n grid fine\nend");
    p.initInputStanzas(1);
  });
  REQUIRE(all == "SkalaPot does not take NWChemParams theory, scfType, "
                 "memoryMb, scratchDir, permanentDir, inputBlocks, "
                 "inputStanzas");
  REQUIRE(error([](::NWChemParams::Builder p) {
            p.setTheory("DFT");
            p.setScfType("uhf");
            p.setMultiplicity(3);
            p.setTitle("triplet");
          }).empty());
}

TEST_CASE("xtb engine matches the generic table contract", "[engine][xtb]") {
  Engine e;
  if (!open_engine("XTB", e)) {
    SKIP("no xtb engine in this build");
  }
  check_identity(e, "xtb");
  RgpotEnginePot *pot = create(e, builtin_params("xtb"));
  REQUIRE(pot != nullptr);
  RgpotEngineCaps caps;
  caps.size = sizeof(caps);
  REQUIRE(e.caps(pot, &caps) == 0);
  REQUIRE(caps.reentrancy == 1);
  // The molecule is non-periodic, so the engine does not advertise stress.
  REQUIRE(caps.stress == 0);

  // Water, Angstrom.
  const double pos[9] = {0.0,     0.0, 0.1173,  0.0,    0.7572,
                         -0.4692, 0.0, -0.7572, -0.4692};
  const int z[3] = {8, 1, 1};
  const std::array<double, 9> box = {20, 0, 0, 0, 20, 0, 0, 0, 20};
  std::vector<double> forces(9, 0.0);
  double energy = 0.0;
  REQUIRE(e.force(pot, 3, pos, z, forces.data(), &energy, nullptr, box.data(),
                  nullptr, nullptr) == 0);
  REQUIRE(energy < -100.0); // eV, GFN2 water is about -137 eV
  e.destroy(pot);

  std::string error;
  REQUIRE(create(e, xtb_params("nonesuch"), &error) == nullptr);
  REQUIRE(error.find("unknown method 'nonesuch'") != std::string::npos);
  RgpotEnginePot *gfn1 = create(e, xtb_params("gfn1"), &error);
  INFO(error);
  REQUIRE(gfn1 != nullptr);
  double gfn1_energy = 0.0;
  REQUIRE(e.force(gfn1, 3, pos, z, forces.data(), &gfn1_energy, nullptr,
                  box.data(), nullptr, nullptr) == 0);
  REQUIRE(gfn1_energy != energy);
  e.destroy(gfn1);
}

TEST_CASE("dxtb engine matches the generic table contract", "[engine][dxtb]") {
  Engine e;
  if (!open_engine("DXTB", e)) {
    SKIP("no dxtb engine in this build");
  }
  check_identity(e, "dxtb");
  // The test environment selects a Python with the dxtb runtime.
  REQUIRE(sym<int (*)()>(e.handle, "rgpot_engine_available")() == 1);
  std::string error;
  RgpotEnginePot *pot = create(e, builtin_params("dxtb"), &error);
  INFO(error);
  REQUIRE(pot != nullptr);
  RgpotEngineCaps caps;
  caps.size = sizeof(caps);
  REQUIRE(e.caps(pot, &caps) == 0);
  REQUIRE(caps.reentrancy == 1);
  REQUIRE(caps.periodic == 0);
  REQUIRE(caps.analytic_hvp == 1);

  // H2, Angstrom.
  const double pos[6] = {0.0, 0.0, -0.37, 0.0, 0.0, 0.37};
  const int z[2] = {1, 1};
  std::vector<double> forces(6, 0.0);
  double energy = 0.0;
  REQUIRE(e.force(pot, 2, pos, z, forces.data(), &energy, nullptr, kBox.data(),
                  nullptr, nullptr) == 0);
  REQUIRE(energy < 0.0);
  REQUIRE(forces[2] == Catch::Approx(-forces[5]));

  REQUIRE(e.set_charge_spin(pot, 0, 0) == 3);
  REQUIRE(error_of(e, pot).find(">= 1") != std::string::npos);
  double again = 0.0;
  REQUIRE(e.force(pot, 2, pos, z, forces.data(), &again, nullptr, kBox.data(),
                  nullptr, nullptr) == 0);
  REQUIRE(again == energy);
  REQUIRE(e.set_charge_spin(pot, 1, 2) == 0);
  e.destroy(pot);

  REQUIRE(create(e, xtb_params("gfn0", "dxtb"), &error) == nullptr);
  REQUIRE(error.find("gfn1 or gfn2") != std::string::npos);
  for (const char *method : {"gfn1-xtb", "gfn2-xtb"}) {
    INFO(method);
    RgpotEnginePot *named = create(e, xtb_params(method, "dxtb"), &error);
    INFO(error);
    REQUIRE(named != nullptr);
    e.destroy(named);
  }
}

// A dissociated ammonia tetramer whose GFN2 SCC does not converge at
// 300 K in 48 iterations (CppCore/tests/XTBPotTest.cc).
const double kAmmoniaPos[48] = {
    -1.66532428, 0.54889027,  -2.03940010, 0.11165024,  2.04946110,
    1.43904553,  -0.42884806, 2.72524649,  0.30972045,  1.43338889,
    2.19082068,  0.90531718,  0.53411760,  1.59058476,  -4.48817656,
    -0.62302497, 2.69900828,  -3.26741719, 1.34429373,  3.32407404,
    -1.22950979, -0.35527480, 1.88804157,  -4.87298828, 1.47996713,
    0.55484625,  3.71752121,  1.28956128,  -0.72444169, 2.95951158,
    -0.20031872, 0.12475055,  3.35919321,  1.70295493,  -0.38386526,
    4.03334277,  -2.71341888, -5.98849237, 1.22333256,  -1.72758892,
    -6.21046903, 1.63826395,  -1.69113306, -6.08127583, -0.32892162,
    -2.20633610, -6.61433582, 0.61469530};
const int kAmmoniaZ[16] = {7, 1, 1, 1, 7, 1, 1, 1, 7, 1, 1, 1, 7, 1, 1, 1};

TEST_CASE("xtb engine flags a rescued SCC and fails it with the rescue off",
          "[engine][xtb][scc]") {
  Engine e;
  if (!open_engine("XTB", e)) {
    SKIP("no xtb engine in this build");
  }
  using LastFlags = long (*)(const RgpotEnginePot *, uint64_t *, long);
  using SetRescue = int (*)(RgpotEnginePot *, int);
  using Revision = const char *(*)();
  auto last_flags = reinterpret_cast<LastFlags>(
      dlsym(e.handle, "rgpot_engine_last_eval_flags"));
  auto set_rescue = reinterpret_cast<SetRescue>(
      dlsym(e.handle, "rgpot_engine_set_scc_rescue"));
  auto revision = reinterpret_cast<Revision>(
      dlsym(e.handle, "rgpot_engine_source_revision"));
  REQUIRE(last_flags != nullptr);
  REQUIRE(set_rescue != nullptr);
  REQUIRE(revision != nullptr);
  REQUIRE(std::string(revision()).size() > 0);

  const double *pos = kAmmoniaPos;
  const int *z = kAmmoniaZ;
  const std::array<double, 9> box = {60, 0, 0, 0, 60, 0, 0, 0, 60};
  const double water[9] = {0.0,     0.0, 0.1173,  0.0,    0.7572,
                           -0.4692, 0.0, -0.7572, -0.4692};
  const int wz[3] = {8, 1, 1};
  std::vector<double> forces(48, 0.0);
  double energy = 0.0;
  uint64_t flags = ~uint64_t{0};

  RgpotEnginePot *pot = create(e, xtb_hard_scc_params());
  REQUIRE(pot != nullptr);
  REQUIRE(last_flags(pot, nullptr, 0) == 0);
  REQUIRE(e.force(pot, 16, pos, z, forces.data(), &energy, nullptr, box.data(),
                  nullptr, nullptr) == 0);
  REQUIRE(std::isfinite(energy));
  REQUIRE(last_flags(pot, &flags, 1) == 1);
  REQUIRE((flags & RGPOT_ENGINE_EVAL_SCC_RESCUED) != 0);
  REQUIRE(e.force(pot, 3, water, wz, forces.data(), &energy, nullptr,
                  box.data(), nullptr, nullptr) == 0);
  REQUIRE(last_flags(pot, &flags, 1) == 1);
  REQUIRE(flags == 0);

  REQUIRE(set_rescue(pot, 0) == 0);
  REQUIRE(e.force(pot, 16, pos, z, forces.data(), &energy, nullptr, box.data(),
                  nullptr, nullptr) == 2);
  REQUIRE(error_of(e, pot).find("SCC rescue disabled") != std::string::npos);
  REQUIRE(last_flags(pot, nullptr, 0) == 0);
  REQUIRE(e.force(pot, 3, water, wz, forces.data(), &energy, nullptr,
                  box.data(), nullptr, nullptr) == 0);
  REQUIRE(set_rescue(pot, 1) == 0);
  e.destroy(pot);
}

TEST_CASE("xtb result cache never serves across an SCC rescue switch",
          "[engine][xtb][scc][cache][cache-db]") {
  Engine e;
  if (!open_engine("XTB", e)) {
    SKIP("no xtb engine in this build");
  }
#ifndef RGPOT_HAS_CACHE
  SKIP("this build has no result cache");
#else
  auto set_rescue = sym<decltype(&rgpot_engine_set_scc_rescue)>(
      e.handle, "rgpot_engine_set_scc_rescue");
  auto last_flags = sym<decltype(&rgpot_engine_last_eval_flags)>(
      e.handle, "rgpot_engine_last_eval_flags");
  auto set_cache = sym<decltype(&rgpot_engine_set_cache)>(
      e.handle, "rgpot_engine_set_cache");
  auto cache_counts = sym<decltype(&rgpot_engine_cache_counts)>(
      e.handle, "rgpot_engine_cache_counts");
  const auto counts = [&](RgpotEnginePot *pot) {
    uint64_t computed = 0;
    uint64_t served = 0;
    REQUIRE(cache_counts(pot, &computed, &served) == 0);
    return std::pair{computed, served};
  };
  using Counts = std::pair<uint64_t, uint64_t>;
  const std::array<double, 9> box = {60, 0, 0, 0, 60, 0, 0, 0, 60};
  std::vector<double> forces(48, 0.0);
  double energy = 0.0;
  uint64_t flags = 0;
  const auto ammonia = [&](RgpotEnginePot *pot) {
    return e.force(pot, 16, kAmmoniaPos, kAmmoniaZ, forces.data(), &energy,
                   nullptr, box.data(), nullptr, nullptr);
  };

  RgpotEnginePot *pot = create(e, xtb_hard_scc_params());
  REQUIRE(pot != nullptr);
  rgpot::tests::TestTempDir directory("rgpot-xtb-rescue-cache");
  const std::string db = (directory.path() / "results").string();
  REQUIRE(set_cache(pot, db.c_str()) == 0);

  REQUIRE(ammonia(pot) == 0);
  CHECK(counts(pot) == Counts{1, 0});
  REQUIRE(ammonia(pot) == 0);
  CHECK(counts(pot) == Counts{1, 1});
  REQUIRE(last_flags(pot, &flags, 1) == 1);
  CHECK(flags == RGPOT_ENGINE_EVAL_CACHED);

  // A stale hit would answer the rescued energy here. With the rescue off
  // the key is new, so the SCC runs and fails.
  REQUIRE(set_rescue(pot, 0) == 0);
  REQUIRE(ammonia(pot) == 2);
  CHECK(error_of(e, pot).find("SCC rescue disabled") != std::string::npos);
  CHECK(counts(pot) == Counts{1, 1});

  REQUIRE(set_rescue(pot, 1) == 0);
  REQUIRE(ammonia(pot) == 0);
  CHECK(counts(pot) == Counts{1, 2});
  e.destroy(pot);
#endif
}

TEST_CASE("metatomic engine keeps its own table and adds the generic one",
          "[engine][metatomic]") {
  Engine e;
  if (!open_engine("METATOMIC", e)) {
    SKIP("no metatomic engine in this build");
  }
  check_identity(e, "metatomic");
  // The Metatomic-specific table is still exported.
  REQUIRE(dlsym(e.handle, "rgpot_mta_abi_version") != nullptr);
  REQUIRE(dlsym(e.handle, "rgpot_mta_create") != nullptr);

  std::string error;
  capnp::MallocMessageBuilder empty;
  empty.initRoot<::MetatomicParams>();
  REQUIRE(create(e, capnp::messageToFlatArray(empty), &error) == nullptr);
  REQUIRE(error.find("modelPath") != std::string::npos);

  // The new fields are readable on the wire.
  capnp::MallocMessageBuilder full;
  auto p = full.initRoot<::MetatomicParams>();
  p.setNSymmetryRotations(4);
  p.setRandomRotation(true);
  p.setSo3ProbeScatter(true);
  p.setTorchDeterminism(::MetatomicParams::TorchDeterminism::DETERMINISTIC);
  p.setIntraopThreads(2);
  p.setInteropThreads(1);
  capnp::MallocMessageBuilder copy;
  copy.setRoot(p.asReader());
  auto r = copy.getRoot<::MetatomicParams>();
  REQUIRE(r.getNSymmetryRotations() == 4);
  REQUIRE(r.getTorchDeterminism() ==
          ::MetatomicParams::TorchDeterminism::DETERMINISTIC);
  REQUIRE(r.getIntraopThreads() == 2);
}

namespace {

/// A model the build exports next to the Metatomic engine.
std::string mta_model(const char *key) {
  const char *path = std::getenv(key);
  INFO(key << " is unset; the build sets it with RGPOT_ENGINE_METATOMIC");
  REQUIRE(path != nullptr);
  return path;
}

kj::Array<capnp::word> metatomic_params(const std::string &model,
                                        int charge = 0, int spin = 1,
                                        bool attach_system_extras = false) {
  capnp::MallocMessageBuilder msg;
  auto p = msg.initRoot<::MetatomicParams>();
  p.setModelPath(model);
  p.setCharge(charge);
  p.setSpin(spin);
  p.setAttachSystemExtras(attach_system_extras);
  return capnp::messageToFlatArray(msg);
}

// An isolated H and O, Angstrom. A model that reads both gives
// E = 2.5 + 10 * charge + multiplicity eV; the forces are -positions.
const double kPair[6] = {0.0, 0.0, 1.0, 0.0, 2.0, 0.0};
const int kPairZ[2] = {1, 8};
const std::array<double, 9> kNoCell = {};

double pair_energy(const Engine &e, RgpotEnginePot *pot) {
  std::vector<double> forces(6, 0.0);
  double energy = 0.0;
  const int rc = e.force(pot, 2, kPair, kPairZ, forces.data(), &energy, nullptr,
                         kNoCell.data(), nullptr, nullptr);
  INFO(error_of(e, pot));
  REQUIRE(rc == 0);
  for (int k = 0; k < 6; ++k) {
    REQUIRE(forces[k] == Catch::Approx(-kPair[k]).margin(1e-12));
  }
  return energy;
}

/// Two copies of the pair in one call, which is one model forward.
std::array<double, 2> pair_batch_energies(const Engine &e,
                                          RgpotEnginePot *pot) {
  std::vector<double> R(kPair, kPair + 6);
  R.insert(R.end(), kPair, kPair + 6);
  std::vector<double> cells(18, 0.0), forces(12, 0.0);
  std::array<double, 2> energies = {0.0, 0.0};
  const int rc =
      e.force_batch(pot, 2, 2, R.data(), kPairZ, forces.data(), energies.data(),
                    nullptr, cells.data(), nullptr, nullptr);
  INFO(error_of(e, pot));
  REQUIRE(rc == 0);
  return energies;
}

} // namespace

TEST_CASE("metatomic charge and spin reach a model that reads them",
          "[engine][metatomic][charge]") {
  Engine e;
  if (!open_engine("METATOMIC", e)) {
    SKIP("no metatomic engine in this build");
  }
  const std::string model = mta_model("MTA_CHARGE_SPIN_PT");
  std::string error;
  for (const int bad : {0, -1}) {
    INFO("spin " << bad);
    RgpotEnginePot *invalid =
        create(e, metatomic_params(model, 0, bad), &error);
    REQUIRE(invalid == nullptr);
    REQUIRE(error.find(">= 1") != std::string::npos);
    REQUIRE(error.find(std::to_string(bad)) != std::string::npos);
  }
  RgpotEnginePot *pot = create(e, metatomic_params(model), &error);
  INFO(error);
  REQUIRE(pot != nullptr);
  CHECK(pair_energy(e, pot) == Catch::Approx(3.5));
  CHECK(e.set_charge_spin(pot, 0, 0) == 3);
  CHECK(error_of(e, pot).find(">= 1") != std::string::npos);
  CHECK(pair_energy(e, pot) == Catch::Approx(3.5));

  REQUIRE(e.set_charge_spin(pot, -1, 3) == 0);
  CHECK(pair_energy(e, pot) == Catch::Approx(-4.5));
  const auto batch = pair_batch_energies(e, pot);
  CHECK(batch[0] == Catch::Approx(-4.5));
  CHECK(batch[1] == Catch::Approx(-4.5));
  REQUIRE(e.set_charge_spin(pot, 0, 1) == 0);
  CHECK(pair_energy(e, pot) == Catch::Approx(3.5));
  e.destroy(pot);

  // MetatomicParams.charge and spin hold until the first set_charge_spin.
  pot = create(e, metatomic_params(model, 1, 2), &error);
  REQUIRE(pot != nullptr);
  CHECK(pair_energy(e, pot) == Catch::Approx(14.5));
  e.destroy(pot);

  // The multiplicity also reaches a model that reads it as rgpot::spin.
  pot = create(e, metatomic_params(mta_model("MTA_SPIN_PT")), &error);
  REQUIRE(pot != nullptr);
  REQUIRE(e.set_charge_spin(pot, 0, 3) == 0);
  CHECK(pair_energy(e, pot) == Catch::Approx(5.5));
  e.destroy(pot);

  // attachSystemExtras hands both to a model that reads them without
  // declaring them.
  pot = create(e, metatomic_params(mta_model("MTA_UNDECLARED_PT"), -1, 3, true),
               &error);
  REQUIRE(pot != nullptr);
  CHECK(pair_energy(e, pot) == Catch::Approx(-4.5));
  REQUIRE(e.set_charge_spin(pot, 1, 2) == 0);
  CHECK(pair_energy(e, pot) == Catch::Approx(14.5));
  e.destroy(pot);
}

TEST_CASE("metatomic result cache never serves across a charge or spin change",
          "[engine][metatomic][charge][cache]") {
  Engine e;
  if (!open_engine("METATOMIC", e)) {
    SKIP("no metatomic engine in this build");
  }
#ifndef RGPOT_HAS_CACHE
  SKIP("this build has no result cache");
#else
  auto set_cache = sym<decltype(&rgpot_engine_set_cache)>(
      e.handle, "rgpot_engine_set_cache");
  auto cache_counts = sym<decltype(&rgpot_engine_cache_counts)>(
      e.handle, "rgpot_engine_cache_counts");
  const auto counts = [&](RgpotEnginePot *pot) {
    uint64_t computed = 0;
    uint64_t served = 0;
    REQUIRE(cache_counts(pot, &computed, &served) == 0);
    return std::pair{computed, served};
  };
  using Counts = std::pair<uint64_t, uint64_t>;

  std::string error;
  RgpotEnginePot *pot =
      create(e, metatomic_params(mta_model("MTA_CHARGE_SPIN_PT")), &error);
  INFO(error);
  REQUIRE(pot != nullptr);
  rgpot::tests::TestTempDir directory("rgpot-metatomic-cache");
  const std::string db = (directory.path() / "results").string();
  REQUIRE(set_cache(pot, db.c_str()) == 0);

  CHECK(pair_energy(e, pot) == Catch::Approx(3.5));
  CHECK(counts(pot) == Counts{1, 0});
  CHECK(pair_energy(e, pot) == Catch::Approx(3.5));
  CHECK(counts(pot) == Counts{1, 1});

  // A stale hit would answer 3.5 here. The new charge and spin are a new key,
  // so the kernel runs again.
  REQUIRE(e.set_charge_spin(pot, -1, 3) == 0);
  CHECK(pair_energy(e, pot) == Catch::Approx(-4.5));
  CHECK(counts(pot) == Counts{2, 1});
  CHECK(pair_energy(e, pot) == Catch::Approx(-4.5));
  CHECK(counts(pot) == Counts{2, 2});
  const auto batch = pair_batch_energies(e, pot);
  CHECK(batch[0] == Catch::Approx(-4.5));
  CHECK(batch[1] == Catch::Approx(-4.5));
  CHECK(counts(pot).first == 2);

  // Each of the charge and the spin changes the key on its own, and returning
  // to the first values finds the first entry again.
  REQUIRE(e.set_charge_spin(pot, -1, 1) == 0);
  CHECK(pair_energy(e, pot) == Catch::Approx(-6.5));
  CHECK(counts(pot).first == 3);
  REQUIRE(e.set_charge_spin(pot, 0, 3) == 0);
  CHECK(pair_energy(e, pot) == Catch::Approx(5.5));
  CHECK(counts(pot).first == 4);
  REQUIRE(e.set_charge_spin(pot, 0, 1) == 0);
  const auto served = counts(pot).second;
  CHECK(pair_energy(e, pot) == Catch::Approx(3.5));
  CHECK(counts(pot) == Counts{4, served + 1});
  e.destroy(pot);
#endif
}

TEST_CASE("metatomic engine refuses a charge or spin its model does not read",
          "[engine][metatomic][charge]") {
  Engine e;
  if (!open_engine("METATOMIC", e)) {
    SKIP("no metatomic engine in this build");
  }
  std::string error;

  // Declares neither, so the model sees neither and there is none to change.
  // The undeclared model reads its defaults, charge 0 and multiplicity 1.
  for (const auto &[key, energy] :
       {std::pair{"MTA_PLAIN_PT", 2.5}, std::pair{"MTA_UNDECLARED_PT", 3.5}}) {
    INFO(key);
    RgpotEnginePot *pot = create(e, metatomic_params(mta_model(key)), &error);
    INFO(error);
    REQUIRE(pot != nullptr);
    CHECK(e.set_charge_spin(pot, -1, 3) == 3);
    CHECK(!error_of(e, pot).empty());
    CHECK(e.set_charge_spin(pot, 0, 1) == 3);
    CHECK(pair_energy(e, pot) == Catch::Approx(energy));
    e.destroy(pot);
  }

  // Reads the charge only: the multiplicity must stay 1, and a refused
  // setting changes nothing.
  RgpotEnginePot *pot =
      create(e, metatomic_params(mta_model("MTA_CHARGE_PT")), &error);
  REQUIRE(pot != nullptr);
  CHECK(e.set_charge_spin(pot, -1, 1) == 0);
  CHECK(pair_energy(e, pot) == Catch::Approx(-7.5));
  CHECK(e.set_charge_spin(pot, 1, 3) == 3);
  CHECK(error_of(e, pot).find("spin") != std::string::npos);
  CHECK(pair_energy(e, pot) == Catch::Approx(-7.5));
  e.destroy(pot);

  // Reads the multiplicity only: the charge must stay 0.
  pot = create(e, metatomic_params(mta_model("MTA_SPIN_PT")), &error);
  REQUIRE(pot != nullptr);
  CHECK(e.set_charge_spin(pot, -1, 3) == 3);
  CHECK(error_of(e, pot).find("charge") != std::string::npos);
  CHECK(pair_energy(e, pot) == Catch::Approx(3.5));
  e.destroy(pot);

  // The same holds for the values in MetatomicParams: create fails.
  for (const auto &[key, charge, spin, word] :
       {std::tuple{"MTA_PLAIN_PT", -1, 1, "charge"},
        std::tuple{"MTA_CHARGE_PT", 0, 2, "spin"},
        std::tuple{"MTA_SPIN_PT", 1, 1, "charge"}}) {
    INFO(key << " charge " << charge << " spin " << spin);
    error.clear();
    pot = create(e, metatomic_params(mta_model(key), charge, spin), &error);
    CHECK(pot == nullptr);
    CHECK(error.find(word) != std::string::npos);
    if (pot != nullptr) {
      e.destroy(pot);
    }
  }
}

TEST_CASE("metatomic engine reads the length unit and refuses other outputs",
          "[engine][metatomic]") {
  Engine e;
  if (!open_engine("METATOMIC", e)) {
    SKIP("no metatomic engine in this build");
  }
  const char *model = std::getenv("MTA_PLAIN_PT");
  REQUIRE(model != nullptr);
  const auto message = [model](auto &&fill) {
    capnp::MallocMessageBuilder msg;
    auto p = msg.initRoot<::MetatomicParams>();
    p.setModelPath(model);
    fill(p);
    return capnp::messageToFlatArray(msg);
  };
  std::string error;
  REQUIRE(create(e, message([](::MetatomicParams::Builder p) {
                   p.setLengthUnit("furlong");
                 }),
                 &error) == nullptr);
  REQUIRE(error.find("furlong") != std::string::npos);
  REQUIRE(create(e, message([](::MetatomicParams::Builder p) {
                   p.initOutputs(1)[0].setName("features");
                 }),
                 &error) == nullptr);
  REQUIRE(error.find("outputs") != std::string::npos);
  RgpotEnginePot *pot = create(e, message([](::MetatomicParams::Builder p) {
                                 p.initOutputs(1)[0].setName("energy");
                               }),
                               &error);
  INFO(error);
  REQUIRE(pot != nullptr);
  e.destroy(pot);
}

TEST_CASE("metatomic engine exposes analytic HVP and Hessian",
          "[engine][metatomic][hvp]") {
  Engine e;
  if (!open_engine("METATOMIC", e)) {
    SKIP("no metatomic engine in this build");
  }
  std::string error;

  // 1. Plain harmonic model: E = 0.5 * sum(pos^2) -> exact Hessian I_6.
  {
    RgpotEnginePot *pot =
        create(e, metatomic_params(mta_model("MTA_PLAIN_PT")), &error);
    INFO(error);
    REQUIRE(pot != nullptr);

    RgpotEngineCaps caps{};
    caps.size = sizeof(caps);
    REQUIRE(e.caps(pot, &caps) == 0);
    REQUIRE(caps.analytic_hvp == 1);

    const double v[6] = {1.5, -2.25, 0.75, -0.5, 3.0, -1.25};
    double hv[6] = {0.0};
    REQUIRE(e.hvp(pot, 2, kPair, kPairZ, v, hv, kNoCell.data()) == 0);
    for (int k = 0; k < 6; ++k) {
      REQUIRE(hv[k] == Catch::Approx(v[k]).margin(1e-12));
    }

    // Overlapping direction and output buffers must be rejected.
    double overlap[6] = {1.0, 2.0, 3.0, 4.0, 5.0, 6.0};
    REQUIRE(e.hvp(pot, 2, kPair, kPairZ, overlap, overlap, kNoCell.data()) ==
            RGPOT_ENGINE_ERR_INVALID);

    double H[36] = {0.0};
    REQUIRE(e.hessian(pot, 2, kPair, kPairZ, H, kNoCell.data()) == 0);
    for (int r = 0; r < 6; ++r) {
      for (int c = 0; c < 6; ++c) {
        REQUIRE(H[r * 6 + c] ==
                Catch::Approx(r == c ? 1.0 : 0.0).margin(1e-12));
      }
    }
    e.destroy(pot);
  }

  // 2. Lennard-Jones neighbor-list model vs centered FD of engine forces.
  const std::string lj_path = "CppCore/tests/data/lj38/lennard-jones.pt";
  if (std::filesystem::is_regular_file(lj_path)) {
    RgpotEnginePot *pot = create(e, metatomic_params(lj_path), &error);
    INFO(error);
    REQUIRE(pot != nullptr);

    const double pos[12] = {0.0, 0.0, 0.0, 1.3, 0.1, -0.1,
                            0.2, 1.4, 0.3, -0.3, 0.4, 1.5};
    const int z[4] = {1, 1, 1, 1};
    const double box[9] = {20.0, 0.0, 0.0, 0.0, 20.0, 0.0, 0.0, 0.0, 20.0};
    const double v[12] = {0.3, -0.5, 0.2, -0.4, 0.6, -0.1,
                          0.2, 0.3, -0.7, -0.1, -0.4, 0.6};
    double hv[12] = {0.0};
    REQUIRE(e.hvp(pot, 4, pos, z, v, hv, box) == 0);

    const double h = 1e-6;
    double vnorm = 0.0;
    for (double x : v)
      vnorm += x * x;
    vnorm = std::sqrt(vnorm);
    double p_plus[12], p_minus[12], f_plus[12], f_minus[12];
    double e_plus = 0.0, e_minus = 0.0;
    for (int i = 0; i < 12; ++i) {
      p_plus[i] = pos[i] + h * v[i] / vnorm;
      p_minus[i] = pos[i] - h * v[i] / vnorm;
    }
    REQUIRE(e.force(pot, 4, p_plus, z, f_plus, &e_plus, nullptr, box, nullptr,
                    nullptr) == 0);
    REQUIRE(e.force(pot, 4, p_minus, z, f_minus, &e_minus, nullptr, box,
                    nullptr, nullptr) == 0);
    double scale = 1.0;
    for (int i = 0; i < 12; ++i)
      scale = std::max(scale, std::abs(hv[i]));
    for (int i = 0; i < 12; ++i) {
      const double fd = (f_minus[i] - f_plus[i]) * (vnorm / (2.0 * h));
      REQUIRE(hv[i] == Catch::Approx(fd).margin(1e-5 * scale));
    }
    e.destroy(pot);
  }
}
