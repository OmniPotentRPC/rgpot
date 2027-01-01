// MIT License
// Copyright 2023--present rgpot developers

#include "lj_eval.hpp"

#include "finite_result.hpp"
#include "rgpot/KeptPotential.hpp"
#include "rgpot/LennardJones/LJPot.hpp"
#include "rgpot/engine_c_abi.h"
#include "rgpot/plugin/DynLib.hpp"

#include <cmath>
#include <cstdio>
#include <cstring>
#include <map>
#include <memory>
#include <mutex>
#include <string>
#include <utility>

namespace {

void fail(char *err, size_t err_len, const char *sentence) {
  if (err == nullptr || err_len == 0) {
    return;
  }
  std::snprintf(err, err_len, "%s", sentence);
}

} // namespace

static int lj_eval_impl(const double *xyz, const int *atomic_numbers, size_t n,
                        const double *box9, double u0, double cutoff, double psi,
                        double switch_width, int tail_correction, double *forces,
                        double *energy, int *has_stress, double stress[9],
                        int compute_stress) {
  if (energy == nullptr || has_stress == nullptr || stress == nullptr) {
    return 1;
  }
  if (n > 0 && (xyz == nullptr || atomic_numbers == nullptr || box9 == nullptr ||
                forces == nullptr)) {
    return 1;
  }
  if (!(cutoff > 0.0) || !(psi > 0.0) || !std::isfinite(u0) ||
      !std::isfinite(cutoff) || !std::isfinite(psi) ||
      !std::isfinite(switch_width) || switch_width < 0.0) {
    return 1;
  }
  const bool tail = tail_correction != 0;
  // The pair list carries over to the next call with the same parameters,
  // atom count and atomic numbers.
  rgpot::KeptKey key;
  key.f64(u0).f64(cutoff).f64(psi);
  if (switch_width != 0.0 || tail) {
    key.f64(switch_width).i64(tail ? 1 : 0);
  }
  key.atoms(n, n > 0 ? atomic_numbers : nullptr);
  try {
    rgpot::Kept<rgpot::LJPot>::with(
        key,
        [&] {
          rgpot::LJConfig config;
          config.u0 = u0;
          config.cutoff = cutoff;
          config.psi = psi;
          config.switch_width = switch_width;
          config.tail_correction = tail;
          return std::make_unique<rgpot::LJPot>(config);
        },
        [&](const rgpot::LJPot &pot) {
          rgpot::ForceOut out{forces, 0.0, 0.0, {}, 0};
          rgpot::ForceInput in{n, xyz, atomic_numbers, box9};
          in.compute_stress = compute_stress != 0;
          pot.forceImpl(in, &out);
          *energy = out.energy;
          *has_stress = out.has_stress;
          std::memcpy(stress, out.stress, 9 * sizeof(double));
        });
  } catch (...) {
    return 1;
  }
  return 0;
}

int rgpot_lj_eval(const double *xyz, const int *atomic_numbers, size_t n,
                  const double *box9, double u0, double cutoff, double psi,
                  double *forces, double *energy, int *has_stress,
                  double stress[9]) {
  return lj_eval_impl(xyz, atomic_numbers, n, box9, u0, cutoff, psi, 0.0, 0,
                      forces, energy, has_stress, stress, 1);
}

int rgpot_lj_eval2(const double *xyz, const int *atomic_numbers, size_t n,
                   const double *box9, double u0, double cutoff, double psi,
                   double *forces, double *energy, int *has_stress,
                   double stress[9], int compute_stress) {
  return lj_eval_impl(xyz, atomic_numbers, n, box9, u0, cutoff, psi, 0.0, 0,
                      forces, energy, has_stress, stress, compute_stress);
}

int rgpot_lj_eval_ext(const double *xyz, const int *atomic_numbers, size_t n,
                      const double *box9, double u0, double cutoff, double psi,
                      double switch_width, int tail_correction, double *forces,
                      double *energy, int *has_stress, double stress[9]) {
  return lj_eval_impl(xyz, atomic_numbers, n, box9, u0, cutoff, psi,
                      switch_width, tail_correction, forces, energy, has_stress,
                      stress, 1);
}

int rgpot_lj_eval_ext2(const double *xyz, const int *atomic_numbers, size_t n,
                       const double *box9, double u0, double cutoff, double psi,
                       double switch_width, int tail_correction, double *forces,
                       double *energy, int *has_stress, double stress[9],
                       int compute_stress) {
  return lj_eval_impl(xyz, atomic_numbers, n, box9, u0, cutoff, psi,
                      switch_width, tail_correction, forces, energy, has_stress,
                      stress, compute_stress);
}

namespace {

namespace dynlib = rgpot::plugin::dynlib;

struct Engine {
  dynlib::Handle library = nullptr;
  RgpotEnginePot *pot = nullptr;
  int (*force)(RgpotEnginePot *, long, const double *, const int *, double *,
               double *, double *, const double *, rgpot_engine_coord_transform,
               void *) = nullptr;
  size_t (*last_error)(const RgpotEnginePot *, char *, size_t) = nullptr;
};

// One engine for each library and configuration, kept for the process. A
// library that does not start is not kept, so a later call tries it again.
const Engine *started(const char *library, const void *config, size_t config_len,
                      char *err, size_t err_len) {
  static std::mutex mutex;
  // Never freed: the engines outlive every static and stay reachable at exit.
  static auto &engines = *new std::map<std::pair<std::string, std::string>, Engine>;
  const std::lock_guard<std::mutex> lock(mutex);
  std::pair<std::string, std::string> key(library, std::string());
  if (config != nullptr) {
    key.second.assign(static_cast<const char *>(config), config_len);
  }
  const auto known = engines.find(key);
  if (known != engines.end()) {
    return &known->second;
  }
  Engine engine;
  engine.library = dynlib::open(library);
  if (engine.library == nullptr) {
    const std::string why = dynlib::error();
    fail(err, err_len, why.empty() ? "loading the engine library failed" : why.c_str());
    return nullptr;
  }
  auto *create = dynlib::loadSym<RgpotEnginePot *(*)(const void *, size_t, char *, size_t)>(
      engine.library, "rgpot_engine_create");
  engine.force =
      dynlib::loadSym<decltype(engine.force)>(engine.library, "rgpot_engine_force");
  if (create == nullptr || engine.force == nullptr) {
    fail(err, err_len, "engine library has no rgpot_engine_create/force");
    return nullptr;
  }
  engine.last_error = dynlib::loadSym<decltype(engine.last_error)>(engine.library,
                                                                   "rgpot_engine_last_error");
  char why[256] = {};
  engine.pot = create(config, config_len, why, sizeof(why));
  if (engine.pot == nullptr) {
    fail(err, err_len, why[0] != '\0' ? why : "rgpot_engine_create returned null");
    return nullptr;
  }
  return &engines.emplace(std::move(key), engine).first->second;
}

} // namespace

int rgpot_engine_eval(const char *library, const void *config, size_t config_len,
                      const double *xyz, const int *atomic_numbers, size_t n,
                      const double *box9, double *forces, double *energy,
                      char *err, size_t err_len) {
  if (library == nullptr || energy == nullptr ||
      (n > 0 && (xyz == nullptr || atomic_numbers == nullptr || box9 == nullptr ||
                 forces == nullptr))) {
    fail(err, err_len, "engine evaluation needs a library and a geometry");
    return 1;
  }
  const Engine *engine = started(library, config, config_len, err, err_len);
  if (engine == nullptr) {
    return 1;
  }
  double variance = 0.0;
  const int status = engine->force(engine->pot, static_cast<long>(n), xyz, atomic_numbers,
                                   forces, energy, &variance, box9, nullptr, nullptr);
  if (status != 0) {
    char why[256] = {};
    if (engine->last_error != nullptr) {
      engine->last_error(engine->pot, why, sizeof(why));
    }
    fail(err, err_len, why[0] != '\0' ? why : "rgpot_engine_force failed");
    return 1;
  }
  if (const char *what = rgpot::spec::notFinite(*energy, forces, n)) {
    fail(err, err_len, what);
    return 1;
  }
  return 0;
}
