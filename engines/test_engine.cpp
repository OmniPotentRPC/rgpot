// MIT License
// Copyright 2023--present rgpot developers
//
// The LJ engine plugin speaks rgpot_engine_force, the same entry a
// metatomic or UMA engine exports. A host dlopens it and does not link
// the potential.

#include "lj_eval.hpp"
#include "rgpot/engine_c_abi.h"
#include "rgpot/plugin/DynLib.hpp"

#include <cmath>
#include <cstdio>
#include <cstring>

namespace {

namespace dynlib = rgpot::plugin::dynlib;

using CreateFn = RgpotEnginePot *(*)(const void *, size_t, char *, size_t);
using ForceFn = int (*)(RgpotEnginePot *, long, const double *, const int *, double *, double *,
                        double *, const double *, rgpot_engine_coord_transform, void *);
using LastErrorFn = size_t (*)(const RgpotEnginePot *, char *, size_t);
using DestroyFn = void (*)(RgpotEnginePot *);

// A failed force call leaves a message. rgpot_engine_last_error
// NUL-terminates every buffer it is given, including one of a single byte.
int check_last_error(const char *library) {
  dynlib::Handle lib = dynlib::open(library);
  if (lib == nullptr) {
    std::fprintf(stderr, "loading %s: %s\n", library, dynlib::error().c_str());
    return 1;
  }
  auto create = dynlib::loadSym<CreateFn>(lib, "rgpot_engine_create");
  auto force = dynlib::loadSym<ForceFn>(lib, "rgpot_engine_force");
  auto last_error = dynlib::loadSym<LastErrorFn>(lib, "rgpot_engine_last_error");
  auto destroy = dynlib::loadSym<DestroyFn>(lib, "rgpot_engine_destroy");
  if (create == nullptr || force == nullptr || last_error == nullptr || destroy == nullptr) {
    std::fprintf(stderr, "missing rgpot_engine_* symbol\n");
    return 1;
  }
  const double bad[3] = {1.0, -1.0, 1.0};
  char err[256] = {};
  RgpotEnginePot *pot = create(bad, sizeof(bad), err, sizeof(err));
  if (pot == nullptr) {
    std::fprintf(stderr, "create: %s\n", err);
    return 1;
  }
  const double xyz[6] = {0, 0, 0, 1.5, 0, 0};
  const double coincident[6] = {0, 0, 0, 0, 0, 0};
  const int z[2] = {1, 1};
  const double box[9] = {20, 0, 0, 0, 20, 0, 0, 0, 20};
  double f[6];
  double e = 0;
  double var = 0;
  int status = 1;
  if (force(pot, 2, xyz, z, f, &e, &var, box, nullptr, nullptr) == 0) {
    std::fprintf(stderr, "negative cutoff was accepted\n");
  } else {
    char one = 'x';
    const size_t full = last_error(pot, &one, 1);
    char wide[256];
    std::memset(wide, 'x', sizeof(wide));
    const size_t again = last_error(pot, wide, sizeof(wide));
    if (full == 0 || one != '\0') {
      std::fprintf(stderr, "last_error(len 1) left the buffer unterminated\n");
    } else if (again != full || std::strlen(wide) != full) {
      std::fprintf(stderr, "last_error length %zu, message %zu\n", full, std::strlen(wide));
    } else {
      status = 0;
    }
  }
  destroy(pot);
  if (status != 0) {
    return status;
  }

  const double valid[3] = {1.0, 8.0, 1.0};
  RgpotEnginePot *good = create(valid, sizeof(valid), err, sizeof(err));
  if (good == nullptr) {
    std::fprintf(stderr, "create valid: %s\n", err);
    return 1;
  }
  const int rc = force(good, 2, coincident, z, f, &e, &var, box, nullptr, nullptr);
  char msg[256] = {};
  last_error(good, msg, sizeof(msg));
  if (rc != RGPOT_ENGINE_ERR_EVAL || msg[0] == '\0') {
    std::fprintf(stderr, "coincident force returned %d (%s)\n", rc, msg);
    destroy(good);
    return 1;
  }
  if (force(good, 2, xyz, z, f, &e, &var, box, nullptr, nullptr) != RGPOT_ENGINE_OK) {
    std::fprintf(stderr, "engine did not recover after coincident pair\n");
    destroy(good);
    return 1;
  }
  destroy(good);
  return 0;
}

/// Every library and config of one process gets its own engine, and one that
/// does not start leaves the next call alone.
int check_engine_choice(const char *path, const double config[3], const double *xyz, const int *z,
                        const double *box, double expected) {
  double f[6];
  double e = 0;
  char err[256] = {};
  const double deeper[3] = {2.0 * config[0], config[1], config[2]};
  if (rgpot_engine_eval(path, deeper, sizeof(deeper), xyz, z, 2, box, f, &e, err, sizeof(err)) !=
          0 ||
      e != 2.0 * expected) {
    std::fprintf(stderr, "twice the well depth gave %g, not %g: %s\n", e, 2.0 * expected, err);
    return 1;
  }
  if (rgpot_engine_eval(path, nullptr, 0, xyz, z, 2, box, f, &e, err, sizeof(err)) != 0 ||
      e == expected || std::fabs(e - expected) > 1e-4) {
    std::fprintf(stderr, "the engine's own parameters, cutoff 15, gave %g: %s\n", e, err);
    return 1;
  }
  const double coincident[6] = {0, 0, 0, 0, 0, 0};
  if (rgpot_engine_eval(path, config, 3 * sizeof(double), coincident, z, 2, box, f, &e, err,
                        sizeof(err)) == 0 ||
      std::strstr(err, "rejected the geometry") == nullptr) {
    std::fprintf(stderr, "the engine's reason is missing: %s\n", err);
    return 1;
  }
  if (rgpot_engine_eval("/nonexistent/libengine.so", config, 3 * sizeof(double), xyz, z, 2, box, f,
                        &e, err, sizeof(err)) == 0) {
    std::fprintf(stderr, "a library that does not exist was accepted\n");
    return 1;
  }
  if (rgpot_engine_eval(path, config, 1, xyz, z, 2, box, f, &e, err, sizeof(err)) == 0 ||
      std::strstr(err, "3, 4 or 5 float64") == nullptr) {
    std::fprintf(stderr, "a config of one byte: %s\n", err);
    return 1;
  }
  if (rgpot_engine_eval(path, config, 3 * sizeof(double), xyz, z, 2, box, f, &e, err,
                        sizeof(err)) != 0 ||
      e != expected) {
    std::fprintf(stderr, "after a failed start: %g, not %g: %s\n", e, expected, err);
    return 1;
  }
  return 0;
}

} // namespace

int main(int argc, char **argv) {
  if (argc != 2) {
    std::fprintf(stderr, "usage: test_engine liblj_engine.so\n");
    return 2;
  }
  const double xyz[6] = {0, 0, 0, 1.5, 0, 0};
  const int z[2] = {1, 1};
  const double box[9] = {20, 0, 0, 0, 20, 0, 0, 0, 20};
  const double config[3] = {1.0, 8.0, 1.0};
  double direct_f[6];
  double direct_e = 0;
  int has_stress = 0;
  double stress[9];
  if (rgpot_lj_eval2(xyz, z, 2, box, config[0], config[1], config[2], direct_f, &direct_e,
                    &has_stress, stress, 0) != 0) {
    return 1;
  }
  double plugin_f[6];
  double plugin_e = 0;
  char err[256] = {};
  if (rgpot_engine_eval(argv[1], config, sizeof(config), xyz, z, 2, box, plugin_f, &plugin_e, err,
                        sizeof(err)) != 0) {
    std::fprintf(stderr, "%s\n", err);
    return 1;
  }
  if (plugin_e != direct_e || std::memcmp(plugin_f, direct_f, sizeof(direct_f)) != 0) {
    std::fprintf(stderr, "engine %g direct %g\n", plugin_e, direct_e);
    return 1;
  }
  double again = 0;
  if (rgpot_engine_eval(argv[1], config, sizeof(config), xyz, z, 2, box, plugin_f, &again, err,
                        sizeof(err)) != 0 || again != direct_e) {
    std::fprintf(stderr, "reopened engine %g\n", again);
    return 1;
  }
  if (check_engine_choice(argv[1], config, xyz, z, box, direct_e) != 0) {
    return 1;
  }
  if (check_last_error(argv[1]) != 0) {
    return 1;
  }
  // 5-double config (u0, cutoff, psi, switch_width, tail_correction) threads
  // switch_width and tail_correction through the C engine ABI and rejects
  // invalid combinations.
  dynlib::Handle lib = dynlib::open(argv[1]);
  if (lib == nullptr) {
    return 1;
  }
  auto create = dynlib::loadSym<CreateFn>(lib, "rgpot_engine_create");
  auto force = dynlib::loadSym<ForceFn>(lib, "rgpot_engine_force");
  auto destroy = dynlib::loadSym<DestroyFn>(lib, "rgpot_engine_destroy");
  const double ext_config[5] = {1.0, 8.0, 1.0, 1.5, 1.0};
  double ext_direct_f[6] = {};
  double ext_direct_e = 0.0;
  int ext_hs = 0;
  double ext_stress[9] = {};
  if (rgpot_lj_eval_ext(xyz, z, 2, box, 1.0, 8.0, 1.0, 1.5, 1, ext_direct_f,
                        &ext_direct_e, &ext_hs, ext_stress) != 0) {
    dynlib::close(lib);
    return 1;
  }
  double ext_plugin_f[6] = {};
  double ext_plugin_e = 0.0;
  double ext_var = 0.0;
  RgpotEnginePot *ext_pot = create(ext_config, sizeof(ext_config), err, sizeof(err));
  if (ext_pot == nullptr) {
    std::fprintf(stderr, "create ext: %s\n", err);
    dynlib::close(lib);
    return 1;
  }
  if (force(ext_pot, 2, xyz, z, ext_plugin_f, &ext_plugin_e, &ext_var, box,
            nullptr, nullptr) != RGPOT_ENGINE_OK) {
    destroy(ext_pot);
    dynlib::close(lib);
    return 1;
  }
  destroy(ext_pot);
  if (ext_plugin_e != ext_direct_e ||
      std::memcmp(ext_plugin_f, ext_direct_f, sizeof(ext_direct_f)) != 0) {
    std::fprintf(stderr, "ext engine %g direct %g\n", ext_plugin_e, ext_direct_e);
    dynlib::close(lib);
    return 1;
  }
  const double bad_tail_config[5] = {1.0, 8.0, 1.0, 8.0, 1.0};
  RgpotEnginePot *bad_pot =
      create(bad_tail_config, sizeof(bad_tail_config), err, sizeof(err));
  if (bad_pot != nullptr) {
    destroy(bad_pot);
    dynlib::close(lib);
    std::fprintf(stderr,
                 "lj_engine accepted switch_width == cutoff with tail_correction\n");
    return 1;
  }
  dynlib::close(lib);
  std::printf("engine energy %.10f\n", plugin_e);
  return 0;
}
