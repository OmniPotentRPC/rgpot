// MIT License
// Copyright 2023--present rgpot developers

#include "rgpot/engine_c_abi.h"

#include "rgpot/EvalFlags.hpp"
#include "rgpot/GradientJet.hpp"
#include "rgpot/engine/EngineError.hpp"
#include "rgpot/engine/EngineTable.hpp"
#include "rgpot/engine/OpenAxes.hpp"
#include "rgpot/engine/Sha256.hpp"

#include <algorithm>
#include <array>
#include <atomic>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <exception>
#include <limits>
#include <mutex>
#include <string>
#include <vector>

#ifndef _WIN32
#include <dlfcn.h>
#endif

#ifndef RGPOT_ENGINE_PROJECT_VERSION
#define RGPOT_ENGINE_PROJECT_VERSION "unknown"
#endif

#ifndef RGPOT_BUILD_REVISION
#define RGPOT_BUILD_REVISION ""
#endif

static_assert(RGPOT_ENGINE_EVAL_SCC_RESCUED == rgpot::eval_flags::SccRescued);
static_assert(RGPOT_ENGINE_EVAL_SCC_RETRIED == rgpot::eval_flags::SccRetried);
static_assert(RGPOT_ENGINE_EVAL_CACHED == rgpot::eval_flags::Cached);

namespace {

// When this engine is called from a Python host (pyeonclient / nanobind) the
// GIL is often still held. Torch autograd refuses that. Soft-resolve CPython
// thread APIs so pure C++ hosts (eonclient binary) need no libpython link.
//
// Only SaveThread when PyGILState_Check() is true: nested release (Job.run
// already dropped the GIL) must not call SaveThread again.
struct SoftGilRelease {
#ifndef _WIN32
  using CheckFn = int (*)();
  using SaveFn = void *(*)();
  using RestoreFn = void (*)(void *);
  void *tstate = nullptr;
  RestoreFn restore = nullptr;
  SoftGilRelease() {
    auto *check =
        reinterpret_cast<CheckFn>(dlsym(RTLD_DEFAULT, "PyGILState_Check"));
    auto *save =
        reinterpret_cast<SaveFn>(dlsym(RTLD_DEFAULT, "PyEval_SaveThread"));
    restore = reinterpret_cast<RestoreFn>(
        dlsym(RTLD_DEFAULT, "PyEval_RestoreThread"));
    if (check && check() && save && restore) {
      tstate = save();
    }
  }
  ~SoftGilRelease() {
    if (tstate && restore) {
      restore(tstate);
    }
  }
#else
  // The Python thread state is released only where dlsym finds it.
  SoftGilRelease() = default;
#endif
  SoftGilRelease(const SoftGilRelease &) = delete;
  SoftGilRelease &operator=(const SoftGilRelease &) = delete;
};

/// One call at a time across every handle of this library (ProcessSerial).
std::mutex &process_mutex() {
  static std::mutex m;
  return m;
}

void copy_message(const std::string &message, char *buf, size_t len) {
  if (!buf || len == 0) {
    return;
  }
  const size_t n = message.size() < len - 1 ? message.size() : len - 1;
  std::memcpy(buf, message.data(), n);
  buf[n] = '\0';
}

} // namespace

struct RgpotEnginePot {
#ifdef RGPOT_HAS_CACHE
  std::unique_ptr<rgpot::cache::PotentialCache> cache;
#endif
  std::unique_ptr<rgpot::engine::Backend> backend;
  rgpot::PotCaps caps;
  /// Rows of the box the system repeats along.
  std::array<bool, 3> periodic{true, true, true};

  mutable std::mutex error_mutex;
  std::string error;

  /// Serializes calls on this handle when the backend is not shared.
  std::mutex call_mutex;
  /// Atom count of the last successful force call, for the component record.
  std::atomic<long> last_atoms{0};

  mutable std::mutex digest_mutex;
  mutable bool digest_done = false;
  mutable std::string digest;

  /// Evaluation flags of each system of the last force call; empty when
  /// it failed.
  mutable std::mutex flags_mutex;
  std::vector<uint64_t> last_flags;

  void set_flags(std::vector<uint64_t> flags) {
    std::lock_guard<std::mutex> lock(flags_mutex);
    last_flags = std::move(flags);
  }

  void set_error(const std::string &message) {
    std::lock_guard<std::mutex> lock(error_mutex);
    error = message;
  }
  void clear_error() {
    std::lock_guard<std::mutex> lock(error_mutex);
    error.clear();
  }

  /// Holds the locks the backend's reentrancy asks for. Take it only after
  /// SoftGilRelease: a thread that blocks here holding the GIL would keep the
  /// owner from taking the GIL back when its call returns.
  struct CallGuard {
    std::unique_lock<std::mutex> handle;
    std::unique_lock<std::mutex> process;
    explicit CallGuard(RgpotEnginePot &p) {
      if (p.caps.reentrancy == rgpot::Reentrancy::ProcessSerial) {
        process = std::unique_lock<std::mutex>(process_mutex());
      }
      if (p.caps.reentrancy != rgpot::Reentrancy::SharedInstance) {
        handle = std::unique_lock<std::mutex>(p.call_mutex);
      }
    }
  };
};

namespace {

const rgpot::GradientJet *gradient_jet(const RgpotEnginePot *pot) {
  return dynamic_cast<const rgpot::GradientJet *>(pot->backend->pot.get());
}

uint64_t computed_count(const RgpotEnginePot *pot) {
#ifdef RGPOT_HAS_CACHE
  if (pot->cache) {
    return pot->cache->counts().computed;
  }
#endif
  (void)pot;
  return 0;
}

/// Flags of the system the backend just answered. A result the attached
/// cache served did not run the backend, so its own flags are not this
/// system's.
uint64_t flags_of_last(const RgpotEnginePot *pot, uint64_t computed_before) {
  if (!pot->backend->last_eval_flags) {
    return 0;
  }
#ifdef RGPOT_HAS_CACHE
  if (pot->cache && pot->cache->counts().computed == computed_before) {
    return RGPOT_ENGINE_EVAL_CACHED;
  }
#endif
  (void)computed_before;
  return pot->backend->last_eval_flags();
}

int fail(RgpotEnginePot *pot, int code, const std::string &message) {
  if (code == 2) {
    std::fprintf(stderr, "rgpot_engine(%s): %s\n",
                 rgpot::engine::backend_name(), message.c_str());
  }
  if (pot) {
    pot->set_error(message);
  }
  return code;
}

bool has_open_axis(const RgpotEnginePot *pot) {
  return pot->caps.periodic &&
         !(pot->periodic[0] && pot->periodic[1] && pot->periodic[2]);
}

/// Widens the open rows of the @a systems cells at @a cells, in place.
/// Does nothing while the system repeats along every row.
void open_cells(const RgpotEnginePot *pot, size_t systems, size_t atoms,
                const double *positions, double *cells) {
  if (!has_open_axis(pot)) {
    return;
  }
  for (size_t i = 0; i < systems; ++i) {
    rgpot::engine::openAxes(atoms, positions + 3 * atoms * i, pot->periodic,
                            *pot->backend->range, pot->backend->mirror,
                            cells + 9 * i);
  }
}

} // namespace

extern "C" {

int rgpot_engine_abi_version(void) { return RGPOT_ENGINE_ABI_VERSION; }

int rgpot_engine_available(void) {
#ifdef RGPOT_ENGINE_PROBES_RUNTIME
  try {
    return rgpot::engine::available() ? 1 : 0;
  } catch (...) {
    return 0;
  }
#else
  return 1;
#endif
}

const char *rgpot_engine_name(void) { return rgpot::engine::backend_name(); }

const char *rgpot_engine_version(void) {
  static const std::string version =
      std::string(rgpot::engine::backend_name()) +
      "/" RGPOT_ENGINE_PROJECT_VERSION;
  return version.c_str();
}

RgpotEnginePot *rgpot_engine_create(const void *config, size_t config_len,
                                    char *errbuf, size_t errlen) {
  const std::string name = rgpot::engine::backend_name();
  if (!config || config_len == 0 || config_len % 8 != 0) {
    copy_message("rgpot_engine_create(" + name +
                     "): a word-aligned Cap'n Proto params message is required",
                 errbuf, errlen);
    return nullptr;
  }
  try {
    rgpot::engine::Created created = rgpot::engine::create(config, config_len);
    if (!created.backend || !created.backend->pot) {
      copy_message(created.error.empty()
                       ? "rgpot_engine_create(" + name + "): no potential"
                       : created.error,
                   errbuf, errlen);
      return nullptr;
    }
    auto pot = std::make_unique<RgpotEnginePot>();
    pot->caps = created.backend->pot->caps();
    pot->backend = std::move(created.backend);
    return pot.release();
  } catch (const std::exception &e) {
    copy_message(e.what(), errbuf, errlen);
    return nullptr;
  } catch (...) {
    copy_message("rgpot_engine_create(" + name + "): unknown exception", errbuf,
                 errlen);
    return nullptr;
  }
}

void rgpot_engine_destroy(RgpotEnginePot *pot) { delete pot; }

int rgpot_engine_set_cache(RgpotEnginePot *pot, const char *path) {
  if (!pot || (path && !*path)) {
    return fail(pot, 1, "invalid result cache argument");
  }
  if (path && pot->backend->components) {
    return fail(pot, RGPOT_ENGINE_ERR_UNSUPPORTED,
                "the result cache does not store per-term component records");
  }
#ifdef RGPOT_HAS_CACHE
  try {
    std::unique_ptr<rgpot::cache::PotentialCache> cache;
    if (path) {
      cache = std::make_unique<rgpot::cache::PotentialCache>(path);
      if (!cache->is_open()) {
        std::string msg = std::string("cannot open result cache: ") + path;
        const std::string detail =
            rgpot::cache::PotentialCache::last_open_error();
        if (!detail.empty()) {
          msg += ": " + detail;
        }
        return fail(pot, 2, msg);
      }
    }
    pot->backend->pot->setCache(cache.get());
    pot->cache = std::move(cache);
    pot->clear_error();
    return 0;
  } catch (const std::exception &e) {
    return fail(pot, 2, e.what());
  } catch (...) {
    return fail(pot, 2, "unknown result cache error");
  }
#else
  return fail(pot, 3, "result cache support is disabled");
#endif
}

int rgpot_engine_cache_counts(RgpotEnginePot *pot, uint64_t *computed,
                              uint64_t *served) {
  if (!pot || !computed || !served) {
    return fail(pot, 1, "invalid result count argument");
  }
#ifdef RGPOT_HAS_CACHE
  if (pot->cache) {
    const auto counts = pot->cache->counts();
    *computed = counts.computed;
    *served = counts.served;
    pot->clear_error();
    return 0;
  }
#endif
  return fail(pot, 3, "no result cache attached");
}

int rgpot_engine_force(RgpotEnginePot *pot, long nAtoms,
                       const double *positions, const int *atomicNrs,
                       double *forces, double *energy, double *variance,
                       const double *box,
                       rgpot_engine_coord_transform transform,
                       void *transform_user) {
  if (!pot || !pot->backend || !positions || !atomicNrs || !forces || !energy ||
      !box || nAtoms <= 0) {
    if (pot) {
      pot->set_flags({});
    }
    return fail(pot, 1, "invalid argument");
  }
  try {
    SoftGilRelease no_gil;
    RgpotEnginePot::CallGuard guard(*pot);
    pot->set_flags({});
    // Scratch copies: a host transform must never mutate caller buffers.
    std::vector<double> R(positions, positions + 3 * nAtoms);
    std::vector<double> cell(box, box + 9);
    if (transform) {
      const int rc = transform(transform_user, nAtoms, R.data(), cell.data());
      if (rc != 0) {
        return fail(pot, rc,
                    "coordinate transform returned " + std::to_string(rc));
      }
    }
    open_cells(pot, 1, static_cast<size_t>(nAtoms), R.data(), cell.data());
    std::vector<double> Fbuf(static_cast<size_t>(nAtoms) * 3);
    const rgpot::ForceInput in{static_cast<size_t>(nAtoms), R.data(), atomicNrs,
                               cell.data()};
    rgpot::ForceOut out{};
    out.F = Fbuf.data();
    const rgpot::ForceBatch batch{1, &in, &out};
    const uint64_t computed = computed_count(pot);
    pot->backend->pot->forceBatch(batch);
    *energy = out.energy;
    if (variance) {
      *variance = out.variance;
    }
    std::memcpy(forces, Fbuf.data(), Fbuf.size() * sizeof(double));
    pot->last_atoms = nAtoms;
    pot->set_flags({flags_of_last(pot, computed)});
    pot->clear_error();
    return 0;
  } catch (const rgpot::engine::BackendError &e) {
    return fail(pot, e.code(), e.what());
  } catch (const std::exception &e) {
    return fail(pot, 2, e.what());
  } catch (...) {
    return fail(pot, 2, "unknown exception");
  }
}

int rgpot_engine_hvp(RgpotEnginePot *pot, long nAtoms, const double *positions,
                     const int *atomicNrs, const double *direction,
                     double *hv_out, const double *box) {
  if (!pot || !pot->backend) {
    return RGPOT_ENGINE_ERR_INVALID;
  }
  if (!pot->caps.analyticHvp) {
    return fail(pot, RGPOT_ENGINE_ERR_UNSUPPORTED,
                "potential has no analytic Hessian-vector product");
  }
  if (!positions || !atomicNrs || !direction || !hv_out || !box ||
      nAtoms <= 0 ||
      static_cast<unsigned long>(nAtoms) >
          std::numeric_limits<size_t>::max() / (3 * sizeof(double))) {
    return fail(pot, RGPOT_ENGINE_ERR_INVALID, "invalid HVP argument");
  }
  const auto hb = reinterpret_cast<std::uintptr_t>(hv_out);
  const std::uintptr_t bytes =
      static_cast<std::uintptr_t>(nAtoms) * 3 * sizeof(double);
  const auto overlaps = [hb, bytes](const void *input,
                                    std::uintptr_t inputBytes) {
    const auto begin = reinterpret_cast<std::uintptr_t>(input);
    return hb < begin + inputBytes && begin < hb + bytes;
  };
  if (overlaps(direction, bytes) || overlaps(positions, bytes) ||
      overlaps(atomicNrs, static_cast<std::uintptr_t>(nAtoms) * sizeof(int)) ||
      overlaps(box, 9 * sizeof(double))) {
    return fail(pot, RGPOT_ENGINE_ERR_INVALID,
                "HVP output overlaps an input buffer");
  }
  try {
    SoftGilRelease no_gil;
    RgpotEnginePot::CallGuard guard(*pot);
    std::array<double, 9> cell{};
    std::copy_n(box, 9, cell.begin());
    open_cells(pot, 1, static_cast<size_t>(nAtoms), positions, cell.data());
    const rgpot::ForceInput in{static_cast<size_t>(nAtoms),
                               positions, atomicNrs, cell.data()};
    pot->backend->pot->hessianVectorImpl(in, direction, hv_out);
    pot->clear_error();
    return RGPOT_ENGINE_OK;
  } catch (const rgpot::engine::BackendError &e) {
    return fail(pot, e.code(), e.what());
  } catch (const std::exception &e) {
    return fail(pot, RGPOT_ENGINE_ERR_EVAL, e.what());
  } catch (...) {
    return fail(pot, RGPOT_ENGINE_ERR_EVAL, "unknown exception");
  }
}

int rgpot_engine_taylor_jet(RgpotEnginePot *pot, long nSystems, long nAtoms,
                            const double *positions, const int *atomicNrs,
                            const double *directions, long order,
                            double *jet_out,
                            RgpotEngineDerivativeReport *report,
                            const double *boxes) {
  if (!pot || !pot->backend) {
    return RGPOT_ENGINE_ERR_INVALID;
  }
  const rgpot::GradientJet *jet = gradient_jet(pot);
  if (!jet) {
    return fail(pot, RGPOT_ENGINE_ERR_UNSUPPORTED,
                "potential has no gradient jet");
  }
  if (!positions || !atomicNrs || !directions || !jet_out || !boxes ||
      nAtoms <= 0 || nSystems <= 0 || order < 1) {
    return fail(pot, RGPOT_ENGINE_ERR_INVALID, "invalid jet argument");
  }
  if (order > jet->maxJetOrder()) {
    return fail(pot, RGPOT_ENGINE_ERR_UNSUPPORTED,
                "jet order " + std::to_string(order) +
                    " exceeds the highest supported order " +
                    std::to_string(jet->maxJetOrder()));
  }
  const auto limit = std::numeric_limits<size_t>::max() / sizeof(double);
  const auto atoms = static_cast<size_t>(nAtoms);
  const auto systems = static_cast<size_t>(nSystems);
  if (atoms > limit / 3 || systems > limit / 9 / 3 / atoms / static_cast<size_t>(order)) {
    return fail(pot, RGPOT_ENGINE_ERR_INVALID, "invalid jet argument");
  }
  const std::uintptr_t block = systems * atoms * 3 * sizeof(double);
  const std::uintptr_t jet_bytes = block * static_cast<std::uintptr_t>(order);
  const auto jb = reinterpret_cast<std::uintptr_t>(jet_out);
  const auto overlaps = [jb, jet_bytes](const void *input,
                                        std::uintptr_t inputBytes) {
    const auto begin = reinterpret_cast<std::uintptr_t>(input);
    return jb < begin + inputBytes && begin < jb + jet_bytes;
  };
  const auto rb = reinterpret_cast<std::uintptr_t>(report);
  if (overlaps(directions, block) || overlaps(positions, block) ||
      overlaps(atomicNrs, atoms * sizeof(int)) ||
      overlaps(boxes, systems * 9 * sizeof(double)) ||
      (report && overlaps(report, sizeof(*report))) ||
      (report && rb % alignof(RgpotEngineDerivativeReport) != 0)) {
    return fail(pot, RGPOT_ENGINE_ERR_INVALID,
                "jet output overlaps an input buffer");
  }
  try {
    SoftGilRelease no_gil;
    RgpotEnginePot::CallGuard guard(*pot);
    // A backend may write part of its buffer and then throw. Hold the jet
    // until the call returns, so jet_out and report stay byte-identical on
    // any failure.
    std::vector<double> scratch(jet_bytes / sizeof(double));
    std::vector<double> cells(boxes, boxes + 9 * systems);
    open_cells(pot, systems, atoms, positions, cells.data());
    const rgpot::DerivativeReport measured =
        jet->gradientJet(systems, atoms, positions, atomicNrs, cells.data(),
                         directions, static_cast<int>(order), scratch.data());
    std::memcpy(jet_out, scratch.data(), jet_bytes);
    if (report) {
      report->tracked = measured.tracked ? 1 : 0;
      report->operations = measured.tracked ? measured.operations : 0;
      report->scale = measured.tracked ? measured.scale : 0.0;
    }
    pot->clear_error();
    return RGPOT_ENGINE_OK;
  } catch (const std::exception &e) {
    return fail(pot, RGPOT_ENGINE_ERR_EVAL, e.what());
  } catch (...) {
    return fail(pot, RGPOT_ENGINE_ERR_EVAL, "unknown exception");
  }
}

int rgpot_engine_hessian(RgpotEnginePot *pot, long nAtoms,
                         const double *positions, const int *atomicNrs,
                         double *hessian_out, const double *box) {
  if (!pot || !pot->backend) {
    return RGPOT_ENGINE_ERR_INVALID;
  }
  if (!pot->caps.analyticHessian && !pot->caps.analyticHvp) {
    return fail(pot, RGPOT_ENGINE_ERR_UNSUPPORTED,
                "potential has no analytic Hessian and no analytic "
                "Hessian-vector product");
  }
  if (!positions || !atomicNrs || !hessian_out || !box || nAtoms <= 0 ||
      nAtoms > std::numeric_limits<long>::max() / 3) {
    return fail(pot, RGPOT_ENGINE_ERR_INVALID, "invalid Hessian argument");
  }
  const size_t dim = static_cast<size_t>(nAtoms) * 3;
  if (dim > std::numeric_limits<size_t>::max() / dim) {
    return fail(pot, RGPOT_ENGINE_ERR_INVALID, "Hessian dimension overflows");
  }
  const size_t n2 = dim * dim;
  if (n2 > std::numeric_limits<size_t>::max() / sizeof(double) ||
      n2 > std::numeric_limits<std::uintptr_t>::max() / sizeof(double)) {
    return fail(pot, RGPOT_ENGINE_ERR_INVALID,
                "Hessian byte count overflows");
  }
  const auto hb = reinterpret_cast<std::uintptr_t>(hessian_out);
  const std::uintptr_t bytes = n2 * sizeof(double);
  const auto end_of = [](std::uintptr_t begin, std::uintptr_t length) {
    return begin > std::numeric_limits<std::uintptr_t>::max() - length
               ? std::numeric_limits<std::uintptr_t>::max()
               : begin + length;
  };
  const auto overlaps = [hb, bytes, &end_of](const void *input,
                                             std::uintptr_t inputBytes) {
    const auto begin = reinterpret_cast<std::uintptr_t>(input);
    return hb < end_of(begin, inputBytes) && begin < end_of(hb, bytes);
  };
  if (overlaps(positions, dim * sizeof(double)) ||
      overlaps(atomicNrs, static_cast<std::uintptr_t>(nAtoms) * sizeof(int)) ||
      overlaps(box, 9 * sizeof(double))) {
    return fail(pot, RGPOT_ENGINE_ERR_INVALID,
                "Hessian output overlaps an input buffer");
  }
  try {
    RgpotEnginePot::CallGuard guard(*pot);
    SoftGilRelease no_gil;
    std::array<double, 9> cell{};
    std::copy(box, box + 9, cell.begin());
    open_cells(pot, 1, static_cast<size_t>(nAtoms), positions, cell.data());
    const rgpot::ForceInput in{static_cast<size_t>(nAtoms), positions, atomicNrs,
                               cell.data()};
    std::vector<double> matrix(n2, 0.0);
    if (pot->caps.analyticHessian) {
      pot->backend->pot->hessianImpl(in, matrix.data());
    } else {
      std::vector<double> direction(dim, 0.0);
      std::vector<double> column(dim, 0.0);
      for (size_t column_index = 0; column_index < dim; ++column_index) {
        std::fill(direction.begin(), direction.end(), 0.0);
        direction[column_index] = 1.0;
        pot->backend->pot->hessianVectorImpl(in, direction.data(),
                                             column.data());
        for (size_t row = 0; row < dim; ++row) {
          matrix[row * dim + column_index] = column[row];
        }
      }
    }
    std::memcpy(hessian_out, matrix.data(), bytes);
    pot->clear_error();
    return RGPOT_ENGINE_OK;
  } catch (const std::exception &e) {
    return fail(pot, RGPOT_ENGINE_ERR_EVAL, e.what());
  } catch (...) {
    return fail(pot, RGPOT_ENGINE_ERR_EVAL, "unknown exception");
  }
}

int rgpot_engine_force_batch(RgpotEnginePot *pot, long nSystems, long nAtoms,
                             const double *positions, const int *atomicNrs,
                             double *forces, double *energies,
                             double *variances, const double *boxes,
                             rgpot_engine_coord_transform transform,
                             void *transform_user) {
  if (!pot || !pot->backend || !positions || !atomicNrs || !forces ||
      !energies || !boxes || nSystems <= 0 || nAtoms <= 0) {
    if (pot) {
      pot->set_flags({});
    }
    return fail(pot, 1, "invalid argument (batch)");
  }
  try {
    SoftGilRelease no_gil;
    RgpotEnginePot::CallGuard guard(*pot);
    pot->set_flags({});
    const size_t B = static_cast<size_t>(nSystems);
    const size_t stride = static_cast<size_t>(nAtoms) * 3;
    std::vector<double> R(positions, positions + stride * B);
    std::vector<double> cells(boxes, boxes + 9 * B);
    if (transform) {
      for (size_t i = 0; i < B; ++i) {
        const int rc = transform(transform_user, nAtoms, R.data() + i * stride,
                                 cells.data() + i * 9);
        if (rc != 0) {
          return fail(pot, rc,
                      "coordinate transform returned " + std::to_string(rc));
        }
      }
    }
    open_cells(pot, B, static_cast<size_t>(nAtoms), R.data(), cells.data());
    std::vector<rgpot::ForceInput> in;
    std::vector<rgpot::ForceOut> out(B);
    in.reserve(B);
    for (size_t i = 0; i < B; ++i) {
      in.push_back(rgpot::ForceInput{static_cast<size_t>(nAtoms),
                                     R.data() + i * stride, atomicNrs,
                                     cells.data() + i * 9});
      out[i] = rgpot::ForceOut{};
      out[i].F = forces + i * stride;
    }
    std::vector<uint64_t> flags(B, 0);
    if (pot->backend->last_eval_flags) {
      for (size_t i = 0; i < B; ++i) {
        const rgpot::ForceBatch one{1, &in[i], &out[i]};
        const uint64_t computed = computed_count(pot);
        pot->backend->pot->forceBatch(one);
        flags[i] = flags_of_last(pot, computed);
      }
    } else {
      const rgpot::ForceBatch batch{B, in.data(), out.data()};
      pot->backend->pot->forceBatch(batch);
    }
    for (size_t i = 0; i < B; ++i) {
      energies[i] = out[i].energy;
      if (variances) {
        variances[i] = out[i].variance;
      }
    }
    pot->last_atoms = nAtoms;
    pot->set_flags(std::move(flags));
    pot->clear_error();
    return 0;
  } catch (const rgpot::engine::BackendError &e) {
    return fail(pot, e.code(), e.what());
  } catch (const std::exception &e) {
    return fail(pot, 2, e.what());
  } catch (...) {
    return fail(pot, 2, "unknown exception");
  }
}

int rgpot_engine_abi_compatible(const RgpotEngineAbiStamp *host_stamp) {
  if (!host_stamp) {
    return 0;
  }
  return host_stamp->abi_major == RGPOT_ENGINE_ABI_VERSION &&
                 host_stamp->layout_revision ==
                     RGPOT_ENGINE_ABI_LAYOUT_REVISION &&
                 RGPOT_ENGINE_ABI_MINOR <= host_stamp->abi_minor
             ? 1
             : 0;
}

int rgpot_engine_caps(const RgpotEnginePot *pot, RgpotEngineCaps *out) {
  if (!pot || !pot->backend || !out) {
    return 1;
  }
  RgpotEngineCaps filled;
  std::memset(&filled, 0, sizeof(filled));
  filled.size = sizeof(RgpotEngineCaps);
  filled.reentrancy = static_cast<int>(pot->caps.reentrancy);
  filled.per_image_instances = pot->caps.perImageInstances ? 1 : 0;
  filled.batched = pot->caps.batched ? 1 : 0;
  filled.periodic = pot->caps.periodic ? 1 : 0;
  filled.stress = pot->caps.stress ? 1 : 0;
  filled.group_collective = pot->caps.groupCollective ? 1 : 0;
  filled.orbital_selection = pot->backend->select_orbitals ? 1 : 0;
  filled.orbital_copy = pot->backend->copy_orbitals ? 1 : 0;
  filled.analytic_hvp = pot->caps.analyticHvp ? 1 : 0;
  if (const rgpot::GradientJet *jet = gradient_jet(pot)) {
    filled.jet_order = jet->maxJetOrder();
  }
  filled.analytic_hessian = pot->caps.analyticHessian ? 1 : 0;
  // The host's struct may be older (smaller) than this engine's: write only
  // the bytes it announced room for.
  const unsigned room = out->size < sizeof(filled) ? out->size : sizeof(filled);
  if (room < sizeof(unsigned)) {
    return 1;
  }
  std::memcpy(out, &filled, room);
  out->size = room;
  return 0;
}

size_t rgpot_engine_last_error(const RgpotEnginePot *pot, char *buf,
                               size_t len) {
  if (!pot) {
    return 0;
  }
  std::lock_guard<std::mutex> lock(pot->error_mutex);
  copy_message(pot->error, buf, len);
  return pot->error.size();
}

size_t rgpot_engine_model_digest(const RgpotEnginePot *pot, char *buf,
                                 size_t len) {
  if (!pot || !pot->backend || pot->backend->model_path.empty()) {
    if (buf && len > 0) {
      buf[0] = '\0';
    }
    return 0;
  }
  std::lock_guard<std::mutex> lock(pot->digest_mutex);
  if (!pot->digest_done) {
    pot->digest = rgpot::engine::Sha256::of_file(pot->backend->model_path);
    pot->digest_done = true;
  }
  copy_message(pot->digest, buf, len);
  return pot->digest.size();
}

int rgpot_engine_set_num_threads(RgpotEnginePot *pot, int intra_op,
                                 int inter_op) {
  if (!pot || !pot->backend) {
    return 1;
  }
  if (!pot->backend->set_num_threads) {
    return fail(pot, 3, "backend has no tensor runtime");
  }
  try {
    pot->backend->set_num_threads(intra_op, inter_op);
    pot->clear_error();
    return 0;
  } catch (const rgpot::engine::BackendError &e) {
    return fail(pot, e.code(), e.what());
  } catch (const std::exception &e) {
    return fail(pot, 2, e.what());
  } catch (...) {
    return fail(pot, 2, "unknown exception");
  }
}

int rgpot_engine_set_charge_spin(RgpotEnginePot *pot, int charge, int spin) {
  if (!pot || !pot->backend || spin < 0) {
    return 1;
  }
  if (!pot->backend->set_charge_spin) {
    return fail(pot, 3, "backend has no charge or spin to change");
  }
  try {
    pot->backend->set_charge_spin(charge, spin);
    pot->clear_error();
    return 0;
  } catch (const rgpot::engine::Unsupported &e) {
    return fail(pot, 3, e.what());
  } catch (const rgpot::engine::BackendError &e) {
    return fail(pot, e.code(), e.what());
  } catch (const std::exception &e) {
    return fail(pot, 2, e.what());
  } catch (...) {
    return fail(pot, 2, "unknown exception");
  }
}

int rgpot_engine_set_periodic(RgpotEnginePot *pot, const int periodic[3]) {
  if (!pot || !pot->backend) {
    return RGPOT_ENGINE_ERR_INVALID;
  }
  if (!periodic) {
    return fail(pot, RGPOT_ENGINE_ERR_INVALID, "invalid periodic argument");
  }
  const std::array<bool, 3> flags{periodic[0] != 0, periodic[1] != 0,
                                  periodic[2] != 0};
  const bool all = flags[0] && flags[1] && flags[2];
  const bool none = !flags[0] && !flags[1] && !flags[2];
  if (!pot->caps.periodic && !all && !none) {
    return fail(pot, RGPOT_ENGINE_ERR_UNSUPPORTED,
                "potential is not periodic along any direction");
  }
  if (pot->caps.periodic && !all && !pot->backend->range) {
    return fail(pot, RGPOT_ENGINE_ERR_UNSUPPORTED,
                "backend cannot leave a cell direction open");
  }
  pot->periodic = flags;
  pot->clear_error();
  return RGPOT_ENGINE_OK;
}

int rgpot_engine_set_scc_rescue(RgpotEnginePot *pot, int enabled) {
  if (!pot || !pot->backend) {
    return 1;
  }
  if (!pot->backend->set_scc_rescue) {
    return fail(pot, 3, "backend has no SCC rescue to switch");
  }
  try {
    pot->backend->set_scc_rescue(enabled != 0);
    pot->clear_error();
    return 0;
  } catch (const std::exception &e) {
    return fail(pot, 2, e.what());
  } catch (...) {
    return fail(pot, 2, "unknown exception");
  }
}

long rgpot_engine_last_eval_flags(const RgpotEnginePot *pot, uint64_t *flags,
                                  long capacity) {
  if (!pot) {
    return -1;
  }
  std::lock_guard<std::mutex> lock(pot->flags_mutex);
  const long total = static_cast<long>(pot->last_flags.size());
  if (flags && capacity > 0) {
    const long n = capacity < total ? capacity : total;
    std::copy(pot->last_flags.begin(), pot->last_flags.begin() + n, flags);
  }
  return total;
}

const char *rgpot_engine_source_revision(void) { return RGPOT_BUILD_REVISION; }

int rgpot_engine_select_orbitals(RgpotEnginePot *pot, long long key) {
  if (!pot || !pot->backend) {
    return 1;
  }
  if (!pot->backend->select_orbitals) {
    return fail(pot, 3, "backend has no orbital selection");
  }
  try {
    pot->backend->select_orbitals(key);
    pot->clear_error();
    return 0;
  } catch (const rgpot::engine::Unsupported &e) {
    return fail(pot, 3, e.what());
  } catch (const std::exception &e) {
    return fail(pot, 2, e.what());
  } catch (...) {
    return fail(pot, 2, "unknown exception");
  }
}

int rgpot_engine_copy_orbitals(RgpotEnginePot *pot, long long from_key,
                               long long to_key) {
  if (!pot || !pot->backend) {
    return 1;
  }
  if (!pot->backend->copy_orbitals) {
    return fail(pot, 3, "backend has no orbital copy");
  }
  try {
    pot->backend->copy_orbitals(from_key, to_key);
    pot->clear_error();
    return 0;
  } catch (const rgpot::engine::Unsupported &e) {
    return fail(pot, 3, e.what());
  } catch (const std::exception &e) {
    return fail(pot, 2, e.what());
  } catch (...) {
    return fail(pot, 2, "unknown exception");
  }
}

long rgpot_engine_last_components(const RgpotEnginePot *pot,
                                  RgpotEngineComponent *out, double *forces,
                                  long capacity) {
  if (!pot || !pot->backend) {
    return -1;
  }
  if (!pot->backend->components) {
    return 0;
  }
  SoftGilRelease no_gil;
  std::lock_guard<std::mutex> lock(const_cast<RgpotEnginePot *>(pot)->call_mutex);
  const auto &components = pot->backend->components();
  const long total = static_cast<long>(components.size());
  if (!out || capacity <= 0) {
    return total;
  }
  const long n = capacity < total ? capacity : total;
  const std::size_t width = 3 * static_cast<std::size_t>(pot->last_atoms.load());
  for (long i = 0; i < n; ++i) {
    const rgpot::SumComponent &c = components[static_cast<std::size_t>(i)];
    RgpotEngineComponent &o = out[i];
    std::memset(&o, 0, sizeof(o));
    o.weight = c.weight;
    o.energy = c.energy;
    o.enabled = c.enabled ? 1 : 0;
    o.evaluated = c.evaluated ? 1 : 0;
    o.has_stress = c.has_stress ? 1 : 0;
    std::memcpy(o.stress, c.stress.data(), sizeof(o.stress));
    if (forces) {
      double *dst = forces + static_cast<std::size_t>(i) * width;
      std::fill(dst, dst + width, 0.0);
      if (c.forces.size() == width) {
        std::copy(c.forces.begin(), c.forces.end(), dst);
      }
    }
  }
  return total;
}

size_t rgpot_engine_component_name(const RgpotEnginePot *pot, long index,
                                   char *buf, size_t len) {
  if (!pot || !pot->backend || !pot->backend->components || index < 0) {
    copy_message("", buf, len);
    return 0;
  }
  SoftGilRelease no_gil;
  std::lock_guard<std::mutex> lock(const_cast<RgpotEnginePot *>(pot)->call_mutex);
  const auto &components = pot->backend->components();
  if (static_cast<std::size_t>(index) >= components.size()) {
    copy_message("", buf, len);
    return 0;
  }
  const std::string &name = components[static_cast<std::size_t>(index)].name;
  copy_message(name, buf, len);
  return name.size();
}

} // extern "C"
