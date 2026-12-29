// MIT License
// Copyright 2023--present rgpot developers
//
// The minimage loader, rgpot_minimage_wrap and rgpot_minimage_nearest. The
// library is reached through the operations table of minimage.h; see
// MinimageDetail.hpp for why this file uses no std::string.

#include "rgpot/nlist/MinimageDetail.hpp"
#include "rgpot/nlist/MinimumImage.hpp"
#include "rgpot/nlist/rgpot_minimage.h"

#include "rgpot/plugin/DynLib.hpp"

#include "minimage.h"

#include <algorithm>
#include <cmath>
#include <cstdarg>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <atomic>
#include <mutex>
#include <stdexcept>
#include <vector>

namespace {

namespace dynlib = rgpot::plugin::dynlib;

constexpr const char *kEnv = "RGPOT_MINIMAGE_LIBRARY";
constexpr std::size_t kPath = 4096;
constexpr std::size_t kWhy = 16384;

struct State {
  std::mutex mutex;
  // Set once, after every other member, and never cleared.
  std::atomic<bool> loaded{false};
  dynlib::Handle handle{};
  minimage_ops ops{};
  minimage_abi abi{};
  char explicit_path[kPath] = {};
  char path[kPath] = {};
  // The candidates and why each was not used, from the last failed load.
  char why[kWhy] = {};
};

State &state() {
  // The library stays loaded for the life of the process.
  static State *const shared = new State;
  return *shared;
}

void append(char *buf, std::size_t cap, const char *fmt, ...) {
  const std::size_t used = std::strlen(buf);
  if (used + 1 >= cap) {
    return;
  }
  va_list args;
  va_start(args, fmt);
  std::vsnprintf(buf + used, cap - used, fmt, args);
  va_end(args);
}

/// The directory of the image that holds this function, with a trailing
/// separator, into `out`; empty when the platform cannot say.
void ownDirectory(char *out, std::size_t cap) {
  out[0] = '\0';
#ifdef _WIN32
  HMODULE module = nullptr;
  if (!GetModuleHandleExA(GET_MODULE_HANDLE_EX_FLAG_FROM_ADDRESS |
                              GET_MODULE_HANDLE_EX_FLAG_UNCHANGED_REFCOUNT,
                          reinterpret_cast<LPCSTR>(&state), &module)) {
    return;
  }
  const DWORD len = GetModuleFileNameA(module, out, static_cast<DWORD>(cap));
  if (len == 0 || len >= cap) {
    out[0] = '\0';
    return;
  }
#else
  Dl_info info{};
  if (dladdr(reinterpret_cast<void *>(&state), &info) == 0 || info.dli_fname == nullptr) {
    return;
  }
  std::snprintf(out, cap, "%s", info.dli_fname);
#endif
  char *slash = std::strrchr(out, '/');
  char *back = std::strrchr(out, '\\');
  if (back != nullptr && (slash == nullptr || back > slash)) {
    slash = back;
  }
  if (slash == nullptr) {
    out[0] = '\0';
    return;
  }
  slash[1] = '\0';
}

const char *libraryFileName() {
#ifdef _WIN32
  return "minimage.dll";
#elif defined(__APPLE__)
  return "libminimage.dylib";
#else
  return "libminimage.so";
#endif
}

template <typename Fn> Fn symbol(dynlib::Handle handle, const char *name) {
  return reinterpret_cast<Fn>(dynlib::sym(handle, name));
}

/// Loads one candidate. Returns true and fills `shared`, or writes the
/// reason to `why`; the library is then closed.
bool tryLoad(State &shared, const char *path, char *why, std::size_t cap) {
  const dynlib::Handle handle = dynlib::open(path);
  if (!handle) {
#ifdef _WIN32
    std::snprintf(why, cap, "cannot be loaded (error %lu)",
                  static_cast<unsigned long>(GetLastError()));
#else
    const char *text = dlerror();
    std::snprintf(why, cap, "%s", text != nullptr ? text : "cannot be loaded");
#endif
    return false;
  }
  auto refuse = [&](const char *text) {
    dynlib::close(handle);
    std::snprintf(why, cap, "%s", text);
    return false;
  };
  using StampFn = int32_t (*)(minimage_abi *);
  using CompatibleFn = int32_t (*)(const minimage_abi *);
  using OpsFn = int32_t (*)(minimage_ops *);
  const auto abi_stamp = symbol<StampFn>(handle, "minimage_abi_stamp");
  const auto abi_compatible = symbol<CompatibleFn>(handle, "minimage_abi_compatible");
  const auto ops_get = symbol<OpsFn>(handle, "minimage_ops_get");
  if (abi_stamp == nullptr || abi_compatible == nullptr || ops_get == nullptr) {
    return refuse("has no minimage_abi_stamp, minimage_abi_compatible or minimage_ops_get (a "
                  "minimage without the loadable C interface)");
  }
  minimage_abi abi{};
  if (abi_stamp(&abi) != MINIMAGE_STATUS_OK) {
    return refuse("wrote no ABI stamp");
  }
  // The same major and layout revision; the minor is reported only.
  const minimage_abi host{MINIMAGE_ABI_MAJOR, MINIMAGE_ABI_MINOR, MINIMAGE_ABI_LAYOUT_REVISION};
  if (abi_compatible(&host) != MINIMAGE_STATUS_OK) {
    dynlib::close(handle);
    std::snprintf(why, cap, "serves ABI %u.%u.%u, and rgpot was compiled against %u.%u.%u",
                  abi.major, abi.minor, abi.layout_revision, host.major, host.minor,
                  host.layout_revision);
    return false;
  }
  minimage_ops ops;
  std::memset(&ops, 0, sizeof ops);
  ops.size = static_cast<uint32_t>(sizeof ops);
  if (ops_get(&ops) != MINIMAGE_STATUS_OK) {
    return refuse("minimage_ops_get failed");
  }
  const char *missing = ops.capabilities == nullptr            ? "capabilities"
                        : ops.lattice_general == nullptr       ? "lattice_general"
                        : ops.lattice_free == nullptr          ? "lattice_free"
                        : ops.lattice_wrap_diffs == nullptr    ? "lattice_wrap_diffs"
                        : ops.lattice_nearest_diffs == nullptr ? "lattice_nearest_diffs"
                                                               : nullptr;
  if (missing != nullptr) {
    dynlib::close(handle);
    std::snprintf(why, cap, "has no %s operation", missing);
    return false;
  }
  minimage_caps caps;
  std::memset(&caps, 0, sizeof caps);
  caps.size = static_cast<uint32_t>(sizeof caps);
  if (ops.capabilities(&caps) != MINIMAGE_STATUS_OK) {
    return refuse("the capabilities operation failed");
  }
  const char *absent = caps.lattice == 0         ? "lattice"
                       : caps.open_axes == 0     ? "open_axes"
                       : caps.wrap_diffs == 0    ? "wrap_diffs"
                       : caps.nearest_diffs == 0 ? "nearest_diffs"
                                                 : nullptr;
  if (absent != nullptr) {
    dynlib::close(handle);
    std::snprintf(why, cap, "lacks the capability %s", absent);
    return false;
  }
  // The handle stays open for the life of the process.
  shared.handle = handle;
  shared.ops = ops;
  shared.abi = abi;
  std::snprintf(shared.path, sizeof shared.path, "%s", path);
  shared.loaded.store(true, std::memory_order_release);
  return true;
}

void report(const State &shared, char *out, std::size_t cap) {
  const char *version = shared.ops.version != nullptr ? shared.ops.version() : nullptr;
  std::snprintf(out, cap,
                "abi library=minimage header=%u.%u.%u loaded=%u.%u.%u version=%s path=%s "
                "status=verified",
                static_cast<unsigned>(MINIMAGE_ABI_MAJOR), static_cast<unsigned>(MINIMAGE_ABI_MINOR),
                static_cast<unsigned>(MINIMAGE_ABI_LAYOUT_REVISION), shared.abi.major,
                shared.abi.minor, shared.abi.layout_revision,
                version != nullptr && version[0] != '\0' ? version : "unknown", shared.path);
}

/// Loads the library on the first call. The caller holds the mutex.
bool loadLocked(State &shared) {
  if (shared.loaded) {
    return true;
  }
  shared.why[0] = '\0';
  char path[kPath];
  char why[1024];
  int tried = 0;
  auto attempt = [&](const char *source, const char *candidate) {
    ++tried;
    if (tryLoad(shared, candidate, why, sizeof why)) {
      return true;
    }
    append(shared.why, sizeof shared.why, "\n  %s: %s: %s", source, candidate, why);
    return false;
  };
  if (shared.explicit_path[0] != '\0' && attempt("setMinimageLibrary", shared.explicit_path)) {
    return true;
  }
  if (const char *env = std::getenv(kEnv); env != nullptr && env[0] != '\0' && attempt(kEnv, env)) {
    return true;
  }
  ownDirectory(path, sizeof path);
#ifdef RGPOT_INSTALL_LIBDIR
  // A relocating package manager rewrites the prefix inside the binary and
  // pads it with zeros, so the length is read when the program runs.
  const char *const volatile installed = RGPOT_INSTALL_LIBDIR;
  const char *const lib = installed;
  const bool elsewhere = std::strcmp(path, lib) != 0;
#endif
  if (path[0] != '\0') {
    append(path, sizeof path, "%s", libraryFileName());
    if (attempt("beside librgpot", path)) {
      return true;
    }
  }
#ifdef RGPOT_INSTALL_LIBDIR
  if (elsewhere) {
    std::snprintf(path, sizeof path, "%s%s", lib, libraryFileName());
    if (attempt("installed with rgpot", path)) {
      return true;
    }
  }
#endif
  if (tried == 0) {
    append(shared.why, sizeof shared.why,
           "\n  no candidate: no path was set and the directory of librgpot is not known");
  }
  if (const char *say = std::getenv("RGPOT_MINIMAGE_REPORT"); say != nullptr && say[0] != '\0') {
    std::fprintf(stderr, "rgpot: no minimage library:%s\n", shared.why);
  }
  return false;
}

} // namespace

namespace rgpot::nlist::detail {

bool minimageLoad() noexcept {
  State &shared = state();
  if (shared.loaded.load(std::memory_order_acquire)) {
    return true;
  }
  const std::lock_guard<std::mutex> lock(shared.mutex);
  const bool was = shared.loaded;
  const bool ok = loadLocked(shared);
  if (ok && !was) {
    if (const char *say = std::getenv("RGPOT_MINIMAGE_REPORT"); say != nullptr && say[0] != '\0') {
      char line[kPath + 256];
      report(shared, line, sizeof line);
      std::fprintf(stderr, "%s\n", line);
    }
  }
  return ok;
}

bool minimageIsLoaded() noexcept {
  State &shared = state();
  const std::lock_guard<std::mutex> lock(shared.mutex);
  return shared.loaded;
}

bool minimageSetPath(const char *path, const char **loaded_from) noexcept {
  State &shared = state();
  const std::lock_guard<std::mutex> lock(shared.mutex);
  if (shared.loaded) {
    *loaded_from = shared.path;
    return false;
  }
  std::snprintf(shared.explicit_path, sizeof shared.explicit_path, "%s", path != nullptr ? path : "");
  return true;
}

void minimageDescribe(char *out, std::size_t cap) noexcept {
  State &shared = state();
  const std::lock_guard<std::mutex> lock(shared.mutex);
  if (shared.loaded) {
    report(shared, out, cap);
  } else {
    std::snprintf(out, cap, "%s", shared.why);
  }
}

} // namespace rgpot::nlist::detail

namespace {

/// The lattice of `cell9`, open along each axis whose `periodic` is zero.
int32_t openLattice(const minimage_ops &ops, const double *cell9, const int32_t *periodic,
                    minimage_lattice **out) {
  const uint32_t mask[3] = {periodic[0] != 0 ? 1u : 0u, periodic[1] != 0 ? 1u : 0u,
                            periodic[2] != 0 ? 1u : 0u};
  const double origin[3] = {0.0, 0.0, 0.0};
  return ops.lattice_general(cell9, mask, origin, out);
}

bool missingArgument(const double *cell9, const int32_t *periodic, const double *diffs, size_t n,
                     const double *out) {
  return cell9 == nullptr || periodic == nullptr ||
         (n > 0 && (diffs == nullptr || out == nullptr));
}

/// rgpot_minimage_nearest without a minimage library.
int32_t nearestWithoutLibrary(const double *cell9, const int32_t *periodic, const double *diffs,
                              size_t n, double *out) {
  try {
    const rgpot::nlist::MinimumImage image(cell9,
                                           {periodic[0] != 0, periodic[1] != 0, periodic[2] != 0});
    // A fold can throw, and `out` is written only when none did.
    std::vector<double> found(diffs, diffs + 3 * n);
    for (size_t i = 0; i < n; ++i) {
      image.fold(found[3 * i], found[3 * i + 1], found[3 * i + 2]);
    }
    std::copy(found.begin(), found.end(), out);
    return MINIMAGE_STATUS_OK;
  } catch (const std::invalid_argument &) {
    return MINIMAGE_STATUS_BAD_CELL;
  } catch (...) {
    return MINIMAGE_STATUS_ERROR;
  }
}

} // namespace

extern "C" int32_t rgpot_minimage_wrap(const double *cell9, const int32_t *periodic,
                                       const double *diffs, size_t n, double *out) {
  if (missingArgument(cell9, periodic, diffs, n, out)) {
    return MINIMAGE_STATUS_NULL_POINTER;
  }
  if (!rgpot::nlist::detail::minimageLoad()) {
    return -1;
  }
  // Loaded once and never replaced: the table is read without the lock.
  const minimage_ops &ops = state().ops;
  minimage_lattice *lattice = nullptr;
  const int32_t built = openLattice(ops, cell9, periodic, &lattice);
  if (built != MINIMAGE_STATUS_OK) {
    return built;
  }
  int32_t status = ops.lattice_wrap_diffs(lattice, diffs, n, out);
  if (status == MINIMAGE_STATUS_UNSUPPORTED) {
    // A sheared lattice with an open axis has no wrap; its nearest image
    // is the minimum image.
    status = ops.lattice_nearest_diffs(lattice, diffs, n, out);
  }
  ops.lattice_free(lattice);
  return status;
}

extern "C" int32_t rgpot_minimage_nearest(const double *cell9, const int32_t *periodic,
                                          const double *diffs, size_t n, double *out) {
  if (missingArgument(cell9, periodic, diffs, n, out)) {
    return MINIMAGE_STATUS_NULL_POINTER;
  }
  // Neither search reports a vector that is not finite before it writes.
  for (size_t k = 0; k < 3 * n; ++k) {
    if (!std::isfinite(diffs[k])) {
      return MINIMAGE_STATUS_ERROR;
    }
  }
  if (!rgpot::nlist::detail::minimageLoad()) {
    return nearestWithoutLibrary(cell9, periodic, diffs, n, out);
  }
  const minimage_ops &ops = state().ops;
  minimage_lattice *lattice = nullptr;
  const int32_t built = openLattice(ops, cell9, periodic, &lattice);
  if (built != MINIMAGE_STATUS_OK) {
    return built;
  }
  const int32_t status = ops.lattice_nearest_diffs(lattice, diffs, n, out);
  ops.lattice_free(lattice);
  return status;
}
