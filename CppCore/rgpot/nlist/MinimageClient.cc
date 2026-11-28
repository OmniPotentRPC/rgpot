// MIT License
// Copyright 2023--present rgpot developers

#include "rgpot/nlist/Minimage.hpp"

#include "rgpot/plugin/DynLib.hpp"

#include "minimage_abi.hpp"

#include <array>
#include <cstdio>
#include <cstdlib>
#include <memory>
#include <mutex>
#include <stdexcept>
#include <string>
#include <vector>

namespace rgpot::nlist {

namespace {

namespace dynlib = rgpot::plugin::dynlib;
namespace mi = minimage::abi;

/// One place the loader looks, and what it is called in a message.
struct Candidate {
  std::string source;
  std::string path;
};

struct Loaded {
  std::unique_ptr<mi::Library> library;
  std::string path;
};

struct State {
  std::mutex mutex;
  std::string explicit_path;
  Loaded loaded;
};

State &state() {
  // The library stays loaded for the life of the process.
  static State *const shared = new State;
  return *shared;
}

/// The directory of the image that holds this function, with a trailing
/// separator, or empty when the platform cannot say.
std::string ownDirectory() {
#ifdef _WIN32
  HMODULE module = nullptr;
  if (!GetModuleHandleExA(GET_MODULE_HANDLE_EX_FLAG_FROM_ADDRESS |
                              GET_MODULE_HANDLE_EX_FLAG_UNCHANGED_REFCOUNT,
                          reinterpret_cast<LPCSTR>(&state), &module)) {
    return {};
  }
  char buffer[MAX_PATH];
  const DWORD len = GetModuleFileNameA(module, buffer, MAX_PATH);
  if (len == 0 || len >= MAX_PATH) {
    return {};
  }
  std::string path(buffer, len);
#else
  Dl_info info{};
  if (dladdr(reinterpret_cast<void *>(&state), &info) == 0 || info.dli_fname == nullptr) {
    return {};
  }
  std::string path(info.dli_fname);
#endif
  const auto slash = path.find_last_of("/\\");
  if (slash == std::string::npos) {
    return {};
  }
  return path.substr(0, slash + 1);
}

std::string libraryFileName() {
#ifdef _WIN32
  return std::string("minimage") + dynlib::so_extension();
#else
  return std::string("libminimage") + dynlib::so_extension();
#endif
}

std::vector<Candidate> candidates(const std::string &explicit_path) {
  std::vector<Candidate> list;
  if (!explicit_path.empty()) {
    list.push_back({"setMinimageLibrary", explicit_path});
  }
  if (const char *env = std::getenv(kMinimageLibraryEnv); env != nullptr && env[0] != '\0') {
    list.push_back({kMinimageLibraryEnv, env});
  }
  if (const std::string dir = ownDirectory(); !dir.empty()) {
    list.push_back({"beside librgpot", dir + libraryFileName()});
  }
  return list;
}

std::string stamp(const mi::Stamp &abi) {
  return std::to_string(abi.major) + "." + std::to_string(abi.minor) + "." +
         std::to_string(abi.layout_revision);
}

/// Loads one candidate. Returns an empty string and fills `out`, or the
/// reason the candidate cannot be used; the library is then closed.
std::string tryLoad(const std::string &path, Loaded &out) {
  const dynlib::Handle handle = dynlib::open(path.c_str());
  if (!handle) {
    const std::string why = dynlib::error();
    return why.empty() ? std::string("cannot be loaded") : why;
  }
  auto refuse = [&](std::string why) {
    dynlib::close(handle);
    return why;
  };
  mi::EntryPoints entry;
  entry.abi_stamp = dynlib::loadSym<decltype(entry.abi_stamp)>(handle, "minimage_abi_stamp");
  entry.abi_compatible =
      dynlib::loadSym<decltype(entry.abi_compatible)>(handle, "minimage_abi_compatible");
  entry.ops_get = dynlib::loadSym<decltype(entry.ops_get)>(handle, "minimage_ops_get");
  if (entry.abi_stamp == nullptr || entry.abi_compatible == nullptr || entry.ops_get == nullptr) {
    return refuse("has no minimage_abi_stamp, minimage_abi_compatible or minimage_ops_get (a "
                  "minimage without the loadable C interface)");
  }
  std::unique_ptr<mi::Library> library;
  try {
    // The same major and layout revision as the header; the minor is
    // reported and not compared.
    library = std::make_unique<mi::Library>(entry);
    const mi::Capabilities caps = library->capabilities();
    const char *absent = !caps.lattice          ? "lattice"
                         : !caps.open_axes      ? "open_axes"
                         : !caps.wrap_diffs     ? "wrap_diffs"
                         : !caps.nearest_diffs  ? "nearest_diffs"
                                                : nullptr;
    if (absent != nullptr) {
      library.reset();
      return refuse(std::string("lacks the capability ") + absent);
    }
  } catch (const mi::Error &err) {
    library.reset();
    return refuse(std::string(err.what()) + " (rgpot was compiled against ABI " +
                  stamp(mi::header_stamp()) + ")");
  }
  // The handle stays open for the life of the process.
  out.library = std::move(library);
  out.path = path;
  return {};
}

std::string report(const Loaded &loaded) {
  std::string version = loaded.library->version();
  return "abi library=minimage header=" + stamp(mi::header_stamp()) +
         " loaded=" + stamp(loaded.library->stamp()) +
         " version=" + (version.empty() ? std::string("unknown") : version) +
         " path=" + loaded.path + " status=verified";
}

/// The loaded library, loading it on the first call. The caller holds
/// the mutex.
const mi::Library &loadLocked(State &shared) {
  if (shared.loaded.library) {
    return *shared.loaded.library;
  }
  const std::vector<Candidate> list = candidates(shared.explicit_path);
  std::string tried;
  for (const Candidate &candidate : list) {
    Loaded loaded;
    const std::string why = tryLoad(candidate.path, loaded);
    if (why.empty()) {
      shared.loaded = std::move(loaded);
      if (const char *say = std::getenv("RGPOT_MINIMAGE_REPORT"); say != nullptr && say[0] != '\0') {
        std::fprintf(stderr, "%s\n", report(shared.loaded).c_str());
      }
      return *shared.loaded.library;
    }
    tried += "\n  " + candidate.source + ": " + candidate.path + ": " + why;
  }
  if (list.empty()) {
    tried = "\n  no candidate: no path was set and the directory of librgpot is not known";
  }
  throw std::runtime_error(
      std::string("rgpot: the minimum-image wrap needs the minimage library and none could be "
                  "used. Searched, in order:") +
      tried + "\nSet " + kMinimageLibraryEnv +
      " to the path of libminimage, call rgpot::nlist::setMinimageLibrary, or install "
      "libminimage beside librgpot.");
}

const mi::Library *loadedOrNull() noexcept {
  State &shared = state();
  const std::lock_guard<std::mutex> lock(shared.mutex);
  try {
    return &loadLocked(shared);
  } catch (...) {
    return nullptr;
  }
}

} // namespace

void setMinimageLibrary(const std::string &path) {
  State &shared = state();
  const std::lock_guard<std::mutex> lock(shared.mutex);
  if (shared.loaded.library) {
    throw std::logic_error("rgpot: a minimage library is already loaded from " +
                           shared.loaded.path);
  }
  shared.explicit_path = path;
}

std::string minimageStatus() {
  State &shared = state();
  const std::lock_guard<std::mutex> lock(shared.mutex);
  loadLocked(shared);
  return report(shared.loaded);
}

bool minimageLoaded() noexcept {
  State &shared = state();
  const std::lock_guard<std::mutex> lock(shared.mutex);
  return static_cast<bool>(shared.loaded.library);
}

} // namespace rgpot::nlist

extern "C" std::int32_t rgpot_minimage_wrap(const double *cell9, const std::int32_t *periodic,
                                            const double *diffs, std::size_t n, double *out) {
  if (cell9 == nullptr || periodic == nullptr || (n > 0 && (diffs == nullptr || out == nullptr))) {
    return MINIMAGE_STATUS_NULL_POINTER;
  }
  const minimage::abi::Library *library = rgpot::nlist::loadedOrNull();
  if (library == nullptr) {
    return -1;
  }
  std::array<double, 9> rows{};
  for (std::size_t k = 0; k < 9; ++k) {
    rows[k] = cell9[k];
  }
  const std::array<bool, 3> mask{periodic[0] != 0, periodic[1] != 0, periodic[2] != 0};
  try {
    const minimage::abi::Lattice lattice = library->general(rows, mask);
    try {
      lattice.wrap_diffs(diffs, n, out);
    } catch (const minimage::abi::Error &err) {
      // A sheared lattice with an open axis has no wrap; its nearest
      // image is the minimum image.
      if (err.status() != MINIMAGE_STATUS_UNSUPPORTED) {
        throw;
      }
      lattice.nearest_diffs(diffs, n, out);
    }
  } catch (const minimage::abi::Error &err) {
    return err.status();
  } catch (...) {
    return MINIMAGE_STATUS_ERROR;
  }
  return MINIMAGE_STATUS_OK;
}
