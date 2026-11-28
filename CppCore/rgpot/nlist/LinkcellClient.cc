// MIT License
// Copyright 2023--present rgpot developers

#include "rgpot/nlist/LinkcellClient.hpp"

#include "rgpot/plugin/DynLib.hpp"

#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <mutex>
#include <stdexcept>
#include <string>
#include <vector>

namespace rgpot::nlist {

namespace {

namespace dynlib = rgpot::plugin::dynlib;

/// One place the loader looks, and what it is called in a message.
struct Candidate {
  std::string source;
  std::string path;
};

struct Loaded {
  dynlib::Handle handle{};
  lc_row_ops ops{};
  lc_abi abi{};
  std::string path;
  std::string version;
};

struct State {
  std::mutex mutex;
  std::string explicit_path;
  bool loaded = false;
  Loaded library;
};

State &state() {
  // The library stays loaded for the life of the process: lists built
  // from it may be destroyed after any static of this file.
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
  return std::string("linkcell") + dynlib::so_extension();
#else
  return std::string("liblinkcell") + dynlib::so_extension();
#endif
}

std::vector<Candidate> candidates(const std::string &explicit_path) {
  std::vector<Candidate> list;
  if (!explicit_path.empty()) {
    list.push_back({"setLinkcellLibrary", explicit_path});
  }
  if (const char *env = std::getenv(kLinkcellLibraryEnv); env != nullptr && env[0] != '\0') {
    list.push_back({kLinkcellLibraryEnv, env});
  }
  if (const std::string dir = ownDirectory(); !dir.empty()) {
    list.push_back({"beside librgpot", dir + libraryFileName()});
  }
  return list;
}

std::string stamp(const lc_abi &abi) {
  return std::to_string(abi.major) + "." + std::to_string(abi.minor) + "." +
         std::to_string(abi.layout_revision);
}

constexpr lc_abi kHeaderAbi{LC_ABI_MAJOR, LC_ABI_MINOR, LC_ABI_LAYOUT_REVISION};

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
  // The stamp first: nothing else is taken from a library that does not
  // serve the header this file was compiled against.
  using StampFn = lc_abi (*)(void);
  using CompatibleFn = int (*)(const lc_abi *);
  using OpsFn = int (*)(lc_row_ops *);
  using VersionFn = const char *(*)(void);
  const auto abi_stamp = dynlib::loadSym<StampFn>(handle, "lc_abi_stamp");
  const auto abi_compatible = dynlib::loadSym<CompatibleFn>(handle, "lc_abi_compatible");
  if (abi_stamp == nullptr || abi_compatible == nullptr) {
    return refuse("has no lc_abi_stamp or lc_abi_compatible (a linkcell without an ABI stamp)");
  }
  const lc_abi abi = abi_stamp();
  if (abi_compatible(&kHeaderAbi) != 1) {
    return refuse("serves ABI " + stamp(abi) + ", and rgpot was compiled against " +
                  stamp(kHeaderAbi));
  }
  const auto ops_get = dynlib::loadSym<OpsFn>(handle, "lc_row_ops_get");
  if (ops_get == nullptr) {
    return refuse("has no lc_row_ops_get");
  }
  lc_row_ops ops;
  std::memset(&ops, 0, sizeof ops);
  ops.size = static_cast<std::uint32_t>(sizeof ops);
  if (ops_get(&ops) != 0) {
    return refuse("lc_row_ops_get failed");
  }
  // A null member is an operation the library does not have.
  const char *missing = ops.build == nullptr          ? "build"
                        : ops.free == nullptr         ? "free"
                        : ops.fill == nullptr         ? "fill"
                        : ops.bins == nullptr         ? "bins"
                        : ops.bound == nullptr        ? "bound"
                        : ops.last_error == nullptr   ? "last_error"
                        : ops.capabilities == nullptr ? "capabilities"
                                                      : nullptr;
  if (missing != nullptr) {
    return refuse(std::string("lacks the row-grid operation ") + missing);
  }
  lc_caps caps;
  std::memset(&caps, 0, sizeof caps);
  caps.size = static_cast<std::uint32_t>(sizeof caps);
  if (ops.capabilities(&caps) != 0) {
    return refuse("lc_capabilities failed");
  }
  const char *absent = caps.row_grid != 1          ? "row_grid"
                       : caps.row_fill != 1        ? "row_fill"
                       : caps.row_bound != 1       ? "row_bound"
                       : caps.open_axes != 1       ? "open_axes"
                       : caps.closed_periodic != 1 ? "closed_periodic"
                                                   : nullptr;
  if (absent != nullptr) {
    return refuse(std::string("lacks the capability ") + absent);
  }
  out.handle = handle;
  out.ops = ops;
  out.abi = abi;
  out.path = path;
  if (const auto version = dynlib::loadSym<VersionFn>(handle, "lc_version"); version != nullptr) {
    out.version = version();
  }
  return {};
}

std::string report(const Loaded &library) {
  return "abi library=linkcell header=" + stamp(kHeaderAbi) + " loaded=" + stamp(library.abi) +
         " version=" + (library.version.empty() ? std::string("unknown") : library.version) +
         " path=" + library.path + " status=verified";
}

/// The loaded library, loading it on the first call. The caller holds
/// the mutex.
const Loaded &loadLocked(State &shared) {
  if (shared.loaded) {
    return shared.library;
  }
  const std::vector<Candidate> list = candidates(shared.explicit_path);
  std::string tried;
  for (const Candidate &candidate : list) {
    Loaded library;
    const std::string why = tryLoad(candidate.path, library);
    if (why.empty()) {
      shared.library = library;
      shared.loaded = true;
      if (const char *say = std::getenv("RGPOT_LINKCELL_REPORT"); say != nullptr && say[0] != '\0') {
        std::fprintf(stderr, "%s\n", report(shared.library).c_str());
      }
      return shared.library;
    }
    tried += "\n  " + candidate.source + ": " + candidate.path + ": " + why;
  }
  if (list.empty()) {
    tried = "\n  no candidate: no path was set and the directory of librgpot is not known";
  }
  throw std::runtime_error(
      std::string("rgpot: the neighbour search needs the linkcell library and none could be "
                  "used. Searched, in order:") +
      tried + "\nSet " + kLinkcellLibraryEnv +
      " to the path of liblinkcell, call rgpot::nlist::setLinkcellLibrary, or install "
      "liblinkcell beside librgpot.");
}

} // namespace

void setLinkcellLibrary(const std::string &path) {
  State &shared = state();
  const std::lock_guard<std::mutex> lock(shared.mutex);
  if (shared.loaded) {
    throw std::logic_error("rgpot: a linkcell library is already loaded from " +
                           shared.library.path);
  }
  shared.explicit_path = path;
}

std::string linkcellStatus() {
  State &shared = state();
  const std::lock_guard<std::mutex> lock(shared.mutex);
  return report(loadLocked(shared));
}

bool linkcellLoaded() noexcept {
  State &shared = state();
  const std::lock_guard<std::mutex> lock(shared.mutex);
  return shared.loaded;
}

namespace detail {

const lc_row_ops &linkcellOps() {
  State &shared = state();
  const std::lock_guard<std::mutex> lock(shared.mutex);
  return loadLocked(shared).ops;
}

std::string linkcellError(const lc_row_ops &ops) {
  const char *message = ops.last_error();
  return message != nullptr ? std::string(message) : std::string("the call failed");
}

} // namespace detail

} // namespace rgpot::nlist
