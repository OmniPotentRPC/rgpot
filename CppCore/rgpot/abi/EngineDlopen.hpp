#pragma once
// MIT License
// Copyright 2023--present rgpot developers

/**
 * @brief Shared candidate-path discovery, dlopen loop, and probe helpers for
 * runtime-loaded engine libraries.
 */

#include "rgpot/FileRecord.hpp"
#include "rgpot/ParamHash.hpp"
#include "rgpot/abi/DynLib.hpp"

#include <cstdint>
#include <cstdlib>
#include <filesystem>
#include <initializer_list>
#include <map>
#include <memory>
#include <mutex>
#include <stdexcept>
#include <string>
#include <system_error>
#include <utility>
#include <vector>

namespace rgpot {
namespace abi {

/// Shared-library naming convention for a target platform.
enum class SonameFormat { Elf, Darwin, Windows };

inline constexpr SonameFormat host_soname_format() noexcept {
#if defined(__APPLE__)
  return SonameFormat::Darwin;
#elif defined(_WIN32)
  return SonameFormat::Windows;
#else
  return SonameFormat::Elf;
#endif
}

inline bool has_directory_separator(const std::string &path) {
  return path.find_first_of("/\\") != std::string::npos;
}

inline void append_env_dirs(std::vector<std::string> &out, const char *env_name,
                            const std::string &stem, SonameFormat format) {
  const char *env = std::getenv(env_name);
  if (!env || !*env) {
    return;
  }
  const std::string s(env);
  std::size_t start = 0;
  while (start < s.size()) {
    std::size_t pos = s.find(':', start);
    if (pos == std::string::npos) {
      pos = s.size();
    }
    if (pos > start) {
      std::string dir = s.substr(start, pos - start);
      if (!dir.empty() && dir.back() != '/') {
        dir += '/';
      }
      if (format == SonameFormat::Darwin) {
        out.push_back(dir + "lib" + stem + ".dylib");
      }
      out.push_back(dir + "lib" + stem + ".so");
    }
    start = pos + 1;
  }
}

inline void append_env_dirs(std::vector<std::string> &out, const char *env_name,
                            const std::string &stem) {
  append_env_dirs(out, env_name, stem, host_soname_format());
}

struct CandidateOptions {
  bool include_cwd_dot_slash = true;
  bool include_dll = true;
  bool include_dir_envs = false;
  bool exclusive_explicit = false;
  bool platform_only_soname = false;
  /// When an environment variable names a library, do not also try the
  /// default file names. An explicit path still follows exclusive_explicit.
  bool exclusive_env = false;
  /// ABI generation tried before the unversioned names. Zero skips it.
  /// ELF hosts use lib<stem>.so.<soversion>. Darwin uses
  /// lib<stem>.<soversion>.dylib. Windows has no soname.
  int soversion = 0;
};

/// File name of a shared library whose name carries an ABI generation.
/// ELF hosts use lib<stem>.so.<generation>. Darwin uses
/// lib<stem>.<generation>.dylib, matching librgpot.<N>.dylib. Windows
/// has no soname, so the result is empty and callers skip it. Non-positive
/// generations and empty stems also return an empty string.
inline std::string versioned_library_name(const std::string &stem,
                                          int generation,
                                          SonameFormat format) {
  if (stem.empty() || generation <= 0) {
    return {};
  }
  switch (format) {
  case SonameFormat::Darwin:
    return "lib" + stem + "." + std::to_string(generation) + ".dylib";
  case SonameFormat::Windows:
    return {};
  case SonameFormat::Elf:
    return "lib" + stem + ".so." + std::to_string(generation);
  }
  return {};
}

inline std::string
versioned_library_name(const std::string &stem, int generation) {
  return versioned_library_name(stem, generation, host_soname_format());
}

inline std::vector<std::string>
engine_candidates(const std::string &stem, const std::string &explicit_path,
                  std::initializer_list<const char *> env_vars,
                  const CandidateOptions &opts, SonameFormat format) {
  std::vector<std::string> out;
  if (!explicit_path.empty()) {
    out.emplace_back(explicit_path);
    if (opts.exclusive_explicit) {
      return out;
    }
  }
  const std::size_t before_env = out.size();
  for (const char *var : env_vars) {
    if (const char *e = std::getenv(var); e && *e) {
      out.emplace_back(e);
    }
  }
  if (opts.exclusive_env && out.size() > before_env) {
    return out;
  }
  if (opts.soversion > 0) {
    std::string soname = versioned_library_name(stem, opts.soversion, format);
    if (!soname.empty()) {
      out.emplace_back(std::move(soname));
    }
  }
  if (opts.platform_only_soname) {
    switch (format) {
    case SonameFormat::Windows:
      out.emplace_back(stem + ".dll");
      out.emplace_back("lib" + stem + ".dll");
      break;
    case SonameFormat::Darwin:
      out.emplace_back("lib" + stem + ".dylib");
      out.emplace_back("lib" + stem + ".so");
      break;
    case SonameFormat::Elf:
      out.emplace_back("lib" + stem + ".so");
      break;
    }
  } else {
    out.emplace_back("lib" + stem + ".so");
    if (opts.include_cwd_dot_slash) {
      out.emplace_back("./lib" + stem + ".so");
    }
    out.emplace_back("lib" + stem + ".dylib");
    if (opts.include_cwd_dot_slash) {
      out.emplace_back("./lib" + stem + ".dylib");
    }
    if (opts.include_dll) {
      out.emplace_back(stem + ".dll");
    }
  }
  if (opts.include_dir_envs) {
    append_env_dirs(out, "EON_POTENTIALS_PATH", stem, format);
    append_env_dirs(out, "RGPOT_ENGINE_PATH", stem, format);
  }
  return out;
}

namespace detail {

// Frees the buffer realpath returns. The call is hidden so an unoptimized
// build does not export the deleter from the shared library.
struct RealpathFree {
#if (defined(__GNUC__) || defined(__clang__)) && !defined(_WIN32) && !defined(__CYGWIN__)
  __attribute__((visibility("hidden")))
#endif
  void operator()(char *p) const noexcept { std::free(p); }
};

#if defined(_WIN32) || defined(_WIN64)
// Path of the file that path opens, with links followed. Returns path when
// the file cannot be opened or its name has a character outside the ANSI
// code page, because DynLib::open reads its argument in that code page.
inline std::string final_path_name(const std::string &path) {
  const std::wstring given = DynLib::wide_acp(path);
  const HANDLE file = CreateFileW(
      given.c_str(), 0, FILE_SHARE_READ | FILE_SHARE_WRITE | FILE_SHARE_DELETE,
      nullptr, OPEN_EXISTING, FILE_FLAG_BACKUP_SEMANTICS, nullptr);
  if (file == INVALID_HANDLE_VALUE) {
    return path;
  }
  // 32767 characters is the longest path Windows has.
  std::wstring name(32768, L'\0');
  const DWORD length = GetFinalPathNameByHandleW(
      file, name.data(), static_cast<DWORD>(name.size()), VOLUME_NAME_DOS);
  CloseHandle(file);
  if (length == 0 || length >= name.size()) {
    return path;
  }
  name.resize(length);
  // The name starts with \\?\ or \\?\UNC\. A path of MAX_PATH characters or
  // more does not load without that prefix.
  if (name.size() < MAX_PATH) {
    if (name.compare(0, 8, L"\\\\?\\UNC\\") == 0) {
      name.replace(0, 8, L"\\\\");
    } else if (name.compare(0, 4, L"\\\\?\\") == 0) {
      name.erase(0, 4);
    }
  }
  const int wide = static_cast<int>(name.size());
  const int bytes = WideCharToMultiByte(CP_ACP, 0, name.data(), wide, nullptr,
                                        0, nullptr, nullptr);
  if (bytes <= 0) {
    return path;
  }
  std::string out(static_cast<std::size_t>(bytes), '\0');
  if (WideCharToMultiByte(CP_ACP, 0, name.data(), wide, out.data(), bytes,
                          nullptr, nullptr) != bytes ||
      DynLib::wide_acp(out) != name) {
    return path;
  }
  return out;
}
#endif

} // namespace detail

// Path to pass to dlopen or LoadLibrary. glibc remembers a mapped object
// by the name it was opened with and returns that object for the same
// name, without reading the file again. Windows does the same for the
// full path of a module. A symlink that later points at another file
// would keep the first library. The resolved path is the file the name
// points at now, and two names that resolve to one file open that file.
// A name with no directory separator is a library search, not a file, and
// a path that does not exist is left unchanged so the open reports it.
inline std::string resolved_library_path(const std::string &path) {
  if (path.empty() || !has_directory_separator(path)) {
    return path;
  }
#if defined(_WIN32) || defined(_WIN64)
  return detail::final_path_name(path);
#else
  // Own the buffer so a throw while copying the path still frees it.
  std::unique_ptr<char, detail::RealpathFree> resolved(
      ::realpath(path.c_str(), nullptr));
  if (!resolved) {
    return path;
  }
  return std::string(resolved.get());
#endif
}

inline std::vector<std::string>
engine_candidates(const std::string &stem, const std::string &explicit_path,
                  std::initializer_list<const char *> env_vars,
                  const CandidateOptions &opts = {}) {
  return engine_candidates(stem, explicit_path, env_vars, opts,
                           host_soname_format());
}

// A link names another engine while the engine it named before is loaded.
class RetargetedEngine : public std::runtime_error {
public:
  using std::runtime_error::runtime_error;
};

namespace detail {

struct OpenedNames {
  std::mutex mutex;
  // The file that each engine name opened last, by absolute name.
  std::map<std::string, std::string> files;
  // The record of each loaded engine, by the name given to the loader.
  std::map<std::string, FileRecord> records;
};

// One list for each shared library, which also opens its own engines. Hidden
// for the reason given at RealpathFree.
#if (defined(__GNUC__) || defined(__clang__)) && !defined(_WIN32) && !defined(__CYGWIN__)
__attribute__((visibility("hidden")))
#endif
inline OpenedNames &opened_names() {
  // Never destroyed: a potential with static storage may open an engine late.
  static auto &names = *new OpenedNames;
  return names;
}

} // namespace detail

// Drops the record of an engine that is not loaded any more. Call it before
// name is opened, so that engine_file records the file that this open maps.
inline void forget_unloaded(const std::string &name) {
  if (DynLib::is_loaded(name)) {
    return;
  }
  auto &names = detail::opened_names();
  const std::lock_guard<std::mutex> lock(names.mutex);
  names.records.erase(name);
}

// Opens the file that name names now and returns that file. The loader
// answers a name it has mapped with the library it mapped for it, so a
// re-pointed link would give the first engine without a message. Opening the
// new file next to the first does not help: with global symbols its calls
// bind to the first engine on ELF systems, and a library that both depend on
// is loaded once on every system. Throws RetargetedEngine in that case.
inline std::string open_engine_file(DynLib &lib, const std::string &name,
                                    bool global) {
  const std::string file = resolved_library_path(name);
  forget_unloaded(file);
  if (!has_directory_separator(name)) {
    lib.open(file, global);
    return file;
  }
  std::error_code error;
  const auto absolute = std::filesystem::absolute(name, error);
  const std::string key = error ? name : absolute.lexically_normal().string();
  auto &names = detail::opened_names();
  std::string before;
  {
    const std::lock_guard<std::mutex> lock(names.mutex);
    if (const auto known = names.files.find(key); known != names.files.end()) {
      before = known->second;
    }
  }
  if (!before.empty() && before != file && DynLib::is_loaded(before)) {
    throw RetargetedEngine(name + " now names " + file + ", but " + before +
                           ", the engine it named before, is still loaded; "
                           "restart the process to use the new engine");
  }
  // Not under the lock: the engine's initializers may open another engine.
  lib.open(file, global);
  const std::lock_guard<std::mutex> lock(names.mutex);
  names.files[key] = file;
  return file;
}

// The file of an opened engine, for a result-cache key. Call it right after
// the open. A name without a directory was found by the library search, so the
// loader is asked which file has symbol, a function of the engine. A loaded
// engine keeps its first record, because the file may be replaced while the
// process still runs the old one.
inline FileRecord engine_file(const std::string &opened, const void *symbol) {
  auto &names = detail::opened_names();
  {
    const std::lock_guard<std::mutex> lock(names.mutex);
    if (const auto known = names.records.find(opened);
        known != names.records.end()) {
      return known->second;
    }
  }
  std::string file = opened;
  if (!has_directory_separator(opened)) {
#if defined(_WIN32) || defined(_WIN64)
    HMODULE module = nullptr;
    char name[MAX_PATH];
    if (GetModuleHandleExA(GET_MODULE_HANDLE_EX_FLAG_FROM_ADDRESS |
                               GET_MODULE_HANDLE_EX_FLAG_UNCHANGED_REFCOUNT,
                           static_cast<LPCSTR>(symbol), &module) != 0) {
      const DWORD length = GetModuleFileNameA(module, name, MAX_PATH);
      if (length != 0 && length < MAX_PATH) {
        file.assign(name, length);
      }
    }
#else
    Dl_info info{};
    if (dladdr(symbol, &info) != 0 && info.dli_fname != nullptr) {
      file = info.dli_fname;
    }
#endif
  }
#if defined(_WIN32) || defined(_WIN64)
  const FileRecord record = fileRecord(DynLib::wide_acp(file));
#else
  const FileRecord record = fileRecord(file);
#endif
  const std::lock_guard<std::mutex> lock(names.mutex);
  return names.records.try_emplace(opened, record).first->second;
}

// Adds the file of a loaded engine to the key of its parameters. An engine
// that did not load has a key of its own: the parameters alone were the key
// before, and a stored cache may have entries under it.
inline std::uint64_t engine_params_key(std::uint64_t params, bool loaded,
                                       const FileRecord &file) noexcept {
  Fnv1a fp{params};
  fp.str(loaded ? "engine file" : "no engine file");
  file.addTo(fp);
  return fp.h;
}

// Opens the first candidate that loads, and sets loaded_path to its file.
// A re-pointed link ends the search, so no other engine takes its place.
inline bool open_first_candidate(DynLib &lib,
                                 const std::vector<std::string> &candidates,
                                 std::string *loaded_path,
                                 std::string *open_error,
                                 bool global = true) {
  if (loaded_path) {
    loaded_path->clear();
  }
  if (open_error) {
    open_error->clear();
  }
  std::string err;
  for (const auto &cand : candidates) {
    try {
      const std::string file = open_engine_file(lib, cand, global);
      if (loaded_path) {
        *loaded_path = file;
      }
      return true;
    } catch (const RetargetedEngine &ex) {
      err = ex.what();
      break;
    } catch (const std::exception &ex) {
      err = ex.what();
    }
  }
  if (open_error) {
    *open_error = err;
  }
  return false;
}

struct OpenedLibrary {
  bool opened = false;
  // True when a library opened and was refused, or when a link names another
  // engine than the one it loaded. error is then that refusal, including when
  // a later candidate does not open.
  bool refused = false;
  // The file that opened, with links resolved.
  std::string path;
  std::string error;
};

// Opens candidates in order. A library that does not open is skipped.
// A library that opens and is refused is closed and the next candidate
// is tried, the same as one that does not open. When nothing is
// accepted, error is the last refusal if any library was refused, so a
// later name that does not exist does not hide that refusal. Otherwise
// error is the last failure to open. A re-pointed link ends the search, see
// open_engine_file. accept returns false to refuse and
// writes the reason into its third argument.
template <typename Accept>
inline OpenedLibrary
open_first_accepted(DynLib &lib, const std::vector<std::string> &candidates,
                    Accept &&accept, bool global = true) {
  OpenedLibrary out;
  std::string open_error;
  std::string refusal;
  bool saw_refusal = false;
  for (const auto &cand : candidates) {
    std::string file;
    try {
      file = open_engine_file(lib, cand, global);
    } catch (const RetargetedEngine &ex) {
      saw_refusal = true;
      refusal = ex.what();
      break;
    } catch (const std::exception &ex) {
      open_error = ex.what();
      continue;
    }
    std::string why;
    if (!accept(lib, cand, why)) {
      saw_refusal = true;
      refusal = std::move(why);
      lib.close();
      continue;
    }
    out.opened = true;
    out.path = std::move(file);
    return out;
  }
  lib.close();
  if (saw_refusal) {
    out.refused = true;
    out.error = std::move(refusal);
  } else {
    out.error = std::move(open_error);
  }
  return out;
}

template <typename Fn>
inline bool probe_once(std::mutex &mu, bool &done, bool &ok, Fn &&fn) {
  std::lock_guard<std::mutex> lock(mu);
  if (!done) {
    ok = fn();
    done = true;
  }
  return ok;
}

} // namespace abi
} // namespace rgpot
