// MIT License
// Copyright 2023--present rgpot developers

#include "rgpot/GPRPot/detail/GpridgeApi.hpp"

#include "rgpot/GPRPot/GPRPot.hpp"
#include "rgpot/abi/DynLib.hpp"
#include "rgpot/abi/EngineDlopen.hpp"

#include <map>
#include <memory>
#include <mutex>
#include <string>
#include <utility>

namespace rgpot {
namespace gpr_detail {

namespace {

/// Fills @p api from @p lib and returns the first function that is missing.
const char *resolve(const DynLib &lib, GpridgeApi &api) {
  const char *missing = nullptr;
#define RGPOT_GPRIDGE_RESOLVE(name)                                            \
  api.name = lib.sym_optional<decltype(api.name)>("gpr_" #name);               \
  if (api.name == nullptr && missing == nullptr) {                             \
    missing = "gpr_" #name;                                                    \
  }
  RGPOT_GPRIDGE_FUNCTIONS(RGPOT_GPRIDGE_RESOLVE)
#undef RGPOT_GPRIDGE_RESOLVE
  return missing;
}

std::string abiText(int major, int minor) {
  return std::to_string(major) + "." + std::to_string(minor);
}

/// Throws unless @p api speaks the C ABI this build calls. The version is
/// checked before the functions, so an old library is named as old and not
/// by the first function it lacks.
void checkAbi(const GpridgeApi &api, const char *missing) {
  const auto refuse = [&](const std::string &why) {
    throw GPRError(GPRErrorCode::AbiMismatch,
                   "GPRPot: " + api.path + ": " + why);
  };
  if (api.abi_check == nullptr || api.abi_version == nullptr) {
    refuse("not a gpridge library (missing " + std::string(missing) + ")");
  }
  int major = 0;
  int minor = 0;
  api.abi_version(&major, &minor);
  if (api.abi_check(kAbiMajor, kAbiMinor) != GPR_SUCCESS) {
    refuse("gpridge C ABI " + abiText(major, minor) + ", and this build needs " +
           abiText(kAbiMajor, kAbiMinor) + " or a later " +
           std::to_string(kAbiMajor) + ".x");
  }
  if (missing != nullptr) {
    refuse("gpridge C ABI " + abiText(major, minor) + " without " + missing);
  }
}

} // namespace

std::string GpridgeApi::reason() const {
  const char *text = last_error();
  return text != nullptr && *text != '\0' ? text : "no reason given";
}

std::string GpridgeApi::failure(int status) const {
  return std::string(status_name(status)) + ": " + reason();
}

const GpridgeApi &gpridge(const std::string &library_path) {
  // Never destroyed: a potential with static storage calls its table after
  // the statics of this function would be gone.
  static auto &mutex = *new std::mutex;
  static auto &tables =
      *new std::map<std::string, std::unique_ptr<const GpridgeApi>>;

  const auto candidates = abi::engine_candidates(
      "gpridge", library_path, {"GPRIDGE_LIBRARY"},
      {.exclusive_explicit = true,
       .platform_only_soname = true,
       .exclusive_env = true});
  const std::lock_guard<std::mutex> lock(mutex);
  DynLib lib;
  auto api = std::make_unique<GpridgeApi>();
  std::string error;
  if (!abi::open_first_candidate(lib, candidates, &api->path, &error,
                                 /*global=*/false)) {
    std::string tried;
    for (const auto &candidate : candidates) {
      tried += " " + candidate;
    }
    throw GPRError(GPRErrorCode::LibraryNotFound,
                   "GPRPot: libgpridge not loaded (tried" + tried +
                       "): " + error);
  }
  if (const auto known = tables.find(api->path); known != tables.end()) {
    return *known->second;
  }
  const char *missing = resolve(lib, *api);
  checkAbi(*api, missing);
  api->library_version = api->version();
  // gpridge keeps thread-local errors and a thread team, so unmapping it
  // while a thread that called it is alive is not safe.
  lib.release();
  const std::string key = api->path;
  return *tables.emplace(key, std::move(api)).first->second;
}

} // namespace gpr_detail
} // namespace rgpot
