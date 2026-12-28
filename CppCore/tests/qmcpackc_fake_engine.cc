// MIT License
// Copyright 2023--present rgpot developers
//
// Stand-in for libqmcpackc: the thirteen symbols of the minimum potential
// ABI profile for the prefix qmcpackc, with the session semantics of the
// engine and no QMCPACK. It samples nothing.
//
// A call returns the reference energy of -1.1103968078553303 hartree,
// raised by 1e-3 hartree times the orbital key when the request carries
// one. The standard error of the n-th call in a row on one geometry is
// 2.3140567996479366e-4 hartree over sqrt(n) and the sample count is 31 n,
// which is how pooled sections behave. Another geometry starts at n = 1.
//
// The configuration is checked as the engine checks it: both template paths
// are required and the method is vmc or dmc. A workDir of FAKE-RUN-FAIL
// makes every call fail with a marker in the thread's last error, and a
// request without an orbital key fails when orbitalFileTemplate is set.

#if defined(__MINGW32__)
#include "rgpot/ThreadLocal.hpp"
#endif
#include "released_peers.hpp"
#include "rgpot/abi/Compat.hpp"
#include "rgpot/rpc/Potentials.capnp.h"

#include <capnp/message.h>
#include <capnp/serialize.h>
#include <kj/array.h>
#include <kj/exception.h>

#include <cmath>
#include <cstddef>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>

#if defined(__GNUC__)
#define FAKE_EXPORT __attribute__((visibility("default")))
#else
#define FAKE_EXPORT
#endif

namespace {

constexpr double kMeanHartree = -1.1103968078553303;
constexpr double kErrorHartree = 2.3140567996479366e-4;
constexpr unsigned long long kSamples = 31;
constexpr double kHartreeInEv = 27.211386245988;

struct Result {
  int ok;
  double energy_h;
  char message[512];
};

struct Session {
  std::string orbital_file_template;
  bool fail_runs = false;
  std::vector<double> geometry; // positions, then atomic numbers
  unsigned long long calls = 0;
};

#if defined(__MINGW32__)
std::string &mingwLastError() {
  struct Tag {};
  return rgpot::thread_local_value<Tag, std::string>();
}
#define g_last_error mingwLastError()
#else
thread_local std::string g_last_error;
#endif

Result failure(const std::string &what) {
  g_last_error = what;
  Result r{};
  r.ok = 0;
  r.energy_h = 0.0;
  std::snprintf(r.message, sizeof(r.message), "%s", what.c_str());
  return r;
}

/// Copies a flat message into aligned words; empty when it is not one.
kj::Array<::capnp::word> aligned(const void *bytes, size_t size) {
  if (bytes == nullptr || size < sizeof(::capnp::word) ||
      size % sizeof(::capnp::word) != 0) {
    return nullptr;
  }
  auto words = kj::heapArray<::capnp::word>(size / sizeof(::capnp::word));
  std::memcpy(static_cast<void *>(words.begin()), bytes, size);
  return words;
}

/// The reason a PotentialConfig is refused; empty when it is accepted.
std::string check_config(const void *config, size_t size, Session *session) {
  const auto words = aligned(config, size);
  if (words.size() == 0) {
    return "qmcpackc: the PotentialConfig message does not parse";
  }
  try {
    ::capnp::FlatArrayMessageReader reader(
        words.asPtr());
    const auto cfg = reader.getRoot<::PotentialConfig>();
    if (cfg.which() != ::PotentialConfig::QMCPACK) {
      return "qmcpackc: the PotentialConfig arm is not qmcpack, the one this "
             "backend accepts";
    }
    const auto params = cfg.getQmcpack();
    if (params.getSystemTemplatePath().size() == 0) {
      return "qmcpackc: QmcpackParams.systemTemplatePath is not set";
    }
    if (params.getSectionTemplatePath().size() == 0) {
      return "qmcpackc: QmcpackParams.sectionTemplatePath is not set";
    }
    const std::string method = params.getMethod().cStr();
    if (method != "vmc" && method != "dmc") {
      return "qmcpackc: QmcpackParams.method is '" + method +
             "', not vmc or dmc";
    }
    if (params.getTargetEnergyUncertainty() > 0.0 &&
        params.getMaxBlocks() == 0) {
      return "qmcpackc: QmcpackParams.targetEnergyUncertainty is set and "
             "maxBlocks is not";
    }
    if (session != nullptr) {
      session->orbital_file_template = params.getOrbitalFileTemplate().cStr();
      session->fail_runs =
          std::string(params.getWorkDir().cStr()) == "FAKE-RUN-FAIL";
    }
  } catch (const kj::Exception &error) {
    return std::string("qmcpackc: ") + error.getDescription().cStr();
  }
  return {};
}

size_t result_bytes(double energy, double uncertainty,
                    unsigned long long samples, void *out, size_t capacity) {
  ::capnp::MallocMessageBuilder message;
  auto result = message.initRoot<::PotentialResult>();
  result.setEnergy(energy);
  result.setEnergyUncertainty(uncertainty);
  result.setEnergySamples(samples);
  result.setForcesValid(false);
  const auto words = ::capnp::messageToFlatArray(message);
  const auto bytes = words.asBytes();
  if (out != nullptr && capacity >= bytes.size()) {
    std::memcpy(out, bytes.begin(), bytes.size());
  }
  return bytes.size();
}

} // namespace

extern "C" {

FAKE_EXPORT int qmcpackc_abi_version(void) { return 1; }

FAKE_EXPORT const char *qmcpackc_version(void) { return "qmcpackc/fake"; }

FAKE_EXPORT int qmcpackc_available(void) { return 1; }

FAKE_EXPORT const char *qmcpackc_last_error(void) {
  return g_last_error.c_str();
}

FAKE_EXPORT void qmcpackc_finalize(void) {}

FAKE_EXPORT int qmcpackc_configure(const void *config, size_t size) {
  g_last_error = check_config(config, size, nullptr);
  return g_last_error.empty() ? 0 : -1;
}

FAKE_EXPORT void *qmcpackc_session_create_from_config(const void *config,
                                                      size_t size) {
  auto *session = new Session;
  g_last_error = check_config(config, size, session);
  if (!g_last_error.empty()) {
    delete session;
    return nullptr;
  }
  return session;
}

FAKE_EXPORT int qmcpackc_session_configure(void *handle, const void *config,
                                           size_t size) {
  auto *session = static_cast<Session *>(handle);
  if (session == nullptr) {
    g_last_error = "qmcpackc: the session is NULL";
    return -1;
  }
  Session next;
  g_last_error = check_config(config, size, &next);
  if (!g_last_error.empty()) {
    return -1;
  }
  *session = next;
  return 0;
}

FAKE_EXPORT void qmcpackc_session_destroy(void *handle) {
  delete static_cast<Session *>(handle);
}

FAKE_EXPORT size_t
qmcpackc_potential_result_size_for_force_input(const void *force_input,
                                               size_t size) {
  if (aligned(force_input, size).size() == 0) {
    g_last_error = "qmcpackc: the ForceInput message does not parse";
    return 0;
  }
  g_last_error.clear();
  return result_bytes(0.0, 0.0, 0, nullptr, 0);
}

FAKE_EXPORT Result qmcpackc_session_calculate_result(void *handle,
                                                     const void *force_input,
                                                     size_t size, void *out,
                                                     size_t capacity,
                                                     size_t *written) {
  auto *session = static_cast<Session *>(handle);
  if (session == nullptr || written == nullptr) {
    return failure("qmcpackc: the session is NULL");
  }
  *written = 0;
  const auto words = aligned(force_input, size);
  if (words.size() == 0) {
    return failure("qmcpackc: the ForceInput message does not parse");
  }
  try {
    ::capnp::FlatArrayMessageReader reader(
        words.asPtr());
    const auto request = reader.getRoot<::ForceInput>();
    const auto pos = request.getPos();
    const auto numbers = request.getAtmnrs();
    if (numbers.size() == 0 || pos.size() != 3 * numbers.size()) {
      return failure("qmcpackc: ForceInput holds no atoms");
    }
    if (std::string(request.getLengthUnit().cStr()) != "angstrom" ||
        std::string(request.getEnergyUnit().cStr()) != "eV") {
      return failure("qmcpackc fake: the frontend sends angstrom and eV");
    }
    if (!session->orbital_file_template.empty() &&
        !request.getHasOrbitalKey()) {
      session->geometry.clear();
      return failure("qmcpackc: an orbital file is asked for and the request "
                     "carries no orbital key");
    }
    if (session->fail_runs) {
      session->geometry.clear();
      return failure("qmcpackc: 'qmcpack' exited with status 3\n"
                     "--- standard error ---\n"
                     "QMCPACKC-FAKE-MARKER walker population collapsed");
    }
    std::vector<double> geometry;
    for (const double x : pos) {
      geometry.push_back(x);
    }
    for (const int z : numbers) {
      geometry.push_back(static_cast<double>(z));
    }
    if (request.getHasOrbitalKey()) {
      geometry.push_back(static_cast<double>(request.getOrbitalKey()));
    }
    if (geometry.size() == session->geometry.size() &&
        std::memcmp(geometry.data(), session->geometry.data(),
                    geometry.size() * sizeof(double)) == 0) {
      ++session->calls;
    } else {
      session->geometry = geometry;
      session->calls = 1;
    }
    const double shift = request.getHasOrbitalKey()
                             ? 1.0e-3 * static_cast<double>(
                                            request.getOrbitalKey())
                             : 0.0;
    const double energy_h = kMeanHartree + shift;
    const double error_h =
        kErrorHartree / std::sqrt(static_cast<double>(session->calls));
    const size_t needed = result_bytes(0.0, 0.0, 0, nullptr, 0);
    if (out == nullptr || capacity < needed) {
      *written = needed;
      return failure("qmcpackc: the PotentialResult buffer is too small");
    }
    *written = result_bytes(energy_h * kHartreeInEv, error_h * kHartreeInEv,
                            kSamples * session->calls, out, capacity);
    g_last_error.clear();
    Result r{};
    r.ok = 1;
    r.energy_h = energy_h;
    if (const char *note = std::getenv("RGPOT_FAKE_ENGINE_NOTE")) {
      std::snprintf(r.message, sizeof(r.message), "%s", note);
    }
    return r;
  } catch (const kj::Exception &error) {
    return failure(std::string("qmcpackc: ") + error.getDescription().cStr());
  }
}

FAKE_EXPORT Result qmcpackc_calculate_result_from_config(
    const void *config, size_t config_size, const void *force_input,
    size_t size, void *out, size_t capacity, size_t *written) {
  void *session = qmcpackc_session_create_from_config(config, config_size);
  if (session == nullptr) {
    return failure(std::string(g_last_error));
  }
  const Result r = qmcpackc_session_calculate_result(session, force_input,
                                                     size, out, capacity,
                                                     written);
  qmcpackc_session_destroy(session);
  return r;
}

FAKE_EXPORT int qmcpackc_capabilities_result(void *out, size_t capacity,
                                             size_t *written) {
  if (written == nullptr) {
    return -1;
  }
  try {
    ::capnp::MallocMessageBuilder message;
    auto caps = message.initRoot<::Capabilities>();
    caps.setBackendName("qmcpackc");
    caps.setBackendVersion(qmcpackc_version());
    caps.setAbiVersion(qmcpackc_abi_version());
    caps.setAvailable(true);
    auto operations = caps.initOperations(1);
    operations.set(0, ::Capabilities::Operation::ENERGY);
    auto kinds = caps.initConfigKinds(1);
    kinds.set(0, "qmcpack");
    caps.setSchemaVersion("fake");
    rgpot::abi::fill_compatibility(caps);
    rgpot::tests::stateReleasedBridge(caps);
    // As libqmcpackc reports them: the schema minor with the stochastic
    // members and a sampled energy.
    caps.setProtocolMinor(5);
    caps.setEnergyStochastic(true);
    const auto words = ::capnp::messageToFlatArray(message);
    const auto bytes = words.asBytes();
    *written = bytes.size();
    if (out == nullptr || capacity < bytes.size()) {
      return -1;
    }
    std::memcpy(out, bytes.begin(), bytes.size());
    return 0;
  } catch (const kj::Exception &) {
    *written = 0;
    return -1;
  }
}

} // extern "C"
