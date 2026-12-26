// MIT License
// Copyright 2023--present rgpot developers

#include "rgpot/ORCACPot/ORCACPot.hpp"
#include "rgpot/nlist/Coincident.hpp"
#include "rgpot/stress.hpp"

#include "rgpot/ORCACPot/orcac_c_abi.h"
#include "rgpot/ParamHash.hpp"
#include "rgpot/abi/DynLib.hpp"
#include "rgpot/abi/EngineDlopen.hpp"
#include "rgpot/detail/EngineNote.hpp"
#include "rgpot/units.hpp"

#include <cstdint>
#include <cstring>
#include <limits>
#include <mutex>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

namespace rgpot {

using units::HARTREE_BOHR_TO_EV_ANGSTROM;
using units::HARTREE_TO_EV;

namespace {

/// The release this frontend is built against. The vendored header is that
/// release's include/orcac.h.
constexpr const char *kNeededOrcac = "0.1.1 or newer";

/// ORCAC_LIBRARY and RGPOT_ORCAC_ENGINE when set, then the soname with its
/// ABI generation and the default names. An explicit path is the only one.
std::vector<std::string> orcacCandidates(const std::string &engine_path) {
  if (!engine_path.empty()) {
    return {engine_path};
  }
  std::vector<std::string> out;
  for (const char *var : {"ORCAC_LIBRARY", "RGPOT_ORCAC_ENGINE"}) {
    if (const char *e = std::getenv(var); e != nullptr && *e != '\0') {
      out.emplace_back(e);
    }
  }
#if !defined(_WIN32) && !defined(__APPLE__)
  out.emplace_back("liborcac.so.1");
#endif
  for (auto &c : abi::engine_candidates("orcac", "", {})) {
    out.push_back(std::move(c));
  }
  return out;
}

void assignWords(std::vector<std::uint64_t> &out, const void *data, std::size_t n_words) {
  out.resize(n_words);
  if (n_words != 0 && data != nullptr) {
    std::memcpy(out.data(), data, n_words * sizeof(std::uint64_t));
  }
}

void writeU32(unsigned char *p, std::uint32_t v) {
  p[0] = static_cast<unsigned char>(v);
  p[1] = static_cast<unsigned char>(v >> 8);
  p[2] = static_cast<unsigned char>(v >> 16);
  p[3] = static_cast<unsigned char>(v >> 24);
}

void writeU64(unsigned char *p, std::uint64_t v) {
  writeU32(p, static_cast<std::uint32_t>(v));
  writeU32(p + 4, static_cast<std::uint32_t>(v >> 32));
}

/// A flat ORCAParams message. Int32 fields are stored xor their schema
/// defaults (multiplicity 1, nprocs 1, maxcoreMb 1024). restart is bit 0
/// of data word 2 and defaults to true, so the stored bit is the inverse.
/// keepFiles is bit 1 and defaults to false. timeoutS is data word 3 xor
/// the bits of 3600. Text fields are byte lists in ordinal order, and an
/// empty text is a null pointer, which reads back as an empty string.
/// The root is a struct with 4 data words and 5 pointers at offset 0, the
/// shape the stand-in and liborcac both read.
std::vector<std::uint64_t> encodeParams(const ORCACConfig &c) {
  const std::string *fields[5] = {&c.executable, &c.method, &c.basis, &c.keywords,
                                  &c.scratch_dir};
  std::size_t blob_words[5] = {};
  std::size_t blobs = 0;
  for (int i = 0; i < 5; ++i) {
    if (!fields[i]->empty()) {
      blob_words[i] = (fields[i]->size() + 1 + 7) / 8;
      blobs += blob_words[i];
    }
  }
  const std::size_t seg_words = 1 + 4 + 5 + blobs;
  std::vector<unsigned char> bytes((1 + seg_words) * 8, 0);
  writeU32(bytes.data() + 4, static_cast<std::uint32_t>(seg_words));
  // Root struct pointer: offset 0, 4 data words, 5 pointers.
  writeU64(bytes.data() + 8, (4ull << 32) | (5ull << 48));
  unsigned char *data = bytes.data() + 16;
  writeU32(data, static_cast<std::uint32_t>(c.charge));
  writeU32(data + 4, static_cast<std::uint32_t>(c.multiplicity ^ 1));
  writeU32(data + 8, static_cast<std::uint32_t>(c.nprocs ^ 1));
  writeU32(data + 12, static_cast<std::uint32_t>(c.maxcore_mb ^ 1024));
  unsigned char bits = 0;
  if (!c.restart)
    bits |= 1u;
  if (c.keep_files)
    bits |= 2u;
  data[16] = bits;
  std::uint64_t timeout_bits = 0;
  static_assert(sizeof(timeout_bits) == sizeof(c.timeout_s));
  std::memcpy(&timeout_bits, &c.timeout_s, sizeof(timeout_bits));
  // Bits of the schema default 3600.
  timeout_bits ^= 4660134898793709568ull;
  writeU64(data + 24, timeout_bits);

  std::size_t blob_at = 1 + 4 + 5;
  unsigned char *blob = bytes.data() + (1 + blob_at) * 8;
  for (int i = 0; i < 5; ++i) {
    if (blob_words[i] == 0)
      continue;
    const std::size_t ptr_at = 5 + static_cast<std::size_t>(i);
    const std::size_t offset = blob_at - (ptr_at + 1);
    const auto count = static_cast<std::uint32_t>(fields[i]->size() + 1);
    const std::uint64_t pointer =
        1ull | (static_cast<std::uint64_t>(offset) << 2) | (2ull << 32) |
        (static_cast<std::uint64_t>(count) << 35);
    writeU64(bytes.data() + (1 + ptr_at) * 8, pointer);
    std::memcpy(blob, fields[i]->data(), fields[i]->size());
    blob[fields[i]->size()] = 0;
    blob += blob_words[i] * 8;
    blob_at += blob_words[i];
  }
  std::vector<std::uint64_t> words(1 + seg_words);
  std::memcpy(words.data(), bytes.data(), bytes.size());
  return words;
}

std::string foundVersion(orcac_version_fn version) {
  if (version == nullptr) {
    return "none";
  }
  const char *v = version();
  return v != nullptr && *v != '\0' ? v : "none";
}

std::string foundAbi(orcac_c_abi_version_fn abi) {
  if (abi == nullptr) {
    return "unknown";
  }
  return std::to_string(abi());
}

} // namespace

struct ORCACPot::Impl {
  ORCACConfig config;
  std::vector<std::uint64_t> message;
  DynLib lib;
  std::string path;
  std::string load_error;
  orcac_version_fn version = nullptr;
  orcac_c_abi_version_fn c_abi_version = nullptr;
  orcac_abi_version_fn abi_version = nullptr;
  orcac_last_error_fn last_error = nullptr;
  orcac_session_create_fn session_create = nullptr;
  orcac_session_create_from_config_fn session_create_from_config = nullptr;
  orcac_session_destroy_fn session_destroy = nullptr;
  orcac_session_energy_gradient_fn energy_gradient = nullptr;
  orcac_session_last_error_fn session_last_error = nullptr;
  OrcaCSession *session = nullptr;
  mutable std::mutex mutex;
  mutable std::vector<double> gradient;

  /// Opens the library and resolves the session calls. A library without
  /// orcac_session_create is the older interface: both generations report
  /// C ABI 1, so the symbol is the check, and the message names both
  /// versions.
  bool open(const std::string &engine_path) {
    const auto candidates = orcacCandidates(engine_path);
    std::string open_error;
    if (!abi::open_first_candidate(lib, candidates, &path, &open_error, /*global=*/false)) {
      load_error = "liborcac not loaded (tried";
      for (const auto &cand : candidates) {
        load_error += " " + cand;
      }
      load_error += "): " + open_error;
      return false;
    }
    const std::string where = path + ": ";
    version = lib.sym_optional<orcac_version_fn>("orcac_version");
    c_abi_version = lib.sym_optional<orcac_c_abi_version_fn>("orcac_c_abi_version");
    abi_version = lib.sym_optional<orcac_abi_version_fn>("orcac_abi_version");
    session_create = lib.sym_optional<orcac_session_create_fn>("orcac_session_create");
    if (session_create == nullptr) {
      load_error = where + "found orcac " + foundVersion(version) + " (C ABI " +
                   foundAbi(c_abi_version) +
                   ") without orcac_session_create; this build needs orcac " + kNeededOrcac +
                   " (C ABI " + std::to_string(RGPOT_ORCAC_C_ABI_VERSION) + ")";
      return false;
    }
    const char *missing = nullptr;
    auto get = [&](auto &fn, const char *name) {
      fn = lib.sym_optional<std::remove_reference_t<decltype(fn)>>(name);
      if (fn == nullptr && missing == nullptr) {
        missing = name;
      }
    };
    get(session_create_from_config, "orcac_session_create_from_config");
    get(session_destroy, "orcac_session_destroy");
    get(energy_gradient, "orcac_session_energy_gradient");
    get(session_last_error, "orcac_session_last_error");
    get(last_error, "orcac_last_error");
    if (version == nullptr && missing == nullptr) {
      missing = "orcac_version";
    }
    if (c_abi_version == nullptr && missing == nullptr) {
      missing = "orcac_c_abi_version";
    }
    if (abi_version == nullptr && missing == nullptr) {
      missing = "orcac_abi_version";
    }
    if (missing != nullptr) {
      load_error = where + "missing " + missing + "; this build needs orcac " + kNeededOrcac +
                   " (C ABI " + std::to_string(RGPOT_ORCAC_C_ABI_VERSION) + ")";
      return false;
    }
    if (c_abi_version() != RGPOT_ORCAC_C_ABI_VERSION || abi_version() != ORCAC_ABI_VERSION) {
      load_error = where + "found orcac " + foundVersion(version) + " (C ABI " +
                   std::to_string(c_abi_version()) + ", ABI " + std::to_string(abi_version()) +
                   "); this build needs orcac " + kNeededOrcac + " (C ABI " +
                   std::to_string(RGPOT_ORCAC_C_ABI_VERSION) + ")";
      return false;
    }
    return true;
  }

  bool start(const void *bytes, std::size_t n_bytes, bool from_config) {
    const std::string where = path + ": ";
    OrcaCSession *created = from_config ? session_create_from_config(bytes, n_bytes)
                                        : session_create(bytes, n_bytes);
    if (created == nullptr) {
      const char *why = last_error != nullptr ? last_error() : nullptr;
      load_error = where + (from_config ? "orcac_session_create_from_config failed: "
                                        : "orcac_session_create failed: ") +
                   (why != nullptr && *why != '\0' ? why : "no reason given");
      return false;
    }
    session = created;
    return true;
  }
};

ORCACPot::ORCACPot(ORCACConfig config) : Potential(PotType::ORCAC), impl_(new Impl) {
  impl_->config = std::move(config);
  const ORCACConfig &c = impl_->config;
  if (!c.blocks.empty()) {
    impl_->load_error = "ORCACConfig.blocks cannot be expressed by orcac " +
                        std::string(kNeededOrcac) + "; put that text in keywords";
    return;
  }
  if (!impl_->open(c.engine_path)) {
    return;
  }
  impl_->message = encodeParams(c);
  impl_->start(impl_->message.data(), impl_->message.size() * sizeof(std::uint64_t),
               /*from_config=*/false);
}

ORCACPot::ORCACPot(const void *config_words, std::size_t n_words, ORCACConfig summary)
    : Potential(PotType::ORCAC), impl_(new Impl) {
  impl_->config = std::move(summary);
  if (!impl_->config.blocks.empty()) {
    impl_->load_error = "ORCACConfig.blocks cannot be expressed by orcac " +
                        std::string(kNeededOrcac) + "; put that text in keywords";
    return;
  }
  if (!impl_->open(impl_->config.engine_path)) {
    return;
  }
  if (config_words == nullptr || n_words == 0) {
    impl_->load_error = impl_->path + ": empty PotentialConfig message";
    return;
  }
  assignWords(impl_->message, config_words, n_words);
  impl_->start(impl_->message.data(), impl_->message.size() * sizeof(std::uint64_t),
               /*from_config=*/true);
}

ORCACPot::~ORCACPot() {
  if (impl_->session != nullptr && impl_->session_destroy != nullptr) {
    impl_->session_destroy(impl_->session);
  }
  delete impl_;
}

bool ORCACPot::available() const noexcept { return impl_->session != nullptr; }

const std::string &ORCACPot::loadError() const noexcept { return impl_->load_error; }

const std::string &ORCACPot::libraryPath() const noexcept { return impl_->path; }

std::string ORCACPot::engineVersion() const {
  if (impl_->version == nullptr) {
    return {};
  }
  const char *v = impl_->version();
  return v != nullptr ? v : "";
}

const ORCACConfig &ORCACPot::config() const noexcept { return impl_->config; }

uint64_t ORCACPot::paramsKey() const noexcept {
  Fnv1a fp;
  fp.str("orcac-");
  fp.str(kNeededOrcac);
  fp.str(impl_->path);
  const auto *bytes = reinterpret_cast<const unsigned char *>(impl_->message.data());
  fp.bytes(bytes, impl_->message.size() * sizeof(std::uint64_t));
  return fp.h;
}

void ORCACPot::forceImpl(const ForceInput &in, ForceOut *out) const {
  if (!available()) {
    throw std::runtime_error("ORCACPot: " + impl_->load_error);
  }
  if (in.nAtoms == 0 || in.nAtoms > static_cast<std::size_t>(std::numeric_limits<int>::max())) {
    throw std::invalid_argument("ORCACPot: nAtoms must be positive and fit in int");
  }
  nlist::requireSeparateAtoms(in.pos, in.nAtoms, nullptr,
                              "ORCACPot: the force is undefined for coincident atoms");
  const int n = static_cast<int>(in.nAtoms);
  // ORCA has no periodic cell: liborcac takes no box, and the box is unused.
  std::lock_guard<std::mutex> lock(impl_->mutex);
  std::vector<double> &g = impl_->gradient;
  g.assign(static_cast<std::size_t>(n) * 3u, 0.0);
  const OrcaCResult result =
      impl_->energy_gradient(impl_->session, n, in.pos, in.atmnrs, g.data());
  if (result.ok == 0) {
    const char *full = impl_->session_last_error(impl_->session);
    const std::string brief = result.message;
    const std::string longer = full != nullptr ? full : "";
    const std::string &why = longer.size() > brief.size() ? longer : brief;
    throw std::runtime_error("ORCACPot: orcac failed: " +
                             (why.empty() ? std::string("no reason given") : why));
  }
  detail::noteEngineMessage("orcac", result.message);
  out->energy = result.energy_h * HARTREE_TO_EV;
  out->variance = 0.0;
  // orcac returns dE/dx; the force is its negative.
  for (std::size_t i = 0; i < g.size(); ++i) {
    out->F[i] = -g[i] * HARTREE_BOHR_TO_EV_ANGSTROM;
  }
  clearStress(out);
}

} // namespace rgpot
