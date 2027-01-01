#pragma once
// MIT License
// Copyright 2023--present rgpot developers

/**
 * @brief Capability handshake for backends loaded through the potential
 * profile: decide from a `Capabilities` message whether this build can drive
 * the backend before any work is dispatched, and fill the same message from
 * the producing side.
 *
 * Metadata a backend leaves unset (empty family, zero DLPack major) is not a
 * declaration and is not checked.
 *
 * The eindir bridge fields are neither stated nor compared. They describe a
 * struct in memory, and only Cap'n Proto messages pass between a host and an
 * engine library or between a client and a server. A program that hands over an
 * `eindir_objective_t` calls `rgpot_eindir_abi_compatible`. Hosts and clients
 * from 3.5.0 to 4.0.0 compare the fields, but accept a peer that leaves them
 * unset.
 *
 * The bridge members of Expectation are without effect. They stay so that code
 * which sets them compiles.
 */

#include "rgpot/rpc/Potentials.capnp.h"

#include <cstdint>
#include <cstring>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

#include <capnp/message.h>
#include <kj/async.h>
#include <capnp/serialize.h>
#include <kj/array.h>

namespace rgpot {
namespace abi {

// Build identity of this rgpot build, defined by the build system. Both are
// empty when unknown. The schema fields exist only in Potentials.capnp
// revisions that carry buildVersion/buildRevision; RGPOT_SCHEMA_HAS_BUILD_IDENTITY
// is defined by the build system when the compiled schema has them.
#ifndef RGPOT_BUILD_VERSION
#define RGPOT_BUILD_VERSION ""
#endif
#ifndef RGPOT_BUILD_REVISION
#define RGPOT_BUILD_REVISION ""
#endif

inline constexpr const char *kProtocolFamily = "rgpot.potentials";
inline constexpr uint16_t kProtocolMajor = 1;
// Minor 2's schema carries ForceInput.wantStress. A minor-1 peer never sets
// it and never reads it, so the stress is treated as not requested.
inline constexpr uint16_t kProtocolMinor = 2;
/** Minor that introduced the orbital-key fields; not tied to kProtocolMinor. */
inline constexpr uint16_t kOrbitalKeyIntroducedMinor = 2;
// First protocol minor whose servers honour ForceInput.wantStress.
inline constexpr uint16_t kStressProtocolMinor = 2;
inline constexpr const char *kSchemaId = "0xbd1f89fa17369103";

/** What the host requires of a backend. */
struct Expectation {
  std::string family = kProtocolFamily;
  uint16_t protocol_major = kProtocolMajor;
  uint16_t protocol_minor_min = 0; //!< Lowest protocol minor accepted.
  std::string schema_id = kSchemaId;
  uint16_t bridge_abi_major = 1;     //!< Without effect.
  uint16_t bridge_abi_minor_max = 3; //!< Without effect.
  uint32_t bridge_layout = 3;        //!< Without effect.
  uint16_t dlpack_major = 1;
  uint16_t dlpack_minor_max = 0;     //!< Highest DLPack minor consumable.
  uint64_t bridge_features = 0x7;    //!< Without effect.
  std::vector<::Capabilities::Operation> required_operations = {
      ::Capabilities::Operation::ENERGY, ::Capabilities::Operation::FORCES};
};

/** Expectation for a request that sets the orbital-key `ForceInput` fields. */
inline Expectation force_input_expectation(bool uses_orbital_key) {
  Expectation want;
  if (uses_orbital_key)
    want.protocol_minor_min = kOrbitalKeyIntroducedMinor;
  return want;
}

/**
 * Cap'n Proto file ids match after one optional `0x` prefix and ASCII case.
 * The same rule is what `rgpot_core::compat` applies.
 */
inline bool schema_ids_match(std::string_view reported, std::string_view expected) {
  auto bare = [](std::string_view id) -> std::string_view {
    if (id.size() >= 2 && id[0] == '0' && (id[1] == 'x' || id[1] == 'X'))
      return id.substr(2);
    return id;
  };
  auto lower = [](unsigned char c) -> unsigned char {
    return (c >= 'A' && c <= 'Z') ? static_cast<unsigned char>(c - 'A' + 'a') : c;
  };
  const std::string_view left = bare(reported);
  const std::string_view right = bare(expected);
  if (left.size() != right.size())
    return false;
  for (size_t i = 0; i < left.size(); ++i) {
    if (lower(static_cast<unsigned char>(left[i])) !=
        lower(static_cast<unsigned char>(right[i])))
      return false;
  }
  return true;
}

/** Empty when @p caps is acceptable, else the first incompatibility. */
inline std::string check_capabilities(::Capabilities::Reader caps,
                                      const Expectation &want = {}) {
  const std::string family = caps.getProtocolFamily().cStr();
  if (!family.empty()) {
    if (family != want.family)
      return "protocol family \"" + family + "\" is not \"" + want.family + "\"";
    if (caps.getProtocolMajor() != want.protocol_major)
      return "protocol major " + std::to_string(caps.getProtocolMajor()) +
             " is not " + std::to_string(want.protocol_major);
    if (caps.getProtocolMinor() < want.protocol_minor_min)
      return "protocol minor " + std::to_string(caps.getProtocolMinor()) +
             " is below the required " +
             std::to_string(want.protocol_minor_min);
  }
  const std::string schema_id = caps.getSchemaId().cStr();
  if (!schema_id.empty() && !schema_ids_match(schema_id, want.schema_id))
    return "schema id " + schema_id + " is not " + want.schema_id;
  if (caps.getDlpackMajor() != 0) {
    if (caps.getDlpackMajor() != want.dlpack_major)
      return "DLPack major " + std::to_string(caps.getDlpackMajor()) +
             " is not " + std::to_string(want.dlpack_major);
    if (caps.getDlpackMinor() > want.dlpack_minor_max)
      return "DLPack minor " + std::to_string(caps.getDlpackMinor()) +
             " exceeds the supported " + std::to_string(want.dlpack_minor_max);
  }
  for (const auto required : want.required_operations) {
    bool served = false;
    for (const auto op : caps.getOperations())
      served = served || op == required;
    if (!served)
      return "a required operation is not served";
  }
  return {};
}

/**
 * Fill the compatibility fields of @p caps with what this build speaks. The
 * eindir bridge and DLPack fields stay unset, because released peers refuse a
 * revision above their own.
 */
inline void fill_compatibility(::Capabilities::Builder caps) {
  const Expectation want;
  caps.setProtocolFamily(want.family);
  caps.setProtocolMajor(want.protocol_major);
  caps.setProtocolMinor(kProtocolMinor);
  caps.setSchemaId(want.schema_id);
#ifdef RGPOT_SCHEMA_HAS_BUILD_IDENTITY
  caps.setBuildVersion(RGPOT_BUILD_VERSION);
  caps.setBuildRevision(RGPOT_BUILD_REVISION);
#endif
}

/**
 * Ask a connected server for its `Capabilities` and return empty when it is
 * compatible, else the reason. A server built before `Potential.getCapabilities`
 * existed answers UNIMPLEMENTED; that is reported as a missing call with the
 * upgrade path, never as a successful handshake.
 */
inline std::string check_server(::Potential::Client &server,
                                kj::WaitScope &wait_scope,
                                const Expectation &want = {}) {
  try {
    auto response = server.getCapabilitiesRequest().send().wait(wait_scope);
    return check_capabilities(response.getCapabilities(), want);
  } catch (const kj::Exception &ex) {
    if (ex.getType() == kj::Exception::Type::UNIMPLEMENTED)
      return "the server does not implement Potential.getCapabilities; "
             "upgrade the server to an rgpot release whose Potentials.capnp "
             "carries it";
    return std::string("capabilities request failed: ") +
           ex.getDescription().cStr();
  }
}

} // namespace abi
} // namespace rgpot
