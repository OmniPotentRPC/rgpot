#pragma once
// MIT License
// Copyright 2023--present rgpot developers
//
// What released rgpot servers and engine libraries say in Capabilities.

#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

#include "rgpot/rpc/Potentials.capnp.h"

namespace rgpot::tests {

/// The eindir bridge that the released engine libraries state: cpmdc 0.10.1,
/// lammpc 0.3.0, nwchemc 1.4.0, orcac 0.1.2 and qmcpackc 0.2.4.
inline void stateReleasedBridge(::Capabilities::Builder caps) {
  caps.setBridgeAbiMajor(1);
  caps.setBridgeAbiMinor(0);
  caps.setBridgeLayout(1);
  caps.setBridgeFeatures(0);
}

/// The Capabilities that a server of rgpot 4.0.0 answered, as a flat Cap'n
/// Proto message in hex.
inline constexpr const char *kServer400 =
    "000000001a0000000000000004000a0000000000010001000200010000000100"
    "0100000000000000030000000000000025000000320000002500000032000000"
    "2500000013000000000000000000000000000000000000000000000000000000"
    "190000008a000000210000009a0000002900000032000000290000000a000000"
    "7267706f74000000342e302e3000000000000100000000007267706f742e706f"
    "74656e7469616c73000000000000000030786264316638396661313733363931"
    "3033000000000000342e302e300000000000000000000000";

inline std::vector<::capnp::word> server400Message() {
  const std::string hex = kServer400;
  std::vector<::capnp::word> words(hex.size() / (2 * sizeof(::capnp::word)));
  auto *bytes = reinterpret_cast<unsigned char *>(words.data());
  for (std::size_t i = 0; i < hex.size() / 2; ++i)
    bytes[i] =
        static_cast<unsigned char>(std::stoi(hex.substr(2 * i, 2), nullptr, 16));
  return words;
}

/// The eindir bridge and DLPack fields of @p caps. A peer from 3.5.0 to 4.0.0
/// skips them when they are zero.
inline std::vector<std::uint64_t> statedRevisions(::Capabilities::Reader caps) {
  return {caps.getBridgeAbiMajor(), caps.getBridgeAbiMinor(),
          caps.getBridgeLayout(),   caps.getBridgeFeatures(),
          caps.getDlpackMajor(),    caps.getDlpackMinor()};
}

} // namespace rgpot::tests
