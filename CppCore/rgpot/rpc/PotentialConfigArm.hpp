#pragma once
// MIT License
// Copyright 2023--present rgpot developers

/**
 * @brief Names of the arms of PotentialConfig, as the schema writes them.
 *
 * A peer built against a newer schema can send an arm this
 * build does not know. which() then returns the raw discriminant, so the
 * name comes from the compiled schema and an unknown arm is reported by
 * its discriminant instead of indexing past the known ones.
 */

#include <cstdint>
#include <string>

#include <capnp/schema.h>

#include "rgpot/rpc/Potentials.capnp.h"

namespace rgpot::rpc {

[[nodiscard]] inline std::string potentialConfigArm(::PotentialConfig::Which arm) {
  const auto which = static_cast<std::uint16_t>(arm);
  for (auto field : capnp::Schema::from<::PotentialConfig>().getUnionFields()) {
    if (field.getProto().getDiscriminantValue() == which) {
      return field.getProto().getName().cStr();
    }
  }
  return "discriminant " + std::to_string(which) + " (not in this build's schema)";
}

/// The arm a configure() call carries.
[[nodiscard]] inline std::string potentialConfigArm(const ::PotentialConfig::Reader &cfg) {
  return potentialConfigArm(cfg.which());
}

} // namespace rgpot::rpc
