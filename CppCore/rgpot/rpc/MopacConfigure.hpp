#pragma once
// MIT License
// Copyright 2023--present rgpot developers

/**
 * @brief MOPACPot settings from the mopac arm of PotentialConfig.
 */

#include "rgpot/MOPACPot/MOPACPot.hpp"
#include "rgpot/rpc/Potentials.capnp.h"
#include "rgpot/rpc/UnreadFields.hpp"

namespace rgpot::rpc {

/// Throws std::invalid_argument when a field that MOPACPot has no setting for
/// is not at its default.
[[nodiscard]] inline MOPACPot::Config
mopacConfigFrom(const ::MOPACParams::Reader &params) {
  UnreadFields unread;
  unread.add(params.getEpsilon() != 1.0, "epsilon");
  unread.add(params.getSolver() != 0, "solver");
  unread.add(params.getExtraKeywords().size() != 0, "extraKeywords");
  unread.add(params.hasCell(), "cell");
  unread.refuse("MOPACPot", "MOPACParams");
  MOPACPot::Config c;
  c.charge = params.getCharge();
  c.spin = params.getSpin();
  c.model = params.getModel();
  c.tolerance = params.getTolerance();
  c.max_time = params.getMaxTime();
  c.engine_path = params.getEnginePath().cStr();
  return c;
}

} // namespace rgpot::rpc
