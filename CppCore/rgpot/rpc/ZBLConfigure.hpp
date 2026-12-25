#pragma once
// MIT License
// Copyright 2023--present rgpot developers

/**
 * @brief ZBL settings from the zbl arm of PotentialConfig.
 */

#include "rgpot/ZBL/ZBLPot.hpp"
#include "rgpot/rpc/Potentials.capnp.h"

namespace rgpot::rpc {

[[nodiscard]] inline ZBLConfig zblConfigFrom(const ::ZBLParams::Reader &params) {
  ZBLConfig c;
  c.cut_inner = params.getCutInner();
  c.cut_global = params.getCutGlobal();
  return c;
}

} // namespace rgpot::rpc
