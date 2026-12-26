#pragma once
// MIT License
// Copyright 2023--present rgpot developers

/**
 * @brief Lennard-Jones settings from the lj arm of PotentialConfig.
 */

#include "rgpot/LennardJones/LJClusterPot.hpp"
#include "rgpot/LennardJones/LJPot.hpp"
#include "rgpot/rpc/Potentials.capnp.h"

namespace rgpot::rpc {

[[nodiscard]] inline LJConfig ljConfigFrom(const ::LennardJonesParams::Reader &params) {
  LJConfig c;
  c.u0 = params.getU0();
  c.psi = params.getPsi();
  c.cutoff = params.getCutoff();
  c.switch_width = params.getSwitchWidth();
  return c;
}

[[nodiscard]] inline LJClusterConfig
ljClusterConfigFrom(const ::LennardJonesParams::Reader &params) {
  LJClusterConfig c;
  c.u0 = params.getU0();
  c.psi = params.getPsi();
  c.cutoff = params.getCutoff();
  c.switch_width = params.getSwitchWidth();
  return c;
}

} // namespace rgpot::rpc
