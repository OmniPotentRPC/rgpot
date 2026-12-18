// MIT License
// Copyright 2023--present rgpot developers

#include "rgpot/LennardJones/LJPot.hpp"
#include "rgpot/PotentialHandle.hpp"

extern "C" rgpot_potential_t *rgpot_test_periodic_lj(void) {
  static rgpot::LJPot pot = [] {
    rgpot::LJConfig cfg;
    cfg.cutoff = 4.0;
    return rgpot::LJPot(cfg);
  }();
  static rgpot::PotentialHandle handle = rgpot::PotentialHandle::from_impl(pot);
  return handle.raw();
}
