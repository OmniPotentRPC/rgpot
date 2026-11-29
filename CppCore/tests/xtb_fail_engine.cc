// MIT License
// Copyright 2023--present rgpot developers
//
// A libxtb_engine stand-in whose force call fails. XTBDlopen must clear a
// caller stress tensor before it throws on that return.

#include "rgpot/XTBPot/xtb_c_abi.h"

namespace {

int g_pot = 1;

} // namespace

extern "C" {

int rgpot_xtb_abi_version(void) { return RGPOT_XTB_ABI_VERSION; }

RgpotXtbPot *rgpot_xtb_create(const RgpotXtbConfig *, char *, size_t) {
  return reinterpret_cast<RgpotXtbPot *>(&g_pot);
}

void rgpot_xtb_destroy(RgpotXtbPot *) {}

int rgpot_xtb_force(RgpotXtbPot *, long, const double *, const int *, double *,
                    double *, double *, const double *) {
  return RGPOT_XTB_RC_FAILED;
}

void rgpot_xtb_reset(RgpotXtbPot *) {}

void rgpot_xtb_set_warm_move(RgpotXtbPot *, double) {}

double rgpot_xtb_warm_move(const RgpotXtbPot *) { return 0.0; }

void rgpot_xtb_set_warm_min_gap(RgpotXtbPot *, double) {}

double rgpot_xtb_warm_min_gap(const RgpotXtbPot *) { return 0.0; }

int rgpot_xtb_reused_wavefunction(const RgpotXtbPot *) { return 0; }

} // extern "C"
