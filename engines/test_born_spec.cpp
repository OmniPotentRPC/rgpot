// MIT License
// Copyright 2023--present rgpot developers
//
// The name Born builds the same potential the class does.

#include "pot_spec.hpp"

#include "rgpot/Born/BornPot.hpp"

#include <cmath>
#include <cstdio>
#include <string>

namespace {

int fail(const std::string &why) {
  std::fprintf(stderr, "born_pot_spec: %s\n", why.c_str());
  return 1;
}

bool same(double a, double b) { return a == b && std::isfinite(a); }

} // namespace

int main() {
  const std::string listed = rgpot::spec::names();
  if (listed.find("Born") == std::string::npos) {
    return fail("names() has no Born");
  }

  const rgpot::spec::Built built = rgpot::spec::build("Born", {}, 0.0);
  if (!built.pot) {
    return fail(built.error);
  }
  const rgpot::BornPot direct;
  if (!same(built.cutoff, direct.config().cutoff) || built.cutoff != 10.0) {
    return fail("default cutoff is not 10");
  }

  const rgpot::spec::Built hosted = rgpot::spec::build("born", {}, 7.0);
  if (!hosted.pot || hosted.cutoff != 7.0) {
    return fail(hosted.pot ? std::string("host cutoff did not win") : hosted.error);
  }
  const rgpot::spec::Built own = rgpot::spec::build("Born", {{"cutoff", "4.5"}}, 7.0);
  if (!own.pot || own.cutoff != 4.5) {
    return fail(own.pot ? std::string("option cutoff was ignored") : own.error);
  }

  const rgpot::spec::Built bad_shift = rgpot::spec::build("Born", {{"shift", "2"}}, 0.0);
  if (bad_shift.pot || bad_shift.error.find("shift") == std::string::npos) {
    return fail(bad_shift.pot ? std::string("shift 2 was accepted") : bad_shift.error);
  }

  const rgpot::spec::Options table = {
      {"cutoff", "6"},
      {"shift", "1"},
      {"table", "Na-Cl:4:0.3:2:10:1,11-11:1.5:0.25:1.8:0:0"},
  };
  const rgpot::spec::Built mixed = rgpot::spec::build("BORN", table, 0.0);
  if (!mixed.pot) {
    return fail(mixed.error);
  }
  rgpot::BornConfig cfg;
  cfg.cutoff = 6.0;
  cfg.shift = true;
  cfg.pairs.push_back({11, 17, 4.0, 0.3, 2.0, 10.0, 1.0});
  cfg.pairs.push_back({11, 11, 1.5, 0.25, 1.8, 0.0, 0.0});
  const rgpot::BornPot typed(cfg);

  const double pos[6] = {0.0, 0.0, 0.0, 2.4, 0.0, 0.0};
  const int z[2] = {11, 17};
  const double box[9] = {20.0, 0.0, 0.0, 0.0, 20.0, 0.0, 0.0, 0.0, 20.0};
  double host_f[6] = {};
  double class_f[6] = {};
  rgpot::ForceOut host{};
  host.F = host_f;
  rgpot::ForceOut plain{};
  plain.F = class_f;
  const rgpot::ForceInput in{2, pos, z, box, true};
  mixed.eval(in, &host);
  typed.forceImpl(in, &plain);
  if (!same(host.energy, plain.energy) || host.has_stress != plain.has_stress || host.has_stress != 1) {
    return fail("table evaluation does not match the class");
  }
  for (int i = 0; i < 6; ++i) {
    if (!same(host_f[i], class_f[i])) {
      return fail("table forces do not match the class");
    }
  }
  if (!mixed.perAtom) {
    return fail("Born has no per-atom evaluation");
  }
  return 0;
}
