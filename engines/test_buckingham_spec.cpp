// MIT License
// Copyright 2023--present rgpot developers
//
// The name Buckingham builds the same potential the class does.

#include "pot_spec.hpp"

#include "rgpot/Buckingham/BuckinghamPot.hpp"

#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

namespace {

int fail(const std::string &why) {
  std::fprintf(stderr, "buckingham_spec: %s\n", why.c_str());
  return 1;
}

bool close(double a, double b) { return std::isfinite(a) && std::fabs(a - b) <= 1e-12; }

} // namespace

int main() {
  const std::string listed = rgpot::spec::names();
  if (listed.find("Buckingham") == std::string::npos) {
    return fail("names() has no Buckingham");
  }

  const rgpot::spec::Options options = {
      {"a", "100.0"}, {"rho", "1.5"}, {"c", "200.0"}, {"cutoff", "10"}, {"shift", "1"},
  };
  const rgpot::spec::Built built = rgpot::spec::build("Buckingham", options, 0.0);
  if (!built.pot) {
    return fail(built.error);
  }
  const rgpot::spec::Built lower = rgpot::spec::build("buckingham", options, 3.0);
  if (!lower.pot) {
    return fail(lower.error);
  }
  if (built.cutoff != 10.0 || lower.cutoff != 10.0) {
    return fail("cutoff option did not win over the host cutoff");
  }

  rgpot::BuckinghamConfig cfg;
  cfg.A = 100.0;
  cfg.rho = 1.5;
  cfg.C = 200.0;
  cfg.cutoff = 10.0;
  cfg.shift = true;
  const rgpot::BuckinghamPot direct(cfg);

  const double pos[6] = {0.0, 0.0, 0.0, 2.0, 0.3, -0.4};
  const int z[2] = {11, 17};
  const double box[9] = {30.0, 0.0, 0.0, 0.0, 30.0, 0.0, 0.0, 0.0, 30.0};
  double host_f[6] = {};
  double class_f[6] = {};
  rgpot::ForceOut host{};
  host.F = host_f;
  rgpot::ForceOut klass{};
  klass.F = class_f;
  const rgpot::ForceInput in{2, pos, z, box, true};
  built.eval(in, &host);
  direct.forceImpl(in, &klass);
  if (!close(host.energy, klass.energy) || host.has_stress != 1 ||
      !close(host.stress[0], klass.stress[0]) || !close(host_f[3], class_f[3])) {
    return fail("host evaluation differs from the class");
  }

  const rgpot::spec::Options table = {{"cutoff", "6"},
                                      {"table", "Na-Cl:50:0.8:10,Cl-Cl:80:0.9:12"}};
  const rgpot::spec::Built species = rgpot::spec::build("Buckingham", table, 0.0);
  if (!species.pot) {
    return fail(species.error);
  }
  rgpot::BuckinghamConfig by_hand;
  by_hand.cutoff = 6.0;
  by_hand.pairs.push_back({11, 17, 50.0, 0.8, 10.0});
  by_hand.pairs.push_back({17, 17, 80.0, 0.9, 12.0});
  const rgpot::BuckinghamPot hand(by_hand);
  double species_f[6] = {};
  double hand_f[6] = {};
  rgpot::ForceOut species_out{};
  species_out.F = species_f;
  rgpot::ForceOut hand_out{};
  hand_out.F = hand_f;
  const rgpot::ForceInput pair_in{2, pos, z, box, false};
  species.eval(pair_in, &species_out);
  hand.forceImpl(pair_in, &hand_out);
  if (!close(species_out.energy, hand_out.energy) || !close(species_f[0], hand_f[0])) {
    return fail("table Na-Cl does not match the species list");
  }

  const rgpot::spec::Built bad = rgpot::spec::build("Buckingham", {{"rho", "0"}}, 4.0);
  if (bad.pot || bad.error.find("rho must be positive") == std::string::npos) {
    return fail(bad.pot ? std::string("a zero range was accepted") : bad.error);
  }
  const rgpot::spec::Built unknown =
      rgpot::spec::build("Buckingham", {{"depth", "1"}}, 4.0);
  if (unknown.pot || unknown.error.find("takes no option depth") == std::string::npos) {
    return fail(unknown.pot ? std::string("an unknown option was accepted") : unknown.error);
  }
  const rgpot::spec::Built swapped =
      rgpot::spec::build("Buckingham", {{"table", "17-11:50:0.8:10"}}, 5.0);
  if (!swapped.pot) {
    return fail(swapped.error);
  }
  const rgpot::spec::Built host_cut =
      rgpot::spec::build("Buckingham", {{"a", "1"}, {"rho", "1"}, {"c", "0"}}, 4.5);
  if (!host_cut.pot || host_cut.cutoff != 4.5) {
    return fail(host_cut.pot ? std::string("host cutoff was ignored") : host_cut.error);
  }
  return 0;
}
