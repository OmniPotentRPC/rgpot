// MIT License
// Copyright 2023--present rgpot developers
//
// The name MEAM builds the same potential the class does.

#include "pot_spec.hpp"

#include "rgpot/MEAM/MEAMPot.hpp"

#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

namespace {

const char *kLibrary = "CppCore/tests/data/meam/library.meam";
const char *kParameters = "CppCore/tests/data/meam/Ni.meam";

int fail(const std::string &why) {
  std::fprintf(stderr, "meam_pot_spec: %s\n", why.c_str());
  return 1;
}

bool same(double a, double b) { return a == b && std::isfinite(a); }

} // namespace

int main() {
  const std::string listed = rgpot::spec::names();
  if (listed.find("MEAM") == std::string::npos) {
    return fail("names() has no MEAM");
  }
  const rgpot::spec::Options options = {
      {"library", kLibrary},
      {"parameters", kParameters},
      {"elements", "Ni"},
  };
  const rgpot::spec::Built built = rgpot::spec::build("MEAM", options, 0.0);
  if (!built.pot) {
    return fail(built.error);
  }
  const rgpot::spec::Built lower = rgpot::spec::build("meam", options, 0.0);
  if (!lower.pot) {
    return fail(lower.error);
  }
  const rgpot::spec::Built missing = rgpot::spec::build("MEAM", {}, 0.0);
  if (missing.pot || missing.error != "MEAM needs library <path>") {
    return fail(missing.pot ? std::string("a missing library was accepted")
                            : missing.error);
  }

  rgpot::MEAMConfig cfg;
  cfg.library = kLibrary;
  cfg.parameters = kParameters;
  cfg.elements = {"Ni"};
  cfg.periodic = true;
  cfg.stress = true;
  const rgpot::MEAMPot pot(cfg);
  if (built.cutoff != pot.model().screening_radius()) {
    return fail("host cutoff is not the screening reach");
  }
  if (!(built.cutoff >= pot.cutoff())) {
    return fail("screening reach is inside the radial cutoff");
  }

  const double pos[6] = {0.0, 0.0, 0.0, 2.49, 0.0, 0.0};
  const int z[2] = {28, 28};
  const double box[9] = {20.0, 0.0, 0.0, 0.0, 20.0, 0.0, 0.0, 0.0, 20.0};
  double host_f[6] = {};
  double class_f[6] = {};
  rgpot::ForceOut host{};
  host.F = host_f;
  rgpot::ForceOut direct{};
  direct.F = class_f;
  const rgpot::ForceInput in{2, pos, z, box};
  built.eval(in, &host);
  pot.forceImpl(in, &direct);
  if (!same(host.energy, direct.energy) ||
      host.has_stress != direct.has_stress || host.has_stress != 1) {
    return fail("host energy does not match the class");
  }
  for (int i = 0; i < 6; ++i) {
    if (!same(host_f[i], class_f[i])) {
      return fail("host forces do not match the class");
    }
  }
  for (int i = 0; i < 9; ++i) {
    if (!same(host.stress[i], direct.stress[i])) {
      return fail("host stress does not match the class");
    }
  }

  rgpot::MEAMConfig quiet = cfg;
  quiet.stress = false;
  const rgpot::MEAMPot off(quiet);
  const rgpot::spec::Options no_stress = {
      {"library", kLibrary},
      {"parameters", kParameters},
      {"elements", "Ni"},
      {"stress", "0"},
  };
  const rgpot::spec::Built built_off =
      rgpot::spec::build("MEAM", no_stress, 0.0);
  if (!built_off.pot) {
    return fail(built_off.error);
  }
  double off_f[6] = {};
  double class_off_f[6] = {};
  rgpot::ForceOut host_off{};
  host_off.F = off_f;
  rgpot::ForceOut direct_off{};
  direct_off.F = class_off_f;
  built_off.eval(in, &host_off);
  off.forceImpl(in, &direct_off);
  if (!same(host_off.energy, direct_off.energy) || host_off.has_stress != 0) {
    return fail("stress 0 still writes a stress");
  }
  for (int i = 0; i < 6; ++i) {
    if (!same(off_f[i], class_off_f[i])) {
      return fail("stress 0 forces do not match the class");
    }
  }
  if (!built_off.pot->caps().stress) {
    return fail("stress 0 cleared the advertisement");
  }
  if (!built.pot->caps().stress) {
    return fail("the default name does not advertise stress");
  }
  double stained_f[6] = {};
  rgpot::ForceOut stained{};
  stained.F = stained_f;
  stained.has_stress = 7;
  for (int i = 0; i < 9; ++i) {
    stained.stress[i] = 3.0;
  }
  built_off.eval(in, &stained);
  if (stained.has_stress != 0) {
    return fail("stress 0 left has_stress set");
  }
  for (int i = 0; i < 9; ++i) {
    if (stained.stress[i] != 0.0) {
      return fail("stress 0 left a stress component");
    }
  }
  rgpot::ForceInput asked = in;
  asked.compute_stress = true;
  double asked_f[6] = {};
  rgpot::ForceOut published{};
  published.F = asked_f;
  off.forceImpl(asked, &published);
  if (published.has_stress != 1) {
    return fail("compute_stress did not publish when the flag is off");
  }
  for (int i = 0; i < 9; ++i) {
    if (!same(published.stress[i], direct.stress[i])) {
      return fail("compute_stress tensor does not match the flag-on call");
    }
  }
  double host_asked_f[6] = {};
  rgpot::ForceOut host_published{};
  host_published.F = host_asked_f;
  asked.compute_stress = built_off.pot->caps().stress;
  built_off.eval(asked, &host_published);
  if (host_published.has_stress != 1) {
    return fail("the name host did not publish a compute_stress request");
  }
  for (int i = 0; i < 9; ++i) {
    if (!same(host_published.stress[i], direct.stress[i])) {
      return fail("the name host tensor does not match the flag-on call");
    }
  }

  const rgpot::spec::Options fractional_periodic = {
      {"library", kLibrary},
      {"parameters", kParameters},
      {"elements", "Ni"},
      {"periodic", "1.5"},
  };
  const rgpot::spec::Built periodic =
      rgpot::spec::build("MEAM", fractional_periodic, 0.0);
  if (periodic.pot || periodic.error != "MEAM: periodic must be an integer") {
    return fail(periodic.pot ? std::string("periodic 1.5 was accepted")
                             : periodic.error);
  }
  const rgpot::spec::Options fractional_stress = {
      {"library", kLibrary},
      {"parameters", kParameters},
      {"elements", "Ni"},
      {"stress", "1.5"},
  };
  const rgpot::spec::Built stress =
      rgpot::spec::build("MEAM", fractional_stress, 0.0);
  if (stress.pot || stress.error != "MEAM: stress must be an integer") {
    return fail(stress.pot ? std::string("stress 1.5 was accepted")
                           : stress.error);
  }
  const rgpot::spec::Options unknown = {
      {"library", kLibrary},
      {"nope", "1"},
  };
  const rgpot::spec::Built nope = rgpot::spec::build("MEAM", unknown, 0.0);
  if (nope.pot || nope.error != "MEAM takes no option nope") {
    return fail(nope.pot ? std::string("an unknown option was accepted")
                         : nope.error);
  }

  double sentinel_f[6] = {7, 7, 7, 7, 7, 7};
  rgpot::ForceOut kept{};
  kept.F = sentinel_f;
  kept.energy = 4.0;
  kept.has_stress = 9;
  for (int i = 0; i < 9; ++i) {
    kept.stress[i] = 3.0;
  }
  const double singular[9] = {};
  const rgpot::ForceInput bad_cell{2, pos, z, singular};
  bool threw = false;
  try {
    built.eval(bad_cell, &kept);
  } catch (const std::invalid_argument &err) {
    threw = true;
    if (std::string(err.what()).find("periodic cell is singular") ==
        std::string::npos) {
      return fail(err.what());
    }
  }
  if (!threw) {
    return fail("a singular cell was accepted");
  }
  if (kept.energy != 4.0 || kept.has_stress != 9) {
    return fail("a singular cell wrote the energy or the stress flag");
  }
  for (int i = 0; i < 6; ++i) {
    if (sentinel_f[i] != 7.0) {
      return fail("a singular cell wrote the forces");
    }
  }
  for (int i = 0; i < 9; ++i) {
    if (kept.stress[i] != 3.0) {
      return fail("a singular cell wrote the stress");
    }
  }
  return 0;
}
