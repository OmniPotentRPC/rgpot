// MIT License
// Copyright 2023--present rgpot developers
//
// The name Mie builds the same potential the class does.

#include "pot_spec.hpp"

#include "rgpot/Mie/MiePot.hpp"

#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

namespace {

int fail(const std::string &why) {
  std::fprintf(stderr, "mie_spec: %s\n", why.c_str());
  return 1;
}

bool close(double a, double b) { return std::isfinite(a) && std::fabs(a - b) <= 1e-12; }

} // namespace

int main() {
  const std::string listed = rgpot::spec::names();
  if (listed.find("Mie") == std::string::npos) {
    return fail("names() has no Mie");
  }

  const rgpot::spec::Options options = {
      {"epsilon", "0.72"}, {"sigma", "3.40"}, {"n", "12"}, {"m", "6"},
      {"cutoff", "10"},    {"shift", "1"},
  };
  const rgpot::spec::Built built = rgpot::spec::build("Mie", options, 0.0);
  if (!built.pot) {
    return fail(built.error);
  }
  const rgpot::spec::Built lower = rgpot::spec::build("mie", options, 3.0);
  if (!lower.pot) {
    return fail(lower.error);
  }
  if (built.cutoff != 10.0 || lower.cutoff != 10.0) {
    return fail("cutoff option did not win over the host cutoff");
  }

  rgpot::MieConfig cfg;
  cfg.epsilon = 0.72;
  cfg.sigma = 3.40;
  cfg.n = 12.0;
  cfg.m = 6.0;
  cfg.cutoff = 10.0;
  cfg.shift = true;
  const rgpot::MiePot direct(cfg);

  const double pos[6] = {0.0, 0.0, 0.0, 3.2, 0.3, -0.4};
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
                                      {"table", "Na-Cl:0.5:2.8:12:6,Cl-Cl:0.4:3.2:12:6"}};
  const rgpot::spec::Built species = rgpot::spec::build("Mie", table, 0.0);
  if (!species.pot) {
    return fail(species.error);
  }
  const double spos[6] = {0.0, 0.0, 0.0, 2.7, 0.2, -0.4};
  const int sz[2] = {11, 17};
  double species_f[6] = {};
  rgpot::ForceOut species_out{};
  species_out.F = species_f;
  const rgpot::ForceInput species_in{2, spos, sz, box, false};
  species.eval(species_in, &species_out);
  const double dx = 2.7;
  const double dy = 0.2;
  const double dz = -0.4;
  const double r = std::sqrt(dx * dx + dy * dy + dz * dz);
  const double eps = 0.5;
  const double sig = 2.8;
  const double nexp = 12.0;
  const double mexp = 6.0;
  const double gap = nexp - mexp;
  const double pref = eps * (nexp / gap) * std::pow(nexp / mexp, mexp / gap);
  const double sr = sig / r;
  const double rep = std::pow(sr, nexp);
  const double att = std::pow(sr, mexp);
  const double expect_e = pref * (rep - att);
  const double fscale = pref * (nexp * rep - mexp * att) / (r * r);
  if (!close(species_out.energy, expect_e) || !close(species_f[3], fscale * dx) ||
      species_out.has_stress != 0) {
    return fail("species table does not match the closed form");
  }

  const rgpot::spec::Options spaced = {
      {"cutoff", "6"},
      {"table", "Na-Cl:0.5:2.8:12:6, Cl-Cl:0.4:3.2:12:6"},
  };
  const rgpot::spec::Built spaced_built = rgpot::spec::build("Mie", spaced, 0.0);
  if (!spaced_built.pot) {
    return fail(spaced_built.error);
  }
  double spaced_f[6] = {};
  rgpot::ForceOut spaced_out{};
  spaced_out.F = spaced_f;
  spaced_built.eval(species_in, &spaced_out);
  if (!close(spaced_out.energy, expect_e) || !close(spaced_f[3], fscale * dx)) {
    return fail("spaces after commas changed the species table");
  }

  const std::string huge_z(40, '9');
  const rgpot::spec::Built huge =
      rgpot::spec::build("Mie", {{"table", huge_z + "-1:0.5:2.8:12:6"}}, 4.0);
  if (huge.pot || huge.error.find("atomic number") == std::string::npos) {
    return fail("an atomic number past int range was accepted");
  }

  const rgpot::spec::Built swapped = rgpot::spec::build("mie", {{"shift", "2"}}, 4.0);
  if (swapped.pot || swapped.error.find("shift") == std::string::npos) {
    return fail("shift 2 was accepted");
  }

  const rgpot::spec::Built host_cut = rgpot::spec::build("Mie", {}, 4.5);
  if (!host_cut.pot || host_cut.cutoff != 4.5) {
    return fail("host cutoff was not kept");
  }
  const rgpot::spec::Built own = rgpot::spec::build("Mie", {}, 0.0);
  if (!own.pot || own.cutoff != 10.0) {
    return fail("default cutoff was not kept");
  }
  return 0;
}
