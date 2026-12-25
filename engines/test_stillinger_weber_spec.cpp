// MIT License
// Copyright 2023--present rgpot developers
//
// The name StillingerWeber builds the same potential the class does.

#include "pot_spec.hpp"

#include "finite_result.hpp"
#include "lammps/centroid_flag.hpp"
#include "rgpot/StillingerWeber/SWPot.hpp"

#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <limits>
#include <stdexcept>
#include <string>

namespace {

int fail(const std::string &why) {
  std::fprintf(stderr, "stillinger_weber_spec: %s\n", why.c_str());
  return 1;
}

bool close(double a, double b) { return std::isfinite(a) && std::fabs(a - b) <= 1e-12; }

} // namespace

int main() {
  const std::string listed = rgpot::spec::names();
  if (listed.find("StillingerWeber") == std::string::npos) {
    return fail("names() has no StillingerWeber");
  }

  const std::filesystem::path path =
      std::filesystem::temp_directory_path() / "rgpot-stillinger-weber-spec.sw";
  {
    std::ofstream out(path);
    out << "1 1 1 1.5 1.1 2.2 2 1 -0.3333333333333333 7 0.5 4 2 0\n";
  }

  const rgpot::spec::Built built =
      rgpot::spec::build("StillingerWeber", {{"file", path.string()}}, 0.0);
  if (!built.pot) {
    return fail(built.error);
  }
  const rgpot::spec::Built lower =
      rgpot::spec::build("stillingerweber", {{"file", path.string()}, {"threebody", "0"}}, 4.0);
  if (!lower.pot) {
    return fail(lower.error);
  }
  if (!(built.cutoff > 0.0) || !close(built.cutoff, lower.cutoff)) {
    return fail("cutoff was not the pair cutoff");
  }
  if (!built.locality.full || built.locality.reach != 2 || !lower.locality.pairwise) {
    return fail("locality did not follow threebody");
  }
  if (rgpot::centroidStressMatchesVirial(true, built.locality.full) ||
      !rgpot::centroidStressMatchesVirial(true, lower.locality.full) ||
      rgpot::centroidStressMatchesVirial(false, lower.locality.full)) {
    return fail("centroid stress did not follow the angle term");
  }

  rgpot::StillingerWeberConfig cfg;
  rgpot::StillingerWeberConfig::Triplet t;
  t.center = t.j = t.k = 1;
  t.epsilon = 1.5;
  t.sigma = 1.1;
  t.a = 2.2;
  t.lambda = 2.0;
  t.gamma = 1.0;
  t.cos_theta0 = -0.3333333333333333;
  t.A = 7.0;
  t.B = 0.5;
  t.p = 4.0;
  t.q = 2.0;
  cfg.triplets.push_back(t);
  const rgpot::StillingerWeberPot direct(cfg);

  const double pos[6] = {0.0, 0.0, 0.0, 1.7, 0.2, -0.1};
  const int z[2] = {1, 1};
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
  const double tri_pos[9] = {0.0, 0.0, 0.0, 1.5, 0.0, 0.0, 0.0, 1.5, 0.0};
  const int tri_z[3] = {1, 1, 1};
  double angle_f[9] = {};
  double pair_f[9] = {};
  rgpot::ForceOut angle{};
  angle.F = angle_f;
  rgpot::ForceOut pairs{};
  pairs.F = pair_f;
  const rgpot::ForceInput tri{3, tri_pos, tri_z, box, false};
  built.eval(tri, &angle);
  lower.eval(tri, &pairs);
  if (!std::isfinite(angle.energy) || !std::isfinite(pairs.energy) ||
      close(angle.energy, pairs.energy)) {
    return fail("threebody 0 left the energy unchanged");
  }
  if (!built.perAtom) {
    return fail("per-atom evaluation is missing");
  }
  const double nan = std::numeric_limits<double>::quiet_NaN();
  const double numbers[3] = {1.0, nan, 1.0};
  if (rgpot::spec::notFinite(1.0, numbers, 0) != nullptr ||
      rgpot::spec::notFinite(1.0, numbers, 1) == nullptr ||
      rgpot::spec::notFinite(nan, numbers, 0) == nullptr) {
    return fail("a number that is not finite was not found");
  }
  // The pair term overflows. This kernel does not check its result.
  const rgpot::spec::Built lj = rgpot::spec::build("LJ", {}, 0.0);
  const double close_pos[6] = {0.0, 0.0, 0.0, 1e-80, 0.0, 0.0};
  const rgpot::ForceInput close_in{2, close_pos, z, box, false};
  for (const bool per_atom : {false, true}) {
    double f[6] = {};
    double e[2] = {};
    rgpot::ForceOut out{f, 0.0, 0.0, {}, 0};
    try {
      if (per_atom) {
        lj.perAtom(close_in, &out, rgpot::PerAtomOut{e, nullptr});
      } else {
        lj.eval(close_in, &out);
      }
      return fail("a host got an energy that is not finite");
    } catch (const std::runtime_error &error) {
      if (std::string(error.what()) != "the energy is not finite") {
        return fail(error.what());
      }
    }
  }

  const rgpot::spec::Built missing =
      rgpot::spec::build("StillingerWeber", {{"file", path.string()}, {"cutoff", "3"}}, 0.0);
  if (missing.pot || missing.error.empty()) {
    return fail("a host cutoff was accepted");
  }
  const rgpot::spec::Built absent = rgpot::spec::build("StillingerWeber", {}, 0.0);
  if (absent.pot || absent.error.empty()) {
    return fail("a missing file was accepted");
  }

  const std::filesystem::path engine =
      std::filesystem::path(__FILE__).parent_path() / "lammps" / "pair_rgpot.cpp";
  std::ifstream source(engine);
  if (!source) {
    return fail("pair_rgpot.cpp was not found");
  }
  bool calls = false;
  std::string line;
  while (std::getline(source, line)) {
    const auto comment = line.find("//");
    const std::string code = comment == std::string::npos ? line : line.substr(0, comment);
    if (code.find("centroidStressMatchesVirial(") != std::string::npos) {
      calls = true;
    }
  }
  if (!calls) {
    return fail("pair_rgpot.cpp does not call centroidStressMatchesVirial");
  }
  return 0;
}
