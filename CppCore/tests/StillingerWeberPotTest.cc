// MIT License
// Copyright 2023--present rgpot developers
//
// StillingerWeberPot against StillingerWeberSi on the eight-atom diamond
// cell, and against the pair_style sw pair and angle formulas.

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <streambuf>
#include <string>
#include <vector>

#include <catch2/catch_all.hpp>

#include "RestoreEnv.hpp"
#include "rgpot/Slices.hpp"
#include "rgpot/StillingerWeber/SWPot.hpp"
#include "rgpot/StillingerWeber/SWSi.hpp"

using Catch::Matchers::WithinAbs;

namespace {

rgpot::StillingerWeberConfig::Triplet row(int center, int j, int k, double epsilon, double sigma,
                                          double a, double lambda, double gamma, double cos0,
                                          double A, double B, double p, double q) {
  rgpot::StillingerWeberConfig::Triplet t;
  t.center = center;
  t.j = j;
  t.k = k;
  t.epsilon = epsilon;
  t.sigma = sigma;
  t.a = a;
  t.lambda = lambda;
  t.gamma = gamma;
  t.cos_theta0 = cos0;
  t.A = A;
  t.B = B;
  t.p = p;
  t.q = q;
  t.tol = 0.0;
  return t;
}

rgpot::StillingerWeberConfig silicon() {
  using S = rgpot::StillingerWeberSi;
  rgpot::StillingerWeberConfig cfg;
  cfg.triplets.push_back(row(14, 14, 14, S::kEpsilon, S::kSigma, S::kCut, S::kLambda, S::kGamma,
                             -1.0 / 3.0, S::kA, S::kB, S::kP, 0.0));
  return cfg;
}

std::vector<double> diamond(double a, double shift) {
  const double basis[8][3] = {{0, 0, 0},         {0.5, 0.5, 0}, {0.5, 0, 0.5}, {0, 0.5, 0.5},
                              {0.25, 0.25, 0.25}, {0.75, 0.75, 0.25}, {0.75, 0.25, 0.75},
                              {0.25, 0.75, 0.75}};
  std::vector<double> pos;
  for (const auto &b : basis) {
    pos.push_back(b[0] * a);
    pos.push_back(b[1] * a);
    pos.push_back(b[2] * a);
  }
  pos[0] += shift;
  return pos;
}

struct Eval {
  double energy = 0.0;
  std::vector<double> forces;
  double stress[9]{};
  int has_stress = 0;
  std::vector<double> atom_energy;
  std::vector<double> atom_virial;
};

Eval run(const rgpot::StillingerWeberPot &pot, const std::vector<double> &pos,
         const std::vector<int> &z, double side, bool stress, bool per_atom) {
  Eval out;
  out.forces.assign(pos.size(), 0.0);
  const double box[9] = {side, 0, 0, 0, side, 0, 0, 0, side};
  const rgpot::ForceInput in{pos.size() / 3, pos.data(), z.empty() ? nullptr : z.data(), box,
                             stress};
  rgpot::ForceOut fo;
  fo.F = out.forces.data();
  if (per_atom) {
    out.atom_energy.assign(pos.size() / 3, 0.0);
    out.atom_virial.assign(2 * pos.size(), 0.0);
    const rgpot::PerAtomOut atoms{out.atom_energy.data(), out.atom_virial.data()};
    pot.forcePerAtom(in, &fo, atoms);
  } else {
    pot.forceImpl(in, &fo);
  }
  out.energy = fo.energy;
  out.has_stress = fo.has_stress;
  for (int i = 0; i < 9; ++i) {
    out.stress[i] = fo.stress[i];
  }
  return out;
}

double lammpsPair(double eps, double sigma, double a, double A, double B, double p, double q,
                  double r) {
  const double cut = a * sigma;
  const double rp = std::pow(r, -p);
  const double rq = std::pow(r, -q);
  const double c5 = A * eps * B * std::pow(sigma, p);
  const double c6 = A * eps * std::pow(sigma, q);
  return (c5 * rp - c6 * rq) * std::exp(sigma / (r - cut));
}

} // namespace

TEST_CASE("StillingerWeberPot matches StillingerWeberSi on diamond silicon", "[StillingerWeber]") {
  const rgpot::StillingerWeberPot general(silicon());
  const rgpot::StillingerWeberSi fixed;
  const double a = 5.431;
  const std::vector<int> z(8, 14);
  for (double shift : {0.0, 0.1}) {
    const std::vector<double> pos = diamond(a, shift);
    const double box[9] = {a, 0, 0, 0, a, 0, 0, 0, a};
    std::vector<double> ff(pos.size(), 0.0);
    rgpot::ForceOut fixed_out;
    fixed_out.F = ff.data();
    const rgpot::ForceInput in{8, pos.data(), z.data(), box, true};
    fixed.forceImpl(in, &fixed_out);
    const Eval got = run(general, pos, z, a, true, false);
    if (shift == 0.0) {
      REQUIRE(fixed_out.energy == -0x1.156818093aeffp+5);
    }
    REQUIRE_THAT(got.energy, WithinAbs(fixed_out.energy, 1e-9));
    for (std::size_t i = 0; i < ff.size(); ++i) {
      REQUIRE_THAT(got.forces[i], WithinAbs(ff[i], 1e-9));
    }
    REQUIRE(got.has_stress == 1);
    REQUIRE(fixed_out.has_stress == 1);
    for (int i = 0; i < 9; ++i) {
      REQUIRE_THAT(got.stress[i], WithinAbs(fixed_out.stress[i], 1e-9));
    }
  }
  REQUIRE(general.locality().full);
  REQUIRE(general.locality().reach == 2);
  REQUIRE_THAT(general.locality().cutoff, WithinAbs(rgpot::StillingerWeberSi::kCut *
                                                        rgpot::StillingerWeberSi::kSigma,
                                                    0.0));
}

TEST_CASE("StillingerWeberPot pair matches the sw two-body formula", "[StillingerWeber]") {
  const double eps = 1.5;
  const double sigma = 1.1;
  const double a = 2.2;
  const double A = 7.0;
  const double B = 0.5;
  const double p = 4.0;
  const double q = 2.0;
  rgpot::StillingerWeberConfig cfg;
  cfg.triplets.push_back(row(1, 1, 1, eps, sigma, a, 0.0, 1.0, -1.0 / 3.0, A, B, p, q));
  const rgpot::StillingerWeberPot pot(cfg);
  const double r = 1.7;
  std::vector<double> pos = {0, 0, 0, r, 0.2, -0.1};
  const double dx = pos[3] - pos[0];
  const double dy = pos[4] - pos[1];
  const double dz = pos[5] - pos[2];
  const double dist = std::sqrt(dx * dx + dy * dy + dz * dz);
  const Eval got = run(pot, pos, {1, 1}, 30.0, true, true);
  const double expect = lammpsPair(eps, sigma, a, A, B, p, q, dist);
  REQUIRE_THAT(got.energy, WithinAbs(expect, 1e-9));
  const double h = 1e-6;
  const double fp = lammpsPair(eps, sigma, a, A, B, p, q, dist + h);
  const double fm = lammpsPair(eps, sigma, a, A, B, p, q, dist - h);
  const double dedr = (fp - fm) / (2.0 * h);
  REQUIRE_THAT(got.forces[3], WithinAbs(-dedr * dx / dist, 1e-6));
  REQUIRE_THAT(got.forces[4], WithinAbs(-dedr * dy / dist, 1e-6));
  REQUIRE_THAT(got.forces[5], WithinAbs(-dedr * dz / dist, 1e-6));
  REQUIRE_THAT(got.atom_energy[0], WithinAbs(0.5 * expect, 1e-9));
  REQUIRE_THAT(got.atom_energy[1], WithinAbs(0.5 * expect, 1e-9));
  REQUIRE_THAT(got.atom_energy[0] + got.atom_energy[1], WithinAbs(got.energy, 1e-9));
  const double volume = 30.0 * 30.0 * 30.0;
  const double wxx = got.atom_virial[0] + got.atom_virial[6];
  REQUIRE_THAT(wxx, WithinAbs(-volume * got.stress[0], 1e-9));
}

TEST_CASE("StillingerWeberPot angle matches the sw three-body formula", "[StillingerWeber]") {
  const double eps = 1.0;
  const double sigma = 1.0;
  const double a = 2.5;
  const double lambda = 3.0;
  const double gamma = 1.2;
  const double cos0 = -1.0 / 3.0;
  rgpot::StillingerWeberConfig cfg;
  cfg.triplets.push_back(row(1, 1, 1, eps, sigma, a, lambda, gamma, cos0, 1.0, 0.5, 4.0, 0.0));
  const rgpot::StillingerWeberPot pot(cfg);
  const double r = 2.0;
  const std::vector<double> pos = {0, 0, 0, r, 0, 0, 0, r, 0};
  const Eval got = run(pot, pos, {}, 40.0, true, true);
  const double pair = lammpsPair(eps, sigma, a, 1.0, 0.5, 4.0, 0.0, r);
  const double cut = a * sigma;
  const double g = std::exp(gamma * sigma / (r - cut));
  const double ang = 0.0 - cos0;
  const double tri = eps * lambda * g * g * ang * ang;
  REQUIRE_THAT(got.energy, WithinAbs(2.0 * pair + tri, 1e-9));
  REQUIRE_THAT(got.atom_energy[0], WithinAbs(pair + tri / 3.0, 1e-9));
  REQUIRE_THAT(got.atom_energy[1], WithinAbs(0.5 * pair + tri / 3.0, 1e-9));
  REQUIRE_THAT(got.atom_energy[2], WithinAbs(0.5 * pair + tri / 3.0, 1e-9));
  REQUIRE_THAT(got.atom_energy[0] + got.atom_energy[1] + got.atom_energy[2],
               WithinAbs(got.energy, 1e-9));
  const double volume = 40.0 * 40.0 * 40.0;
  REQUIRE_THAT(got.atom_virial[0] + got.atom_virial[6] + got.atom_virial[12],
               WithinAbs(-volume * got.stress[0], 1e-9));
  REQUIRE(got.has_stress == 1);

  rgpot::StillingerWeberConfig off = cfg;
  off.three_body = false;
  const rgpot::StillingerWeberPot bare(off);
  const Eval no_angle = run(bare, pos, {1, 1, 1}, 40.0, false, false);
  REQUIRE_THAT(no_angle.energy, WithinAbs(2.0 * pair, 1e-9));
  REQUIRE(bare.locality().pairwise);
  REQUIRE_FALSE(bare.locality().full);
}

TEST_CASE("StillingerWeberPot rejects a bad table and an unknown species", "[StillingerWeber]") {
  rgpot::StillingerWeberConfig bad = silicon();
  bad.triplets[0].sigma = 0.0;
  REQUIRE_THROWS_AS(rgpot::StillingerWeberPot(bad), std::invalid_argument);
  bad = silicon();
  bad.triplets[0].tol = -1.0;
  REQUIRE_THROWS_AS(rgpot::StillingerWeberPot(bad), std::invalid_argument);
  bad = silicon();
  bad.triplets[0].cos_theta0 = 2.0;
  REQUIRE_THROWS_AS(rgpot::StillingerWeberPot(bad), std::invalid_argument);
  bad = silicon();
  bad.triplets.push_back(bad.triplets[0]);
  REQUIRE_THROWS_AS(rgpot::StillingerWeberPot(bad), std::invalid_argument);

  rgpot::StillingerWeberConfig two;
  const auto base = row(1, 1, 1, 1, 1, 1.5, 1, 1, 0, 1, 1, 4, 0);
  for (int c : {1, 2}) {
    for (int j : {1, 2}) {
      for (int k : {1, 2}) {
        auto t = base;
        t.center = c;
        t.j = j;
        t.k = k;
        two.triplets.push_back(t);
      }
    }
  }
  REQUIRE_NOTHROW(rgpot::StillingerWeberPot(two));
  two.triplets.pop_back();
  REQUIRE_THROWS_AS(rgpot::StillingerWeberPot(two), std::invalid_argument);

  rgpot::StillingerWeberConfig skew;
  for (int c : {1, 2}) {
    for (int j : {1, 2}) {
      for (int k : {1, 2}) {
        auto t = base;
        t.center = c;
        t.j = j;
        t.k = k;
        if (c == 1 && j == 2 && k == 2) {
          t.sigma = 1.1;
        }
        skew.triplets.push_back(t);
      }
    }
  }
  REQUIRE_THROWS_AS(rgpot::StillingerWeberPot(skew), std::invalid_argument);

  const rgpot::StillingerWeberPot pot(silicon());
  const std::vector<double> pos = {0, 0, 0, 2.3, 0, 0};
  REQUIRE_THROWS_AS(run(pot, pos, {6, 14}, 20.0, false, false), std::invalid_argument);
}

TEST_CASE("StillingerWeberPot reads a parameter file", "[StillingerWeber]") {
  const std::filesystem::path path =
      std::filesystem::temp_directory_path() / "rgpot-stillinger-weber-row.sw";
  {
    std::ofstream out(path);
    out << "# silicon row\n\n";
    out << "Si Si Si 2.0 2.0 1.8 21 1.2 -0.3333333333333333 7 0.6 4 0 0\n";
  }
  const rgpot::StillingerWeberConfig from = rgpot::StillingerWeberConfig::fromFile(path.string());
  REQUIRE(from.triplets.size() == 1);
  REQUIRE(from.triplets[0].center == 14);
  REQUIRE(from.three_body);
  const rgpot::StillingerWeberConfig digits =
      rgpot::StillingerWeberConfig::fromFile(path.string(), false);
  REQUIRE_FALSE(digits.three_body);
  const std::filesystem::path numbers =
      std::filesystem::temp_directory_path() / "rgpot-stillinger-weber-row-z.sw";
  {
    std::ofstream out(numbers);
    out << "14 14 14 2.0 2.0 1.8 21 1.2 -0.3333333333333333 7 0.6 4 0 0\n";
  }
  const std::vector<double> pos = {0, 0, 0, 2.2, 0, 0};
  for (bool three : {true, false}) {
    const rgpot::StillingerWeberConfig symbols =
        rgpot::StillingerWeberConfig::fromFile(path.string(), three);
    const rgpot::StillingerWeberConfig by_number =
        rgpot::StillingerWeberConfig::fromFile(numbers.string(), three);
    REQUIRE(by_number.triplets.size() == 1);
    REQUIRE(by_number.triplets[0].center == 14);
    REQUIRE(by_number.triplets[0].j == 14);
    REQUIRE(by_number.triplets[0].k == 14);
    REQUIRE(by_number.three_body == three);
    const Eval with_names =
        run(rgpot::StillingerWeberPot(symbols), pos, {}, 20.0, false, false);
    const Eval with_numbers =
        run(rgpot::StillingerWeberPot(by_number), pos, {14, 14}, 20.0, false, false);
    REQUIRE_THAT(with_names.energy, WithinAbs(with_numbers.energy, 0.0));
  }
  REQUIRE_THROWS_AS(rgpot::StillingerWeberConfig::fromFile("no-such-stillinger-weber.sw"),
                    std::invalid_argument);
}

TEST_CASE("StillingerWeberPot gives an atom out of reach of its images zero energy and stress",
          "[StillingerWeber]") {
  const rgpot::StillingerWeberPot pot(silicon());
  const Eval got = run(pot, {0.4, 0.2, 0.1}, {14}, 8.0, true, false);
  REQUIRE(got.energy == 0.0);
  REQUIRE(got.has_stress == 1);
  for (double component : got.stress) {
    REQUIRE(component == 0.0);
  }
  for (double component : got.forces) {
    REQUIRE(component == 0.0);
  }
}

TEST_CASE("StillingerWeberPot names a null cell", "[StillingerWeber]") {
  const rgpot::StillingerWeberPot pot(silicon());
  const double pos[3] = {0.0, 0.0, 0.0};
  double forces[3] = {1.0, 2.0, 3.0};
  rgpot::ForceOut fo;
  fo.F = forces;
  fo.energy = 4.0;
  const rgpot::ForceInput in{1, pos, nullptr, nullptr, false};
  try {
    pot.forceImpl(in, &fo);
    FAIL("a null cell was accepted");
  } catch (const std::invalid_argument &err) {
    REQUIRE(std::string(err.what()) == "StillingerWeber: null cell");
  }
  REQUIRE(fo.energy == 4.0);
  REQUIRE(forces[0] == 1.0);
  REQUIRE(forces[1] == 2.0);
  REQUIRE(forces[2] == 3.0);
}

TEST_CASE("StillingerWeberPot leaves buffers when a position is not finite",
          "[StillingerWeber]") {
  const rgpot::StillingerWeberPot pot(silicon());
  std::vector<double> pos = {0.1, 0.2, 0.3, 2.4, 0.2, 0.1};
  pos[4] = std::numeric_limits<double>::infinity();
  std::vector<double> forces = {1.25, -2.5, 3.5, -4.5, 5.5, -6.5};
  const std::vector<double> forces_before = forces;
  double energy_atoms[2] = {8.0, 9.0};
  double virial[12];
  for (int i = 0; i < 12; ++i) {
    virial[i] = 0.5 * i + 0.25;
  }
  const double box[9] = {20, 0, 0, 0, 20, 0, 0, 0, 20};
  const int z[2] = {14, 14};
  rgpot::ForceOut fo;
  fo.F = forces.data();
  fo.energy = 11.0;
  fo.has_stress = 1;
  fo.stress[0] = 13.0;
  const rgpot::ForceInput in{2, pos.data(), z, box, true};
  const rgpot::PerAtomOut atoms{energy_atoms, virial};
  REQUIRE_THROWS_AS(pot.forcePerAtom(in, &fo, atoms), std::invalid_argument);
  REQUIRE(fo.energy == 11.0);
  REQUIRE(fo.has_stress == 1);
  REQUIRE(fo.stress[0] == 13.0);
  REQUIRE(forces == forces_before);
  REQUIRE(energy_atoms[0] == 8.0);
  REQUIRE(energy_atoms[1] == 9.0);
  REQUIRE(virial[11] == 0.5 * 11 + 0.25);

  std::vector<double> one = {std::numeric_limits<double>::quiet_NaN(), 0.0, 0.0};
  std::vector<double> one_f = {3.0, 4.0, 5.0};
  rgpot::ForceOut one_out;
  one_out.F = one_f.data();
  one_out.energy = 6.0;
  one_out.has_stress = 1;
  one_out.stress[3] = 7.0;
  const rgpot::ForceInput one_in{1, one.data(), nullptr, box, true};
  REQUIRE_THROWS_AS(pot.forceImpl(one_in, &one_out), std::invalid_argument);
  REQUIRE(one_out.energy == 6.0);
  REQUIRE(one_out.has_stress == 1);
  REQUIRE(one_out.stress[3] == 7.0);
  REQUIRE(one_f[0] == 3.0);
  REQUIRE(one_f[1] == 4.0);
  REQUIRE(one_f[2] == 5.0);
}

TEST_CASE("StillingerWeberPot angle forces match a central difference", "[StillingerWeber]") {
  const double eps = 1.0;
  const double sigma = 1.0;
  const double a = 2.5;
  const double lambda = 3.0;
  const double gamma = 1.2;
  const double cos0 = -1.0 / 3.0;
  rgpot::StillingerWeberConfig cfg;
  cfg.triplets.push_back(row(1, 1, 1, eps, sigma, a, lambda, gamma, cos0, 0.0, 0.5, 4.0, 0.0));
  const rgpot::StillingerWeberPot pot(cfg);
  std::vector<double> pos = {0.0, 0.0, 0.0, 2.0, 0.0, 0.0, 0.0, 2.0, 0.0};
  const Eval got = run(pot, pos, {}, 40.0, true, true);
  const double cut = a * sigma;
  const double g = std::exp(gamma * sigma / (2.0 - cut));
  const double tri = eps * lambda * g * g * cos0 * cos0;
  REQUIRE_THAT(lammpsPair(eps, sigma, a, 0.0, 0.5, 4.0, 0.0, 2.0), WithinAbs(0.0, 0.0));
  REQUIRE_THAT(got.energy, WithinAbs(tri, 1e-9));
  REQUIRE_THAT(got.atom_energy[0], WithinAbs(tri / 3.0, 1e-9));
  REQUIRE_THAT(got.atom_energy[1], WithinAbs(tri / 3.0, 1e-9));
  REQUIRE_THAT(got.atom_energy[2], WithinAbs(tri / 3.0, 1e-9));
  const double h = 1e-5;
  for (int atom = 0; atom < 3; ++atom) {
    for (int dim = 0; dim < 3; ++dim) {
      const int slot = 3 * atom + dim;
      pos[static_cast<std::size_t>(slot)] += h;
      const double e_plus = run(pot, pos, {}, 40.0, false, false).energy;
      pos[static_cast<std::size_t>(slot)] -= 2.0 * h;
      const double e_minus = run(pot, pos, {}, 40.0, false, false).energy;
      pos[static_cast<std::size_t>(slot)] += h;
      const double numeric = -(e_plus - e_minus) / (2.0 * h);
      REQUIRE_THAT(got.forces[static_cast<std::size_t>(slot)], WithinAbs(numeric, 1e-5));
    }
  }
}

namespace {

/// A stream that reads a prefix, then sets failbit and keeps returning
/// characters. The failure is not an end of file, and getline can still
/// finish the line it has started.
class FailStream : public std::istream {
public:
  FailStream(std::string data, std::size_t at) : std::istream(nullptr), buf_(std::move(data), at, *this) {
    rdbuf(&buf_);
    clear();
  }

private:
  class Buf : public std::streambuf {
  public:
    Buf(std::string data, std::size_t at, std::istream &owner)
        : data_(std::move(data)), at_(at), owner_(owner) {
      const std::size_t prefix = std::min(at_, data_.size());
      setg(data_.data(), data_.data(), data_.data() + prefix);
    }

  protected:
    int_type underflow() override {
      if (gptr() < egptr()) {
        return traits_type::to_int_type(*gptr());
      }
      if (at_ >= data_.size()) {
        return traits_type::eof();
      }
      if (!failed_) {
        failed_ = true;
        owner_.setstate(std::ios::failbit);
      }
      setg(data_.data() + at_, data_.data() + at_, data_.data() + data_.size());
      return traits_type::to_int_type(*gptr());
    }

  private:
    std::string data_;
    std::size_t at_;
    std::istream &owner_;
    bool failed_ = false;
  };

  Buf buf_;
};

std::vector<double> supercell(int copies, double a, double shift) {
  const std::vector<double> cell = diamond(a, 0.0);
  std::vector<double> pos;
  for (int ix = 0; ix < copies; ++ix) {
    for (int iy = 0; iy < copies; ++iy) {
      for (int iz = 0; iz < copies; ++iz) {
        for (int atom = 0; atom < 8; ++atom) {
          pos.push_back(cell[static_cast<std::size_t>(3 * atom)] + ix * a);
          pos.push_back(cell[static_cast<std::size_t>(3 * atom + 1)] + iy * a);
          pos.push_back(cell[static_cast<std::size_t>(3 * atom + 2)] + iz * a);
        }
      }
    }
  }
  pos[0] += shift;
  return pos;
}

void requireRelative(double got, double expect) {
  const double scale = std::max(1.0, std::max(std::fabs(got), std::fabs(expect)));
  REQUIRE(std::fabs(got - expect) <= 1e-12 * scale);
}

} // namespace

TEST_CASE("StillingerWeberPot leaves every buffer when an angle term is not finite",
          "[StillingerWeber]") {
  rgpot::StillingerWeberConfig cfg;
  cfg.triplets.push_back(
      row(1, 1, 1, 1e300, 1.0, 3.0, 1e200, 1.0, -1.0 / 3.0, 0.0, 0.0, 4.0, 0.0));
  const rgpot::StillingerWeberPot pot(cfg);
  const std::vector<double> pos = {0.0, 0.0, 0.0, 1.2, 0.0, 0.0, 0.0, 1.2, 0.0};
  std::vector<double> forces = {1.5, 2.5, 3.5, 4.5, 5.5, 6.5, 7.5, 8.5, 9.5};
  const std::vector<double> forces_before = forces;
  double atom_e[3] = {11.0, 12.0, 13.0};
  double virial[18];
  for (int i = 0; i < 18; ++i) {
    virial[i] = 20.0 + i;
  }
  const double box[9] = {20, 0, 0, 0, 20, 0, 0, 0, 20};
  const int z[3] = {1, 1, 1};
  rgpot::ForceOut fo;
  fo.F = forces.data();
  fo.energy = 31.0;
  fo.variance = 32.0;
  fo.has_stress = 1;
  for (int i = 0; i < 9; ++i) {
    fo.stress[i] = 40.0 + i;
  }
  const rgpot::ForceInput in{3, pos.data(), z, box, true};
  const rgpot::PerAtomOut atoms{atom_e, virial};
  try {
    pot.forcePerAtom(in, &fo, atoms);
    FAIL("a non-finite angle term was accepted");
  } catch (const std::domain_error &err) {
    REQUIRE(std::string(err.what()) == "StillingerWeber: non-finite energy or force");
  }
  REQUIRE(fo.energy == 31.0);
  REQUIRE(fo.variance == 32.0);
  REQUIRE(fo.has_stress == 1);
  for (int i = 0; i < 9; ++i) {
    REQUIRE(fo.stress[i] == 40.0 + i);
  }
  REQUIRE(forces == forces_before);
  REQUIRE(atom_e[0] == 11.0);
  REQUIRE(atom_e[1] == 12.0);
  REQUIRE(atom_e[2] == 13.0);
  REQUIRE(virial[0] == 20.0);
  REQUIRE(virial[17] == 37.0);
}

TEST_CASE("StillingerWeberPot refuses a table stream that fails before the end",
          "[StillingerWeber]") {
  const std::string row = "1 1 1 1 1 2 1 1 0 1 1 4 0 0\n";
  std::stringstream whole(row + row);
  REQUIRE(rgpot::StillingerWeberConfig::fromStream(whole).triplets.size() == 2);
  std::stringstream bare("1 1 1 1 1 2 1 1 0 1 1 4 0 0");
  REQUIRE(rgpot::StillingerWeberConfig::fromStream(bare).triplets.size() == 1);
  std::stringstream dead;
  dead.setstate(std::ios::failbit);
  try {
    const rgpot::StillingerWeberConfig ignored = rgpot::StillingerWeberConfig::fromStream(dead);
    (void)ignored;
    FAIL("a failed stream was accepted");
  } catch (const std::invalid_argument &err) {
    REQUIRE(std::string(err.what()) == "StillingerWeber: cannot read the table");
  }

  FailStream broken(row + row, row.size());
  try {
    const rgpot::StillingerWeberConfig ignored = rgpot::StillingerWeberConfig::fromStream(broken);
    (void)ignored;
    FAIL("a short read returned a table");
  } catch (const std::invalid_argument &err) {
    REQUIRE(std::string(err.what()) == "StillingerWeber: cannot read the table");
  }
}

TEST_CASE("StillingerWeberPot agrees across thread counts", "[StillingerWeber]") {
  const double a = 5.431;
  const std::vector<double> pos = supercell(2, a, 0.05);
  const std::vector<int> z(pos.size() / 3, 14);
  const double side = 2.0 * a;
  const rgpot::StillingerWeberPot pot(silicon());
  Eval serial;
  Eval serial_again;
  {
    rgpot::test_support::RestoreEnv one("OMP_NUM_THREADS");
    one.set("1");
    const std::uint64_t before = rgpot::teamsOpened();
    serial = run(pot, pos, z, side, true, true);
    REQUIRE(rgpot::teamsOpened() == before);
    serial_again = run(pot, pos, z, side, true, true);
  }
  REQUIRE(serial_again.energy == serial.energy);
  REQUIRE(serial_again.forces == serial.forces);
  REQUIRE(serial_again.atom_energy == serial.atom_energy);
  REQUIRE(serial_again.atom_virial == serial.atom_virial);
  Eval parallel;
  Eval parallel_again;
  {
    rgpot::test_support::RestoreEnv four("OMP_NUM_THREADS");
    four.set("4");
    const rgpot::TeamThreshold gate(0);
    const std::uint64_t before = rgpot::teamsOpened();
    parallel = run(pot, pos, z, side, true, true);
#if defined(_OPENMP)
    REQUIRE(rgpot::threadsRequested() == 4);
    REQUIRE(rgpot::teamsOpened() > before);
#else
    REQUIRE(rgpot::teamsOpened() == before);
#endif
    parallel_again = run(pot, pos, z, side, true, true);
  }
  REQUIRE(parallel.energy == parallel_again.energy);
  REQUIRE(parallel.forces == parallel_again.forces);
  REQUIRE(parallel.atom_energy == parallel_again.atom_energy);
  REQUIRE(parallel.atom_virial == parallel_again.atom_virial);
  for (int i = 0; i < 9; ++i) {
    REQUIRE(parallel.stress[i] == parallel_again.stress[i]);
  }
  requireRelative(parallel.energy, serial.energy);
  REQUIRE(parallel.forces.size() == serial.forces.size());
  for (std::size_t i = 0; i < serial.forces.size(); ++i) {
    requireRelative(parallel.forces[i], serial.forces[i]);
  }
  for (std::size_t i = 0; i < serial.atom_energy.size(); ++i) {
    requireRelative(parallel.atom_energy[i], serial.atom_energy[i]);
  }
  for (std::size_t i = 0; i < serial.atom_virial.size(); ++i) {
    requireRelative(parallel.atom_virial[i], serial.atom_virial[i]);
  }
  for (int i = 0; i < 9; ++i) {
    requireRelative(parallel.stress[i], serial.stress[i]);
  }
  REQUIRE(parallel.has_stress == serial.has_stress);
}
