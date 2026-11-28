// MIT License
// Copyright 2023--present rgpot developers
//
// Frozen LAMMPS pair_style lj/cut reference. The numbers live in
// CppCore/tests/data/lammps_parity/lj_bulk.ref, recorded from LAMMPS
// stable_30Sep2026_update1 (package version 2026.9.30.1). The commands
// that produced them are in that file. This test does not link LAMMPS.

#include <fstream>
#include <iomanip>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include <catch2/catch_all.hpp>

#include "rgpot/LennardJones/LJPot.hpp"

namespace {

struct Ref {
  std::string lammps;
  int natoms = 0;
  double u0 = 0;
  double psi = 0;
  double cutoff = 0;
  double energy = 0;
  double box[9] = {};
  double stress[9] = {};
  std::vector<int> z;
  std::vector<double> pos;
  std::vector<double> forces;
};

void need_double(std::istream &ls, double &dest, const char *what) {
  if (!(ls >> dest)) {
    throw std::runtime_error(std::string("failed to read ") + what);
  }
}

Ref load_lj_bulk(std::istream &in) {
  if (!in) {
    throw std::runtime_error("lj reference is not readable");
  }
  Ref ref;
  bool got_lammps = false;
  bool got_natoms = false;
  bool got_u0 = false;
  bool got_psi = false;
  bool got_cutoff = false;
  bool got_energy = false;
  bool got_box = false;
  bool got_stress = false;
  std::string line;
  bool atoms = false;
  while (std::getline(in, line)) {
    if (line.empty() || line[0] == '#') {
      continue;
    }
    if (line == "atoms") {
      atoms = true;
      continue;
    }
    if (atoms) {
      std::istringstream row(line);
      int z = 0;
      double x = 0, y = 0, zc = 0, fx = 0, fy = 0, fz = 0;
      if (!(row >> z >> x >> y >> zc >> fx >> fy >> fz)) {
        throw std::runtime_error("failed to read a force row");
      }
      ref.z.push_back(z);
      ref.pos.insert(ref.pos.end(), {x, y, zc});
      ref.forces.insert(ref.forces.end(), {fx, fy, fz});
      continue;
    }
    std::istringstream ls(line);
    std::string key;
    ls >> key;
    if (key == "lammps") {
      if (!(ls >> ref.lammps) || ref.lammps.empty()) {
        throw std::runtime_error("failed to read lammps");
      }
      got_lammps = true;
    } else if (key == "natoms") {
      if (!(ls >> ref.natoms)) {
        throw std::runtime_error("failed to read natoms");
      }
      got_natoms = true;
    } else if (key == "u0") {
      need_double(ls, ref.u0, "u0");
      got_u0 = true;
    } else if (key == "psi") {
      need_double(ls, ref.psi, "psi");
      got_psi = true;
    } else if (key == "cutoff") {
      need_double(ls, ref.cutoff, "cutoff");
      got_cutoff = true;
    } else if (key == "energy") {
      need_double(ls, ref.energy, "energy");
      got_energy = true;
    } else if (key == "box") {
      for (double &v : ref.box) {
        need_double(ls, v, "box");
      }
      got_box = true;
    } else if (key == "stress") {
      for (double &v : ref.stress) {
        need_double(ls, v, "stress");
      }
      got_stress = true;
    }
  }
  if (!got_lammps || !got_natoms || !got_u0 || !got_psi || !got_cutoff ||
      !got_energy || !got_box || !got_stress) {
    throw std::runtime_error("truncated lj reference");
  }
  if (ref.z.empty()) {
    throw std::runtime_error("lj reference has no atoms");
  }
  return ref;
}

Ref load_lj_bulk() {
  std::ifstream in("CppCore/tests/data/lammps_parity/lj_bulk.ref");
  if (!in) {
    throw std::runtime_error("missing lj_bulk.ref");
  }
  return load_lj_bulk(in);
}

void require_abs(const std::string &label, double got, double expected,
                 double tol) {
  INFO(std::setprecision(17) << label << " got " << got << " ref " << expected);
  REQUIRE_THAT(got, Catch::Matchers::WithinAbs(expected, tol));
}

} // namespace

TEST_CASE("LJPot matches a frozen LAMMPS lj/cut bulk cell", "[LJPot][lammps]") {
  const Ref ref = load_lj_bulk();
  REQUIRE(ref.lammps == "2026.9.30.1");
  REQUIRE(ref.natoms == static_cast<int>(ref.z.size()));
  REQUIRE(ref.z.size() == 32);
  const rgpot::LJPot pot(rgpot::LJConfig{
      .u0 = ref.u0,
      .cutoff = ref.cutoff,
      .psi = ref.psi,
      .switch_width = 0.0,
  });
  std::vector<double> forces(3 * ref.z.size(), 0.0);
  rgpot::ForceOut out{
      .F = forces.data(),
      .energy = 0.0,
      .variance = 0.0,
      .stress = {},
      .has_stress = 0,
  };
  // Ask for the Cauchy stress. The kernel publishes it on that request.
  pot.forceImpl(rgpot::ForceInput{.nAtoms = static_cast<std::size_t>(ref.natoms),
                                  .pos = ref.pos.data(),
                                  .atmnrs = ref.z.data(),
                                  .box = ref.box,
                                  .compute_stress = true},
                &out);
  REQUIRE(out.has_stress == 1);
  // Wide enough for roundoff of this cell, and still fails if the
  // shift or the well depth changes.
  constexpr double tol = 1e-12;
  require_abs("energy", out.energy, ref.energy, tol);
  for (size_t i = 0; i < forces.size(); ++i) {
    require_abs("force " + std::to_string(i), forces[i], ref.forces[i], tol);
  }
  for (int i = 0; i < 9; ++i) {
    require_abs("stress " + std::to_string(i), out.stress[i], ref.stress[i], tol);
  }
}

TEST_CASE("a truncated or garbled LJ reference throws", "[LJPot][lammps]") {
  SECTION("truncated") {
    std::istringstream in("lammps 2026.9.30.1\n"
                          "u0 0.0104\n"
                          "psi 3.40\n"
                          "cutoff 4.5\n"
                          "energy\n");
    REQUIRE_THROWS_AS(load_lj_bulk(in), std::runtime_error);
  }
  SECTION("garbled") {
    std::istringstream in("u0 not-a-number\n");
    REQUIRE_THROWS_AS(load_lj_bulk(in), std::runtime_error);
  }
}
