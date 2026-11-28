// MIT License
// Copyright 2023--present rgpot developers
//
// Frozen LAMMPS pair_style lj/cut reference. The numbers live in
// CppCore/tests/data/lammps_parity/lj_bulk.ref, recorded from LAMMPS
// stable_30Sep2026_update1 (package version 2026.9.30.1). The commands
// that produced them are in that file. This test does not link LAMMPS.

#include <charconv>
#include <clocale>
#include <cmath>
#include <cstddef>
#include <fstream>
#include <iomanip>
#include <sstream>
#include <stdexcept>
#include <string>
#include <system_error>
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

// A token has to be the whole number. A prefix such as -0.719junk
// leaves an unparsed tail, and from_chars does not follow LC_NUMERIC.
std::string take_token(std::istream &in, const char *what) {
  std::string token;
  if (!(in >> token)) {
    throw std::runtime_error(std::string("failed to read ") + what);
  }
  return token;
}

double full_double(std::istream &in, const char *what) {
  const std::string token = take_token(in, what);
  double value = 0.0;
  const char *first = token.data();
  const char *last = first + token.size();
  const std::from_chars_result result = std::from_chars(first, last, value);
  if (result.ec != std::errc() || result.ptr != last || !std::isfinite(value)) {
    throw std::runtime_error(std::string("failed to read ") + what);
  }
  return value;
}

int full_int(std::istream &in, const char *what) {
  const std::string token = take_token(in, what);
  int value = 0;
  const char *first = token.data();
  const char *last = first + token.size();
  const std::from_chars_result result = std::from_chars(first, last, value);
  if (result.ec != std::errc() || result.ptr != last) {
    throw std::runtime_error(std::string("failed to read ") + what);
  }
  return value;
}

void require_done(std::istream &in, const char *what) {
  std::string extra;
  if (in >> extra) {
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
      const int z = full_int(row, "a force row");
      const double x = full_double(row, "a force row");
      const double y = full_double(row, "a force row");
      const double zc = full_double(row, "a force row");
      const double fx = full_double(row, "a force row");
      const double fy = full_double(row, "a force row");
      const double fz = full_double(row, "a force row");
      require_done(row, "a force row");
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
      require_done(ls, "lammps");
      got_lammps = true;
    } else if (key == "natoms") {
      ref.natoms = full_int(ls, "natoms");
      require_done(ls, "natoms");
      got_natoms = true;
    } else if (key == "u0") {
      ref.u0 = full_double(ls, "u0");
      require_done(ls, "u0");
      got_u0 = true;
    } else if (key == "psi") {
      ref.psi = full_double(ls, "psi");
      require_done(ls, "psi");
      got_psi = true;
    } else if (key == "cutoff") {
      ref.cutoff = full_double(ls, "cutoff");
      require_done(ls, "cutoff");
      got_cutoff = true;
    } else if (key == "energy") {
      ref.energy = full_double(ls, "energy");
      require_done(ls, "energy");
      got_energy = true;
    } else if (key == "box") {
      for (double &v : ref.box) {
        v = full_double(ls, "box");
      }
      require_done(ls, "box");
      got_box = true;
    } else if (key == "stress") {
      for (double &v : ref.stress) {
        v = full_double(ls, "stress");
      }
      require_done(ls, "stress");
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

std::string minimal_ref(const std::string &energy = "-0.71913131448994616",
                        const std::string &natoms = "1",
                        const std::string &row = "1 0 0 0 0 0 0") {
  return "lammps 2026.9.30.1\n"
         "natoms " +
         natoms +
         "\n"
         "u0 0.0104\n"
         "psi 3.40\n"
         "cutoff 4.5\n"
         "energy " +
         energy +
         "\n"
         "box 1 0 0 0 1 0 0 0 1\n"
         "stress 0 0 0 0 0 0 0 0 0\n"
         "atoms\n" +
         row + "\n";
}

void require_abs(const std::string &label, double got, double expected,
                 double tol) {
  INFO(std::setprecision(17) << label << " got " << got << " ref " << expected);
  REQUIRE_THAT(got, Catch::Matchers::WithinAbs(expected, tol));
}

class CLocaleGuard {
public:
  CLocaleGuard() {
    if (const char *cur = std::setlocale(LC_ALL, nullptr)) {
      m_saved = cur;
    }
  }
  ~CLocaleGuard() {
    if (!m_saved.empty()) {
      std::setlocale(LC_ALL, m_saved.c_str());
    }
  }
  CLocaleGuard(const CLocaleGuard &) = delete;
  CLocaleGuard &operator=(const CLocaleGuard &) = delete;

private:
  std::string m_saved;
};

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
  SECTION("energy trailing junk") {
    std::istringstream in(minimal_ref("-0.719junk"));
    REQUIRE_THROWS_AS(load_lj_bulk(in), std::runtime_error);
  }
  SECTION("natoms trailing junk") {
    std::istringstream in(minimal_ref("-0.71913131448994616", "1junk"));
    REQUIRE_THROWS_AS(load_lj_bulk(in), std::runtime_error);
  }
  SECTION("force trailing junk") {
    std::istringstream in(minimal_ref("-0.71913131448994616", "1", "1 -0.719junk 0 0 0 0 0"));
    REQUIRE_THROWS_AS(load_lj_bulk(in), std::runtime_error);
  }
}

TEST_CASE("dotted LJ numbers still parse under a comma-decimal locale",
          "[LJPot][lammps]") {
  CLocaleGuard guard;
  bool found = false;
  for (const char *cand :
       {"de_DE.UTF-8", "de_DE.utf8", "fr_FR.UTF-8", "fr_FR.utf8",
        "es_ES.UTF-8", "es_ES.utf8", "it_IT.UTF-8", "pt_BR.UTF-8"}) {
    if (std::setlocale(LC_ALL, cand) == nullptr) {
      continue;
    }
    const std::lconv *conv = std::localeconv();
    if (conv != nullptr && conv->decimal_point != nullptr &&
        conv->decimal_point[0] == ',' && conv->decimal_point[1] == '\0') {
      found = true;
      break;
    }
  }
  if (!found) {
    SKIP("no comma-decimal C locale is installed");
  }

  std::istringstream row_in(minimal_ref());
  const Ref row = load_lj_bulk(row_in);
  REQUIRE(row.natoms == 1);
  REQUIRE(row.cutoff == 4.5);
  REQUIRE(row.z.size() == 1);

  const Ref file = load_lj_bulk();
  REQUIRE(file.natoms == 32);
  REQUIRE(file.lammps == "2026.9.30.1");
  const std::string energy = "-0.71913131448994616";
  double expected = 0.0;
  const char *first = energy.data();
  const char *last = first + energy.size();
  const std::from_chars_result parsed = std::from_chars(first, last, expected);
  REQUIRE(parsed.ec == std::errc());
  REQUIRE(parsed.ptr == last);
  REQUIRE(file.energy == expected);

  std::istringstream comma(minimal_ref("0,719"));
  REQUIRE_THROWS_AS(load_lj_bulk(comma), std::runtime_error);
}
