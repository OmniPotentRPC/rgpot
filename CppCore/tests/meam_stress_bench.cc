// MIT License
// Copyright 2023--present rgpot developers
//
// Wall time of one kept MEAMPot with the stress off and with it on.
// The geometry is a .ref file written by make_lammps_ref.py.
// Pin the process, as with taskset -c 0.
//
// meam_stress_bench library parameters element ref repeats

#include "rgpot/MEAM/MEAMPot.hpp"

#include <chrono>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

struct Geom {
  std::vector<double> pos;
  std::vector<int> z;
  double box[9]{};
};

Geom load_ref(const std::string &path) {
  std::ifstream in(path);
  if (!in) {
    throw std::runtime_error("cannot open " + path);
  }
  Geom g;
  std::string line;
  while (std::getline(in, line)) {
    if (line.empty() || line[0] == '#') {
      continue;
    }
    std::istringstream row(line);
    std::string key;
    row >> key;
    if (key == "box") {
      for (double &v : g.box) {
        row >> v;
      }
    } else if (key == "elements" || key == "energy" || key == "virial" ||
               key == "stress" || key == "atoms") {
      continue;
    } else {
      int z = 0;
      double x = 0, y = 0, zc = 0;
      std::istringstream nums(line);
      nums >> z >> x >> y >> zc;
      g.z.push_back(z);
      g.pos.push_back(x);
      g.pos.push_back(y);
      g.pos.push_back(zc);
    }
  }
  return g;
}

double seconds(const rgpot::MEAMPot &pot, const Geom &g, int repeats) {
  std::vector<double> forces(g.pos.size(), 0.0);
  rgpot::ForceOut out{};
  out.F = forces.data();
  const rgpot::ForceInput in{g.z.size(), g.pos.data(), g.z.data(), g.box};
  pot.forceImpl(in, &out);
  const auto t0 = std::chrono::steady_clock::now();
  for (int i = 0; i < repeats; ++i) {
    pot.forceImpl(in, &out);
  }
  const auto t1 = std::chrono::steady_clock::now();
  const double elapsed = std::chrono::duration<double>(t1 - t0).count();
  std::cout << "energy " << out.energy << "\n";
  return elapsed;
}

} // namespace

int repeats_of(const char *text) {
  const std::string raw(text == nullptr ? "" : text);
  std::size_t used = 0;
  int repeats = 0;
  try {
    repeats = std::stoi(raw, &used);
  } catch (const std::exception &) {
    throw std::runtime_error("repeats is not an integer");
  }
  if (used != raw.size()) {
    throw std::runtime_error("repeats is not an integer");
  }
  if (repeats < 1) {
    throw std::runtime_error("repeats must be at least 1");
  }
  return repeats;
}

int main(int argc, char **argv) {
  if (argc != 6) {
    std::cerr
        << "usage: meam_stress_bench library parameters element ref repeats\n";
    return 2;
  }
  try {
    const int repeats = repeats_of(argv[5]);
    const Geom g = load_ref(argv[4]);
    rgpot::MEAMConfig off;
    off.library = argv[1];
    off.parameters = argv[2];
    off.elements = {argv[3]};
    off.periodic = true;
    off.stress = false;
    rgpot::MEAMConfig on = off;
    on.stress = true;
    const rgpot::MEAMPot pot_off(off);
    const rgpot::MEAMPot pot_on(on);
    const double t_off = seconds(pot_off, g, repeats);
    const double t_on = seconds(pot_on, g, repeats);
    std::cout << "atoms " << g.z.size() << " repeats " << repeats << "\n";
    std::cout << "stress_off_s " << t_off << "\n";
    std::cout << "stress_on_s " << t_on << "\n";
  } catch (const std::exception &err) {
    std::cerr << err.what() << "\n";
    return 2;
  }
  return 0;
}
