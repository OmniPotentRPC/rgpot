#pragma once
// MIT License
// Copyright 2023--present rgpot developers
//
// A cell row of zeros is an open direction. Each check compares it with a row
// written by hand at right angles to the others, so long that no atom reaches
// an image across it.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <string>
#include <type_traits>
#include <vector>

#include <catch2/catch_all.hpp>

#include "rgpot/ForceStructs.hpp"
#include "rgpot/PerAtom.hpp"

namespace open_rows {

using Cell = std::array<double, 9>;

struct Open {
  std::string name;
  Cell zero{};
  Cell wide{};
};

/// The three slabs and the three wires that keep rows of `cell`.
inline std::vector<Open> openings(const Cell &cell) {
  constexpr double kLength = 120.0;
  using Row = std::array<double, 3>;
  const auto row = [&](std::size_t k) {
    return Row{cell[3 * k], cell[3 * k + 1], cell[3 * k + 2]};
  };
  const auto across = [](const Row &a, const Row &b) {
    Row c{a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2],
          a[0] * b[1] - a[1] * b[0]};
    const double norm = std::hypot(c[0], c[1], c[2]);
    for (double &x : c) {
      x *= kLength / norm;
    }
    return c;
  };
  const auto put = [](Cell &target, std::size_t k, const Row &value) {
    std::copy(value.begin(), value.end(), &target[3 * k]);
  };
  std::vector<Open> all;
  for (std::size_t k = 0; k < 3; ++k) {
    const std::size_t next = (k + 1) % 3;
    const std::size_t last = (k + 2) % 3;
    Open slab{"slab open along " + std::to_string(k), cell, cell};
    put(slab.zero, k, {});
    put(slab.wide, k, across(row(next), row(last)));
    all.push_back(slab);
    Open wire{"wire along " + std::to_string(k), {}, {}};
    put(wire.zero, k, row(k));
    put(wire.wide, k, row(k));
    const Row first = across(row(k), row(next));
    put(wire.wide, next, first);
    put(wire.wide, last, across(row(k), first));
    all.push_back(wire);
  }
  return all;
}

struct Terms {
  double energy = 0.0;
  std::vector<double> forces;
  std::vector<double> atom_energies;
  int has_stress = 0;
};

template <typename Pot>
Terms evaluate(Pot &pot, const std::vector<int> &numbers,
               const std::vector<double> &positions, const Cell &cell,
               bool stress) {
  Terms terms;
  terms.forces.resize(positions.size());
  const rgpot::ForceInput in{.nAtoms = numbers.size(),
                             .pos = positions.data(),
                             .atmnrs = numbers.data(),
                             .box = cell.data(),
                             .compute_stress = stress};
  rgpot::ForceOut out{};
  out.F = terms.forces.data();
  pot.forceImpl(in, &out);
  terms.energy = out.energy;
  terms.has_stress = out.has_stress;
  if constexpr (rgpot::PerAtomPotential<std::remove_cvref_t<Pot>>) {
    terms.atom_energies.resize(numbers.size());
    std::vector<double> virials(6 * numbers.size());
    rgpot::PerAtomOut atoms{};
    atoms.energy = terms.atom_energies.data();
    atoms.virial = virials.data();
    pot.forcePerAtom(in, &out, atoms);
    REQUIRE(out.energy == Catch::Approx(terms.energy).margin(1e-12));
    REQUIRE(out.has_stress == terms.has_stress);
  }
  return terms;
}

/// Energy, forces and per-atom energies of every slab and wire of `cell`. A
/// system without a volume has no stress, also when the call asks for one.
template <typename Pot>
void requireOpen(Pot &&pot, const std::vector<int> &numbers,
                 const std::vector<double> &positions, const Cell &cell,
                 double energy_bound, double force_bound) {
  using Catch::Matchers::WithinAbs;
  for (const Open &open : openings(cell)) {
    INFO(open.name);
    const Terms got = evaluate(pot, numbers, positions, open.zero, true);
    const Terms want = evaluate(pot, numbers, positions, open.wide, false);
    REQUIRE(got.has_stress == 0);
    REQUIRE_THAT(got.energy, WithinAbs(want.energy, energy_bound));
    for (std::size_t k = 0; k < got.forces.size(); ++k) {
      INFO("force component " << k);
      REQUIRE_THAT(got.forces[k], WithinAbs(want.forces[k], force_bound));
    }
    for (std::size_t a = 0; a < got.atom_energies.size(); ++a) {
      INFO("atom " << a);
      REQUIRE_THAT(got.atom_energies[a],
                   WithinAbs(want.atom_energies[a], energy_bound));
    }
  }
}

} // namespace open_rows
