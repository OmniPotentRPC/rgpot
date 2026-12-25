#pragma once
// MIT License
// Copyright 2023--present rgpot developers
//
// What every potential does with two atoms on one point: std::domain_error
// with both atoms, on each call, and the right answer once they are apart.

#include <array>
#include <cmath>
#include <cstddef>
#include <memory>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <catch2/catch_all.hpp>

#include "rgpot/ForceStructs.hpp"
#include "rgpot/Potential.hpp"

namespace coincident {

struct System {
  std::vector<double> positions;
  std::vector<int> numbers;
  std::array<double, 9> box{};
};

struct Answer {
  double energy = 0.0;
  std::vector<double> forces;
};

/// `cells` cubed copies of a crystal of side `a`. The atoms are off their
/// sites, each by its own amount.
inline System crystal(double a, int cells,
                      const std::vector<std::array<double, 3>> &basis,
                      const std::vector<int> &numbers) {
  System s;
  const double side = a * cells;
  s.box = {side, 0.0, 0.0, 0.2 * a, side, 0.0, 0.0, 0.1 * a, side};
  for (int x = 0; x < cells; ++x) {
    for (int y = 0; y < cells; ++y) {
      for (int z = 0; z < cells; ++z) {
        for (std::size_t b = 0; b < basis.size(); ++b) {
          const double f[3] = {(x + basis[b][0]) / cells,
                               (y + basis[b][1]) / cells,
                               (z + basis[b][2]) / cells};
          for (std::size_t k = 0; k < 3; ++k) {
            const auto at = static_cast<double>(s.positions.size());
            const double off = 0.004 * a * ((at * 0.37) - static_cast<int>(at * 0.37));
            s.positions.push_back(f[0] * s.box[k] + f[1] * s.box[3 + k] +
                                  f[2] * s.box[6 + k] + off);
          }
          s.numbers.push_back(numbers[b]);
        }
      }
    }
  }
  return s;
}

inline std::vector<std::array<double, 3>> fcc() {
  return {{0.0, 0.0, 0.0}, {0.0, 0.5, 0.5}, {0.5, 0.0, 0.5}, {0.5, 0.5, 0.0}};
}

inline std::vector<std::array<double, 3>> diamond() {
  auto sites = fcc();
  for (const auto &site : fcc()) {
    sites.push_back({site[0] + 0.25, site[1] + 0.25, site[2] + 0.25});
  }
  return sites;
}

inline Answer evaluate(rgpot::PotentialBase &pot, const System &s) {
  Answer a;
  a.forces.assign(s.positions.size(), 0.0);
  const rgpot::ForceInput in{s.numbers.size(), s.positions.data(),
                             s.numbers.data(), s.box.data()};
  rgpot::ForceOut out{};
  out.F = a.forces.data();
  const rgpot::ForceBatch one{.nSystems = 1, .in = &in, .out = &out};
  pot.forceBatch(one);
  a.energy = out.energy;
  return a;
}

inline void requireRefused(rgpot::PotentialBase &pot, const System &s,
                           std::size_t i, std::size_t j) {
  const std::string both =
      "(" + std::to_string(i) + " and " + std::to_string(j) + ")";
  try {
    const Answer a = evaluate(pot, s);
    FAIL("no error, energy " << a.energy);
  } catch (const std::domain_error &e) {
    REQUIRE_THAT(e.what(), Catch::Matchers::ContainsSubstring("coincident") ||
                               Catch::Matchers::ContainsSubstring("at one position"));
    REQUIRE_THAT(e.what(), Catch::Matchers::EndsWith(both));
  }
}

/// @p make builds one object. @p images is false for a potential that reads
/// no cell.
template <class Make>
void requireAllRefused(const std::string &name, const Make &make,
                       const System &apart, bool images = true) {
  INFO(name);
  const auto pot = make();
  const Answer first = evaluate(*pot, apart);
  REQUIRE(std::isfinite(first.energy));

  const std::size_t last = apart.numbers.size() - 1;
  // One image is enough in a large cell.
  const std::size_t rows = !images ? 0 : last < 300 ? 3 : 1;
  for (const auto &[i, j] :
       {std::pair<std::size_t, std::size_t>{0, 1}, {1, last}}) {
    System together = apart;
    for (std::size_t k = 0; k < 3; ++k) {
      together.positions[3 * j + k] = together.positions[3 * i + k];
    }
    // The second call finds the coordinates and the list of the first.
    requireRefused(*pot, together, i, j);
    requireRefused(*pot, together, i, j);
    requireRefused(*make(), together, i, j);

    for (std::size_t row = 0; row < rows; ++row) {
      System image = together;
      for (std::size_t k = 0; k < 3; ++k) {
        image.positions[3 * j + k] += image.box[3 * row + k];
      }
      requireRefused(*pot, image, i, j);
      requireRefused(*make(), image, i, j);
    }

    // A list that was built with the two atoms on one point has no such
    // pair. It must not serve the atoms once they are apart.
    System moved = together;
    moved.positions[3 * j] += 0.01;
    const auto fresh = make();
    const Answer want = evaluate(*fresh, moved);
    const Answer got = evaluate(*pot, moved);
    REQUIRE_THAT(got.energy, Catch::Matchers::WithinRel(want.energy, 1e-10));
  }

  const Answer again = evaluate(*pot, apart);
  REQUIRE_THAT(again.energy, Catch::Matchers::WithinRel(first.energy, 1e-10));
  for (std::size_t k = 0; k < first.forces.size(); ++k) {
    REQUIRE_THAT(again.forces[k], Catch::Matchers::WithinAbs(first.forces[k], 1e-8));
  }
}

} // namespace coincident
