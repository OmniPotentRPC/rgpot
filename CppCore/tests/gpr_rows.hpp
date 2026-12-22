#pragma once
// MIT License
// Copyright 2023--present rgpot developers
//
// Training rows for the tests of GPRPot: a small cluster on a sum of Morse
// pairs, whose energy and gradient are known in closed form.

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <map>
#include <random>
#include <string>
#include <vector>

#include "npy_io.hpp"
#include "rgpot/GPRPot/GPRPot.hpp"

namespace rgpot::testgpr {

/// O H H C O. Oxygen is there twice, and not in one block.
inline const std::vector<int> kNumbers = {8, 1, 1, 6, 8};
inline const std::vector<double> kBase = {0.0, 0.0, 0.0,  0.95, 0.1,
                                          0.0, -0.3, 0.92, 0.05, 1.4,
                                          1.9, 0.6, 2.6,  0.9,  -0.7};

/// The energy of kNumbers at @p x (Angstrom) in eV, and dE/dR in
/// @p gradient. The well of two atoms with the sum of atomic numbers s is
/// 0.3 + 0.05 s eV deep at 1 + 0.06 s Angstrom.
inline double surface(const std::vector<double> &x,
                      std::vector<double> &gradient) {
  constexpr double kDecay = 1.4;
  gradient.assign(x.size(), 0.0);
  double energy = 0.0;
  for (std::size_t i = 0; i < kNumbers.size(); ++i) {
    for (std::size_t j = i + 1; j < kNumbers.size(); ++j) {
      const double *a = x.data() + 3 * i;
      const double *b = x.data() + 3 * j;
      const double r = std::hypot(a[0] - b[0], a[1] - b[1], a[2] - b[2]);
      const double sum = kNumbers[i] + kNumbers[j];
      const double depth = 0.3 + 0.05 * sum;
      const double decayed = std::exp(-kDecay * (r - (1.0 + 0.06 * sum)));
      energy += depth * ((1.0 - decayed) * (1.0 - decayed) - 1.0);
      const double slope = 2.0 * depth * (1.0 - decayed) * kDecay * decayed;
      for (std::size_t axis = 0; axis < 3; ++axis) {
        const double part = slope * (a[axis] - b[axis]) / r;
        gradient[3 * i + axis] += part;
        gradient[3 * j + axis] -= part;
      }
    }
  }
  return energy;
}

/// kBase with every coordinate of an atom that is not in @p frozen moved by
/// up to @p amplitude. The standard fixes the output of the generator, not
/// that of its distributions.
inline std::vector<double> displaced(std::mt19937 &random, double amplitude,
                                     const std::vector<int> &frozen = {}) {
  std::vector<double> x = kBase;
  for (std::size_t k = 0; k < x.size(); ++k) {
    if (frozen.empty() || frozen[k / 3] == 0) {
      x[k] += amplitude * (std::ldexp(random() + 0.5, -31) - 1.0);
    }
  }
  return x;
}

inline constexpr double kAmplitude = 0.12;

inline std::vector<double> times(std::vector<double> x, double factor) {
  for (double &value : x) {
    value *= factor;
  }
  return x;
}

/// @p count rows of the surface, over geometries @p size times as large.
inline GPRTrainingSet rows(std::size_t count,
                           const std::vector<int> &frozen = {},
                           double size = 1.0) {
  std::mt19937 random(7);
  GPRTrainingSet out;
  out.atomic_numbers = kNumbers;
  out.is_frozen = frozen;
  for (std::size_t r = 0; r < count; ++r) {
    const auto x = times(displaced(random, kAmplitude, frozen), size);
    std::vector<double> gradient;
    out.energies.push_back(surface(x, gradient));
    out.positions.insert(out.positions.end(), x.begin(), x.end());
    out.gradients.insert(out.gradients.end(), gradient.begin(), gradient.end());
  }
  return out;
}

/// Geometries between the rows, none of which is a row.
inline std::vector<std::vector<double>>
queries(std::size_t count, const std::vector<int> &frozen = {},
        double size = 1.0) {
  std::mt19937 random(11);
  std::vector<std::vector<double>> out;
  for (std::size_t q = 0; q < count; ++q) {
    out.push_back(times(displaced(random, 0.8 * kAmplitude, frozen), size));
  }
  return out;
}

/// The arrays of a training archive, by name.
inline std::map<std::string, std::vector<std::uint8_t>>
archiveArrays(const GPRTrainingSet &set) {
  using testio::npy_payload;
  const auto wide = [](const std::vector<int> &values) {
    return npy_payload(std::vector<std::int64_t>(values.begin(), values.end()),
                       {values.size()});
  };
  const std::size_t n = set.energies.size();
  const std::size_t width = 3 * set.atomic_numbers.size();
  std::map<std::string, std::vector<std::uint8_t>> out = {
      {"R", npy_payload(set.positions, {n, width})},
      {"E", npy_payload(set.energies, {n})},
      {"G", npy_payload(set.gradients, {n, width})},
      {"atomic_numbers", wide(set.atomic_numbers)}};
  if (!set.is_frozen.empty()) {
    out.emplace("is_frozen", wide(set.is_frozen));
  }
  if (!set.atom_types.empty()) {
    out.emplace("atom_types", wide(set.atom_types));
  }
  return out;
}

} // namespace rgpot::testgpr
