#pragma once
// MIT License
// Copyright 2023--present rgpot developers
//
// Checks a kernel in cells that are short compared with its cutoff. There an
// atom sees several images of one partner, and images of itself. The
// references are the lattice sums of scripts/validation/image_sums.py, kept
// in CppCore/tests/data/image_sums/.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <fstream>
#include <sstream>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

#include <catch2/catch_all.hpp>

#include "rgpot/ForceStructs.hpp"
#include "rgpot/PerAtom.hpp"
#include "rgpot/nlist/MultiImage.hpp"
#include "rgpot/stress.hpp"

namespace image_sums {

/// One cell and its reference. Units are eV and Angstrom.
struct Frame {
  std::string name;
  double cutoff = 0.0;
  std::array<double, 9> cell{};
  std::vector<int> numbers;
  std::vector<double> positions;
  double terms = 0.0;     //!< Number of terms in the energy sum.
  double magnitude = 0.0; //!< Sum of their absolute values.
  double energy = 0.0;
  std::vector<double> forces;
  std::array<double, 9> stress{};
};

inline std::vector<Frame> load(const std::string &file) {
  const std::string path = "CppCore/tests/data/image_sums/" + file + ".txt";
  std::ifstream in(path);
  INFO(path);
  REQUIRE(in.good());
  std::vector<Frame> frames;
  double cutoff = 0.0;
  for (std::string line; std::getline(in, line);) {
    std::istringstream fields(line);
    std::string key;
    fields >> key;
    if (key == "#") {
      continue;
    }
    if (key == "cutoff") {
      fields >> cutoff;
    } else if (key == "frame") {
      frames.emplace_back();
      frames.back().cutoff = cutoff;
      fields >> frames.back().name;
    } else {
      Frame &frame = frames.back();
      if (key == "cell") {
        for (double &v : frame.cell) {
          fields >> v;
        }
      } else if (key == "terms") {
        fields >> frame.terms;
      } else if (key == "magnitude") {
        fields >> frame.magnitude;
      } else if (key == "energy") {
        fields >> frame.energy;
      } else if (key == "stress") {
        for (double &v : frame.stress) {
          fields >> v;
        }
      } else if (key == "atom") {
        frame.numbers.emplace_back();
        fields >> frame.numbers.back();
        for (std::vector<double> *part : {&frame.positions, &frame.forces}) {
          for (int k = 0; k < 3; ++k) {
            part->emplace_back();
            fields >> part->back();
          }
        }
      } else {
        FAIL(line);
      }
    }
    INFO(line);
    REQUIRE_FALSE(fields.fail());
  }
  REQUIRE_FALSE(frames.empty());
  return frames;
}

struct Result {
  double energy = 0.0;
  std::vector<double> forces;
  std::array<double, 9> stress{};
};

template <typename Pot>
Result evaluate(Pot &pot, const std::vector<int> &numbers,
                const std::vector<double> &positions,
                const std::array<double, 9> &cell, bool stress) {
  Result result;
  result.forces.resize(positions.size());
  const rgpot::ForceInput in{.nAtoms = numbers.size(),
                             .pos = positions.data(),
                             .atmnrs = numbers.data(),
                             .box = cell.data(),
                             .compute_stress = stress};
  rgpot::ForceOut out{};
  out.F = result.forces.data();
  pot.forceBatch({.nSystems = 1, .in = &in, .out = &out});
  REQUIRE((out.has_stress != 0) == stress);
  result.energy = out.energy;
  std::copy(out.stress, out.stress + 9, result.stress.begin());
  return result;
}

/// Rounding of an energy, in eV. A sum of N terms with absolute sum A is off
/// by at most N u A, with u = 2^-53. A term carries at most 100 rounding
/// errors of its own, and an embedding polynomial of degree eight multiplies
/// those of its density by eight. Kernel and reference both round.
inline double energyBound(const Frame &frame, double copies = 1.0) {
  return 2.0 * 8.0 * (copies * frame.terms + 100.0) * 0x1p-53 * frame.magnitude;
}

/// Rounding of a force component, in eV/Angstrom. No term here changes by
/// more than ten times its size per Angstrom: the steepest exponential is
/// exp(-7.4 r), and a power r^-n changes by n / r, less than 4. The bond terms
/// of water are the exception, because they vanish at their minimum. Their
/// forces are 53 eV/Angstrom^2 times a stretch that is off by a few u, less
/// than what this bound gives for the hundred errors alone.
inline double forceBound(const Frame &frame, double copies = 1.0) {
  return 10.0 * energyBound(frame, copies);
}

/// Rounding of dE/d(strain), in eV: force times distance, summed over pairs
/// inside the cutoff.
inline double strainBound(const Frame &frame, double copies = 1.0) {
  return frame.cutoff * forceBound(frame, copies);
}

/// Energy and forces of two evaluations of the same atoms.
inline void requireEqual(const Result &left, const Result &right,
                         const Frame &frame) {
  using Catch::Matchers::WithinAbs;
  REQUIRE_THAT(left.energy, WithinAbs(right.energy, energyBound(frame)));
  for (std::size_t k = 0; k < left.forces.size(); ++k) {
    INFO("force component " << k);
    REQUIRE_THAT(left.forces[k], WithinAbs(right.forces[k], forceBound(frame)));
  }
}

/// Compares `slope` with a central difference of `value`, whose rounding
/// error is `rounding`. The step from 2 h to h removes three quarters of the
/// truncation error, so the change bounds what is left in the finer one.
template <typename Value>
void requireSlope(Value &&value, double h, double slope, double rounding) {
  const double coarse = (value(2.0 * h) - value(-2.0 * h)) / (4.0 * h);
  const double fine = (value(h) - value(-h)) / (2.0 * h);
  REQUIRE_THAT(fine, Catch::Matchers::WithinAbs(slope, std::abs(fine - coarse) +
                                                           rounding / h));
}

/// Forces and strain derivatives against differences of the energy.
template <typename Pot>
void requireGradient(Pot &pot, const Frame &frame, const Result &result,
                     bool stress) {
  const double step = 1e-4;
  const double rounding = energyBound(frame);
  auto energy = [&](const std::vector<double> &positions,
                    const std::array<double, 9> &cell) {
    return evaluate(pot, frame.numbers, positions, cell, false).energy;
  };
  for (std::size_t k = 0; k < frame.positions.size(); ++k) {
    INFO("force component " << k);
    auto moved = [&](double t) {
      std::vector<double> positions = frame.positions;
      positions[k] += t;
      return energy(positions, frame.cell);
    };
    requireSlope(moved, step, -result.forces[k], rounding);
  }
  const double volume = rgpot::cellVolume(frame.cell.data());
  for (std::size_t k = 0; stress && k < 9; ++k) {
    INFO("stress component " << k);
    auto strained = [&](double t) {
      std::vector<double> positions = frame.positions;
      std::array<double, 9> cell = frame.cell;
      for (std::size_t a = 0; a < positions.size(); a += 3) {
        positions[a + k % 3] += t * positions[a + k / 3];
      }
      for (std::size_t a = 0; a < 9; a += 3) {
        cell[a + k % 3] += t * cell[a + k / 3];
      }
      return energy(positions, cell);
    };
    requireSlope(strained, step / frame.cutoff, volume * result.stress[k],
                 rounding);
  }
}

/// The cell with `copies` of its atoms, repeated along its vectors.
struct Supercell {
  double copies = 1.0;
  std::vector<int> numbers;
  std::vector<double> positions;
  std::array<double, 9> cell{};
};

inline Supercell tiled(const Frame &frame, const std::array<int, 3> &repeat) {
  Supercell wide;
  wide.copies = 1.0 * repeat[0] * repeat[1] * repeat[2];
  for (int a = 0; a < repeat[0]; ++a) {
    for (int b = 0; b < repeat[1]; ++b) {
      for (int c = 0; c < repeat[2]; ++c) {
        wide.numbers.insert(wide.numbers.end(), frame.numbers.begin(),
                            frame.numbers.end());
        for (std::size_t k = 0; k < frame.positions.size(); ++k) {
          wide.positions.push_back(frame.positions[k] + a * frame.cell[k % 3] +
                                   b * frame.cell[3 + k % 3] +
                                   c * frame.cell[6 + k % 3]);
        }
      }
    }
  }
  for (std::size_t k = 0; k < 9; ++k) {
    wide.cell[k] = repeat[k / 3] * frame.cell[k];
  }
  return wide;
}

/// The cell repeated until each pair has at most one image in range.
inline Supercell repeated(const Frame &frame) {
  std::array<int, 3> repeat{};
  for (int axis = 0; axis < 3; ++axis) {
    repeat[axis] = 1 + static_cast<int>(
                           2.0 * frame.cutoff /
                           rgpot::nlist::faceSpacing(frame.cell.data(), axis));
  }
  return tiled(frame, repeat);
}

/// The cell repeated along its first vector to at least 128 atoms, enough for
/// a team of threads. Its other faces stay as close as they are.
inline Supercell elongated(const Frame &frame) {
  const int atoms = static_cast<int>(frame.numbers.size());
  return tiled(frame, {(127 + atoms) / atoms, 1, 1});
}

/// The repeated cell has the same energy per cell, forces and stress. This
/// needs no reference.
template <typename Pot>
void requireSupercell(Pot &pot, const Frame &frame, const Supercell &cell,
                      const Result &result, bool stress) {
  const double copies = cell.copies;
  const Result wide =
      evaluate(pot, cell.numbers, cell.positions, cell.cell, stress);
  using Catch::Matchers::WithinAbs;
  INFO(copies << " copies");
  REQUIRE_THAT(result.energy,
               WithinAbs(wide.energy / copies, energyBound(frame, copies)));
  for (std::size_t k = 0; k < wide.forces.size(); ++k) {
    INFO("force component " << k);
    REQUIRE_THAT(wide.forces[k],
                 WithinAbs(result.forces[k % frame.positions.size()],
                           forceBound(frame, copies)));
  }
  for (std::size_t k = 0; k < 9; ++k) {
    INFO("stress component " << k);
    REQUIRE_THAT(
        result.stress[k],
        WithinAbs(wide.stress[k], strainBound(frame, copies) /
                                      rgpot::cellVolume(frame.cell.data())));
  }
}

/// Each atom may stand for any of its periodic images.
template <typename Pot>
void requireAnyImage(Pot &pot, const Frame &frame, const Result &result) {
  std::vector<double> positions = frame.positions;
  for (std::size_t k = 0; k < positions.size(); ++k) {
    std::size_t digits = k / 3;
    for (std::size_t axis = 0; axis < 3; ++axis, digits /= 3) {
      const double steps = static_cast<double>(digits % 3) - 1.0;
      positions[k] += steps * frame.cell[3 * axis + k % 3];
    }
  }
  INFO("each atom at another image");
  requireEqual(evaluate(pot, frame.numbers, positions, frame.cell, false),
               result, frame);
}

/// Rows of integers with determinant 1 or -1. The rows times the vectors of a
/// cell are other vectors of the same lattice.
using Form = std::array<int, 9>;

inline constexpr std::array<Form, 4> kSlantedForms{{
    {1, 0, 0, 2, 1, 0, -1, 1, 1},
    {1, 0, 0, 17, 1, 0, 5, -11, 1},
    {0, 1, 0, 0, -23, 1, 1, 8, -3},
    {-1, 0, 0, 130, 1, 0, -40, 90, -1},
}};

inline std::array<double, 9> written(const Form &form,
                                     const std::array<double, 9> &cell) {
  std::array<double, 9> out{};
  for (std::size_t r = 0; r < 3; ++r) {
    for (std::size_t c = 0; c < 3; ++c) {
      for (std::size_t k = 0; k < 3; ++k) {
        out[3 * r + c] += form[3 * r + k] * cell[3 * k + c];
      }
    }
  }
  return out;
}

/// What the rounding of a cell in this form adds to that of the short one: a
/// short lattice vector is the difference of vectors this much longer, and
/// the coefficients of the difference grow like the square.
inline double slant(const Form &form) {
  double sum = 0.0;
  for (int v : form) {
    sum += std::abs(v);
  }
  return sum * sum;
}

/// The same lattice in slanted vectors gives the same result.
template <typename Pot>
void requireAnyForm(Pot &pot, const Frame &frame, const Result &result,
                    bool stress) {
  using Catch::Matchers::WithinAbs;
  for (std::size_t f = 0; f < kSlantedForms.size(); ++f) {
    INFO("slanted form " << f);
    const std::array<double, 9> cell = written(kSlantedForms[f], frame.cell);
    const double wider = 1.0 + slant(kSlantedForms[f]);
    const Result other =
        evaluate(pot, frame.numbers, frame.positions, cell, stress);
    REQUIRE_THAT(other.energy,
                 WithinAbs(result.energy, wider * energyBound(frame)));
    for (std::size_t k = 0; k < other.forces.size(); ++k) {
      INFO("force component " << k);
      REQUIRE_THAT(other.forces[k], WithinAbs(result.forces[k],
                                              wider * forceBound(frame)));
    }
    for (std::size_t k = 0; stress && k < 9; ++k) {
      INFO("stress component " << k);
      REQUIRE_THAT(other.stress[k],
                   WithinAbs(result.stress[k],
                             wider * strainBound(frame) /
                                 rgpot::cellVolume(frame.cell.data())));
    }
  }
}

struct PerAtom {
  double energy = 0.0;
  std::vector<double> energies;
  std::vector<double> virials;
};

template <typename Pot>
PerAtom evaluatePerAtom(Pot &pot, const std::vector<int> &numbers,
                        const std::vector<double> &positions,
                        const std::array<double, 9> &cell) {
  PerAtom atoms{.energies = std::vector<double>(numbers.size()),
                .virials = std::vector<double>(6 * numbers.size())};
  std::vector<double> forces(positions.size());
  rgpot::ForceOut out{};
  out.F = forces.data();
  rgpot::invokeForcePerAtom(pot,
                            rgpot::ForceInput{.nAtoms = numbers.size(),
                                              .pos = positions.data(),
                                              .atmnrs = numbers.data(),
                                              .box = cell.data()},
                            &out,
                            {atoms.energies.data(), atoms.virials.data()});
  atoms.energy = out.energy;
  return atoms;
}

/// The per-atom terms add up to the totals, and are those of the same atom in
/// the repeated cells.
template <typename Pot>
void requirePerAtom(Pot &pot, const Frame &frame, const Result &result,
                    bool stress) {
  using Catch::Matchers::WithinAbs;
  const PerAtom atoms =
      evaluatePerAtom(pot, frame.numbers, frame.positions, frame.cell);
  const std::size_t n = frame.numbers.size();
  double energy = 0.0;
  std::array<double, 6> virial{};
  for (std::size_t a = 0; a < n; ++a) {
    energy += atoms.energies[a];
    for (std::size_t k = 0; k < 6; ++k) {
      virial[k] += atoms.virials[6 * a + k];
    }
  }
  REQUIRE_THAT(atoms.energy, WithinAbs(result.energy, energyBound(frame)));
  REQUIRE_THAT(energy, WithinAbs(result.energy, energyBound(frame)));
  const std::array<std::size_t, 6> voigt{0, 4, 8, 5, 2, 1};
  const double volume = rgpot::cellVolume(frame.cell.data());
  for (std::size_t k = 0; stress && k < 6; ++k) {
    INFO("virial component " << k);
    REQUIRE_THAT(virial[k], WithinAbs(-volume * result.stress[voigt[k]],
                                      strainBound(frame)));
  }
  for (const Supercell &cell : {repeated(frame), elongated(frame)}) {
    const PerAtom wide =
        evaluatePerAtom(pot, cell.numbers, cell.positions, cell.cell);
    for (std::size_t a = 0; a < wide.energies.size(); ++a) {
      INFO("atom " << a << " of " << cell.copies << " copies");
      REQUIRE_THAT(
          wide.energies[a],
          WithinAbs(atoms.energies[a % n], energyBound(frame, cell.copies)));
      for (std::size_t k = 0; k < 6; ++k) {
        REQUIRE_THAT(wide.virials[6 * a + k],
                     WithinAbs(atoms.virials[6 * (a % n) + k],
                               strainBound(frame, cell.copies)));
      }
    }
  }
}

/// Every frame of `file` against its reference, against differences of the
/// energy, against other images of its atoms, against the same lattice in
/// slanted vectors and against repeated cells. A potential with per-atom
/// output has that checked as well. A kernel that is given three edges in
/// place of a cell says so with a member `kEdgesOnly`.
template <typename Pot> void requireFrames(Pot &&pot, const std::string &file) {
  using Catch::Matchers::WithinAbs;
  const bool stress = pot.caps().stress;
  for (const Frame &frame : load(file)) {
    DYNAMIC_SECTION(file << " " << frame.name) {
      const Result plain =
          evaluate(pot, frame.numbers, frame.positions, frame.cell, false);
      const Result result =
          evaluate(pot, frame.numbers, frame.positions, frame.cell, stress);
      REQUIRE_THAT(result.energy, WithinAbs(frame.energy, energyBound(frame)));
      REQUIRE_THAT(plain.energy, WithinAbs(result.energy, energyBound(frame)));
      for (std::size_t k = 0; k < frame.forces.size(); ++k) {
        INFO("force component " << k);
        REQUIRE_THAT(result.forces[k],
                     WithinAbs(frame.forces[k], forceBound(frame)));
        REQUIRE_THAT(plain.forces[k],
                     WithinAbs(result.forces[k], forceBound(frame)));
      }
      for (std::size_t k = 0; stress && k < 9; ++k) {
        INFO("stress component " << k);
        REQUIRE_THAT(result.stress[k],
                     WithinAbs(frame.stress[k],
                               strainBound(frame) /
                                   rgpot::cellVolume(frame.cell.data())));
      }
      requireGradient(pot, frame, result, stress);
      requireAnyImage(pot, frame, result);
      if constexpr (!requires { std::remove_cvref_t<Pot>::kEdgesOnly; }) {
        requireAnyForm(pot, frame, result, stress);
      }
      requireSupercell(pot, frame, repeated(frame), result, stress);
      requireSupercell(pot, frame, elongated(frame), result, stress);
      if constexpr (rgpot::PerAtomPotential<std::remove_cvref_t<Pot>>) {
        requirePerAtom(pot, frame, result, stress);
      }
    }
  }
}

/// The frame of that name.
inline Frame frameOf(const std::string &file, const std::string &name) {
  for (const Frame &frame : load(file)) {
    if (frame.name == name) {
      return frame;
    }
  }
  FAIL(file << " has no frame " << name);
  return {};
}

/// A third edge of length zero gives what an edge longer than every bond
/// gives.
template <typename Pot>
void requireOpenEdge(Pot &&pot, const std::string &file,
                     const std::string &name) {
  Frame frame = frameOf(file, name);
  const auto along = [&](double edge) {
    frame.cell[8] = edge;
    return evaluate(pot, frame.numbers, frame.positions, frame.cell, false);
  };
  requireEqual(along(0.0), along(100.0), frame);
}

/// A wide cell keeps its list. A short one is summed over its images without
/// a list, and `listReused()` says so. The wide cell after it has the bits of
/// `fresh`, a potential without an earlier call.
template <typename Pot>
void requireListDropped(Pot &pot, Pot &fresh, const Frame &frame) {
  Supercell wide = repeated(frame);
  const auto widely = [&](Pot &called) {
    return evaluate(called, wide.numbers, wide.positions, wide.cell, false);
  };
  widely(pot);
  widely(pot);
  REQUIRE(pot.listReused());
  evaluate(pot, frame.numbers, frame.positions, frame.cell, false);
  REQUIRE_FALSE(pot.listReused());
  // In reverse order the same atoms have another list.
  const std::size_t n = wide.numbers.size();
  for (std::size_t a = 0; a < n / 2; ++a) {
    std::swap(wide.numbers[a], wide.numbers[n - 1 - a]);
    std::swap_ranges(&wide.positions[3 * a], &wide.positions[3 * a] + 3,
                     &wide.positions[3 * (n - 1 - a)]);
  }
  const Result after = widely(pot);
  REQUIRE_FALSE(pot.listReused());
  const Result first = widely(fresh);
  REQUIRE(after.energy == first.energy);
  REQUIRE(after.forces == first.forces);
}

} // namespace image_sums
