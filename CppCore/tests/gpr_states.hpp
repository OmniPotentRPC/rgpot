#pragma once
// MIT License
// Copyright 2023--present rgpot developers
//
// The trained states under data/gpr: the arrays that gpridge's own writer put
// into gp-state.npz, kept as text, and what the model that was saved predicts.

#include <algorithm>
#include <bit>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <map>
#include <ostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "npy_io.hpp"
#include "rgpot/NpzReader.hpp"

namespace rgpot::testgpr {

using NpzArrays = std::map<std::string, npz::Array>;

/// Writes arrays as text. A record is a line with the name, the element type
/// and the extents, then the values in C order, one row to a line. Bytes that
/// are text follow in quotes, with \n for a line end.
inline void writeArrays(std::ostream &out, const NpzArrays &arrays) {
  for (const auto &[name, array] : arrays) {
    out << name << ' ' << array.descr;
    for (const std::size_t extent : array.shape) {
      out << ' ' << extent;
    }
    out << '\n';
    if (array.descr == "|u1" &&
        std::all_of(array.bytes.begin(), array.bytes.end(), [](auto byte) {
          return byte == '\n' || (byte >= ' ' && byte < 127);
        })) {
      out << '"';
      for (const char c : array.text()) {
        out << (c == '\n' ? std::string("\\n") : std::string(1, c));
      }
      out << "\"\n";
      continue;
    }
    std::vector<std::string> words;
    if (array.descr == "<f8") {
      for (const double value : array.f64()) {
        char word[32];
        std::snprintf(word, sizeof word, "%.17g", value);
        words.emplace_back(word);
      }
    } else {
      for (const std::int64_t value : array.integers()) {
        words.push_back(std::to_string(value));
      }
    }
    for (std::size_t i = 0; i < words.size(); ++i) {
      out << words[i] << ((i + 1) % array.shape.back() == 0 ? '\n' : ' ');
    }
  }
}

/// Reads back what writeArrays wrote. Lines that start with # are comments.
inline NpzArrays readArrays(const std::string &path) {
  std::ifstream in(path);
  if (!in) {
    throw std::runtime_error("cannot read " + path);
  }
  NpzArrays out;
  for (std::string line; std::getline(in, line);) {
    if (line.empty() || line.front() == '#') {
      continue;
    }
    std::istringstream head(line);
    std::string name;
    npz::Array array;
    head >> name >> array.descr;
    for (std::size_t extent = 0; head >> extent;) {
      array.shape.push_back(extent);
    }
    array.label = path + ": " + name;
    const auto item = static_cast<std::size_t>(array.descr.back() - '0');
    while (array.bytes.size() < item * array.size() && std::getline(in, line)) {
      if (line.front() == '"') {
        for (std::size_t i = 1; i + 1 < line.size(); ++i) {
          const bool escaped = line[i] == '\\';
          array.bytes.push_back(
              static_cast<std::uint8_t>(escaped ? '\n' : line[i]));
          i += escaped ? 1 : 0;
        }
        continue;
      }
      std::istringstream row(line);
      for (std::string word; row >> word;) {
        const auto bits =
            array.descr == "<f8"
                ? std::bit_cast<std::uint64_t>(std::stod(word))
                : static_cast<std::uint64_t>(std::stoll(word));
        for (std::size_t byte = 0; byte < item; ++byte) {
          array.bytes.push_back(static_cast<std::uint8_t>(bits >> (8 * byte)));
        }
      }
    }
    if (array.bytes.size() != item * array.size()) {
      array.fail("does not fill its shape " + array.shapeText());
    }
    out.emplace(name, std::move(array));
  }
  return out;
}

/// What an atom is to a model. One that is left out is frozen and enters no
/// covariance.
enum class Role { Moving, Frozen, Left };

/// A state under data/gpr, as dump_gpr_states.cc wrote it.
struct StoredState {
  std::string name;
  std::vector<Role> roles;
  bool morse = false;

  [[nodiscard]] std::vector<int> frozen() const {
    std::vector<int> out;
    for (const Role role : roles) {
      out.push_back(role == Role::Moving ? 0 : 1);
    }
    return out;
  }
};

inline std::vector<StoredState> storedStates() {
  const std::vector<Role> all(5, Role::Moving);
  return {{"moving", all, false},
          {"morse", all, true},
          {"frozen",
           {Role::Moving, Role::Moving, Role::Frozen, Role::Frozen, Role::Left},
           false}};
}

/// In a file under data/gpr, the names of the predictions start with this.
inline const std::string kPredicted = "predicted_";

inline std::string storedPath(const std::string &name) {
  return "CppCore/tests/data/gpr/" + name + ".txt";
}

/// The arrays of the trained state @p name.
inline NpzArrays stateOf(const std::string &name) {
  NpzArrays out = readArrays(storedPath(name));
  std::erase_if(out, [](const auto &entry) {
    return entry.first.starts_with(kPredicted);
  });
  return out;
}

/// The same as the members of an archive, for a test to change one of them.
inline std::map<std::string, std::vector<std::uint8_t>>
payloadsOf(const NpzArrays &arrays) {
  std::map<std::string, std::vector<std::uint8_t>> out;
  for (const auto &[name, array] : arrays) {
    out[name] = testio::npy_payload(array.descr, array.shape, array.bytes);
  }
  return out;
}

/// What gpridge predicted from a state before it saved it.
struct Prediction {
  std::vector<double> x; ///< Every atom.
  double energy = 0.0;
  std::vector<double> gradient; ///< Over the atoms that move.
};

inline std::vector<Prediction> predictionsOf(const std::string &name) {
  const NpzArrays arrays = readArrays(storedPath(name));
  const auto row = [&](const char *array, std::size_t at) {
    const auto &from = arrays.at(kPredicted + array);
    const auto values = from.f64();
    const auto first = values.begin() +
                       static_cast<std::ptrdiff_t>(at * from.shape.at(1));
    return std::vector<double>(
        first, first + static_cast<std::ptrdiff_t>(from.shape.at(1)));
  };
  const auto energies = arrays.at(kPredicted + "E").f64();
  std::vector<Prediction> out;
  for (std::size_t q = 0; q < energies.size(); ++q) {
    out.push_back({row("R", q), energies[q], row("G", q)});
  }
  return out;
}

} // namespace rgpot::testgpr
