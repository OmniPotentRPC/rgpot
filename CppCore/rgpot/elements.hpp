// MIT License
// Copyright 2023--present rgpot developers
#pragma once

#include <array>
#include <cstddef>
#include <stdexcept>
#include <string>
#include <string_view>

namespace rgpot::elements {

inline constexpr std::array<std::string_view, 118> symbols = {
    "H",  "He", "Li", "Be", "B",  "C",  "N",  "O",  "F",  "Ne", "Na", "Mg",
    "Al", "Si", "P",  "S",  "Cl", "Ar", "K",  "Ca", "Sc", "Ti", "V",  "Cr",
    "Mn", "Fe", "Co", "Ni", "Cu", "Zn", "Ga", "Ge", "As", "Se", "Br", "Kr",
    "Rb", "Sr", "Y",  "Zr", "Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd",
    "In", "Sn", "Sb", "Te", "I",  "Xe", "Cs", "Ba", "La", "Ce", "Pr", "Nd",
    "Pm", "Sm", "Eu", "Gd", "Tb", "Dy", "Ho", "Er", "Tm", "Yb", "Lu", "Hf",
    "Ta", "W",  "Re", "Os", "Ir", "Pt", "Au", "Hg", "Tl", "Pb", "Bi", "Po",
    "At", "Rn", "Fr", "Ra", "Ac", "Th", "Pa", "U",  "Np", "Pu", "Am", "Cm",
    "Bk", "Cf", "Es", "Fm", "Md", "No", "Lr", "Rf", "Db", "Sg", "Bh", "Hs",
    "Mt", "Ds", "Rg", "Cn", "Nh", "Fl", "Mc", "Lv", "Ts", "Og"};

inline int atomicNumber(std::string_view symbol) noexcept {
  for (std::size_t i = 0; i < symbols.size(); ++i)
    if (symbols[i] == symbol)
      return static_cast<int>(i) + 1;
  return 0;
}

/// An atomic number as an error message shows it, "Cu (29)", or the bare
/// number when no element has it.
inline std::string label(int z) {
  const auto count = static_cast<int>(symbols.size());
  const std::string number = std::to_string(z);
  return z < 1 || z > count
             ? number
             : std::string(symbols[static_cast<std::size_t>(z) - 1]) + " (" +
                   number + ")";
}

/// Throws std::invalid_argument unless atoms @p first to @p last (exclusive)
/// are all of element @p z. The message names @p potential, the first atom of
/// another element and the @p rule it breaks. A null @p atomic_numbers names
/// no element: the caller answers for the atoms, and nothing is checked.
inline void require(std::string_view potential, const int *atomic_numbers,
                    std::size_t first, std::size_t last, int z,
                    std::string_view rule) {
  if (atomic_numbers == nullptr) {
    return;
  }
  for (std::size_t i = first; i < last; ++i) {
    if (atomic_numbers[i] != z) {
      throw std::invalid_argument(std::string(potential) + ": atom " +
                                  std::to_string(i) + " is " +
                                  label(atomic_numbers[i]) + ", not " +
                                  label(z) + "; " + std::string(rule));
    }
  }
}

} // namespace rgpot::elements
