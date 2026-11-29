// MIT License
// Copyright 2023--present rgpot developers

#include "rgpot/QMCPot/QMCFiles.hpp"

#include "rgpot/elements.hpp"
#include "rgpot/units.hpp"

#include <algorithm>
#include <cerrno>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <locale>
#include <locale.h>
#if defined(__APPLE__) || defined(__FreeBSD__)
#include <xlocale.h>
#endif
#include <sstream>
#include <stdexcept>

namespace rgpot::qmc {

namespace {

[[noreturn]] void malformed(const std::string &what) {
  throw std::runtime_error("QMCPot: malformed scalar.dat: " + what);
}

locale_t cLocale() {
  static const locale_t loc = ::newlocale(LC_NUMERIC_MASK, "C", nullptr);
  if (loc == nullptr) {
    throw std::runtime_error("QMCPot: could not create the C locale");
  }
  return loc;
}

std::vector<std::string> splitWords(const std::string &line) {
  std::vector<std::string> words;
  std::istringstream in(line);
  in.imbue(std::locale::classic());
  std::string word;
  while (in >> word) {
    words.push_back(word);
  }
  return words;
}

double parseReal(const std::string &token, std::size_t row, const char *name) {
  errno = 0;
  char *end = nullptr;
  const double value = ::strtod_l(token.c_str(), &end, cLocale());
  if (end == token.c_str() || *end != '\0' || !std::isfinite(value)) {
    malformed(std::string(name) + " '" + token + "' in data row " +
              std::to_string(row) + " is not a finite number");
  }
  return value;
}

/// Standard error of the weighted mean of one level, with its own
/// uncertainty.
BlockingLevel levelOf(const std::vector<double> &x,
                      const std::vector<double> &w) {
  const std::size_t n = x.size();
  double total = 0.0;
  double sum = 0.0;
  for (std::size_t i = 0; i < n; ++i) {
    total += w[i];
    sum += w[i] * x[i];
  }
  const double mean = sum / total;
  double scatter = 0.0;
  for (std::size_t i = 0; i < n; ++i) {
    const double d = w[i] * (x[i] - mean);
    scatter += d * d;
  }
  const double nd = static_cast<double>(n);
  BlockingLevel level;
  level.blocks = n;
  level.standard_error =
      std::sqrt(scatter / (total * total) * nd / (nd - 1.0));
  level.error_of_error = level.standard_error / std::sqrt(2.0 * (nd - 1.0));
  return level;
}

void replaceAll(std::string &text, const std::string &token,
                const std::string &value) {
  std::size_t at = 0;
  while ((at = text.find(token, at)) != std::string::npos) {
    text.replace(at, token.size(), value);
    at += value.size();
  }
}

bool holds(const std::string &text, const char *token) {
  return text.find(token) != std::string::npos;
}

/// The shortest of 15 and 17 significant digits that reads back as @p value.
std::string realText(double value) {
  for (const int digits : {15, 17}) {
    std::ostringstream out;
    out.imbue(std::locale::classic());
    out << std::setprecision(digits) << value;
    const std::string text = out.str();
    if (digits == 17 || ::strtod_l(text.c_str(), nullptr, cLocale()) == value) {
      return text;
    }
  }
  return {};
}

[[noreturn]] void unset(const char *token, const char *field) {
  throw std::invalid_argument(std::string("QMCPot: the deck template holds ") +
                              token + " and " + field + " is not set");
}

} // namespace

ScalarSeries parseScalarDat(const std::string &text) {
  std::istringstream lines(text);
  std::string line;
  std::size_t energy_col = 0;
  std::size_t energy_sq_col = 0;
  std::size_t weight_col = 0;
  std::size_t columns = 0;
  bool header = false;
  ScalarSeries series;
  std::size_t row = 0;
  while (std::getline(lines, line)) {
    const auto first = line.find_first_not_of(" \t\r");
    if (first == std::string::npos) {
      continue;
    }
    if (line[first] == '#') {
      if (header) {
        continue;
      }
      const auto names = splitWords(line.substr(first + 1));
      const auto column = [&](const char *name) {
        const auto it = std::find(names.begin(), names.end(), name);
        if (it == names.end()) {
          malformed(std::string("the header names no ") + name + " column");
        }
        return static_cast<std::size_t>(it - names.begin());
      };
      energy_col = column("LocalEnergy");
      energy_sq_col = column("LocalEnergy_sq");
      weight_col = column("BlockWeight");
      columns = names.size();
      header = true;
      continue;
    }
    if (!header) {
      malformed("data before the header line");
    }
    ++row;
    const auto fields = splitWords(line);
    if (fields.size() != columns) {
      malformed("data row " + std::to_string(row) + " has " +
                std::to_string(fields.size()) + " fields, the header names " +
                std::to_string(columns));
    }
    series.energy.push_back(parseReal(fields[energy_col], row, "LocalEnergy"));
    series.energy_sq.push_back(
        parseReal(fields[energy_sq_col], row, "LocalEnergy_sq"));
    const double weight = parseReal(fields[weight_col], row, "BlockWeight");
    if (!(weight > 0.0)) {
      malformed("BlockWeight in data row " + std::to_string(row) +
                " is not positive");
    }
    series.weight.push_back(weight);
  }
  if (!header) {
    malformed("no header line");
  }
  if (series.energy.empty()) {
    malformed("no data rows");
  }
  return series;
}

std::size_t equilibrationLength(const std::vector<double> &energy) {
  const std::size_t n = energy.size();
  if (n < 2) {
    return 0;
  }
  // Suffix sums give the scatter of energy[d..n) for every d in one pass.
  std::vector<double> sum(n + 1, 0.0);
  std::vector<double> sum_sq(n + 1, 0.0);
  // Deviations from the last value keep the squares small.
  const double origin = energy[n - 1];
  for (std::size_t i = n; i-- > 0;) {
    const double v = energy[i] - origin;
    sum[i] = sum[i + 1] + v;
    sum_sq[i] = sum_sq[i + 1] + v * v;
  }
  std::size_t best = 0;
  double best_value = 0.0;
  for (std::size_t d = 0; d <= n / 2; ++d) {
    const double kept = static_cast<double>(n - d);
    const double scatter = sum_sq[d] - sum[d] * sum[d] / kept;
    const double value = scatter / (kept * kept);
    if (d == 0 || value < best_value) {
      best = d;
      best_value = value;
    }
  }
  return best;
}

EnergyEstimate blockingEstimate(const ScalarSeries &series,
                                std::size_t discard) {
  const std::size_t total = series.energy.size();
  if (series.energy_sq.size() != total || series.weight.size() != total) {
    throw std::runtime_error("QMCPot: the series columns differ in length");
  }
  if (discard > total || total - discard < kMinBlocks) {
    throw std::runtime_error(
        "QMCPot: " + std::to_string(total) + " blocks with " +
        std::to_string(discard) + " discarded leave fewer than " +
        std::to_string(kMinBlocks) + " for the estimate");
  }
  using diff = std::vector<double>::difference_type;
  std::vector<double> x(series.energy.begin() + static_cast<diff>(discard),
                        series.energy.end());
  std::vector<double> w(series.weight.begin() + static_cast<diff>(discard),
                        series.weight.end());

  EnergyEstimate estimate;
  estimate.equilibration = discard;
  estimate.blocks = x.size();
  double weight = 0.0;
  double sum = 0.0;
  double sum_sq = 0.0;
  for (std::size_t i = 0; i < x.size(); ++i) {
    weight += w[i];
    sum += w[i] * x[i];
    sum_sq += w[i] * series.energy_sq[discard + i];
  }
  estimate.mean = sum / weight;
  estimate.local_energy_variance =
      sum_sq / weight - estimate.mean * estimate.mean;

  while (x.size() >= 2) {
    estimate.levels.push_back(levelOf(x, w));
    // Merge neighbours; an odd block at the end is dropped.
    const std::size_t half = x.size() / 2;
    for (std::size_t i = 0; i < half; ++i) {
      const double pair = w[2 * i] + w[2 * i + 1];
      x[i] = (w[2 * i] * x[2 * i] + w[2 * i + 1] * x[2 * i + 1]) / pair;
      w[i] = pair;
    }
    x.resize(half);
    w.resize(half);
  }
  estimate.naive_standard_error = estimate.levels.front().standard_error;
  if (!(estimate.naive_standard_error > 0.0)) {
    throw std::runtime_error(
        "QMCPot: the kept blocks all hold the same energy, so the series "
        "has no standard error");
  }

  // The plateau is the first level that no later level exceeds by more than
  // that later level's own uncertainty.
  const std::size_t count = estimate.levels.size();
  std::size_t chosen = count - 1;
  for (std::size_t k = 0; k < count; ++k) {
    bool settled = true;
    for (std::size_t j = k + 1; j < count; ++j) {
      if (estimate.levels[j].standard_error -
              estimate.levels[j].error_of_error >
          estimate.levels[k].standard_error) {
        settled = false;
        break;
      }
    }
    if (settled) {
      chosen = k;
      break;
    }
  }
  estimate.plateau_level = chosen;
  estimate.standard_error = estimate.levels[chosen].standard_error;
  estimate.plateau = estimate.levels[chosen].blocks >= kMinPlateauBlocks;
  const double ratio = estimate.naive_standard_error / estimate.standard_error;
  const double effective =
      static_cast<double>(estimate.blocks) * ratio * ratio;
  estimate.effective_samples =
      effective < 1.0 ? 1U
                      : static_cast<std::uint64_t>(std::min(
                            std::floor(effective + 0.5),
                            static_cast<double>(estimate.blocks)));
  return estimate;
}

EnergyEstimate estimateEnergy(const ScalarSeries &series,
                              std::size_t equilibration_blocks) {
  const std::size_t discard = equilibration_blocks != 0
                                  ? equilibration_blocks
                                  : equilibrationLength(series.energy);
  return blockingEstimate(series, discard);
}

std::string orbitalFile(const DeckValues &values) {
  if (values.orbital_file_template.empty()) {
    throw std::invalid_argument(
        "QMCPot: an orbital file is asked for and orbitalFileTemplate is "
        "not set");
  }
  if (!values.orbital_key) {
    throw std::invalid_argument(
        "QMCPot: an orbital file is asked for and the request carries no "
        "orbital key");
  }
  std::string path = values.orbital_file_template;
  replaceAll(path, "@RGPOT_ORBITAL_KEY@", std::to_string(*values.orbital_key));
  return path;
}

std::string renderDeck(const std::string &deck_template,
                       const DeckValues &values, std::size_t n_atoms,
                       const double *pos_angstrom, const int *atomic_numbers,
                       const double *box_angstrom) {
  if (!holds(deck_template, "@RGPOT_POSITIONS@")) {
    throw std::invalid_argument(
        "QMCPot: the deck template holds no @RGPOT_POSITIONS@ token");
  }
  std::string deck = deck_template;

  std::ostringstream positions;
  positions.imbue(std::locale::classic());
  positions << std::setprecision(17);
  std::string ids;
  for (std::size_t i = 0; i < n_atoms; ++i) {
    const int z = atomic_numbers[i];
    if (z < 1 || z > static_cast<int>(elements::symbols.size())) {
      throw std::invalid_argument("QMCPot: atomic number " +
                                  std::to_string(z) +
                                  " has no element symbol");
    }
    if (i != 0) {
      positions << '\n';
      ids += ' ';
    }
    ids += std::string(elements::symbols[static_cast<std::size_t>(z) - 1]);
    positions << pos_angstrom[3 * i] * units::ANGSTROM_TO_BOHR << ' '
              << pos_angstrom[3 * i + 1] * units::ANGSTROM_TO_BOHR << ' '
              << pos_angstrom[3 * i + 2] * units::ANGSTROM_TO_BOHR;
  }
  // The orbital file is expanded first: its template holds the key token.
  if (holds(deck, "@RGPOT_ORBITAL_FILE@")) {
    replaceAll(deck, "@RGPOT_ORBITAL_FILE@", orbitalFile(values));
  }
  if (holds(deck, "@RGPOT_ORBITAL_KEY@")) {
    if (!values.orbital_key) {
      unset("@RGPOT_ORBITAL_KEY@", "the orbital key of the request");
    }
    replaceAll(deck, "@RGPOT_ORBITAL_KEY@",
               std::to_string(*values.orbital_key));
  }
  if (holds(deck, "@RGPOT_LATTICE@")) {
    if (box_angstrom == nullptr) {
      unset("@RGPOT_LATTICE@", "the box");
    }
    std::ostringstream lattice;
    lattice.imbue(std::locale::classic());
    lattice << std::setprecision(17);
    for (int r = 0; r < 3; ++r) {
      lattice << (r == 0 ? "" : "\n")
              << box_angstrom[3 * r] * units::ANGSTROM_TO_BOHR << ' '
              << box_angstrom[3 * r + 1] * units::ANGSTROM_TO_BOHR << ' '
              << box_angstrom[3 * r + 2] * units::ANGSTROM_TO_BOHR;
    }
    replaceAll(deck, "@RGPOT_LATTICE@", lattice.str());
  }
  if (holds(deck, "@RGPOT_WALKERS@")) {
    if (values.walkers == 0) {
      unset("@RGPOT_WALKERS@", "walkers");
    }
    replaceAll(deck, "@RGPOT_WALKERS@", std::to_string(values.walkers));
  }
  if (holds(deck, "@RGPOT_TIMESTEP@")) {
    if (!(values.time_step > 0.0)) {
      unset("@RGPOT_TIMESTEP@", "timeStep");
    }
    replaceAll(deck, "@RGPOT_TIMESTEP@", realText(values.time_step));
  }
  if (holds(deck, "@RGPOT_BLOCKS@")) {
    if (values.blocks == 0) {
      unset("@RGPOT_BLOCKS@", "maxBlocks");
    }
    replaceAll(deck, "@RGPOT_BLOCKS@", std::to_string(values.blocks));
  }
  if (holds(deck, "@RGPOT_TARGET_UNCERTAINTY@")) {
    if (!(values.target_uncertainty > 0.0)) {
      unset("@RGPOT_TARGET_UNCERTAINTY@", "targetEnergyUncertainty");
    }
    replaceAll(deck, "@RGPOT_TARGET_UNCERTAINTY@",
               realText(values.target_uncertainty));
  }
  replaceAll(deck, "@RGPOT_METHOD@", values.method);
  replaceAll(deck, "@RGPOT_NATOMS@", std::to_string(n_atoms));
  replaceAll(deck, "@RGPOT_IONIDS@", ids);
  replaceAll(deck, "@RGPOT_POSITIONS@", positions.str());

  const auto left = deck.find("@RGPOT_");
  if (left != std::string::npos) {
    const auto end = deck.find('@', left + 1);
    throw std::invalid_argument(
        "QMCPot: the deck template holds the unknown token " +
        deck.substr(left, end == std::string::npos ? 32 : end - left + 1));
  }
  return deck;
}

std::string renderArgument(const std::string &argument,
                           const std::string &input,
                           const std::string &workdir) {
  std::string out = argument;
  replaceAll(out, "@RGPOT_INPUT@", input);
  replaceAll(out, "@RGPOT_WORKDIR@", workdir);
  return out;
}

std::string fileTail(const std::string &path, std::size_t max_bytes) {
  std::ifstream in(path, std::ios::binary);
  if (!in) {
    return "(" + path + " could not be read)";
  }
  in.seekg(0, std::ios::end);
  const std::streamoff size = in.tellg();
  if (size <= 0) {
    return "(empty)";
  }
  const std::streamoff keep =
      size < static_cast<std::streamoff>(max_bytes)
          ? size
          : static_cast<std::streamoff>(max_bytes);
  in.seekg(size - keep, std::ios::beg);
  std::string tail(static_cast<std::size_t>(keep), '\0');
  in.read(tail.data(), keep);
  tail.resize(static_cast<std::size_t>(in.gcount()));
  if (keep < size) {
    const auto cut = tail.find('\n');
    if (cut != std::string::npos && cut + 1 < tail.size()) {
      tail.erase(0, cut + 1);
    }
  }
  while (!tail.empty() && (tail.back() == '\n' || tail.back() == '\r')) {
    tail.pop_back();
  }
  return tail.empty() ? "(empty)" : tail;
}

} // namespace rgpot::qmc
