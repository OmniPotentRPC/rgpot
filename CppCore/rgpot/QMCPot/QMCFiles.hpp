#pragma once
// MIT License
// Copyright 2023--present rgpot developers

/**
 * @file QMCFiles.hpp
 * @brief QMCPACK deck text, scalar.dat parsing and the blocking estimate,
 * with no process handling.
 *
 * Pure functions, so the deck QMCPot hands QMCPACK and the statistics of
 * what QMCPACK wrote back can be checked without a QMCPACK installation.
 *
 * The standard error follows Flyvbjerg and Petersen, J. Chem. Phys. 91, 461
 * (1989): the series is reblocked by pairs and the error estimate of the
 * mean is read where it stops growing. The equilibration length, when the
 * caller leaves it open, is the truncation point of the marginal standard
 * error rule of White, Simulation 69, 323 (1997).
 */

#include <cstddef>
#include <cstdint>
#include <optional>
#include <string>
#include <vector>

namespace rgpot::qmc {

/// The columns of a scalar.dat the estimate reads, one entry per block, in
/// the unit QMCPACK wrote.
struct ScalarSeries {
  std::vector<double> energy;    ///< LocalEnergy.
  std::vector<double> energy_sq; ///< LocalEnergy_sq.
  std::vector<double> weight;    ///< BlockWeight.
};

/// One level of the blocking transformation.
struct BlockingLevel {
  std::size_t blocks = 0;        ///< Blocks at this level.
  double standard_error = 0.0;   ///< Standard error of the mean.
  double error_of_error = 0.0;   ///< Uncertainty of standard_error.
};

/// The weighted mean of a series and its standard error.
struct EnergyEstimate {
  double mean = 0.0;           ///< Weighted mean of LocalEnergy.
  double standard_error = 0.0; ///< Plateau value of the blocking estimate.
  /// Standard error with every block taken as independent (level 0).
  double naive_standard_error = 0.0;
  /// Weighted mean of LocalEnergy_sq minus mean squared.
  double local_energy_variance = 0.0;
  /// Blocks kept times (naive_standard_error / standard_error)^2, at least 1.
  std::uint64_t effective_samples = 0;
  std::size_t equilibration = 0; ///< Leading blocks discarded.
  std::size_t blocks = 0;        ///< Blocks kept.
  std::size_t plateau_level = 0; ///< Index into levels of the value reported.
  /// False when the level reported has fewer than kMinPlateauBlocks blocks:
  /// the estimate was still growing and standard_error is a lower bound.
  bool plateau = false;
  std::vector<BlockingLevel> levels; ///< Level 0 first.
};

/// Fewest blocks a series must keep after equilibration.
inline constexpr std::size_t kMinBlocks = 16;
/// Fewest blocks the plateau level must hold for EnergyEstimate::plateau.
inline constexpr std::size_t kMinPlateauBlocks = 16;

/// Parse the text of a scalar.dat. The first line that starts with `#` names
/// the columns; LocalEnergy, LocalEnergy_sq and BlockWeight are read by name
/// and the other columns are skipped. Throws std::runtime_error naming the
/// first thing that does not fit: no header, a missing column, a row with
/// another number of fields, a field that is not a finite number, a weight
/// that is not positive, or no rows.
ScalarSeries parseScalarDat(const std::string &text);

/// Leading blocks to discard, by the marginal standard error rule: the
/// truncation point d, at most half the series, that minimises the squared
/// standard error of the mean of the remaining blocks.
std::size_t equilibrationLength(const std::vector<double> &energy);

/// Weighted mean and blocking standard error of the blocks after the first
/// @p discard. Throws std::runtime_error when fewer than kMinBlocks remain
/// or the kept energies do not vary.
EnergyEstimate blockingEstimate(const ScalarSeries &series,
                                std::size_t discard);

/// blockingEstimate after discarding @p equilibration_blocks, or after
/// equilibrationLength when that count is zero.
EnergyEstimate estimateEnergy(const ScalarSeries &series,
                              std::size_t equilibration_blocks);

/// The values a deck template can ask for besides the geometry.
struct DeckValues {
  std::string method = "dmc";
  std::uint32_t walkers = 0;        ///< 0: not set.
  double time_step = 0.0;           ///< 0: not set.
  double target_uncertainty = 0.0;  ///< 0: not set.
  std::uint32_t blocks = 0;         ///< 0: not set.
  std::optional<std::int64_t> orbital_key;
  /// Path with `@RGPOT_ORBITAL_KEY@`; empty: not set.
  std::string orbital_file_template;
};

/// The orbital file @p values selects: orbital_file_template with every
/// `@RGPOT_ORBITAL_KEY@` replaced by the key. Throws std::invalid_argument
/// when the template or the key is not set.
std::string orbitalFile(const DeckValues &values);

/// The deck for one geometry. Positions and box are Angstrom and are written
/// in bohr, QMCPACK's length unit. The template must hold
/// `@RGPOT_POSITIONS@`. Throws std::invalid_argument for a template without
/// it, for a token whose value is not set, for an `@RGPOT_...@` token this
/// function does not know, and for an atomic number without a symbol.
std::string renderDeck(const std::string &deck_template,
                       const DeckValues &values, std::size_t n_atoms,
                       const double *pos_angstrom, const int *atomic_numbers,
                       const double *box_angstrom);

/// One argument of the command with `@RGPOT_INPUT@` and `@RGPOT_WORKDIR@`
/// replaced.
std::string renderArgument(const std::string &argument,
                           const std::string &input,
                           const std::string &workdir);

/// The last @p max_bytes bytes of @p path, cut at a line start where one
/// exists. A file that cannot be read gives a note saying so; this never
/// throws.
std::string fileTail(const std::string &path, std::size_t max_bytes);

} // namespace rgpot::qmc
