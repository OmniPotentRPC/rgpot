#pragma once
// MIT License
// Copyright 2023--present rgpot developers

/**
 * @file QMCPot.hpp
 * @brief QMCPACK energy with a statistical error bar behind the Potential
 * interface.
 *
 * Each call writes a deck from the configured template with the geometry
 * substituted, runs the configured command as a child process in a run
 * directory of its own, and reads the scalar.dat of the last series QMCPACK
 * wrote. The energy is the weighted mean of LocalEnergy after the
 * equilibration blocks are discarded, and its standard error is the plateau
 * of the Flyvbjerg-Petersen blocking estimate. QMCPACK is neither linked nor
 * loaded.
 *
 * No forces are returned: every entry of ForceOut::F is a quiet NaN, so a
 * caller that reads them cannot mistake them for a stationary point.
 * ForceOut::variance is the square of the standard error, in eV^2.
 *
 * The orbitals of a geometry are the caller's. selectOrbitals names the
 * prepared orbital file of the next call through
 * QMCConfig::orbital_file_template; QMCPot never generates orbitals.
 */

#include "rgpot/Potential.hpp"
#include "rgpot/QMCPot/QMCFiles.hpp"

#include <cstdint>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

namespace rgpot {

/// A failure of the QMCPACK run itself: no configuration, the deck could not
/// be written, the process could not be started, ended with a non-zero
/// status or a signal, left no scalar.dat or more than one for its last
/// series, wrote one that is malformed, or wrote a series too short for the
/// blocking estimate to reach a plateau. The message carries the tail of the
/// process's stderr and stdout. Input a caller got wrong (an unknown method,
/// a template without `@RGPOT_POSITIONS@`, a token whose value is not set)
/// throws std::invalid_argument instead.
class QMCError : public std::runtime_error {
public:
  using std::runtime_error::runtime_error;
};

/**
 * @brief Parameters for QMCPot, the fields of QmcpackParams.
 */
struct QMCConfig {
  /// Argument vector of the run. `@RGPOT_INPUT@` is replaced by the deck
  /// file name and `@RGPOT_WORKDIR@` by the run directory. The first entry
  /// is a path, or a bare name looked up on PATH. Required.
  std::vector<std::string> command;
  /// File holding the deck template. Required.
  std::string deck_template_path;
  /// `vmc` or `dmc`; fills `@RGPOT_METHOD@`.
  std::string method = "dmc";
  /// Fills `@RGPOT_WALKERS@`. Zero leaves the count to the deck.
  std::uint32_t walkers = 0;
  /// Fills `@RGPOT_TIMESTEP@`, in 1/hartree. Zero leaves it to the deck.
  double time_step = 0.0;
  /// Standard error asked for, in energy_unit; fills
  /// `@RGPOT_TARGET_UNCERTAINTY@`. Zero sets no target. QMCPot neither
  /// extends nor stops a run to meet it: the result reports the standard
  /// error reached.
  double target_energy_uncertainty = 0.0;
  /// Fills `@RGPOT_BLOCKS@`. Zero leaves the run length to the deck.
  std::uint32_t max_blocks = 0;
  /// Leading blocks discarded. Zero chooses the count from the series.
  std::uint32_t equilibration_blocks = 0;
  /// Unit of LocalEnergy in the scalar.dat. QMCPACK reports hartree.
  std::string energy_unit = "hartree";
  /// Directory under which the run directory is created. Empty uses the
  /// system temporary directory.
  std::string work_dir;
  /// Path with `@RGPOT_ORBITAL_KEY@`; fills `@RGPOT_ORBITAL_FILE@`.
  std::string orbital_file_template;
};

/**
 * @class QMCPot
 * @brief QMCPACK energy and standard error through a child process.
 * @ingroup rgpot_potentials
 */
class QMCPot : public Potential<QMCPot> {
public:
  /// An instance without a configuration. Every force call throws QMCError
  /// until a configured instance replaces it.
  QMCPot();

  /// Reads the deck template, resolves the executable and creates the run
  /// directory. Throws std::invalid_argument for a config that cannot run
  /// (an empty command, an empty template path, a method that is neither
  /// vmc nor dmc, a negative or non-finite time step or target, a unit that
  /// is not an energy, a template without `@RGPOT_POSITIONS@`) and QMCError
  /// when the template cannot be read, no executable is found or the
  /// directory cannot be made.
  explicit QMCPot(const QMCConfig &config);
  ~QMCPot() override;

  QMCPot(const QMCPot &) = delete;
  QMCPot &operator=(const QMCPot &) = delete;

  /// Positions in Angstrom, energy in eV. Every entry of ForceOut::F is a
  /// quiet NaN and ForceOut::variance is the squared standard error in
  /// eV^2. A run that fails throws QMCError.
  void forceImpl(const ForceInput &in, ForceOut *out) const override;

  /// One instance owns one run directory, so concurrent callers need one
  /// instance each. The deck decides the boundary conditions. No stress.
  [[nodiscard]] PotCaps caps() const noexcept override {
    return {.reentrancy = Reentrancy::PerInstance,
            .periodic = true,
            .stress = false};
  }

  [[nodiscard]] uint64_t paramsKey() const noexcept override;

  /// The orbital key of the following calls, or none.
  void selectOrbitals(std::optional<std::int64_t> key) { m_orbital_key = key; }

  [[nodiscard]] bool configured() const noexcept { return m_configured; }
  [[nodiscard]] const QMCConfig &config() const noexcept { return m_config; }

  /// Directory holding the deck and the files of the last run.
  [[nodiscard]] const std::string &runDirectory() const noexcept {
    return m_run_dir;
  }

  /// Statistics of the last successful call, in QMCConfig::energy_unit.
  [[nodiscard]] const qmc::EnergyEstimate &lastEstimate() const noexcept {
    return m_last;
  }
  /// Standard error of the last successful call, in eV.
  [[nodiscard]] double lastUncertainty() const noexcept {
    return m_last.standard_error * m_to_ev;
  }
  /// Effective independent samples of the last successful call.
  [[nodiscard]] std::uint64_t lastSamples() const noexcept {
    return m_last.effective_samples;
  }

  static constexpr uint64_t kKernelVersion = 1;

private:
  QMCConfig m_config;
  bool m_configured = false;
  std::string m_template;
  std::string m_executable;
  std::string m_run_dir;
  double m_to_ev = 1.0;
  std::optional<std::int64_t> m_orbital_key;
  mutable qmc::EnergyEstimate m_last;
};

} // namespace rgpot
