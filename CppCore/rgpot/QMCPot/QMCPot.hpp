#pragma once
// MIT License
// Copyright 2023--present rgpot developers

/**
 * @file QMCPot.hpp
 * @brief QMCPACK energy with a statistical error bar behind the Potential
 * interface, through the split libqmcpackc engine (OmniPotentRPC/qmcpackc).
 *
 * The frontend opens libqmcpackc through the minimum potential ABI profile
 * (abi::ProfileLoader, prefix `qmcpackc`), hands it the QmcpackParams as a
 * PotentialConfig message and keeps one engine session. The engine renders
 * the two deck templates, runs QMCPACK (as a child process, or inside the
 * process in a build of the engine that links it), parses the scalar.dat
 * and estimates the error by blocking. Nothing here links, loads or parses
 * QMCPACK.
 *
 * The energy of a geometry is cumulative: a call for the geometry of the
 * call before it makes the engine sample further and pool the new blocks
 * with the earlier ones, so the error bar shrinks from call to call.
 *
 * No forces are returned: every entry of ForceOut::F is a quiet NaN, so a
 * caller that reads them cannot mistake them for a stationary point.
 * ForceOut::variance is the square of the standard error, in eV^2.
 *
 * The orbitals of a geometry are the caller's. selectOrbitals names the
 * prepared orbital file of the next call through
 * QMCConfig::orbital_file_template; neither the frontend nor the engine
 * generates orbitals.
 */

#include "rgpot/Potential.hpp"

#include <cstdint>
#include <memory>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

namespace rgpot {

/// A failure at run time: no configuration, libqmcpackc could not be
/// loaded or is not a profile engine, or the engine reported a failed run.
/// The message carries the engine's own text, which ends with the tail of
/// what QMCPACK wrote. A configuration the engine refuses throws
/// std::invalid_argument instead.
class QMCError : public std::runtime_error {
public:
  using std::runtime_error::runtime_error;
};

/**
 * @brief Parameters for QMCPot: the fields of QmcpackParams and the engine
 * library to open.
 */
struct QMCConfig {
  /// Argument vector of the engine's process arm. `@RGPOT_INPUT@` is
  /// replaced by the input file name and `@RGPOT_WORKDIR@` by the run
  /// directory. Empty selects the arm that runs QMCPACK inside the engine,
  /// in a build of the engine that has it.
  std::vector<std::string> command;
  /// File holding the system part of the input, with no qmc section.
  /// Required.
  std::string system_template_path;
  /// File holding one qmc element, the sampling section. Required.
  std::string section_template_path;
  /// `vmc` or `dmc`; fills `@RGPOT_METHOD@`.
  std::string method = "dmc";
  /// Fills `@RGPOT_WALKERS@`. Zero leaves the count to the section.
  std::uint32_t walkers = 0;
  /// Fills `@RGPOT_TIMESTEP@`, in 1/hartree. Zero leaves it to the section.
  double time_step = 0.0;
  /// Pooled standard error to reach, in energy_unit. With it set, one call
  /// runs sections until the error is at or below it or max_blocks blocks
  /// are pooled. Zero sets no target: each call adds one section.
  double target_energy_uncertainty = 0.0;
  /// Most pooled blocks one geometry may accumulate; required with a
  /// target. Zero sets no limit.
  std::uint32_t max_blocks = 0;
  /// Leading blocks discarded from a section that starts new walkers. Zero
  /// chooses the count from the series.
  std::uint32_t equilibration_blocks = 0;
  /// Unit of LocalEnergy in the scalar.dat. QMCPACK reports hartree.
  std::string energy_unit = "hartree";
  /// Directory under which the engine creates its run directory. Empty
  /// uses the system temporary directory.
  std::string work_dir;
  /// Path with `@RGPOT_ORBITAL_KEY@`; fills `@RGPOT_ORBITAL_FILE@`.
  std::string orbital_file_template;
  /// Fills `@RGPOT_BLOCKS@`. Zero leaves the count to the section.
  std::uint32_t blocks_per_section = 0;
  /// Fills `@RGPOT_STEPS@`. Zero leaves the count to the section.
  std::uint32_t steps_per_block = 0;
  /// The library to open. Empty searches QMCPACKC_LIBRARY,
  /// RGPOT_QMCPACKC_ENGINE and the default names of libqmcpackc. Not a
  /// field of QmcpackParams.
  std::string engine_path;
};

/**
 * @class QMCPot
 * @brief QMCPACK energy and standard error through libqmcpackc.
 * @ingroup rgpot_potentials
 */
class QMCPot : public Potential<QMCPot> {
public:
  /// An instance without a configuration. Every force call throws QMCError
  /// until a configured instance replaces it.
  QMCPot();

  /// Loads libqmcpackc and creates the engine session. Throws QMCError when
  /// the library cannot be loaded or lacks the profile, and
  /// std::invalid_argument with the engine's reason when it refuses the
  /// configuration (a template that cannot be read, a method that is
  /// neither vmc nor dmc, a target without max_blocks, an empty command in
  /// an engine without the embedded arm).
  explicit QMCPot(const QMCConfig &config);
  ~QMCPot() override;

  QMCPot(const QMCPot &) = delete;
  QMCPot &operator=(const QMCPot &) = delete;

  /// Positions in Angstrom, energy in eV. Every entry of ForceOut::F is a
  /// quiet NaN and ForceOut::variance is the squared standard error in
  /// eV^2. A run that fails throws QMCError.
  void forceImpl(const ForceInput &in, ForceOut *out) const override;

  /// One instance owns one engine session, so concurrent callers need one
  /// instance each. The system template decides the boundary conditions.
  /// No stress. The energy is a DMC or VMC estimate with no forces.
  [[nodiscard]] PotCaps caps() const noexcept override {
    return {.reentrancy = Reentrancy::PerInstance,
            .periodic = true,
            .stress = false,
            .energyOnly = true,
            .stochasticEnergy = true};
  }

  [[nodiscard]] uint64_t paramsKey() const noexcept override;

  /// The orbital key of the following calls, or none.
  void selectOrbitals(std::optional<std::int64_t> key) { m_orbital_key = key; }

  [[nodiscard]] bool configured() const noexcept;
  [[nodiscard]] const QMCConfig &config() const noexcept { return m_config; }

  /// The candidate libqmcpackc was opened from; empty when none is open.
  [[nodiscard]] const std::string &libraryPath() const noexcept;
  /// qmcpackc_version() of the loaded library; empty when none is loaded.
  [[nodiscard]] std::string engineVersion() const;

  /// Standard error of the last successful call, in eV. It covers every
  /// block the engine has pooled for the geometry.
  [[nodiscard]] double lastUncertainty() const noexcept;
  /// Effective independent samples behind the last successful call.
  [[nodiscard]] std::uint64_t lastSamples() const noexcept;

  static constexpr uint64_t kKernelVersion = 2;

private:
  struct Impl;
  QMCConfig m_config;
  std::optional<std::int64_t> m_orbital_key;
  std::unique_ptr<Impl> m_impl;
};

} // namespace rgpot
