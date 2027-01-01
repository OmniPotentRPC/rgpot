#pragma once
// MIT License
// Copyright 2023--present rgpot developers

/**
 * @file KIMPot.hpp
 * @brief OpenKIM portable interatomic model backend via libkim-api.
 *
 * Evaluates any installed OpenKIM portable model that supports
 * @c partialEnergy and @c partialForces through the KIM API C++ simulator
 * interface (Tadmor, Elliott, Sethna, Miller and Becker, JOM 63(7), 17 (2011),
 * doi:10.1007/s11837-011-0102-6). Positions and cell vectors enter in Angstrom;
 * energies return in eV, forces in eV/Angstrom and Cauchy stress in
 * eV/Angstrom^3.
 */

// clang-format off
#include <cstdint>
#include <memory>
#include <string>
#include <vector>
// clang-format on

#include "rgpot/Potential.hpp"

namespace rgpot {

/**
 * @brief Configuration for @c KIMPot.
 */
struct KIMConfig {
  std::string model_name; //!< Installed OpenKIM portable model identifier.
};

/**
 * @class KIMPot
 * @brief OpenKIM portable model evaluated through @c libkim-api.
 * @ingroup rgpot_potentials
 */
class KIMPot final : public Potential<KIMPot> {
public:
  /// Open clusters (null or all-zero box), slabs, wires and 3D periodic cells
  /// are all supported.
  static constexpr bool kCellOptional = true;

  /**
   * @brief Loads the OpenKIM portable model named by @a config.
   * @param config Configuration holding the installed model name.
   */
  explicit KIMPot(KIMConfig config);

  /**
   * @brief Loads the OpenKIM portable model named @a model_name.
   * @param model_name Installed OpenKIM portable model identifier.
   */
  explicit KIMPot(std::string model_name);

  /**
   * @brief Releases the KIM compute arguments and model handles.
   */
  ~KIMPot() override;

  KIMPot(const KIMPot &) = delete;
  KIMPot &operator=(const KIMPot &) = delete;

  /**
   * @brief Moves the potential and its KIM handles.
   * @param other Potential to move from.
   */
  KIMPot(KIMPot &&other) noexcept;

  /**
   * @brief Move-assigns the potential and its KIM handles.
   * @param other Potential to move from.
   * @return This potential.
   */
  KIMPot &operator=(KIMPot &&other) noexcept;

  /**
   * @brief Computes energy, forces and optional Cauchy stress.
   * @param in Input positions (Angstrom), atomic numbers and optional cell.
   * @param out Output energy (eV), forces (eV/Angstrom) and optional stress.
   */
  void forceImpl(const ForceInput &in, ForceOut *out) const override;

  /**
   * @brief Reports the concurrency and derivative capabilities.
   * @return Capability descriptor (@c PerInstance, periodic, Cauchy stress).
   */
  [[nodiscard]] PotCaps caps() const noexcept override;

  /**
   * @brief Returns the 64-bit FNV-1a fingerprint of the loaded model and units.
   * @return Parameter key for result caching.
   */
  [[nodiscard]] uint64_t paramsKey() const noexcept override;

  /**
   * @brief Returns the configuration used to load this model.
   * @return Reference to the stored @c KIMConfig.
   */
  [[nodiscard]] const KIMConfig &config() const noexcept;

  /**
   * @brief Returns the OpenKIM model identifier.
   * @return Reference to the model name string.
   */
  [[nodiscard]] const std::string &modelName() const noexcept;

  /**
   * @brief Returns the model influence distance in Angstrom.
   * @return Influence distance in Angstrom.
   */
  [[nodiscard]] double influenceDistance() const noexcept;

  /**
   * @brief Returns the model neighbour-list cutoffs in Angstrom.
   * @return Vector of neighbour-list cutoffs in Angstrom.
   */
  [[nodiscard]] const std::vector<double> &cutoffs() const noexcept;

private:
  struct Impl;
  std::unique_ptr<Impl> impl_;
};

} // namespace rgpot
