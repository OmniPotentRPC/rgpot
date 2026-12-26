#pragma once
// MIT License
// Copyright 2023--present rgpot developers
//
// The TIP4P, SPC/E and TIP4P-Pt kernels are the eOn water tree
// (client/potentials/Water and client/potentials/Water_Pt), BSD-3-Clause,
// copyright the eOn Development Team. The eOn wrappers call them with a
// cutoff of 8.5 angstrom and a switching width of 1.0 angstrom.
//
// Each of the three sums every periodic image within the cutoff, in a cell of
// any shape. An edge of length zero in a cell at right angles is an open
// direction. forceImpl throws std::invalid_argument for a singular cell, for
// a coordinate that is not finite and for atomic numbers that are not in the
// order of the potential, and std::domain_error when two oxygens coincide.

#include <cstdint>
#include <memory>

#include "rgpot/ParamHash.hpp"
#include "rgpot/Potential.hpp"

namespace rgpot {

/// Cutoff and switching width shared by the flexible water kernels.
/// The defaults are the values the eOn wrappers pass. The constructors throw
/// std::invalid_argument unless the cutoff is finite and above zero and the
/// width is between zero and the cutoff.
struct WaterConfig {
  double cutoff = 8.5;
  double switching_width = 1.0;
};

/// Flexible TIP4P. Atoms are ordered H, H, ..., O, O, one molecule per
/// three atoms. A null species pointer names no element, and only the count is
/// checked.
class TIP4PPot : public Potential<TIP4PPot> {
public:
  TIP4PPot();
  explicit TIP4PPot(const WaterConfig &config);
  ~TIP4PPot() override;

  TIP4PPot(const TIP4PPot &) = delete;
  TIP4PPot &operator=(const TIP4PPot &) = delete;

  [[nodiscard]] const WaterConfig &config() const noexcept { return m_config; }

  [[nodiscard]] PotCaps caps() const noexcept override {
    return {.reentrancy = Reentrancy::PerInstance, .perImageInstances = true};
  }

  [[nodiscard]] uint64_t paramsKey() const noexcept override {
    return m_paramsKey;
  }

  void forceImpl(const ForceInput &in, ForceOut *out) const override;

private:
  struct Impl;
  WaterConfig m_config;
  uint64_t m_paramsKey = 0;
  std::unique_ptr<Impl> m_impl;
};

/// Flexible SPC/E with the CCL intramolecular term. The atom order and its
/// check are those of TIP4P.
class SPCEPot : public Potential<SPCEPot> {
public:
  SPCEPot();
  explicit SPCEPot(const WaterConfig &config);
  ~SPCEPot() override;

  SPCEPot(const SPCEPot &) = delete;
  SPCEPot &operator=(const SPCEPot &) = delete;

  [[nodiscard]] const WaterConfig &config() const noexcept { return m_config; }

  [[nodiscard]] PotCaps caps() const noexcept override {
    return {.reentrancy = Reentrancy::PerInstance, .perImageInstances = true};
  }

  [[nodiscard]] uint64_t paramsKey() const noexcept override {
    return m_paramsKey;
  }

  void forceImpl(const ForceInput &in, ForceOut *out) const override;

private:
  struct Impl;
  WaterConfig m_config;
  uint64_t m_paramsKey = 0;
  std::unique_ptr<Impl> m_impl;
};

/// TIP4P water on platinum (Zhu-Philpott). Hydrogens come in pairs at the
/// front, then the oxygens, then the platinum atoms. The metal is a mirror in
/// the plane z = 0, and forceImpl throws std::invalid_argument for a cell that
/// this mirror does not map onto itself. An oxygen in that plane, or one that
/// coincides with a platinum atom, is a std::domain_error.
class TIP4PPtPot : public Potential<TIP4PPtPot> {
public:
  TIP4PPtPot();
  explicit TIP4PPtPot(const WaterConfig &config);
  ~TIP4PPtPot() override;

  TIP4PPtPot(const TIP4PPtPot &) = delete;
  TIP4PPtPot &operator=(const TIP4PPtPot &) = delete;

  [[nodiscard]] const WaterConfig &config() const noexcept { return m_config; }

  [[nodiscard]] PotCaps caps() const noexcept override {
    return {.reentrancy = Reentrancy::PerInstance, .perImageInstances = true};
  }

  [[nodiscard]] uint64_t paramsKey() const noexcept override {
    return m_paramsKey;
  }

  void forceImpl(const ForceInput &in, ForceOut *out) const override;

private:
  struct Impl;
  WaterConfig m_config;
  uint64_t m_paramsKey = 0;
  std::unique_ptr<Impl> m_impl;
};

} // namespace rgpot
