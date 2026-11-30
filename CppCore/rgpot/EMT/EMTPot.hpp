#pragma once
// MIT License
// Copyright 2023--present rgpot developers
//
// The Asap effective-medium kernel is the eOn vendored tree
// (client/potentials/EMT/Asap), BSD-3-Clause, copyright the eOn
// Development Team.

#include <cstdint>
#include <vector>

#include "rgpot/ParamHash.hpp"
#include "rgpot/PerAtom.hpp"
#include "rgpot/Potential.hpp"

namespace rgpot {

/// Parameters for the Asap effective-medium potential.
/// `rasmussen` selects EMTRasmussenParameterProvider (Al, Cu, Ag, Au). The
/// default, `emt_rasmussen = false`, is the Asap default provider (H, Mg,
/// Al, Ni, Cu, Pd, Ag, Pt, Au).
struct EMTConfig {
  bool rasmussen = false;
};

class EMTPot : public Potential<EMTPot> {
public:
  EMTPot() : EMTPot(EMTConfig{}) {}
  explicit EMTPot(const EMTConfig &config);
  ~EMTPot() override;

  EMTPot(const EMTPot &) = delete;
  EMTPot &operator=(const EMTPot &) = delete;

  [[nodiscard]] const EMTConfig &config() const noexcept { return m_config; }

  [[nodiscard]] PotCaps caps() const noexcept override {
    return {.reentrancy = Reentrancy::PerInstance,
            .perImageInstances = true,
            .stress = true};
  }

  [[nodiscard]] uint64_t paramsKey() const noexcept override {
    return m_paramsKey;
  }

  void forceImpl(const ForceInput &in, ForceOut *out) const override;

  /// forceImpl, and the per-atom arrays when their pointers are set.
  /// Each atom receives its own Ec + Eas - E0. The virial is that atom's
  /// share of the strain derivative, negated, in the Voigt order of
  /// stress.hpp. A null pointer skips that array. The totals match forceImpl.
  void forcePerAtom(const ForceInput &in, ForceOut *out, const PerAtomOut &atoms) const;

private:
  void reset() const;
  // The shared body of forceImpl and forcePerAtom. Hidden so the only
  // added strong symbol is forcePerAtom. The soversion, the layout stamp
  // and the rgpot_* names stay unchanged.
#if (defined(__GNUC__) || defined(__clang__)) && !defined(_WIN32) &&           \
    !defined(__CYGWIN__)
  __attribute__((visibility("hidden")))
#endif
  void evaluate(const ForceInput &in, ForceOut *out,
                const PerAtomOut *atoms) const;

  EMTConfig m_config;
  uint64_t m_paramsKey = 0;
  // Installed layout. m_cell addresses the cached kernel. The other pointers
  // observe the objects that kernel owns.
  mutable long m_nAtoms = 0;
  mutable std::vector<int> m_numbers;
  mutable void *m_cell = nullptr;
  mutable void *m_atoms = nullptr;
  mutable void *m_provider = nullptr;
  mutable void *m_emt = nullptr;
};

} // namespace rgpot
