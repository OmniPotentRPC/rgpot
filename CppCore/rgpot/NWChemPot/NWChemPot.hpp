#pragma once
// MIT License
// Copyright 2023--present rgpot developers

/**
 * @brief NWChem potential under rgpot `PotentialConfig` user parameters.
 *
 * User path: Cap'n Proto `PotentialConfig` / `NWChemParams` only. The frontend
 * serializes that message and passes it through C ABI symbols resolved by
 * dlopen.
 */

#include "rgpot/Potential.hpp"
#include "rgpot/rgpot_api.h"
#include "rgpot/rpc/Potentials.capnp.h"

#include <string>
#include <vector>

namespace rgpot {

class RGPOT_API NWChemPot : public Potential<NWChemPot> {
public:
  NWChemPot();
  /** Apply schema defaults, then optional Cap'n Proto NWChemParams. */
  explicit NWChemPot(const ::NWChemParams::Reader &params);
  ~NWChemPot() override;

  NWChemPot(const NWChemPot &) = delete;
  NWChemPot &operator=(const NWChemPot &) = delete;

  void forceImpl(const ForceInput &in, ForceOut *out) const override;

  /// NWChem's analytic Hessian in eV/Angstrom^2. The Hessian of the last
  /// geometry is kept, so a repeated call and every product at that geometry
  /// cost no further calculation. Throws with the reason of nwchemc when
  /// NWChem has no analytic Hessian for the method, and when the library is
  /// too old to offer one.
  void hessianImpl(const ForceInput &in, double *hessian) const override;

  /// Product of the analytic Hessian with @p v, in eV/Angstrom.
  void hessianVectorImpl(const ForceInput &in, const double *v,
                         double *hv) const override;

  /// Drops the kept Hessian. A group of ranks calls it on every rank after a
  /// failure on one of them, so that no rank answers from memory while
  /// another waits in the engine.
  void forgetHessian() const;

  /// The dlopen'd engine keeps global session state: serialize
  /// process-wide. The second derivatives are advertised when the library
  /// exports nwchemc_analytic_hessian and the theory is scf or dft. A
  /// functional or an option without them still fails in the call.
  [[nodiscard]] PotCaps caps() const noexcept override;

  /// Fingerprint of the parameter message and of the engine file that loaded,
  /// with links resolved.
  [[nodiscard]] uint64_t paramsKey() const noexcept override;

  /** Apply NWChem arm payload as the next Cap'n Proto message for the engine. */
  bool setParams(const ::NWChemParams::Reader &params);

  /** Write last applied NWChem params back to Cap'n Proto. */
  void getParams(::NWChemParams::Builder out) const;

  /**
   * Apply full rgpot PotentialConfig; only succeeds for none or nwchem arms.
   */
  bool setPotentialConfig(const ::PotentialConfig::Reader &cfg,
                          std::string *message_out = nullptr);

  bool available() const;
  static bool probeAvailable();
  static bool abiAvailable();

private:
  [[nodiscard]] const std::vector<double> &
  hessianAt(const ForceInput &in) const;

  struct Impl;
  Impl *impl_;
};

} // namespace rgpot
