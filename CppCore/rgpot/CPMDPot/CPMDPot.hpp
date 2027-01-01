#pragma once
// MIT License
// Copyright 2023--present rgpot developers

/**
 * @brief CPMD potential under rgpot `PotentialConfig` user parameters.
 */

#include "rgpot/Potential.hpp"
#include "rgpot/rgpot_api.h"
#include "rgpot/rpc/Potentials.capnp.h"

#include <cstdint>
#include <string>

namespace rgpot {

class RGPOT_API CPMDPot : public Potential<CPMDPot> {
public:
  CPMDPot();
  explicit CPMDPot(const ::CPMDParams::Reader &params);
  ~CPMDPot() override;

  CPMDPot(const CPMDPot &) = delete;
  CPMDPot &operator=(const CPMDPot &) = delete;

  /// Every rank of the calling calculator enters this call together; other
  /// calculators need not (a host may give them no system in a batch).
  /// The call fills ForceOut on the rank that calls it. A failure is
  /// printed on every rank of the calculator, then MPI_Abort runs on
  /// MPI_COMM_WORLD, and then the exception leaves the call.
  void forceImpl(const ForceInput &in, ForceOut *out) const override;

  /// The dlopen'd engine keeps global session state: serialize
  /// process-wide. Every rank of a calculator enters forceImpl together:
  /// the engine's SCF and the error exchange are collectives on the
  /// calculator's communicator.
  [[nodiscard]] PotCaps caps() const noexcept override {
    return {.reentrancy = Reentrancy::ProcessSerial, .groupCollective = true};
  }

  /// FNV-1a over the serialized CPMDParams bytes, kKernelVersion and the
  /// engine file that loaded, with links resolved, so two CPMDPot instances
  /// with different params or engines never share result-cache entries.
  /// setParams changes it.
  [[nodiscard]] uint64_t paramsKey() const noexcept override;

  /// Bump whenever the engine-facing numerics change.
  static constexpr uint64_t kKernelVersion = 1;

  bool setParams(const ::CPMDParams::Reader &params);

  /// Names the active orbital key in the engine session at call time.
  /// The key is applied eagerly to a live session and re-applied when a
  /// session is recreated, so the selected key is never deferred to the
  /// next force call. A session is recreated when the parameters change
  /// and when the next force call changes the atom count or the element
  /// counts. When a live session refuses the key, throws
  /// std::runtime_error and leaves the previous orbital key in place.
  void selectOrbitals(int64_t key);

  /// True when the loaded engine keeps orbitals per key.
  [[nodiscard]] bool keepsOrbitalsPerKey() const;

  /// Copy converged orbitals from one key to another in the engine session.
  /// Returns false when the loaded engine does not export a copy primitive.
  [[nodiscard]] bool copyOrbitals(int64_t from_key, int64_t to_key);

  void getParams(::CPMDParams::Builder out) const;

  bool setPotentialConfig(const ::PotentialConfig::Reader &cfg,
                          std::string *message_out = nullptr);

  bool available() const;
  static bool probeAvailable();
  static bool abiAvailable();

  /// Collective on MPI_COMM_WORLD. rgpot splits into calculators of
  /// ranks_per_calc ranks and cpmdc_adopt_calculator_comm gives the
  /// engine that same communicator. One NEB image is one calculator.
  /// A second band calls this on its own world. Every rank must call
  /// it before the first force. Returns the group index, or -1 before
  /// the split when the engine has no communicator-adoption symbol.
  ///
  /// Instances may be constructed before or after calculator binding.
  /// Every rank uses the same construction and binding order. Each
  /// engine adopts the split once and stays loaded through process exit.
  /// Constructing an instance after rgpot::bindCalculators gives its
  /// engine the existing communicator without another split.
  static int bindCalculators(int ranks_per_calc);

private:
  struct Impl;
  Impl *impl_;

  void forceImplOrThrow(const ForceInput &in, ForceOut *out) const;
};

} // namespace rgpot
