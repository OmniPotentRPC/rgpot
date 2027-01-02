#pragma once
// MIT License
// Copyright 2023--present rgpot developers
//
// Neighbour lists are nlist::build, which loads linkcell. A metatomic
// package that imports vesin brings that wheel itself.

#include <atomic>
#include <cstdint>
#include <mutex>
#include <string>
#include <vector>

#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wpedantic"
#pragma GCC diagnostic ignored "-Wunused-parameter"
#pragma GCC diagnostic ignored "-Wfloat-equal"
#pragma GCC diagnostic ignored "-Wfloat-conversion"
#pragma GCC diagnostic ignored "-Wsign-conversion"
#pragma GCC diagnostic ignored "-Wold-style-cast"

#include <torch/script.h>

#include "metatensor/torch.hpp"
#include "metatensor/torch/module.hpp"
#include "metatomic/torch.hpp"

#pragma GCC diagnostic pop

#include "rgpot/MetatomicPot/MetatomicConfig.hpp"
#include "rgpot/Potential.hpp"

namespace rgpot {

class MetatomicPot : public Potential<MetatomicPot> {
public:
  explicit MetatomicPot(const MetatomicConfig &config);
  ~MetatomicPot() = default;

  MetatomicPot(const MetatomicPot &) = delete;
  MetatomicPot &operator=(const MetatomicPot &) = delete;

  void forceImpl(const ForceInput &in, ForceOut *out) const override;

  /// One model forward over the batch when no orientation average is on.
  /// Rotations stay on the per-system path, which owns that average.
  void forceBatchImpl(const ForceBatch &batch) const override;

  /// Exact Hessian-vector product H v via Torch higher-order autograd
  /// (reverse-over-reverse through differentiable neighbour pair vectors).
  void hessianVectorImpl(const ForceInput &in, const double *v,
                         double *hv_out) const override;

  /// Change the charge and multiplicity the model reads. The parameter key
  /// follows, so a result cached under the previous values is never served for
  /// the new ones.
  void setChargeSpin(int charge, int spin);

  /// Fingerprint of every setting that can change a result: the model, device,
  /// units, dtype, orientation averaging, determinism policy, task head, the
  /// charge and the spin multiplicity.
  [[nodiscard]] uint64_t paramsKey() const noexcept override {
    return m_params_key.load(std::memory_order_acquire);
  }

  /// Whether the model reads the charge (rgpot::charge) and the multiplicity
  /// (rgpot::spin_multiplicity or rgpot::spin): it declares them, or
  /// attach_system_extras is set.
  [[nodiscard]] bool readsCharge() const noexcept { return m_attach_charge; }
  [[nodiscard]] bool readsSpin() const noexcept {
    return m_attach_spin_multiplicity || m_attach_spin;
  }

  /// Internal mutex serializes the torch session, so a shared instance is
  /// safe; multi-image callers still prefer clones for throughput.
  [[nodiscard]] PotCaps caps() const noexcept override {
    return {.reentrancy = Reentrancy::SharedInstance,
            .perImageInstances = true,
            .batched = true,
            .analyticHvp = true};
  }

private:
  MetatomicConfig m_config;
  std::atomic<uint64_t> m_params_key{0};

  mutable metatensor_torch::Module m_model;
  metatomic_torch::ModelCapabilities m_capabilities;
  std::vector<metatomic_torch::NeighborListOptions> m_nl_requests;
  metatomic_torch::ModelEvaluationOptions m_eval_options;

  torch::ScalarType m_dtype;
  torch::Device m_device;
  bool m_check_consistency;
  std::string m_energy_key;
  std::string m_energy_uncertainty_key;
  double m_uncertainty_threshold = -1.0;
  bool m_attach_charge = false;
  bool m_attach_spin_multiplicity = false;
  bool m_attach_spin = false;

  mutable std::mutex m_mutex;
  mutable torch::Tensor m_cached_types;
  mutable size_t m_cached_natoms = 0;

  metatensor_torch::TensorBlock
  computeNeighbors(metatomic_torch::NeighborListOptions request, long nAtoms,
                   const double *positions, const double *box,
                   const bool periodic[3]) const;

  metatensor_torch::TensorBlock computeNeighborsAutograd(
      metatomic_torch::NeighborListOptions request, long nAtoms,
      const double *positions, const double *box, const bool periodic[3],
      const torch::Tensor &torch_positions,
      const torch::Tensor &torch_cell) const;

  void attachSystemExtras(const metatomic_torch::System &system) const;
};

} // namespace rgpot
