#pragma once
// MIT License
// Copyright 2023--present rgpot developers

/**
 * @brief A potential served by an engine library over the generic engine C
 * ABI of `rgpot/engine_c_abi.h`.
 *
 * The library is the first candidate path that opens and exports
 * `rgpot_engine_create`, `rgpot_engine_destroy` and `rgpot_engine_force`.
 * One engine instance is created from the configuration message the caller
 * passes (for the in-tree engines a word-aligned Cap'n Proto flat array
 * whose root is the backend's params struct) and destroyed with the
 * potential. The library stays mapped for the life of the process, as the
 * engine loaders of rgpot-core keep theirs: a backend may own threads or
 * runtimes that outlive its last instance.
 *
 * Calls on one instance are serialised; engines that allow concurrent calls
 * on a handle are still called one at a time through this class.
 *
 * An engine that learns from its calls takes a new point into its model at
 * an incorporation boundary, which its host declares. This class declares
 * none and asks for each geometry with rgpot_engine_force, because a
 * potential returns the same answer for the same geometry whatever it was
 * asked before. Such an engine answers every call from its oracle here. A
 * host that wants the model drives the engine through the C ABI.
 */

#include <cstddef>
#include <cstdint>
#include <memory>
#include <mutex>
#include <string>
#include <vector>

#include "rgpot/Potential.hpp"

namespace rgpot {

class EnginePot : public Potential<EnginePot> {
public:
  /// Opens the first of @p candidates that loads and exports the engine
  /// symbols and creates an instance from @p config (@p config_len bytes).
  /// @p label names the backend in error messages ("orcac", "plugin uma").
  /// Throws std::runtime_error when no candidate opens, the engine reports
  /// itself unavailable or another ABI major, or create fails; the message
  /// names every path tried.
  EnginePot(const std::vector<std::string> &candidates, const void *config,
            std::size_t config_len, std::string label);
  /// @p model_file is the model that @p config names. It is not opened
  /// here. By it, paramsKey() tells a replaced model from the old one.
  EnginePot(const std::vector<std::string> &candidates, const void *config,
            std::size_t config_len, std::string label,
            const std::string &model_file);
  ~EnginePot() override;

  EnginePot(const EnginePot &) = delete;
  EnginePot &operator=(const EnginePot &) = delete;

  void forceImpl(const ForceInput &in, ForceOut *out) const override;

  [[nodiscard]] PotCaps caps() const noexcept override;

  /// The library file, the model file and the configuration bytes.
  [[nodiscard]] uint64_t paramsKey() const noexcept override;

  /// The library file that was opened, with links resolved.
  [[nodiscard]] const std::string &libraryPath() const noexcept;

  /// The label given at construction.
  [[nodiscard]] const std::string &label() const noexcept;

private:
  struct Impl;
  std::unique_ptr<Impl> impl_;
};

} // namespace rgpot
