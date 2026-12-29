#pragma once
// MIT License
// Copyright 2023--present rgpot developers

/**
 * @file EngineTable.hpp
 * @brief One implementation of the generic engine C ABI over any
 * @c PotentialBase.
 *
 * `EngineTable.cc` exports every `rgpot_engine_*` symbol of
 * `engine_c_abi.h` for an engine library except `rgpot_engine_abi_stamp`,
 * which `EngineAbiStamp.cc` defines. The library supplies what only the
 * backend knows by defining `rgpot::engine::create` and
 * `rgpot::engine::backend_name`; the adapter does argument validation, the
 * coordinate transform, batching, the error text, the thread-safety policy,
 * the identity queries and the Python GIL release.
 *
 * Thread safety of a handle follows the backend's @c PotCaps::reentrancy:
 * - @c SharedInstance: any number of threads may call force and force_batch on
 *   one handle at once.
 * - @c PerInstance: the adapter admits one call at a time per handle, so a
 *   handle is safe from any thread and calls on it are serialized.
 * - @c ProcessSerial: the adapter admits one call at a time in the process
 *   across all handles of the library.
 * Setting calls (threads, charge and spin, periodic axes, SCC rescue) and
 * destroy must not run concurrently with a call on the same handle.
 */

#include <cstdint>
#include <functional>
#include <memory>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

#include "rgpot/Potential.hpp"
#include "rgpot/engine/EngineError.hpp"
#include "rgpot/SumPot/SumPot.hpp"

namespace rgpot::engine {

/// What a backend hands the adapter at create.
struct Backend {
  std::unique_ptr<PotentialBase> pot;
  /// Distance beyond which two atoms do not interact, in Angstrom. The adapter
  /// sizes the cell along an open direction by it. 0 for a kernel that keeps
  /// the nearest image and has no cutoff.
  /// Empty when the range is not known, and open directions are then refused.
  std::optional<double> range;
  /// The kernel reflects the atoms in a plane through the origin.
  bool mirror = false;
  /// File whose SHA-256 identifies the loaded model; empty when the backend
  /// has no model file.
  std::string model_path;
  /// Empty when the backend has no charge and spin to change. Throws
  /// Unsupported, before changing anything, for a value it cannot take.
  std::function<void(int charge, int spin)> set_charge_spin;
  /// Empty when the backend has no tensor runtime.
  std::function<void(int intra_op, int inter_op)> set_num_threads;
  /// Empty when the backend keeps one wavefunction for every call.
  /// The argument is the caller's key: an image of a band, a bead of a ring.
  std::function<void(long long key)> select_orbitals;
  /// Empty when the backend cannot copy orbitals between keys.
  std::function<void(long long from_key, long long to_key)> copy_orbitals;
  /// Empty when the backend is not a sum; otherwise the per-term record of
  /// its last force call (rgpot::SumPot::lastComponents).
  std::function<const std::vector<SumComponent> &()> components;
  /// Empty when the backend has no SCC rescue to switch.
  std::function<void(bool enabled)> set_scc_rescue;
  /// Empty when the backend records no evaluation flags; otherwise the
  /// rgpot::eval_flags bits of its last successful force. With the hook
  /// set, force_batch evaluates one system at a time to read each one.
  std::function<std::uint64_t()> last_eval_flags;
};

struct Created {
  std::unique_ptr<Backend> backend;
  std::string error; ///< Reason when @c backend is null.
};

/// Defined by the engine library: builds the backend from the Cap'n Proto
/// flat-array message `config` (`config_len` bytes).
Created create(const void *config, std::size_t config_len);

/// Defined by the engine library: short name of the backend ("uma", "lj").
const char *backend_name();

/// Defined by an engine library built with RGPOT_ENGINE_PROBES_RUNTIME, whose
/// rgpot_engine_available returns this; every other library returns 1.
bool available();

} // namespace rgpot::engine
