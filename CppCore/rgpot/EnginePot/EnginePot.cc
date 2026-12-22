// MIT License
// Copyright 2023--present rgpot developers

#include "rgpot/EnginePot/EnginePot.hpp"
#include "rgpot/stress.hpp"

#include "rgpot/ParamHash.hpp"
#include "rgpot/abi/DynLib.hpp"
#include "rgpot/engine_c_abi.h"

#include <algorithm>
#include <array>
#include <atomic>
#include <stdexcept>
#include <utility>

namespace rgpot {
namespace {

using AbiVersionFn = int (*)();
using AvailableFn = int (*)();
using CreateFn = RgpotEnginePot *(*)(const void *, size_t, char *, size_t);
using DestroyFn = void (*)(RgpotEnginePot *);
using ForceFn = int (*)(RgpotEnginePot *, long, const double *, const int *,
                        double *, double *, double *, const double *,
                        rgpot_engine_coord_transform, void *);
using LastErrorFn = size_t (*)(const RgpotEnginePot *, char *, size_t);
using ModelStateFn = unsigned long long (*)(const RgpotEnginePot *);
using HintFn = int (*)(RgpotEnginePot *, const void *, size_t, char *, size_t);

struct Symbols {
  CreateFn create = nullptr;
  DestroyFn destroy = nullptr;
  ForceFn force = nullptr;
  LastErrorFn last_error = nullptr;
  AbiVersionFn abi_version = nullptr;
  AvailableFn available = nullptr;
  ModelStateFn model_state = nullptr;
  HintFn hint = nullptr;

  /// A static engine leaves the learning set out.
  [[nodiscard]] bool learns() const {
    return model_state != nullptr && hint != nullptr;
  }
};

} // namespace

struct EnginePot::Impl {
  std::string label;
  std::string path;
  std::vector<unsigned char> config;
  Symbols sym;
  RgpotEnginePot *pot = nullptr;
  mutable std::mutex mutex;

  // Of a learning engine. A model belongs to the system of the first call.
  std::vector<int> atoms;
  std::array<double, 9> cell{};
  // The geometries of the calls since the last boundary, and those behind
  // the model at the model state seen last. The model state alone counts the
  // changes, and two instances that learned other geometries count alike.
  Fnv1a calls;
  std::atomic<std::uint64_t> learned{Fnv1a::kOffset};
  unsigned long long state = 0;

  /// Throws for a call on another system than the first.
  void keepSystem(const ForceInput &in);
  /// One call of the engine.
  void evaluate(const ForceInput &in, ForceOut *out);
  /// Lets the model take up the rows that the calls since the last boundary
  /// left.
  void incorporate();
  /// Moves the calls behind the model once the model has changed.
  void follow();
};

void EnginePot::Impl::keepSystem(const ForceInput &in) {
  const std::vector<int> numbers(in.atmnrs, in.atmnrs + in.nAtoms);
  std::array<double, 9> box{};
  if (in.box != nullptr) {
    std::copy_n(in.box, box.size(), box.begin());
  }
  if (atoms.empty()) {
    atoms = numbers;
    cell = box;
    return;
  }
  if (numbers.size() != atoms.size()) {
    throw std::invalid_argument(
        label + ": the call has " + std::to_string(numbers.size()) +
        " atoms, and the engine learns a system of " +
        std::to_string(atoms.size()));
  }
  const auto [was, now] =
      std::mismatch(atoms.begin(), atoms.end(), numbers.begin());
  if (was != atoms.end()) {
    throw std::invalid_argument(
        label + ": atom " + std::to_string(was - atoms.begin()) +
        " has atomic number " + std::to_string(*now) +
        ", and the engine learns a system with " + std::to_string(*was) +
        " there");
  }
  if (box != cell) {
    throw std::invalid_argument(
        label + ": the cell changed, and the engine learns one cell");
  }
}

void EnginePot::Impl::evaluate(const ForceInput &in, ForceOut *out) {
  double energy = 0.0;
  double variance = 0.0;
  const int rc =
      sym.force(pot, static_cast<long>(in.nAtoms), in.pos, in.atmnrs, out->F,
                &energy, &variance, in.box, nullptr, nullptr);
  if (sym.learns()) {
    // A call that fails may leave a row as well.
    calls.bytes(in.pos, 3 * in.nAtoms * sizeof(double));
    follow();
  }
  if (rc != RGPOT_ENGINE_OK) {
    std::string why;
    if (sym.last_error != nullptr) {
      char buf[1024] = {};
      sym.last_error(pot, buf, sizeof(buf));
      why = buf;
    }
    throw std::runtime_error(label + ": rgpot_engine_force returned " +
                             std::to_string(rc) +
                             (why.empty() ? std::string() : ": " + why));
  }
  out->energy = energy;
  out->variance = variance;
  clearStress(out);
}

void EnginePot::Impl::incorporate() {
  char err[1024] = {};
  const int rc = sym.hint(pot, nullptr, 0, err, sizeof(err));
  follow();
  if (rc != RGPOT_ENGINE_OK) {
    // The rows wait for the next boundary.
    throw std::runtime_error(label + ": rgpot_engine_hint returned " +
                             std::to_string(rc) + ": " +
                             (err[0] != '\0' ? err : "no reason given"));
  }
  calls = {};
}

void EnginePot::Impl::follow() {
  const auto now = sym.model_state(pot);
  if (now != state) {
    Fnv1a rows{learned.load()};
    rows.u64(calls.h);
    learned.store(rows.h);
    state = now;
  }
}

EnginePot::EnginePot(const std::vector<std::string> &candidates,
                     const void *config, std::size_t config_len,
                     std::string label)
    : Potential(PotType::Engine), impl_(std::make_unique<Impl>()) {
  impl_->label = std::move(label);
  if (candidates.empty()) {
    throw std::runtime_error(impl_->label + ": no engine library to open");
  }
  std::string tried;
  DynLib lib;
  for (const std::string &path : candidates) {
    try {
      lib.open(path, /*global=*/false);
    } catch (const std::exception &e) {
      tried += "; " + std::string(e.what());
      continue;
    }
    Symbols s;
    s.create = lib.sym_optional<CreateFn>("rgpot_engine_create");
    s.destroy = lib.sym_optional<DestroyFn>("rgpot_engine_destroy");
    s.force = lib.sym_optional<ForceFn>("rgpot_engine_force");
    s.last_error = lib.sym_optional<LastErrorFn>("rgpot_engine_last_error");
    s.abi_version = lib.sym_optional<AbiVersionFn>("rgpot_engine_abi_version");
    s.available = lib.sym_optional<AvailableFn>("rgpot_engine_available");
    s.model_state = lib.sym_optional<ModelStateFn>("rgpot_engine_model_state");
    s.hint = lib.sym_optional<HintFn>("rgpot_engine_hint");
    if (s.create == nullptr || s.destroy == nullptr || s.force == nullptr) {
      tried += "; " + path +
               ": missing rgpot_engine_create, rgpot_engine_destroy or "
               "rgpot_engine_force";
      lib.close();
      continue;
    }
    impl_->sym = s;
    impl_->path = path;
    break;
  }
  if (impl_->path.empty()) {
    throw std::runtime_error(impl_->label + ": engine library not loaded" +
                             tried);
  }
  // The mapping stays for the life of the process (see the class comment).
  lib.release();

  const std::string where = impl_->label + " (" + impl_->path + ")";
  if (impl_->sym.abi_version != nullptr &&
      impl_->sym.abi_version() != RGPOT_ENGINE_ABI_VERSION) {
    throw std::runtime_error(where + ": engine ABI " +
                             std::to_string(impl_->sym.abi_version()) +
                             ", this rgpot speaks " +
                             std::to_string(RGPOT_ENGINE_ABI_VERSION));
  }
  if (impl_->sym.available != nullptr && impl_->sym.available() == 0) {
    throw std::runtime_error(where + ": the engine reports its runtime unavailable");
  }
  const auto *bytes = static_cast<const unsigned char *>(config);
  impl_->config.assign(bytes, bytes + (bytes != nullptr ? config_len : 0));
  char err[1024] = {};
  impl_->pot = impl_->sym.create(impl_->config.data(), impl_->config.size(),
                                 err, sizeof(err));
  if (impl_->pot == nullptr) {
    throw std::runtime_error(where + ": rgpot_engine_create failed: " +
                             (err[0] != '\0' ? err : "no reason given"));
  }
  if (impl_->sym.learns()) {
    impl_->state = impl_->sym.model_state(impl_->pot);
  }
}

EnginePot::~EnginePot() {
  if (impl_ && impl_->pot != nullptr) {
    impl_->sym.destroy(impl_->pot);
  }
}

void EnginePot::forceImpl(const ForceInput &in, ForceOut *out) const {
  std::lock_guard<std::mutex> lock(impl_->mutex);
  if (!impl_->sym.learns()) {
    impl_->evaluate(in, out);
    return;
  }
  impl_->keepSystem(in);
  impl_->evaluate(in, out);
  impl_->incorporate();
}

void EnginePot::forceBatchImpl(const ForceBatch &batch) const {
  if (!impl_->sym.learns()) {
    Potential::forceBatchImpl(batch);
    return;
  }
  std::lock_guard<std::mutex> lock(impl_->mutex);
  for (std::size_t i = 0; i < batch.nSystems; ++i) {
    impl_->keepSystem(batch.in[i]);
  }
  for (std::size_t i = 0; i < batch.nSystems; ++i) {
    impl_->evaluate(batch.in[i], &batch.out[i]);
  }
  impl_->incorporate();
}

PotCaps EnginePot::caps() const noexcept {
  return {.reentrancy = Reentrancy::PerInstance};
}

uint64_t EnginePot::paramsKey() const noexcept {
  Fnv1a fp;
  fp.str("engine");
  fp.str(impl_->path);
  fp.u64(impl_->config.size());
  fp.bytes(impl_->config.data(), impl_->config.size());
  if (impl_->sym.learns()) {
    fp.u64(impl_->learned.load());
  }
  return fp.h;
}

const std::string &EnginePot::libraryPath() const noexcept {
  return impl_->path;
}

const std::string &EnginePot::label() const noexcept { return impl_->label; }

} // namespace rgpot
