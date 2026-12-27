// MIT License
// Copyright 2023--present rgpot developers

#include "rgpot/NWChemPot/NWChemPot.hpp"
#include "rgpot/ParamHash.hpp"
#include "rgpot/nlist/Coincident.hpp"
#include "rgpot/stress.hpp"

#include <capnp/message.h>
#include <capnp/serialize.h>
#include <kj/array.h>

#include "rgpot/NWChemPot/nwchem_c_abi.h"
#include "rgpot/abi/CapnpParamsHelper.hpp"
#include "rgpot/abi/EngineDlopen.hpp"
#include "rgpot/abi/ProfileLoader.hpp"
#include "rgpot/detail/EngineNote.hpp"
#include "rgpot/rpc/PotentialConfigArm.hpp"
#include "rgpot/units.hpp"

#include <algorithm>
#include <cctype>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <mutex>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace rgpot {

using units::BOHR_TO_ANGSTROM;
using units::HARTREE_TO_EV;
using units::NEG_GRAD_TO_FORCE;

namespace {

using EnergyGradientFn = NWChemCResult (*)(int, const double *, const int *,
                                           const void *, size_t, double *);
using AnalyticHessianFn = NWChemCResult (*)(int, const double *, const int *,
                                            const void *, size_t, double *);
using SetParamsFn = int (*)(const void *, size_t);

void apply_env_hints(const std::string &nwchem_root) {
  if (!nwchem_root.empty()) {
#if !defined(_WIN32)
    setenv("NWCHEM_TOP", nwchem_root.c_str(), 1);
    if (!std::getenv("NWCHEM_BASIS_LIBRARY") ||
        !std::getenv("NWCHEM_BASIS_LIBRARY")[0]) {
      std::string bas = nwchem_root + "/src/basis/libraries/";
      setenv("NWCHEM_BASIS_LIBRARY", bas.c_str(), 0);
    }
#endif
  }
}

struct EngineBundle {
  abi::ProfileLoader profile;
  EnergyGradientFn energy_gradient = nullptr;
  // Null for a library that predates the function.
  AnalyticHessianFn analytic_hessian = nullptr;
  SetParamsFn set_params = nullptr;
  // For the cache key: the library file, with links resolved.
  std::string file;
  std::string load_error;
  // Explicit enginePath the current function table was loaded from; empty when
  // it came from the environment seams or the default names.
  std::string loaded_path;
  bool loaded = false;
};

// NWChem/GA/MA session state and engine-owned exit handlers have process
// lifetime. Keep one owning handle for each resolved function table, so
// destroying a calculator neither finalizes a live peer nor reloads the engine.
void retain_engine(EngineBundle &bundle) {
  struct RetainedEngine {
    EnergyGradientFn energy_gradient;
    SetParamsFn set_params;
    abi::ProfileLoader::VersionFn version;
    abi::ProfileLoader::AvailableFn available;
    DynLib library;
  };
  static std::mutex mutex;
  // The registry has no static destructor: the engine owns finalization and
  // its callbacks require the library mapping through process teardown.
  static auto *engines = new std::vector<RetainedEngine>;
  std::lock_guard<std::mutex> lock(mutex);
  for (const auto &engine : *engines) {
    if (engine.energy_gradient == bundle.energy_gradient &&
        engine.set_params == bundle.set_params &&
        engine.version == bundle.profile.version &&
        engine.available == bundle.profile.available) {
      bundle.profile.lib().close();
      return;
    }
  }
  engines->push_back({bundle.energy_gradient, bundle.set_params,
                      bundle.profile.version, bundle.profile.available,
                      std::move(bundle.profile.lib())});
}

// A library that reports another generation is closed and the next
// candidate is tried. A library without the symbol counts as the generation
// NWCHEMC_PRE_SYMBOL_GENERATION names.
bool nwchem_generation_ok(const DynLib &lib, const std::string &path,
                          std::string &why) {
  const abi::AbiReport got =
      abi::check_engine_abi(lib, "nwchemc_abi_version", NWCHEMC_ABI_VERSION);
  const int generation = got.speak == abi::AbiSpeak::missing
                             ? NWCHEMC_PRE_SYMBOL_GENERATION
                             : got.reported;
  if (generation == NWCHEMC_ABI_VERSION)
    return true;
  why = abi::engine_abi_message(path, "nwchemc", NWCHEMC_ABI_VERSION, got);
  return false;
}

bool try_load_engine(EngineBundle &b, const std::string &engine_path) {
  b = EngineBundle{};
  const auto cands = abi::engine_candidates(
      "nwchemc", engine_path,
      {"NWCHEMC_LIBRARY", "RGPOT_NWCHEMC_ENGINE", "RGPOT_NWCHEM_ENGINE"},
      abi::CandidateOptions{.exclusive_explicit = true, .exclusive_env = true});
  DynLib lib;
  const abi::OpenedLibrary opened =
      abi::open_first_accepted(lib, cands, nwchem_generation_ok);
  if (!opened.opened) {
    if (opened.refused)
      b.load_error = opened.error;
    else
      b.load_error = "libnwchemc not loaded: " + opened.error;
    return false;
  }
  b.profile.attach("nwchemc", opened.path, std::move(lib));

  b.energy_gradient =
      b.profile.lib().sym_optional<EnergyGradientFn>("nwchemc_energy_gradient");
  b.set_params =
      b.profile.lib().sym_optional<SetParamsFn>("nwchemc_set_params");

  b.analytic_hessian = b.profile.lib().sym_optional<AnalyticHessianFn>(
      "nwchemc_analytic_hessian");

  if (!b.energy_gradient) {
    b.load_error = "engine missing nwchemc_energy_gradient";
    return false;
  }
  if (!b.set_params) {
    b.load_error = "engine missing nwchemc_set_params";
    return false;
  }
  b.file = abi::engine_file(
      opened.path, reinterpret_cast<const void *>(b.energy_gradient));
  retain_engine(b);
  b.loaded_path = engine_path;
  b.loaded = true;
  return true;
}

// NWChemPot is host-only dlopen of libnwchemc.so (no second "embed mode").
// Cap'n Proto fields enginePath / nwchemRoot are for *this* process to find
// and env-hint the library; the loaded ABI rejects non-empty enginePath in
// set_params / energy_gradient (not NWChem method input). Strip them from
// the blob passed across the dlopen boundary so multi-call SCF works.
std::vector<::capnp::word>
serialize_params_for_abi(const ::NWChemParams::Reader &params) {
  // Deep-copy all schema fields, then clear host-only library paths so the
  // loaded libnwchemc rejects non-empty enginePath/nwchemRoot in set_params.
  ::capnp::MallocMessageBuilder msg;
  msg.setRoot(params);
  auto out = msg.getRoot<::NWChemParams>();
  out.setEnginePath("");
  out.setNwchemRoot("");
  return abi::serialize_capnp(out.asReader());
}

bool push_params_to_engine(EngineBundle &b,
                           const std::vector<::capnp::word> &params_words) {
  if (!b.set_params)
    return false;
  const abi::BytesView view = abi::words_view(params_words);
  return b.set_params(view.data, view.size) == 0;
}

std::string params_summary(const ::NWChemParams::Reader &params) {
  std::string out = "basis=" + std::string(params.getBasis().cStr()) +
                    " theory=" + std::string(params.getTheory().cStr()) +
                    " scfType=" + std::string(params.getScfType().cStr()) +
                    " charge=" + std::to_string(params.getCharge()) +
                    " mult=" + std::to_string(params.getMultiplicity());
  if (params.getEnginePath().size() > 0)
    out += " enginePath=" + std::string(params.getEnginePath().cStr());
  if (params.getNwchemRoot().size() > 0)
    out += " nwchemRoot=" + std::string(params.getNwchemRoot().cStr());
  return out;
}

void copy_params_to_builder(const ::NWChemParams::Reader &params,
                            ::NWChemParams::Builder out) {
  out.setBasis(params.getBasis());
  out.setTheory(params.getTheory());
  out.setScfType(params.getScfType());
  out.setCharge(params.getCharge());
  out.setMultiplicity(params.getMultiplicity());
  out.setEnginePath(params.getEnginePath());
  out.setNwchemRoot(params.getNwchemRoot());
  out.setTask(params.getTask());
  out.setTitle(params.getTitle());
  out.setMemoryMb(params.getMemoryMb());
  out.setScratchDir(params.getScratchDir());
  out.setPermanentDir(params.getPermanentDir());
  const auto blocks = params.getInputBlocks();
  auto out_blocks = out.initInputBlocks(blocks.size());
  for (unsigned int i = 0; i < blocks.size(); ++i)
    out_blocks.set(i, blocks[i]);
  out.setInputStanzas(params.getInputStanzas());
}

::NWChemParams::Reader
read_params_words(const std::vector<::capnp::word> &params_words,
                  ::capnp::FlatArrayMessageReader &reader) {
  (void)params_words;
  return reader.getRoot<::NWChemParams>();
}

// The theories NWChem has second derivatives for. nwchemc reads an empty
// theory as scf.
bool theory_has_hessian(std::string theory) {
  std::transform(theory.begin(), theory.end(), theory.begin(),
                 [](unsigned char c) { return std::tolower(c); });
  return theory.empty() || theory == "scf" || theory == "dft";
}

// The Hessian of one geometry in eV/Angstrom^2. Positions and cell are
// compared bit for bit.
struct HessianCache {
  std::vector<double> positions;
  std::vector<int> numbers;
  std::vector<double> matrix;
  NWChemCResult answer{};

  [[nodiscard]] bool holds(const ForceInput &in) const {
    return !matrix.empty() && numbers.size() == in.nAtoms &&
           std::memcmp(numbers.data(), in.atmnrs,
                       in.nAtoms * sizeof(int)) == 0 &&
           std::memcmp(positions.data(), in.pos,
                       3 * in.nAtoms * sizeof(double)) == 0;
  }
};

std::mutex g_probe_mu;
bool g_probe_done = false;
bool g_probe_ok = false;
bool g_abi_probe_done = false;
bool g_abi_probe_ok = false;

} // namespace

struct NWChemPot::Impl {
  EngineBundle bundle;
  // Full params for getParams() (may include enginePath / nwchemRoot).
  std::vector<::capnp::word> params_words;
  // ABI blob (enginePath/nwchemRoot cleared) for set_params / energy_gradient.
  std::vector<::capnp::word> abi_params_words;
  std::string engine_path;
  std::string nwchem_root;
  // Reused gradient buffer for the engine ABI; avoids a per-call heap
  // allocation in forceImpl. forceImpl is const, hence mutable.
  mutable std::vector<double> grad_scratch;
  // Emptied by store(), so a Hessian never outlives its method options.
  mutable HessianCache hessian_cache;
  bool theory_has_hessian = true;

  void store(const ::NWChemParams::Reader &params) {
    params_words = abi::serialize_capnp(params);
    abi_params_words = serialize_params_for_abi(params);
    theory_has_hessian = rgpot::theory_has_hessian(params.getTheory().cStr());
    hessian_cache = HessianCache{};
  }
};

NWChemPot::NWChemPot() : Potential(PotType::NWChem), impl_(new Impl) {
  {
    ::capnp::MallocMessageBuilder msg;
    auto p = msg.initRoot<::NWChemParams>();
    impl_->store(p.asReader());
  }
  apply_env_hints(impl_->nwchem_root);
  if (try_load_engine(impl_->bundle, impl_->engine_path))
    (void)push_params_to_engine(impl_->bundle, impl_->abi_params_words);
}

NWChemPot::NWChemPot(const ::NWChemParams::Reader &params)
    : Potential(PotType::NWChem), impl_(new Impl) {
  impl_->store(params);
  impl_->engine_path = params.getEnginePath().cStr();
  impl_->nwchem_root = params.getNwchemRoot().cStr();
  apply_env_hints(impl_->nwchem_root);
  if (try_load_engine(impl_->bundle, impl_->engine_path))
    (void)push_params_to_engine(impl_->bundle, impl_->abi_params_words);
}

NWChemPot::~NWChemPot() { delete impl_; }

uint64_t NWChemPot::paramsKey() const noexcept {
  Fnv1a fp;
  fp.str("rgpot::NWChemPot");
  if (impl_) {
    fp.bytes(impl_->params_words.data(),
             impl_->params_words.size() * sizeof(::capnp::word));
    return abi::engine_params_key(fp.h, impl_->bundle.loaded,
                                  impl_->bundle.file);
  }
  return fp.h;
}

bool NWChemPot::setParams(const ::NWChemParams::Reader &params) {
  if (!impl_)
    impl_ = new Impl;

  const std::string next_engine_path = params.getEnginePath().cStr();
  const std::string next_nwchem_root = params.getNwchemRoot().cStr();

  impl_->store(params);
  impl_->engine_path = next_engine_path;
  impl_->nwchem_root = next_nwchem_root;
  apply_env_hints(impl_->nwchem_root);

  // Do not dlclose libnwchemc once loaded: NWChem/GA/MA are process-global.
  // A loaded engine stays in use unless an explicit enginePath names a
  // different library. That path is then loaded, and a failed load leaves the
  // bundle unloaded so the old engine cannot report success for it.
  const bool explicit_path_changed =
      !next_engine_path.empty() &&
      next_engine_path != impl_->bundle.loaded_path;
  if (!impl_->bundle.loaded || explicit_path_changed) {
    if (!try_load_engine(impl_->bundle, impl_->engine_path))
      return false;
  }
  if (!impl_->bundle.loaded)
    return false;
  return push_params_to_engine(impl_->bundle, impl_->abi_params_words);
}

void NWChemPot::getParams(::NWChemParams::Builder out) const {
  if (!impl_ || impl_->params_words.empty()) {
    ::capnp::MallocMessageBuilder msg;
    auto params = msg.initRoot<::NWChemParams>();
    copy_params_to_builder(params.asReader(), out);
    return;
  }

  auto words = kj::arrayPtr<const ::capnp::word>(impl_->params_words.data(),
                                                 impl_->params_words.size());
  ::capnp::FlatArrayMessageReader reader(words);
  auto params = read_params_words(impl_->params_words, reader);
  copy_params_to_builder(params, out);
}

bool NWChemPot::setPotentialConfig(const ::PotentialConfig::Reader &cfg,
                                   std::string *message_out) {
  switch (cfg.which()) {
  case ::PotentialConfig::NONE:
    if (message_out)
      *message_out = "no-op (rgpot params: none)";
    return true;
  case ::PotentialConfig::NWCHEM: {
    const auto nw = cfg.getNwchem();
    const bool ok = setParams(nw);
    if (message_out) {
      const std::string sum = params_summary(nw);
      if (ok)
        *message_out = "rgpot params applied (nwchem arm): " + sum;
      else if (!available())
        *message_out =
            "rgpot params nwchem arm failed (engine not loaded): " + sum;
      else
        *message_out = "rgpot params nwchem arm rejected by embed: " + sum;
    }
    return ok;
  }
  default:
    if (message_out)
      *message_out = "rgpot params arm " + rgpot::rpc::potentialConfigArm(cfg) +
                     " not handled by NWChemPot (use matching backend pot)";
    return false;
  }
}

bool NWChemPot::available() const {
  return impl_ && impl_->bundle.loaded && impl_->bundle.energy_gradient &&
         impl_->bundle.set_params;
}

// Keep a process-lifetime engine handle for probes. Real libnwchemc (and NWChem
// Fortran runtime) is not safe to dlclose and reload in the same process; a
// temporary EngineBundle destructor would unload symbols and poison later calls.
EngineBundle &probe_engine_bundle() {
  static EngineBundle retained;
  return retained;
}

bool NWChemPot::probeAvailable() {
  return abi::probe_once(g_probe_mu, g_probe_done, g_probe_ok, [] {
    EngineBundle &tmp = probe_engine_bundle();
    return tmp.loaded || try_load_engine(tmp, "");
  });
}

bool NWChemPot::abiAvailable() {
  return abi::probe_once(g_probe_mu, g_abi_probe_done, g_abi_probe_ok, [] {
    EngineBundle &tmp = probe_engine_bundle();
    if (!tmp.loaded && !try_load_engine(tmp, "")) {
      return false;
    }
    return tmp.profile.available != nullptr && tmp.profile.available() != 0;
  });
}

void NWChemPot::forceImpl(const ForceInput &in, ForceOut *out) const {
  if (!available()) {
    throw std::runtime_error(
        std::string("NWChem engine (libnwchemc) not loaded: ") +
        (impl_ ? impl_->bundle.load_error : "no impl"));
  }

  const int n = static_cast<int>(in.nAtoms);
  if (n <= 0)
    throw std::runtime_error("NWChemPot: nAtoms must be positive");
  if (!in.pos || !in.atmnrs || !out || !out->F)
    throw std::runtime_error("NWChemPot: null positions/atmnrs/forces buffer");

  nlist::requireSeparateAtoms(in.pos, in.nAtoms, nullptr,
                              "NWChemPot: the force is undefined for coincident atoms");

  std::vector<double> &grad = impl_->grad_scratch;
  grad.assign(static_cast<size_t>(n) * 3u, 0.0);
  const abi::BytesView params = abi::words_view(
      impl_->abi_params_words.empty() ? impl_->params_words
                                      : impl_->abi_params_words);
  NWChemCResult res = impl_->bundle.energy_gradient(
      n, in.pos, in.atmnrs, params.data, params.size, grad.data());

  if (!res.ok) {
    throw std::runtime_error(std::string("NWChem engine failed: ") +
                             res.message);
  }
  detail::noteEngineMessage("nwchemc", res.message);

  out->energy = res.energy_h * HARTREE_TO_EV;
  out->variance = 0.0;
  for (int i = 0; i < n * 3; ++i)
    out->F[static_cast<size_t>(i)] =
        grad[static_cast<size_t>(i)] * NEG_GRAD_TO_FORCE;
  clearStress(out);
}

PotCaps NWChemPot::caps() const noexcept {
  const bool second = available() && impl_->bundle.analytic_hessian &&
                      impl_->theory_has_hessian;
  return {.reentrancy = Reentrancy::ProcessSerial,
          .periodic = false,
          .analyticHvp = second,
          .analyticHessian = second};
}

const std::vector<double> &NWChemPot::hessianAt(const ForceInput &in) const {
  if (!available()) {
    throw std::runtime_error(
        std::string("NWChem engine (libnwchemc) not loaded: ") +
        (impl_ ? impl_->bundle.load_error : "no impl"));
  }
  if (!impl_->bundle.analytic_hessian) {
    throw std::runtime_error(
        "NWChemPot: this libnwchemc has no nwchemc_analytic_hessian; a newer "
        "nwchemc is needed for analytic second derivatives");
  }
  if (in.nAtoms == 0 ||
      in.nAtoms > static_cast<size_t>(std::numeric_limits<int>::max()) / 3)
    throw std::runtime_error("NWChemPot: invalid atom count for a Hessian");
  if (!in.pos || !in.atmnrs)
    throw std::runtime_error("NWChemPot: null positions/atmnrs buffer");
  nlist::requireSeparateAtoms(in.pos, in.nAtoms, nullptr,
                              "NWChemPot: the force is undefined for coincident atoms");

  HessianCache &cache = impl_->hessian_cache;
  if (cache.holds(in)) {
    // What the engine said belongs to the matrix, however often it is used.
    detail::noteEngineMessage("nwchemc", cache.answer.message);
    return cache.matrix;
  }
  cache = HessianCache{};

  const size_t dim = 3 * in.nAtoms;
  std::vector<double> matrix(dim * dim, 0.0);
  const abi::BytesView params = abi::words_view(impl_->abi_params_words);
  const NWChemCResult res = impl_->bundle.analytic_hessian(
      static_cast<int>(in.nAtoms), in.pos, in.atmnrs, params.data, params.size,
      matrix.data());
  if (!res.ok) {
    throw std::runtime_error(std::string("NWChem engine failed: ") +
                             res.message);
  }
  detail::noteEngineMessage("nwchemc", res.message);
  constexpr double to_ev_per_angstrom2 =
      HARTREE_TO_EV / (BOHR_TO_ANGSTROM * BOHR_TO_ANGSTROM);
  for (double &value : matrix)
    value *= to_ev_per_angstrom2;

  cache.positions.assign(in.pos, in.pos + dim);
  cache.numbers.assign(in.atmnrs, in.atmnrs + in.nAtoms);
  cache.matrix = std::move(matrix);
  cache.answer = res;
  return cache.matrix;
}

void NWChemPot::forgetHessian() const {
  if (impl_)
    impl_->hessian_cache = HessianCache{};
}

void NWChemPot::hessianImpl(const ForceInput &in, double *hessian) const {
  if (!hessian)
    throw std::runtime_error("NWChemPot: null Hessian buffer");
  const std::vector<double> &matrix = hessianAt(in);
  std::copy(matrix.begin(), matrix.end(), hessian);
}

void NWChemPot::hessianVectorImpl(const ForceInput &in, const double *v,
                                  double *hv) const {
  if (!v || !hv)
    throw std::runtime_error("NWChemPot: null Hessian-vector buffer");
  const std::vector<double> &matrix = hessianAt(in);
  const size_t dim = 3 * in.nAtoms;
  std::vector<double> product(dim, 0.0);
  for (size_t row = 0; row < dim; ++row)
    for (size_t col = 0; col < dim; ++col)
      product[row] += matrix[row * dim + col] * v[col];
  std::copy(product.begin(), product.end(), hv);
}

} // namespace rgpot
