// MIT License
// Copyright 2023--present rgpot developers

#include "rgpot/QMCPot/QMCPot.hpp"

#include "rgpot/FileRecord.hpp"
#include "rgpot/ParamHash.hpp"
#include "rgpot/abi/CapnpParamsHelper.hpp"
#include "rgpot/abi/Compat.hpp"
#include "rgpot/abi/ProfileLoader.hpp"
#include "rgpot/detail/EngineNote.hpp"
#include "rgpot/rpc/Potentials.capnp.h"
#include "rgpot/nlist/Coincident.hpp"
#include "rgpot/stress.hpp"

#include <capnp/message.h>
#include <capnp/serialize.h>

#include <algorithm>
#include <cmath>
#include <cstring>
#include <limits>
#include <mutex>
#include <utility>

namespace rgpot {

namespace {

constexpr const char *kPrefix = "qmcpackc";

/// What the frontend asks of the engine's Capabilities: the schema that
/// carries the stochastic-energy members, and the energy operation alone.
abi::Expectation engineExpectation() {
  abi::Expectation want;
  want.protocol_minor_min = 5;
  want.bridge_features = 0;
  want.required_operations = {::Capabilities::Operation::ENERGY};
  return want;
}

/// A PotentialConfig message whose arm is the QmcpackParams of @p config.
std::vector<::capnp::word> configWords(const QMCConfig &config) {
  ::capnp::MallocMessageBuilder message;
  auto params = message.initRoot<::PotentialConfig>().initQmcpack();
  auto command =
      params.initCommand(static_cast<unsigned int>(config.command.size()));
  for (unsigned int i = 0; i < command.size(); ++i) {
    command.set(i, config.command[i].c_str());
  }
  params.setSystemTemplatePath(config.system_template_path.c_str());
  params.setSectionTemplatePath(config.section_template_path.c_str());
  params.setMethod(config.method.c_str());
  params.setWalkers(config.walkers);
  params.setTimeStep(config.time_step);
  params.setTargetEnergyUncertainty(config.target_energy_uncertainty);
  params.setMaxBlocks(config.max_blocks);
  params.setEquilibrationBlocks(config.equilibration_blocks);
  params.setEnergyUnit(config.energy_unit.c_str());
  params.setWorkDir(config.work_dir.c_str());
  params.setOrbitalFileTemplate(config.orbital_file_template.c_str());
  params.setBlocksPerSection(config.blocks_per_section);
  params.setStepsPerBlock(config.steps_per_block);
  auto flat = ::capnp::messageToFlatArray(message);
  std::vector<::capnp::word> words(flat.size());
  if (!words.empty()) {
    std::memcpy(words.data(), flat.begin(), flat.asBytes().size());
  }
  return words;
}

/// The ForceInput of one call: Angstrom in, eV out, and the orbital key
/// when one is selected. A box of zeros stands for no cell.
std::vector<::capnp::word>
forceInputWords(const ForceInput &in, const std::optional<std::int64_t> &key) {
  ::capnp::MallocMessageBuilder message;
  auto force_input = message.initRoot<::ForceInput>();
  const auto coordinates = static_cast<unsigned int>(in.nAtoms * 3u);
  auto pos = force_input.initPos(coordinates);
  for (unsigned int i = 0; i < coordinates; ++i) {
    pos.set(i, in.pos[i]);
  }
  auto numbers = force_input.initAtmnrs(static_cast<unsigned int>(in.nAtoms));
  for (unsigned int i = 0; i < in.nAtoms; ++i) {
    numbers.set(i, in.atmnrs[i]);
  }
  auto box = force_input.initBox(9);
  for (unsigned int i = 0; i < 9; ++i) {
    box.set(i, in.box[i]);
  }
  force_input.setLengthUnit("angstrom");
  force_input.setEnergyUnit("eV");
  if (key) {
    force_input.setHasOrbitalKey(true);
    force_input.setOrbitalKey(*key);
  }
  auto flat = ::capnp::messageToFlatArray(message);
  std::vector<::capnp::word> words(flat.size());
  if (!words.empty()) {
    std::memcpy(words.data(), flat.begin(), flat.asBytes().size());
  }
  return words;
}

} // namespace

struct QMCPot::Impl {
  abi::ProfileLoader profile;
  void *session = nullptr;
  FileRecord library;
  FileRecord system_template;
  FileRecord section_template;
  mutable std::mutex mutex;
  mutable double last_uncertainty_ev = 0.0;
  mutable std::uint64_t last_samples = 0;

  ~Impl() {
    if (session != nullptr && profile.session_destroy != nullptr) {
      profile.session_destroy(session);
    }
  }

  /// The engine's thread-local reason for the call that just failed.
  std::string engineError() const {
    const char *text =
        profile.last_error != nullptr ? profile.last_error() : nullptr;
    return (text != nullptr && *text != '\0') ? text : "no reason given";
  }
};

QMCPot::QMCPot() : Potential(PotType::QMC) {}

QMCPot::QMCPot(const QMCConfig &config)
    : Potential(PotType::QMC), m_config(config),
      m_impl(std::make_unique<Impl>()) {
  try {
    abi::checked_load(m_impl->profile, kPrefix, config.engine_path,
                      engineExpectation());
  } catch (const std::exception &error) {
    throw QMCError(std::string("QMCPot: ") + error.what());
  }
  m_impl->library = abi::engine_file(
      m_impl->profile.loaded_path(),
      reinterpret_cast<const void *>(m_impl->profile.session_create_from_config));
  m_impl->system_template = fileRecord(config.system_template_path);
  m_impl->section_template = fileRecord(config.section_template_path);
  const auto words = configWords(config);
  const abi::BytesView view = abi::words_view(words);
  m_impl->session =
      m_impl->profile.session_create_from_config(view.data, view.size);
  if (m_impl->session == nullptr) {
    throw std::invalid_argument("QMCPot: " + m_impl->engineError());
  }
}

QMCPot::~QMCPot() = default;

bool QMCPot::configured() const noexcept {
  return m_impl != nullptr && m_impl->session != nullptr;
}

const std::string &QMCPot::libraryPath() const noexcept {
  static const std::string none;
  return m_impl != nullptr ? m_impl->profile.loaded_path() : none;
}

std::string QMCPot::engineVersion() const {
  if (m_impl == nullptr || m_impl->profile.version == nullptr) {
    return {};
  }
  const char *text = m_impl->profile.version();
  return text != nullptr ? text : "";
}

double QMCPot::lastUncertainty() const noexcept {
  return m_impl != nullptr ? m_impl->last_uncertainty_ev : 0.0;
}

std::uint64_t QMCPot::lastSamples() const noexcept {
  return m_impl != nullptr ? m_impl->last_samples : 0;
}

uint64_t QMCPot::paramsKey() const noexcept {
  Fnv1a fp;
  fp.u64(kKernelVersion);
  if (m_impl != nullptr) {
    m_impl->library.addTo(fp);
    m_impl->system_template.addTo(fp);
    m_impl->section_template.addTo(fp);
  }
  fp.u64(m_config.command.size());
  for (const std::string &argument : m_config.command) {
    fp.str(argument);
  }
  fp.str(m_config.system_template_path);
  fp.str(m_config.section_template_path);
  fp.str(m_config.method);
  fp.u64(m_config.walkers);
  fp.f64(m_config.time_step);
  fp.f64(m_config.target_energy_uncertainty);
  fp.u64(m_config.max_blocks);
  fp.u64(m_config.equilibration_blocks);
  fp.str(m_config.energy_unit);
  fp.str(m_config.orbital_file_template);
  fp.u64(m_config.blocks_per_section);
  fp.u64(m_config.steps_per_block);
  return fp.h;
}

void QMCPot::forceImpl(const ForceInput &in, ForceOut *out) const {
  if (!configured()) {
    throw QMCError("QMCPot: no configuration; send the qmcpack arm of "
                   "PotentialConfig through configure before calculate");
  }
  const std::size_t n = in.nAtoms;
  if (n == 0) {
    throw std::invalid_argument("QMCPot: nAtoms must be positive");
  }
  nlist::requireSeparateAtoms(in.pos, in.nAtoms, nullptr,
                              "QMCPot: the force is undefined for coincident atoms");
  const std::lock_guard<std::mutex> lock(m_impl->mutex);
  const abi::ProfileLoader &profile = m_impl->profile;

  const auto request = forceInputWords(in, m_orbital_key);
  const abi::BytesView request_view = abi::words_view(request);
  const std::size_t required = profile.potential_result_size_for_force_input(
      request_view.data, request_view.size);
  if (required == 0) {
    throw QMCError("QMCPot: the engine refused the request: " +
                   m_impl->engineError());
  }
  std::vector<::capnp::word> reply(
      (required + sizeof(::capnp::word) - 1u) / sizeof(::capnp::word));
  std::size_t written = 0;
  const abi::ProfileResult status = profile.session_calculate_result(
      m_impl->session, request_view.data, request_view.size, reply.data(),
      reply.size() * sizeof(::capnp::word), &written);
  if (status.ok == 0) {
    // The thread's last error is the full text; the result carries its
    // first 511 bytes.
    const std::string full = m_impl->engineError();
    throw QMCError("QMCPot: " +
                   (full != "no reason given" ? full
                                              : std::string(status.message)));
  }
  detail::noteEngineMessage("qmcpackc", status.message);
  if (written == 0 || written > reply.size() * sizeof(::capnp::word) ||
      written % sizeof(::capnp::word) != 0) {
    throw QMCError("QMCPot: the engine returned an invalid PotentialResult");
  }
  ::capnp::FlatArrayMessageReader reader(kj::arrayPtr<const ::capnp::word>(
      reply.data(), written / sizeof(::capnp::word)));
  const auto result = reader.getRoot<::PotentialResult>();
  if (result.getForcesValid() || result.getForces().size() != 0) {
    throw QMCError("QMCPot: the engine returned forces; this frontend "
                   "serves the energy-only qmcpackc profile");
  }
  const double sigma = result.getEnergyUncertainty();
  if (!std::isfinite(result.getEnergy()) || !(sigma > 0.0) ||
      result.getEnergySamples() == 0) {
    throw QMCError("QMCPot: the engine returned an energy without a "
                   "standard error and a sample count");
  }
  m_impl->last_uncertainty_ev = sigma;
  m_impl->last_samples = result.getEnergySamples();
  out->energy = result.getEnergy();
  out->variance = sigma * sigma;
  std::fill(out->F, out->F + 3 * n, std::numeric_limits<double>::quiet_NaN());
  clearStress(out);
}

} // namespace rgpot
