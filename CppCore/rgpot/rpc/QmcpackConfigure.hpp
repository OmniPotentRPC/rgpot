#pragma once
// MIT License
// Copyright 2023--present rgpot developers

#include <exception>
#include <memory>
#include <stdexcept>
#include <string>

#include "rgpot/QMCPot/QMCPot.hpp"
#include "rgpot/rpc/PotentialConfigArm.hpp"
#include "rgpot/rpc/Potentials.capnp.h"

namespace rgpot::rpc {

/// Every field is on the wire, so the result never depends on the pot being
/// replaced.
[[nodiscard]] inline QMCConfig
qmcConfigFrom(const ::QmcpackParams::Reader &params) {
  QMCConfig config;
  for (const auto argument : params.getCommand()) {
    config.command.emplace_back(argument.cStr());
  }
  config.system_template_path = params.getSystemTemplatePath().cStr();
  config.section_template_path = params.getSectionTemplatePath().cStr();
  config.method = params.getMethod().cStr();
  config.walkers = params.getWalkers();
  config.time_step = params.getTimeStep();
  config.target_energy_uncertainty = params.getTargetEnergyUncertainty();
  config.max_blocks = params.getMaxBlocks();
  config.equilibration_blocks = params.getEquilibrationBlocks();
  config.energy_unit = params.getEnergyUnit().cStr();
  config.work_dir = params.getWorkDir().cStr();
  config.orbital_file_template = params.getOrbitalFileTemplate().cStr();
  config.blocks_per_section = params.getBlocksPerSection();
  config.steps_per_block = params.getStepsPerBlock();
  return config;
}

struct QmcpackConfigureResult {
  bool ok = false;
  std::unique_ptr<QMCPot> replacement;
  std::string message;
};

[[nodiscard]] inline QmcpackConfigureResult
configureQmcpack(const ::PotentialConfig::Reader &cfg) {
  QmcpackConfigureResult result;
  if (cfg.which() == ::PotentialConfig::NONE) {
    result.ok = true;
    result.message = "no-op (rgpot params: none)";
    return result;
  }
  if (cfg.which() != ::PotentialConfig::QMCPACK) {
    result.message =
        "rgpot params arm " + potentialConfigArm(cfg) +
        " not handled by QMCPot (use matching backend pot)";
    return result;
  }
  try {
    result.replacement =
        std::make_unique<QMCPot>(qmcConfigFrom(cfg.getQmcpack()));
    result.ok = true;
    result.message = "rgpot params applied (qmcpack arm)";
  } catch (const std::exception &error) {
    result.message =
        std::string("rgpot params qmcpack arm rejected: ") + error.what();
  }
  return result;
}

} // namespace rgpot::rpc
