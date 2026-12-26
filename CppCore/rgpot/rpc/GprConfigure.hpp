#pragma once
// MIT License
// Copyright 2023--present rgpot developers

#include <cstdint>
#include <exception>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <utility>

#include "rgpot/GPRPot/GPRPot.hpp"
#include "rgpot/rpc/PotentialConfigArm.hpp"
#include "rgpot/rpc/Potentials.capnp.h"

namespace rgpot::rpc {

/// The fixed model of the gpr arm.
///
/// The other mode of the arm, a surrogate that learns from `oracle`, answers
/// a geometry by what it was asked before. A potential does not, so that mode
/// belongs to a host that drives a learning engine through the engine C ABI.
///
/// Throws std::invalid_argument for a message that sets both or neither of
/// `oracle` and `model`, that sets `oracle`, or that gives the fixed model a
/// setting of the learning mode.
[[nodiscard]] inline ::GprModelParams::Reader
gprModelFrom(const ::GprParams::Reader &params) {
  if (params.hasOracle() == params.hasModel()) {
    throw std::invalid_argument(
        std::string("the gpr arm sets ") +
        (params.hasModel() ? "both oracle and model"
                           : "neither oracle nor model") +
        ", and it takes one of them");
  }
  if (params.hasOracle()) {
    throw std::invalid_argument(
        "the gpr arm sets oracle, and rgpot serves the fixed model of that arm "
        "only; a surrogate that learns from an oracle is an engine that its "
        "host drives");
  }
  const ::GprParams::Reader plain;
  std::string names;
  const auto note = [&](bool differs, const char *name) {
    if (differs) {
      names += (names.empty() ? "" : ", ") + std::string(name);
    }
  };
  note(params.getSigmaLoFactor() != plain.getSigmaLoFactor(), "sigmaLoFactor");
  note(params.getSigmaHiFactor() != plain.getSigmaHiFactor(), "sigmaHiFactor");
  note(params.getCertifyBelowForce() != plain.getCertifyBelowForce(),
       "certifyBelowForce");
  note(params.getRefitTrainingRevisions() != plain.getRefitTrainingRevisions(),
       "refitTrainingRevisions");
  note(params.getEnginePath().size() != 0, "enginePath");
  if (!names.empty()) {
    throw std::invalid_argument(
        "the gpr arm sets model, and a fixed model does not read " + names);
  }
  return params.getModel();
}

/// The fields of GprModelParams as those of GPRConfig, whose constructor
/// checks the values.
[[nodiscard]] inline GPRConfig
gprConfigFrom(const ::GprModelParams::Reader &params) {
  const auto newer = [](const char *field) {
    return std::invalid_argument("the gpr arm has a " + std::string(field) +
                                 " newer than this build's schema");
  };
  GPRConfig config;
  config.model_path = params.getModelPath().cStr();
  config.training_path = params.getTrainingPath().cStr();
  config.library_path = params.getLibraryPath().cStr();
  switch (params.getProcess()) {
  case ::GprModelParams::Process::GAUSSIAN:
    config.process = GPRProcess::Gaussian;
    break;
  case ::GprModelParams::Process::STUDENT_T:
    config.process = GPRProcess::StudentT;
    break;
  default:
    throw newer("process");
  }
  switch (params.getFitObjective()) {
  case ::GprModelParams::FitObjective::MAXIMUM_A_POSTERIORI:
    config.fit_objective = GPRFitObjective::MaximumAPosteriori;
    break;
  case ::GprModelParams::FitObjective::MARGINAL_LIKELIHOOD:
    config.fit_objective = GPRFitObjective::MarginalLikelihood;
    break;
  default:
    throw newer("fitObjective");
  }
  switch (params.getPriorMean()) {
  case ::GprModelParams::PriorMean::CONSTANT:
    config.prior_mean = GPRPriorMean::Constant;
    break;
  case ::GprModelParams::PriorMean::ZBL:
    config.prior_mean = GPRPriorMean::ZBL;
    break;
  case ::GprModelParams::PriorMean::MORSE:
    config.prior_mean = GPRPriorMean::Morse;
    break;
  default:
    throw newer("priorMean");
  }
  config.likelihood_noise_variance = params.getLikelihoodNoiseVariance();
  config.max_iterations = params.getMaxIterations();
  config.function_tolerance = params.getFunctionTolerance();
  config.solution_tolerance = params.getSolutionTolerance();
  config.student_t_shape = params.getStudentTShape();
  config.student_t_scale = params.getStudentTScale();
  config.frozen_activation_radius = params.getFrozenActivationRadius();
  const auto features = params.getRffFeatures();
  switch (features.which()) {
  case ::FeatureCount::DISABLED:
    config.rff_features = 0;
    break;
  case ::FeatureCount::AUTO_SELECT:
    config.rff_features = -1;
    break;
  case ::FeatureCount::COUNT: {
    // GPRConfig gives 0 and -1 other meanings, so a count that would become
    // one of them stops here.
    constexpr auto kMost = std::numeric_limits<std::int32_t>::max();
    const std::uint32_t count = features.getCount();
    if (count < 1 || count > static_cast<std::uint32_t>(kMost)) {
      throw std::invalid_argument("the gpr arm has an rffFeatures count of " +
                                  std::to_string(count) + ", and it is 1 to " +
                                  std::to_string(kMost));
    }
    config.rff_features = static_cast<std::int32_t>(count);
    break;
  }
  default:
    throw newer("rffFeatures");
  }
  config.rff_force_tolerance_fraction = params.getRffForceToleranceFraction();
  config.use_rigid_null_deflation = params.getUseRigidNullDeflation();
  switch (params.getPosteriorSolver()) {
  case ::GprModelParams::PosteriorSolver::LIBRARY_DEFAULT:
    config.posterior_solver = GPRPosteriorSolver::LibraryDefault;
    break;
  case ::GprModelParams::PosteriorSolver::HS_SVD:
    config.posterior_solver = GPRPosteriorSolver::HsSvd;
    break;
  case ::GprModelParams::PosteriorSolver::CHOLESKY:
    config.posterior_solver = GPRPosteriorSolver::Cholesky;
    break;
  default:
    throw newer("posteriorSolver");
  }
  config.jitter_variance = params.getJitterVariance();
  config.answer_outside_support = params.getAnswerOutsideSupport();
  config.predict_variance = params.getPredictVariance();
  return config;
}

struct GprConfigureResult {
  bool ok = false;
  std::unique_ptr<GPRPot> replacement;
  std::string message;
};

/// Builds the model of the gpr arm. The message says how the fit ended. A fit
/// that reached maxIterations is served, and nothing else tells the client.
[[nodiscard]] inline GprConfigureResult
configureGpr(const ::PotentialConfig::Reader &cfg) {
  GprConfigureResult result;
  if (cfg.which() == ::PotentialConfig::NONE) {
    result.ok = true;
    result.message = "no-op (rgpot params: none)";
    return result;
  }
  if (cfg.which() != ::PotentialConfig::GPR) {
    result.message =
        "rgpot params arm " + potentialConfigArm(cfg) +
        " not handled by GPRPot (use matching backend pot)";
    return result;
  }
  try {
    auto pot =
        std::make_unique<GPRPot>(gprConfigFrom(gprModelFrom(cfg.getGpr())));
    const GPRModelReport &report = pot->report();
    result.message = "rgpot params applied (gpr arm): " +
                     std::to_string(report.observations) +
                     " training geometries, ";
    if (pot->config().model_path.empty()) {
      result.message += std::to_string(report.fit_iterations) +
                        " fit iterations, stop reason " +
                        report.fit_stop_reason;
    } else {
      result.message += "trained state restored";
    }
    result.message += ", gpridge " + pot->libraryVersion();
    result.replacement = std::move(pot);
    result.ok = true;
  } catch (const std::exception &error) {
    result.message =
        std::string("rgpot params gpr arm rejected: ") + error.what();
  }
  return result;
}

} // namespace rgpot::rpc
