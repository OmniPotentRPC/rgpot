// MIT License
// Copyright 2023--present rgpot developers
//
// The gpr arm of a PotentialConfig: its fields against those of GPRConfig,
// the potential makePotential builds from it, and what it refuses.
// RGPOT_GPRIDGE_FAKE names a stand-in for libgpridge.

#include <cstddef>
#include <cstdint>
#include <functional>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <capnp/any.h>
#include <capnp/dynamic.h>
#include <capnp/message.h>
#include <capnp/schema.h>
#include <capnp/serialize.h>
#include <catch2/catch_all.hpp>

#include "gpr_test_support.hpp"
#include "rgpot/GPRPot/GPRPot.hpp"
#include "rgpot/PotentialFactory.hpp"
#include "rgpot/rpc/GprConfigure.hpp"

using Catch::Matchers::ContainsSubstring;
using Catch::Matchers::MessageMatches;
using rgpot::GPRConfig;
using rgpot::GPRErrorCode;
using rgpot::GPRFitObjective;
using rgpot::GPRPosteriorSolver;
using rgpot::GPRPot;
using rgpot::GPRPriorMean;
using rgpot::GPRProcess;
using rgpot::rpc::gprConfigFrom;
using namespace rgpot::testgpr;

namespace {

/// A PotentialConfig with the gpr arm, and the potential a host makes of it.
struct Arm {
  capnp::MallocMessageBuilder message;
  ::PotentialConfig::Builder config = message.initRoot<::PotentialConfig>();
  ::GprParams::Builder gpr = config.initGpr();

  [[nodiscard]] std::unique_ptr<rgpot::PotentialBase> make() {
    return rgpot::makePotential(config.asReader());
  }
  /// As a host does that got the message from elsewhere.
  [[nodiscard]] std::unique_ptr<rgpot::PotentialBase> fromBytes() {
    const auto words = capnp::messageToFlatArray(message);
    return rgpot::makePotential(words.asBytes().begin(),
                                words.asBytes().size());
  }
};

/// Compares every field. One that GPRConfig gains stops the binding.
void checkSame(const GPRConfig &got, const GPRConfig &want) {
  const auto &[model_path, training_path, library_path, process, fit_objective,
               prior_mean, noise, max_iterations, function_tolerance,
               solution_tolerance, shape, scale, radius, features, fraction,
               deflation, solver, jitter, outside, variance] = want;
  CHECK(got.model_path == model_path);
  CHECK(got.training_path == training_path);
  CHECK(got.library_path == library_path);
  CHECK(got.process == process);
  CHECK(got.fit_objective == fit_objective);
  CHECK(got.prior_mean == prior_mean);
  CHECK(got.likelihood_noise_variance == noise);
  CHECK(got.max_iterations == max_iterations);
  CHECK(got.function_tolerance == function_tolerance);
  CHECK(got.solution_tolerance == solution_tolerance);
  CHECK(got.student_t_shape == shape);
  CHECK(got.student_t_scale == scale);
  CHECK(got.frozen_activation_radius == radius);
  CHECK(got.rff_features == features);
  CHECK(got.rff_force_tolerance_fraction == fraction);
  CHECK(got.use_rigid_null_deflation == deflation);
  CHECK(got.posterior_solver == solver);
  CHECK(got.jitter_variance == jitter);
  CHECK(got.answer_outside_support == outside);
  CHECK(got.predict_variance == variance);
}

/// Checks that @p pairs has every enumerant of the schema, that each becomes
/// its counterpart, and that one behind the last is refused.
template <class Wire, class Native>
void checkEnumerants(const char *name,
                     void (::GprModelParams::Builder::*set)(Wire),
                     Native GPRConfig::*field,
                     const std::vector<std::pair<Wire, Native>> &pairs) {
  INFO(name);
  capnp::MallocMessageBuilder message;
  auto params = message.initRoot<::GprModelParams>();
  CHECK(pairs.size() == capnp::Schema::from<Wire>().getEnumerants().size());
  for (const auto &[wire, native] : pairs) {
    (params.*set)(wire);
    CHECK(gprConfigFrom(params.asReader()).*field == native);
  }
  (params.*set)(static_cast<Wire>(pairs.size()));
  CHECK_THROWS_MATCHES(
      gprConfigFrom(params.asReader()), std::invalid_argument,
      MessageMatches(ContainsSubstring("the gpr arm has a " + std::string(name) +
                                       " newer than this build's schema")));
}

} // namespace

TEST_CASE("every field of a model reaches GPRConfig", "[gpr-arm]") {
  capnp::MallocMessageBuilder message;
  auto params = message.initRoot<::GprModelParams>();
  // The defaults of the schema are those of GPRConfig.
  checkSame(gprConfigFrom(params.asReader()), GPRConfig{});

  GPRConfig want;
  params.setModelPath(want.model_path = "state.npz");
  params.setTrainingPath(want.training_path = "rows.npz");
  params.setLibraryPath(want.library_path = "libgpridge.so");
  params.setProcess(::GprModelParams::Process::STUDENT_T);
  want.process = GPRProcess::StudentT;
  params.setFitObjective(::GprModelParams::FitObjective::MARGINAL_LIKELIHOOD);
  want.fit_objective = GPRFitObjective::MarginalLikelihood;
  params.setPriorMean(::GprModelParams::PriorMean::MORSE);
  want.prior_mean = GPRPriorMean::Morse;
  params.setLikelihoodNoiseVariance(want.likelihood_noise_variance = 2e-5);
  params.setMaxIterations(want.max_iterations = 4000000000u);
  params.setFunctionTolerance(want.function_tolerance = 3e-5);
  params.setSolutionTolerance(want.solution_tolerance = 4e-5);
  params.setStudentTShape(want.student_t_shape = 5.0);
  params.setStudentTScale(want.student_t_scale = 6.0);
  params.setFrozenActivationRadius(want.frozen_activation_radius = 7.0);
  params.initRffFeatures().setCount(want.rff_features = 2147483647);
  params.setRffForceToleranceFraction(want.rff_force_tolerance_fraction = 0.8);
  params.setUseRigidNullDeflation(want.use_rigid_null_deflation = true);
  params.setPosteriorSolver(::GprModelParams::PosteriorSolver::CHOLESKY);
  want.posterior_solver = GPRPosteriorSolver::Cholesky;
  params.setJitterVariance(want.jitter_variance = 9e-5);
  params.setAnswerOutsideSupport(want.answer_outside_support = true);
  params.setPredictVariance(want.predict_variance = false);
  checkSame(gprConfigFrom(params.asReader()), want);

  // No field of the schema was left out above.
  const capnp::DynamicStruct::Reader fields(params.asReader());
  for (const auto field : fields.getSchema().getFields()) {
    INFO(field.getProto().getName().cStr());
    CHECK(fields.has(field, capnp::HasMode::NON_DEFAULT));
  }
}

TEST_CASE("each enumerant of a model has its counterpart", "[gpr-arm]") {
  using Wire = ::GprModelParams;
  checkEnumerants<Wire::Process, GPRProcess>(
      "process", &Wire::Builder::setProcess, &GPRConfig::process,
      {{Wire::Process::GAUSSIAN, GPRProcess::Gaussian},
       {Wire::Process::STUDENT_T, GPRProcess::StudentT}});
  checkEnumerants<Wire::FitObjective, GPRFitObjective>(
      "fitObjective", &Wire::Builder::setFitObjective,
      &GPRConfig::fit_objective,
      {{Wire::FitObjective::MAXIMUM_A_POSTERIORI,
        GPRFitObjective::MaximumAPosteriori},
       {Wire::FitObjective::MARGINAL_LIKELIHOOD,
        GPRFitObjective::MarginalLikelihood}});
  checkEnumerants<Wire::PriorMean, GPRPriorMean>(
      "priorMean", &Wire::Builder::setPriorMean, &GPRConfig::prior_mean,
      {{Wire::PriorMean::CONSTANT, GPRPriorMean::Constant},
       {Wire::PriorMean::ZBL, GPRPriorMean::ZBL},
       {Wire::PriorMean::MORSE, GPRPriorMean::Morse}});
  checkEnumerants<Wire::PosteriorSolver, GPRPosteriorSolver>(
      "posteriorSolver", &Wire::Builder::setPosteriorSolver,
      &GPRConfig::posterior_solver,
      {{Wire::PosteriorSolver::LIBRARY_DEFAULT,
        GPRPosteriorSolver::LibraryDefault},
       {Wire::PosteriorSolver::HS_SVD, GPRPosteriorSolver::HsSvd},
       {Wire::PosteriorSolver::CHOLESKY, GPRPosteriorSolver::Cholesky}});
}

TEST_CASE("a count of features keeps its meaning", "[gpr-arm]") {
  capnp::MallocMessageBuilder message;
  auto params = message.initRoot<::GprModelParams>();
  auto features = params.initRffFeatures();
  const auto got = [&] { return gprConfigFrom(params.asReader()).rff_features; };
  CHECK(got() == 0);
  features.setAutoSelect();
  CHECK(got() == -1);
  features.setCount(24);
  CHECK(got() == 24);
  // As numbers of GPRConfig these are none, -1 and -2147483648.
  for (const std::uint32_t count : {0u, 4294967295u, 2147483648u}) {
    features.setCount(count);
    CHECK_THROWS_MATCHES(
        got(), std::invalid_argument,
        MessageMatches(ContainsSubstring(
            "the gpr arm has an rffFeatures count of " + std::to_string(count) +
            ", and it is 1 to 2147483647")));
  }

  const auto shape = capnp::Schema::from<::FeatureCount>().getProto().getStruct();
  capnp::toAny(features).getDataSection()[2 * shape.getDiscriminantOffset()] =
      static_cast<kj::byte>(shape.getDiscriminantCount());
  CHECK_THROWS_MATCHES(got(), std::invalid_argument,
                       MessageMatches(ContainsSubstring(
                           "rffFeatures newer than this build's schema")));
}

TEST_CASE("the gpr arm serves the model its file names", "[gpr-arm]") {
  const Scratch scratch;
  Arm arm;
  auto model = arm.gpr.initModel();
  GPRConfig config;
  model.setLibraryPath(config.library_path = requiredEnv("RGPOT_GPRIDGE_FAKE"));
  SECTION("rows to fit") {
    config.training_path = scratch.file("rows.npz");
    rgpot::testio::save_npz(config.training_path, archiveArrays(rows(3)));
    model.setTrainingPath(config.training_path);
  }
  SECTION("a trained state") {
    model.setModelPath(config.model_path = scratch.state("moving"));
  }

  const GPRPot direct(config);
  const auto geometry = queries(1).front();
  const auto want = ask(direct, kNumbers, geometry);
  const auto check = [&](const std::unique_ptr<rgpot::PotentialBase> &made) {
    const auto *pot = dynamic_cast<const GPRPot *>(made.get());
    REQUIRE(pot != nullptr);
    checkSame(pot->config(), config);
    CHECK(pot->paramsKey() == direct.paramsKey());
    const auto got = ask(*pot, kNumbers, geometry);
    CHECK(got.energy == want.energy);
    CHECK(got.variance == want.variance);
    CHECK(got.forces == want.forces);
    refused([&] { ask(*pot, {8, 1, 1, 7, 8}, geometry); },
            GPRErrorCode::UnknownElement,
            "atom 3 is N, which is not in the training set");
  };
  check(arm.make());
  check(arm.fromBytes());

  model.setLibraryPath("/nonexistent/libgpridge.so");
  refused([&] { (void)arm.make(); }, GPRErrorCode::LibraryNotFound,
          "libgpridge not loaded (tried /nonexistent/libgpridge.so)");
}

TEST_CASE("a gpr arm that rgpot cannot honour is refused by name",
          "[gpr-arm]") {
  // The library does not exist, so a refusal comes before it is opened.
  const auto fixed = [](Arm &arm) {
    auto model = arm.gpr.initModel();
    model.setTrainingPath("/nonexistent/rows.npz");
    model.setLibraryPath("/nonexistent/libgpridge.so");
    return model;
  };
  const auto learn = [](Arm &arm) {
    arm.gpr.initOracle().initBuiltin().setName("morse");
  };
  const std::vector<std::pair<std::function<void(Arm &)>, std::string>> cases = {
      {[](Arm &) {}, "the gpr arm sets neither oracle nor model"},
      {[=](Arm &arm) {
         fixed(arm);
         learn(arm);
       },
       "the gpr arm sets both oracle and model"},
      {learn, "the gpr arm sets oracle, and rgpot serves the fixed model"},

      {[=](Arm &arm) {
         fixed(arm);
         arm.gpr.setSigmaLoFactor(0.5);
       },
       "a fixed model does not read sigmaLoFactor"},
      {[=](Arm &arm) {
         fixed(arm);
         arm.gpr.setSigmaHiFactor(std::numeric_limits<double>::quiet_NaN());
         arm.gpr.setCertifyBelowForce(0.01);
       },
       "a fixed model does not read sigmaHiFactor, certifyBelowForce"},
      {[=](Arm &arm) {
         fixed(arm);
         arm.gpr.setRefitTrainingRevisions(0);
         arm.gpr.setEnginePath("/nonexistent/libgpr_engine.so");
       },
       "a fixed model does not read refitTrainingRevisions, enginePath"},

      {[=](Arm &arm) { fixed(arm).setModelPath("/nonexistent/state.npz"); },
       "set one of model_path and training_path"},
      {[=](Arm &arm) { fixed(arm).setLikelihoodNoiseVariance(0.0); },
       "likelihood_noise_variance is 0"},
      {[=](Arm &arm) { fixed(arm).setMaxIterations(0); },
       "max_iterations is 0"},
      {[=](Arm &arm) { fixed(arm).setStudentTShape(3.0); },
       "student_t_shape and student_t_scale are read with process StudentT"},
  };
  for (const auto &[change, why] : cases) {
    INFO(why);
    Arm arm;
    change(arm);
    CHECK_THROWS_MATCHES(arm.make(), std::invalid_argument,
                         MessageMatches(ContainsSubstring(why)));
    CHECK_THROWS_MATCHES(arm.fromBytes(), std::invalid_argument,
                         MessageMatches(ContainsSubstring(why)));
  }
}
