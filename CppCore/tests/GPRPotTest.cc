// MIT License
// Copyright 2023--present rgpot developers
//
// GPRPot over the stand-in of gpridge_fake_library.cc: what reaches the
// library, how the atoms and rows are laid out, and every refusal.
// GPRPotGpridgeTest.cc compares the numbers with gpridge itself.
//
// RGPOT_GPRIDGE_FAKE names the stand-in. The names with _MAJOR2, _MINOR12,
// _LACKING and _OTHER behind it are the same library with another ABI, with
// a function left out, and with all of them left out.

#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <functional>
#include <limits>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <catch2/catch_all.hpp>
#include <gpridge_c.h>

#include "gpr_test_support.hpp"

using Catch::Matchers::ContainsSubstring;
using Catch::Matchers::MessageMatches;
using rgpot::GPRConfig;
using rgpot::GPRError;
using rgpot::GPRErrorCode;
using rgpot::GPRFitObjective;
using rgpot::GPRPosteriorSolver;
using rgpot::GPRPot;
using rgpot::GPRPriorMean;
using rgpot::GPRProcess;
using rgpot::GPRTrainingSet;
using rgpot::testio::npy_payload;
using namespace rgpot::testgpr;

namespace {

constexpr double kStiffness = 4.0; // of the stand-in, eV/Angstrom^2

GPRConfig standIn() {
  GPRConfig config;
  config.library_path = requiredEnv("RGPOT_GPRIDGE_FAKE");
  return config;
}

/// A configuration whose library does not exist. What it throws comes
/// before the library is opened.
GPRConfig withoutLibrary() {
  GPRConfig config;
  config.library_path = "/nonexistent/libgpridge.so";
  return config;
}

/// What the stand-in was given by the last training call.
std::map<std::string, std::string> given(const std::string &path) {
  std::map<std::string, std::string> out;
  std::ifstream in(path);
  for (std::string line; std::getline(in, line);) {
    const auto at = line.find('=');
    out[line.substr(0, at)] = line.substr(at + 1);
  }
  REQUIRE_FALSE(out.empty());
  return out;
}

double real(const std::map<std::string, std::string> &log,
            const std::string &key) {
  INFO(key);
  return std::stod(log.at(key));
}
int whole(const std::map<std::string, std::string> &log,
          const std::string &key) {
  INFO(key);
  return std::stoi(log.at(key));
}

std::vector<double> reals(const std::string &text) {
  std::istringstream in(text);
  std::vector<double> out;
  for (double value = 0.0; in >> value;) {
    out.push_back(value);
  }
  return out;
}

using Arrays = std::map<std::string, std::vector<std::uint8_t>>;

Arrays arraysOf(const std::string &name) { return payloadsOf(stateOf(name)); }

std::vector<std::uint8_t> one(double value) {
  return npy_payload(std::vector<double>{value}, {1});
}
std::vector<std::uint8_t> one(std::int64_t value) {
  return npy_payload(std::vector<std::int64_t>{value}, {1});
}
std::vector<std::uint8_t> flag(bool value) {
  return npy_payload(std::vector<std::uint8_t>(1, value ? 1 : 0), {1});
}
std::vector<std::uint8_t> text(const std::string &value) {
  return npy_payload(std::vector<std::uint8_t>(value.begin(), value.end()),
                     {value.size()});
}

std::string identityOf(const std::string &name) {
  return stateOf(name).at("identity").text();
}

/// @p text with its first @p from replaced by @p to.
std::string edited(std::string text, const std::string &from,
                   const std::string &to) {
  const auto at = text.find(from);
  REQUIRE(at != std::string::npos);
  return text.replace(at, from.size(), to);
}

constexpr const char *kMoving = "moving";
constexpr const char *kMorse = "morse";
constexpr const char *kFrozen = "frozen";

} // namespace

TEST_CASE("every option of a fit reaches the library", "[standin]") {
  const Scratch scratch;
  const std::string log = scratch.file("log");
  const RestoreEnv logging("GPRIDGE_FAKE_LOG", log.c_str());
  GPRConfig config = standIn();

  SECTION("the defaults") {
    const GPRPot pot(config, rows(3));
    const auto got = given(log);
    CHECK(got.at("process") == "GP");
    CHECK(got.at("fit") == "map");
    CHECK(real(got, "sigma2") == 1e-4);
    CHECK(real(got, "jitter_sigma2") == 1e-4);
    CHECK(whole(got, "max_iter") == 400);
    CHECK(real(got, "tol_func") == 1e-3);
    CHECK(real(got, "tol_sol") == 1e-3);
    CHECK(real(got, "tp_hyperprior_a") == 1e-20);
    CHECK(real(got, "tp_hyperprior_b") == 1e-20);
    CHECK(got.at("use_zbl_prior_mean") == "0");
    CHECK(got.at("use_ff_prior_mean") == "0");
    CHECK(whole(got, "use_hssvd_backend") == GPR_HSSVD_BACKEND_DEFAULT);
    CHECK(got.at("features") == "0");
    CHECK(got.at("deflation") == "0");
    CHECK(got.at("rows") == "3");
    CHECK(whole(got, "optim_alg") == GPR_OPT_SCG);
    // Nothing is printed by a potential.
    CHECK(got.at("report_level") == "0");
    CHECK(pot.report().observations == 3);
    CHECK(pot.report().fit_iterations == 7);
    CHECK(pot.report().fit_stop_reason == "library");
    CHECK(pot.report().signal_variance == 2.0);
    CHECK(pot.report().noise_variance == 1e-4);
    // Three elements form six pairs.
    CHECK(pot.report().length_scales ==
          std::vector<double>{1, 2, 3, 4, 5, 6});
    CHECK(pot.report().rff_features == 0);
    CHECK(pot.libraryVersion() == "fake");
    CHECK(pot.libraryPath() == config.library_path);
    CHECK(pot.atomicNumbers() == kNumbers);
    CHECK(pot.getType() == rgpot::PotType::GPR);
  }
  SECTION("a Student-t process") {
    config.process = GPRProcess::StudentT;
    config.prior_mean = GPRPriorMean::Morse;
    config.likelihood_noise_variance = 2e-5;
    config.max_iterations = 5;
    config.function_tolerance = 1e-5;
    config.solution_tolerance = 1e-6;
    config.student_t_shape = 3.0;
    config.student_t_scale = 4.0;
    config.posterior_solver = GPRPosteriorSolver::Cholesky;
    config.jitter_variance = 0.0;
    const GPRPot pot(config, rows(3));
    const auto got = given(log);
    CHECK(got.at("process") == "TP");
    CHECK(got.at("use_ff_prior_mean") == "1");
    CHECK(got.at("use_zbl_prior_mean") == "0");
    CHECK(real(got, "sigma2") == 2e-5);
    CHECK(whole(got, "max_iter") == 5);
    CHECK(real(got, "tol_func") == 1e-5);
    CHECK(real(got, "tol_sol") == 1e-6);
    CHECK(real(got, "tp_hyperprior_a") == 3.0);
    CHECK(real(got, "tp_hyperprior_b") == 4.0);
    CHECK(whole(got, "use_hssvd_backend") == GPR_HSSVD_BACKEND_CHOLESKY);
    CHECK(real(got, "jitter_sigma2") == 0.0);
    // The fit ended at the limit, and the report says so.
    CHECK(pot.report().fit_iterations == 5);
    CHECK(pot.report().fit_stop_reason == "budget");
  }
  SECTION("a marginal-likelihood fit with deflated rigid motions") {
    config.fit_objective = GPRFitObjective::MarginalLikelihood;
    config.prior_mean = GPRPriorMean::ZBL;
    config.use_rigid_null_deflation = true;
    config.posterior_solver = GPRPosteriorSolver::HsSvd;
    const GPRPot pot(config, rows(3));
    const auto got = given(log);
    CHECK(got.at("fit") == "marginal likelihood");
    CHECK(got.at("use_zbl_prior_mean") == "1");
    CHECK(got.at("use_ff_prior_mean") == "0");
    CHECK(got.at("deflation") == "1");
    CHECK(whole(got, "use_hssvd_backend") == GPR_HSSVD_BACKEND_HSSVD);
  }
  SECTION("a count of random features") {
    config.rff_features = 24; // the most that 3 x 16 values carry
    const GPRPot pot(config, rows(3));
    CHECK(given(log).at("features") == "24");
    CHECK(pot.report().rff_features == 24);
  }
  SECTION("a selected count of random features") {
    config.rff_features = -1;
    config.rff_force_tolerance_fraction = 0.25;
    const GPRPot pot(config, rows(3));
    const auto got = given(log);
    CHECK(got.at("features") == "-1");
    CHECK(real(got, "features_fraction") == 0.25);
    CHECK(pot.report().rff_features == 5);
  }
}

TEST_CASE("a model answers for its atoms", "[standin]") {
  const auto set = rows(4);
  const GPRPot pot(standIn(), set);
  double mean = 0.0;
  for (const double energy : set.energies) {
    mean += energy / 4;
  }
  const auto geometries = queries(3);
  std::vector<Answer> alone;
  for (const auto &x : geometries) {
    alone.push_back(ask(pot, kNumbers, x));
    double square = 0.0;
    for (std::size_t k = 0; k < x.size(); ++k) {
      const double offset = x[k] - set.positions[k];
      square += offset * offset;
      // The force is the negative of the gradient that gpridge returns.
      CHECK(alone.back().forces[k] == -kStiffness * offset);
    }
    CHECK_THAT(alone.back().energy,
               Catch::Matchers::WithinRel(mean + 0.5 * kStiffness * square,
                                          1e-14));
    CHECK_THAT(alone.back().variance,
               Catch::Matchers::WithinRel(1e-4 + square, 1e-14));
    CHECK(alone.back().has_stress == 0);
  }
  // A batch gives each geometry what it gets alone.
  const auto together = askAll(pot, kNumbers, geometries);
  REQUIRE(together.size() == alone.size());
  for (std::size_t s = 0; s < alone.size(); ++s) {
    CHECK(together[s].energy == alone[s].energy);
    CHECK(together[s].variance == alone[s].variance);
    CHECK(together[s].forces == alone[s].forces);
  }

  GPRConfig silent = standIn();
  silent.predict_variance = false;
  const auto mute = ask(GPRPot(silent, set), kNumbers, geometries[0]);
  CHECK(mute.energy == alone[0].energy);
  CHECK(mute.variance == 0.0);
}

TEST_CASE("frozen atoms take part and do not move", "[standin]") {
  const Scratch scratch;
  const std::string log = scratch.file("log");
  const RestoreEnv logging("GPRIDGE_FAKE_LOG", log.c_str());
  const std::vector<int> frozen = {0, 1, 1, 0, 1};
  const std::vector<std::size_t> moving = {0, 3};
  const auto set = rows(3, frozen);
  const GPRPot pot(standIn(), set);

  // The moving atoms come first, at their places in the first row, and the
  // types run over the elements by atomic number.
  auto got = given(log);
  CHECK(got.at("atomic_nrs") == "8 6 1 1 8");
  CHECK(got.at("is_frozen") == "0 0 1 1 1");
  CHECK(got.at("atom_types") == "2 1 0 0 2");
  CHECK(real(got, "actdist_fro") == 0.0);
  const auto places = reals(got.at("positions"));
  REQUIRE(places.size() == kBase.size());
  const std::array<std::size_t, 5> order = {0, 3, 1, 2, 4};
  for (std::size_t k = 0; k < places.size(); ++k) {
    CHECK_THAT(places[k], Catch::Matchers::WithinAbs(
                              set.positions[3 * order[k / 3] + k % 3], 1e-6));
  }

  const auto x = queries(1, frozen).front();
  const auto answer = ask(pot, kNumbers, x);
  for (std::size_t k = 0; k < x.size(); ++k) {
    INFO("coordinate " << k);
    CHECK(answer.forces[k] ==
          (frozen[k / 3] == 0 ? -kStiffness * (x[k] - set.positions[k]) : 0.0));
  }

  const std::size_t n = x.size();
  std::vector<double> hessian(n * n, -1.0);
  const rgpot::ForceInput in{kNumbers.size(), x.data(), kNumbers.data(),
                             kNoCell.data()};
  pot.hessianImpl(in, hessian.data());
  std::vector<double> want(n * n, 0.0);
  std::vector<double> direction(n, 0.0), product(n, -1.0), want_product(n, 0.0);
  for (std::size_t m = 0; m < 3 * moving.size(); ++m) {
    const std::size_t k = 3 * moving[m / 3] + m % 3;
    want[k * n + k] = kStiffness + static_cast<double>(m);
    direction[k] = 0.5 - 0.1 * static_cast<double>(m);
    want_product[k] = want[k * n + k] * direction[k];
  }
  CHECK(hessian == want);
  pot.hessianVectorImpl(in, direction.data(), product.data());
  CHECK(product == want_product);
  direction[3] = 1e-3;
  CHECK_THROWS_MATCHES(
      pot.hessianVectorImpl(in, direction.data(), product.data()),
      std::invalid_argument,
      MessageMatches(ContainsSubstring("the direction moves frozen atom 1")));

  SECTION("a frozen atom that moved is refused") {
    auto moved = x;
    moved[3 * 4 + 1] += 1e-3;
    refused([&] { ask(pot, kNumbers, moved); }, GPRErrorCode::AtomMismatch,
            "the model has a frozen O at (2.6, 0.9, -0.7) Angstrom, and the "
            "call has none there");
    // A coordinate that went through a text file with six decimals is the
    // same place.
    moved = x;
    moved[3 * 4 + 1] += 5e-7;
    CHECK(ask(pot, kNumbers, moved).energy == answer.energy);
  }
  SECTION("two frozen atoms of one element may change places") {
    auto swapped = x;
    for (std::size_t axis = 0; axis < 3; ++axis) {
      std::swap(swapped[3 + axis], swapped[6 + axis]);
    }
    CHECK(ask(pot, kNumbers, swapped).energy == answer.energy);
  }
  SECTION("a radius leaves far atoms out") {
    // In every row both H are within 1.2 Angstrom of the first O, and the
    // last O is more than 1.8 from both atoms that move.
    GPRConfig config = standIn();
    config.frozen_activation_radius = 1.4;
    const GPRPot near(config, set);
    got = given(log);
    CHECK(got.at("atomic_nrs") == "8 6 1 1");
    CHECK(got.at("is_frozen") == "0 0 1 1");
    CHECK(ask(near, kNumbers, x).energy == answer.energy);
    // The model knows nothing of the last O, so a geometry that comes
    // within the radius of it has no answer.
    auto close = x;
    close[9] += 0.7;
    close[10] -= 0.5;
    close[11] -= 0.7;
    refused([&] { ask(near, kNumbers, close); }, GPRErrorCode::OutsideSupport,
            "atom 3 is within frozen_activation_radius of frozen atom 4, "
            "which the model leaves out");
    config.answer_outside_support = true;
    CHECK(std::isfinite(ask(GPRPot(config, set), kNumbers, close).energy));
    // It must still be where it was.
    auto moved = x;
    moved[3 * 4] += 1.0;
    refused([&] { ask(near, kNumbers, moved); }, GPRErrorCode::AtomMismatch,
            "the model has a frozen O at (2.6, 0.9, -0.7) Angstrom");
  }
  SECTION("the deflation of rigid motions is refused") {
    GPRConfig config = standIn();
    config.use_rigid_null_deflation = true;
    CHECK_THROWS_MATCHES(
        GPRPot(config, set), std::invalid_argument,
        MessageMatches(ContainsSubstring("use_rigid_null_deflation is for a "
                                         "model without frozen atoms")));
  }
}

TEST_CASE("atom types group the length scales", "[standin]") {
  const Scratch scratch;
  const std::string log = scratch.file("log");
  const RestoreEnv logging("GPRIDGE_FAKE_LOG", log.c_str());
  auto set = rows(2);
  set.atom_types = {40, 7, 7, 40, 41}; // C with the first O
  const GPRPot pot(standIn(), set);
  CHECK(given(log).at("atom_types") == "1 0 0 1 2");
  CHECK(pot.report().length_scales.size() == 6);
  set.atom_types.assign(5, 3);
  CHECK(GPRPot(standIn(), set).report().length_scales.size() == 1);
}

TEST_CASE("the library is named by the configuration, the environment, or "
          "its own name",
          "[standin]") {
  const std::string fake = requiredEnv("RGPOT_GPRIDGE_FAKE");
  const std::string other = requiredEnv("RGPOT_GPRIDGE_FAKE_MAJOR2");
  GPRConfig config;
  {
    const RestoreEnv named("GPRIDGE_LIBRARY", fake.c_str());
    CHECK(GPRPot(config, rows(1)).libraryPath() == fake);
  }
  {
    // The configuration wins, and a wrong path does not fall back.
    const RestoreEnv named("GPRIDGE_LIBRARY", other.c_str());
    config.library_path = fake;
    CHECK(GPRPot(config, rows(1)).libraryPath() == fake);
    const RestoreEnv right("GPRIDGE_LIBRARY", fake.c_str());
    config.library_path = "/nonexistent/libgpridge.so";
    refused([&] { GPRPot(config, rows(1)); }, GPRErrorCode::LibraryNotFound,
            "libgpridge not loaded (tried /nonexistent/libgpridge.so): ");
    config.library_path.clear();
  }
  {
    const RestoreEnv named("GPRIDGE_LIBRARY", "/absent/libgpridge.so");
    refused([&] { GPRPot(config, rows(1)); }, GPRErrorCode::LibraryNotFound,
            "libgpridge not loaded (tried /absent/libgpridge.so): ");
  }
}

TEST_CASE("a library that is not a gpridge this build can call is refused",
          "[standin]") {
  GPRConfig config;
  const auto opened = [&](const char *variable, const std::string &why) {
    config.library_path = requiredEnv(variable);
    refused([&] { GPRPot(config, rows(1)); }, GPRErrorCode::AbiMismatch,
            config.library_path + ": " + why);
    // A refused library is refused again, not remembered as loaded.
    refused([&] { GPRPot(config, rows(1)); }, GPRErrorCode::AbiMismatch, why);
  };
  opened("RGPOT_GPRIDGE_FAKE_MAJOR2",
         "gpridge C ABI 2.0, and this build needs 1.26 or a later 1.x");
  opened("RGPOT_GPRIDGE_FAKE_MINOR12",
         "gpridge C ABI 1.12, and this build needs 1.26 or a later 1.x");
  opened("RGPOT_GPRIDGE_FAKE_LACKING",
         "gpridge C ABI 1.28 without gpr_model_predict_hessian_action_checked");
  opened("RGPOT_GPRIDGE_FAKE_OTHER",
         "not a gpridge library (missing gpr_abi_check)");
}

TEST_CASE("an instance without a model has no answer", "[standin]") {
  const GPRPot pot;
  CHECK_FALSE(pot.configured());
  CHECK(pot.paramsKey() == 0);
  CHECK(pot.atomicNumbers().empty());
  CHECK(pot.libraryPath().empty());
  CHECK(pot.libraryVersion().empty());
  CHECK(pot.report().observations == 0);
  const rgpot::ForceInput in{kNumbers.size(), kBase.data(), kNumbers.data(),
                             kNoCell.data()};
  std::vector<double> out(225);
  refused([&] { ask(pot, kNumbers, kBase); }, GPRErrorCode::NotConfigured,
          "no model is loaded");
  refused([&] { pot.hessianImpl(in, out.data()); },
          GPRErrorCode::NotConfigured, "no model is loaded");
  refused([&] { pot.hessianVectorImpl(in, kBase.data(), out.data()); },
          GPRErrorCode::NotConfigured, "no model is loaded");
}

TEST_CASE("a call with other atoms than the model's is refused",
          "[standin]") {
  const GPRPot pot(standIn(), rows(2));
  const auto x = queries(1).front();
  refused([&] { ask(pot, {8, 1, 1, 7, 8}, x); }, GPRErrorCode::UnknownElement,
          "atom 3 is N, which is not in the training set");
  // The element is named also when the count differs.
  refused([&] { ask(pot, {8, 1, 26}, {0, 0, 0, 1, 0, 0, 3, 0, 0}); },
          GPRErrorCode::UnknownElement,
          "atom 2 is Fe, which is not in the training set");
  refused([&] { ask(pot, {8, 1, 1, 200, 8}, x); },
          GPRErrorCode::UnknownElement, "atom 3 is atomic number 200");
  refused([&] { ask(pot, {8, 1, 1}, {0, 0, 0, 1, 0, 0, 3, 0, 0}); },
          GPRErrorCode::AtomMismatch,
          "the call has 3 atoms, and the model has 5");
  refused([&] { ask(pot, {8, 1, 6, 1, 8}, x); }, GPRErrorCode::AtomMismatch,
          "atom 2 is C, and the model has H there");
  // One wrong geometry fails the batch.
  std::vector<double> forces(30);
  const std::vector<int> wrong = {8, 1, 1, 7, 8};
  const std::array<rgpot::ForceInput, 2> in = {
      {{5, x.data(), kNumbers.data(), kNoCell.data()},
       {5, x.data(), wrong.data(), kNoCell.data()}}};
  std::array<rgpot::ForceOut, 2> out{};
  out[0].F = forces.data();
  out[1].F = forces.data() + 15;
  refused([&] { pot.forceBatchImpl({2, in.data(), out.data()}); },
          GPRErrorCode::UnknownElement, "atom 3 is N");
}

TEST_CASE("a geometry far from the rows is refused", "[standin]") {
  const auto set = rows(2);
  auto far = std::vector<double>(set.positions.begin(),
                                 set.positions.begin() + 15);
  far[0] -= 6.0; // the stand-in supports 5 Angstrom
  GPRConfig config = standIn();
  const GPRPot careful(config, set);
  refused([&] { ask(careful, kNumbers, far); }, GPRErrorCode::OutsideSupport,
          "no training row is close to the geometry; answer_outside_support "
          "takes the prediction anyway");
  config.answer_outside_support = true;
  const GPRPot bold(config, set);
  CHECK(ask(bold, kNumbers, far).variance > 36.0);

  // What gpridge cannot evaluate carries its status and its reason.
  far[0] -= 60.0;
  const auto error = refused([&] { ask(bold, kNumbers, far); },
                             GPRErrorCode::EvaluationFailed,
                             "the prediction failed: GPR_ERR_INTERNAL: fake "
                             "gpridge: prediction is not finite");
  CHECK(error.status() == GPR_ERR_INTERNAL);
}

TEST_CASE("a model other than the one asked for is refused", "[standin]") {
  GPRConfig config = standIn();
  SECTION("the features could not be built") {
    config.rff_features = 3; // the stand-in keeps the exact posterior
    refused([&] { GPRPot(config, rows(3)); }, GPRErrorCode::FitFailed,
            "gpridge kept the exact posterior instead of rff_features 3");
  }
  SECTION("no count of features was accepted") {
    config.rff_features = -1; // the stand-in selects from two rows on
    refused([&] { GPRPot(config, rows(1)); }, GPRErrorCode::FitFailed,
            "gpridge kept the exact posterior instead of rff_features -1");
  }
  SECTION("another solver") {
    config.posterior_solver = GPRPosteriorSolver::HsSvd;
    config.jitter_variance = 0.0; // the stand-in falls back to Cholesky
    refused([&] { GPRPot(config, rows(3)); }, GPRErrorCode::FitFailed,
            "gpridge kept another posterior_solver than HsSvd");
  }
  SECTION("too many features for the rows") {
    config.rff_features = 25;
    CHECK_THROWS_MATCHES(
        GPRPot(config, rows(3)), std::invalid_argument,
        MessageMatches(ContainsSubstring(
            "rff_features is 25, and 48 training values carry at most 24")));
  }
}

TEST_CASE("a configuration that contradicts itself is refused by name",
          "[standin]") {
  using Change = std::function<void(GPRConfig &)>;
  const double inf = std::numeric_limits<double>::infinity();
  const double nan = std::numeric_limits<double>::quiet_NaN();
  const std::vector<std::pair<Change, std::string>> cases = {
      {[](GPRConfig &c) { c.likelihood_noise_variance = 0.0; },
       "likelihood_noise_variance is 0, and it is a positive number"},
      {[](GPRConfig &c) { c.likelihood_noise_variance = -1.0; },
       "likelihood_noise_variance is -1"},
      {[=](GPRConfig &c) { c.likelihood_noise_variance = nan; },
       "likelihood_noise_variance is"},
      {[](GPRConfig &c) { c.function_tolerance = 0.0; },
       "function_tolerance is 0"},
      {[=](GPRConfig &c) { c.solution_tolerance = inf; },
       "solution_tolerance is inf"},
      {[](GPRConfig &c) { c.max_iterations = 0; },
       "max_iterations is 0, and it is 1 to 2147483647"},
      {[](GPRConfig &c) { c.max_iterations = 2147483648u; },
       "max_iterations is 2147483648"},
      {[](GPRConfig &c) { c.jitter_variance = -1e-4; },
       "jitter_variance is -0.0001, and it is zero or a positive number"},
      {[](GPRConfig &c) { c.frozen_activation_radius = -0.5; },
       "frozen_activation_radius is -0.5"},
      {[](GPRConfig &c) { c.rff_features = -2; },
       "rff_features is -2, and it is -1, zero or a count"},
      {[](GPRConfig &c) {
         c.rff_features = -1;
         c.rff_force_tolerance_fraction = 1.0;
       },
       "rff_force_tolerance_fraction is 1, and it lies in [0, 1)"},
      {[](GPRConfig &c) {
         c.rff_features = 8;
         c.rff_force_tolerance_fraction = 0.1;
       },
       "rff_force_tolerance_fraction is read when rff_features is -1"},
      {[](GPRConfig &c) {
         c.process = GPRProcess::StudentT;
         c.student_t_shape = -3.0;
       },
       "student_t_shape is -3"},
      {[](GPRConfig &c) { c.student_t_scale = 2.0; },
       "student_t_shape and student_t_scale are read with process StudentT"},
      {[](GPRConfig &c) {
         c.process = GPRProcess::StudentT;
         c.fit_objective = GPRFitObjective::MarginalLikelihood;
       },
       "process StudentT takes the MaximumAPosteriori fit_objective alone"},
      {[](GPRConfig &c) {
         c.process = GPRProcess::StudentT;
         c.rff_features = 8;
       },
       "process StudentT takes the MaximumAPosteriori fit_objective alone"},
      {[](GPRConfig &c) {
         c.process = GPRProcess::StudentT;
         c.use_rigid_null_deflation = true;
       },
       "process StudentT takes the MaximumAPosteriori fit_objective alone"},
      {[](GPRConfig &c) {
         c.rff_features = 8;
         c.posterior_solver = GPRPosteriorSolver::Cholesky;
       },
       "rff_features replaces the exact factorization"},
      {[](GPRConfig &c) {
         c.rff_features = 8;
         c.use_rigid_null_deflation = true;
       },
       "rff_features replaces the exact factorization"},
      {[](GPRConfig &c) { c.model_path = "state.npz"; },
       "model_path and training_path are empty beside rows in memory"},
  };
  for (const auto &[change, why] : cases) {
    GPRConfig config = withoutLibrary();
    change(config);
    INFO(why);
    CHECK_THROWS_MATCHES(GPRPot(config, rows(3)), std::invalid_argument,
                         MessageMatches(ContainsSubstring(why)));
  }

  // One of the two files, never both and never none.
  GPRConfig config = withoutLibrary();
  const auto both = ContainsSubstring("set one of model_path and training_path");
  CHECK_THROWS_MATCHES(GPRPot(config), std::invalid_argument,
                       MessageMatches(both));
  config.model_path = "state.npz";
  config.training_path = "rows.npz";
  CHECK_THROWS_MATCHES(GPRPot(config), std::invalid_argument,
                       MessageMatches(both));
}

TEST_CASE("the prior means end where their radii do", "[standin]") {
  auto set = rows(2);
  set.atomic_numbers[3] = 97;
  GPRConfig config = withoutLibrary();
  for (const auto mean : {GPRPriorMean::ZBL, GPRPriorMean::Morse}) {
    config.prior_mean = mean;
    CHECK_THROWS_MATCHES(
        GPRPot(config, set), std::invalid_argument,
        MessageMatches(ContainsSubstring(
            "the ZBL and Morse prior means have covalent radii up to Cm, and "
            "the model has Bk")));
  }
  CHECK_NOTHROW(GPRPot(standIn(), set));
}

TEST_CASE("a training archive gives the model of its rows", "[standin]") {
  const Scratch scratch;
  const std::vector<int> frozen = {0, 0, 1, 0, 0};
  auto set = rows(3, frozen);
  set.atom_types = {5, 1, 1, 2, 5};
  GPRConfig config = standIn();
  const GPRPot memory(config, set);
  const auto x = queries(1, frozen).front();
  const auto want = ask(memory, kNumbers, x);

  auto arrays = archiveArrays(set);
  config.training_path = scratch.file("rows.npz");
  rgpot::testio::save_npz(config.training_path, arrays);
  const GPRPot file(config);
  CHECK(file.paramsKey() == memory.paramsKey());
  CHECK(ask(file, kNumbers, x).energy == want.energy);
  CHECK(ask(file, kNumbers, x).forces == want.forces);

  // The shapes ASE users write: one matrix per geometry, a column of
  // energies, and boolean flags of four bytes.
  arrays["R"] = npy_payload(set.positions, {3, 5, 3});
  arrays["G"] = npy_payload(set.gradients, {3, 5, 3});
  arrays["E"] = npy_payload(set.energies, {3, 1});
  arrays["is_frozen"] = npy_payload(frozen, {5});
  rgpot::testio::save_npz(config.training_path, arrays);
  CHECK(GPRPot(config).paramsKey() == memory.paramsKey());
}

TEST_CASE("an unusable training archive is refused by name", "[standin]") {
  const Scratch scratch;
  GPRConfig config = withoutLibrary();
  config.training_path = scratch.file("rows.npz");
  refused([&] { GPRPot{config}; }, GPRErrorCode::ModelFile,
          "GPRPot: cannot read training archive " + config.training_path);

  const auto set = rows(3, {0, 0, 1, 0, 0});
  const Arrays good = archiveArrays(set);
  const auto fails = [&](const std::string &name,
                         const std::vector<std::uint8_t> &payload,
                         const std::string &why) {
    INFO(name << ": " << why);
    Arrays changed = good;
    changed[name] = payload;
    rgpot::testio::save_npz(config.training_path, changed);
    refused([&] { GPRPot{config}; }, GPRErrorCode::ModelFile, why);
  };
  for (const char *name : {"R", "E", "G", "atomic_numbers"}) {
    Arrays changed = good;
    changed.erase(name);
    rgpot::testio::save_npz(config.training_path, changed);
    refused([&] { GPRPot{config}; }, GPRErrorCode::ModelFile,
            "training archive " + config.training_path + ": holds no array " +
                name);
  }
  // Forces under their own name would otherwise be read as nothing.
  fails("F", good.at("G"),
        "holds F, and the arrays read are R, E, G, atomic_numbers, "
        "is_frozen, atom_types");
  fails("R", npy_payload(set.positions, {15, 3}),
        "R.npy has shape (15, 3), not (3, 15) or (3, 5, 3)");
  fails("G", npy_payload(std::vector<double>(30), {2, 15}),
        "G.npy has shape (2, 15), not (3, 15) or (3, 5, 3)");
  fails("E", npy_payload(std::vector<std::int64_t>{1, 2, 3}, {3}),
        "E.npy holds <i8");
  auto energies = set.energies;
  energies[1] = std::numeric_limits<double>::quiet_NaN();
  fails("E", npy_payload(energies, {3}), "E.npy holds a value that is not "
                                         "finite");
  fails("atomic_numbers", npy_payload(std::vector<int>{8, 1, 1, 0, 8}, {5}),
        "gives atom 3 the atomic number 0");
  fails("is_frozen", npy_payload(std::vector<int>{0, 1}, {2}),
        "is_frozen.npy has shape (2,), not (5,)");
  fails("is_frozen", npy_payload(std::vector<int>(5, 1), {5}),
        "has no atom that moves");
  fails("is_frozen", npy_payload(std::vector<int>{1, 0, 1, 0, 0}, {5}),
        "moves frozen atom 0 in row 1");
  fails("atom_types",
        npy_payload(std::vector<std::int64_t>{0, 1, 1, std::int64_t{1} << 40, 0},
                    {5}),
        "holds 1099511627776, which is no int");
}

TEST_CASE("rows in memory are checked as those of a file", "[standin]") {
  const GPRConfig config = withoutLibrary();
  const auto fails = [&](const GPRTrainingSet &set, const std::string &why) {
    CHECK_THROWS_MATCHES(GPRPot(config, set), std::invalid_argument,
                         MessageMatches(ContainsSubstring(
                             "GPRPot: the training set " + why)));
  };
  fails({}, "has no atoms");
  auto set = rows(0);
  fails(set, "has no rows");
  set = rows(2);
  set.gradients.pop_back();
  fails(set, "has 30 coordinates and 29 gradient components for 2 rows of 5 "
             "atoms");
  set = rows(2);
  set.atom_types = {1, 2};
  fails(set, "has 2 entries in atom_types for 5 atoms");
  set = rows(2);
  set.is_frozen = {1};
  fails(set, "has 1 entries in is_frozen for 5 atoms");
}

TEST_CASE("a trained state gives back its rows and hyperparameters",
          "[standin]") {
  const Scratch scratch;
  const std::string log = scratch.file("log");
  const RestoreEnv logging("GPRIDGE_FAKE_LOG", log.c_str());
  GPRConfig config = standIn();
  config.model_path = scratch.state(kMoving);
  const GPRPot pot(config);
  const auto state = stateOf(kMoving);
  const double scale = state.at("output_scale").f64()[0];
  const double noise = state.at("sigma2").f64()[0] * scale * scale;
  CHECK_THAT(noise, Catch::Matchers::WithinRel(1e-4, 1e-14));

  CHECK(pot.atomicNumbers() == kNumbers);
  const auto &report = pot.report();
  CHECK(report.observations == 10);
  CHECK(report.fit_iterations == 0);
  CHECK(report.fit_stop_reason == "restored");
  CHECK(report.length_scales == state.at("length_scale").f64());
  CHECK(report.signal_variance == state.at("magn_sigma2").f64()[0]);
  CHECK(report.noise_variance == noise);
  const auto got = given(log);
  CHECK(got.at("rows") == "10");
  CHECK(got.at("atomic_nrs") == "8 1 1 6 8");
  CHECK(got.at("atom_types") == "0 1 1 2 0");
  CHECK(got.at("use_ff_prior_mean") == "0");
  // The rows are those the state was written from, up to the last digits
  // another compiler gives the exponentials of the surface.
  const auto x = queries(1).front();
  CHECK_THAT(ask(pot, kNumbers, x).energy,
             Catch::Matchers::WithinRel(
                 ask(GPRPot(standIn(), rows(10)), kNumbers, x).energy, 1e-12));

  SECTION("in the numbering of gpridge") {
    // Another numbering of the pairs, with -1 for C C, which no two atoms
    // form.
    auto arrays = arraysOf(kMoving);
    const auto lengths = state.at("length_scale").f64();
    arrays["identity"] = text(edited(identityOf(kMoving), "3 3 0 1 2 1 3 4 2 4 5",
                                     "3 3 2 0 4 0 1 3 4 3 -1"));
    arrays["length_scale"] = npy_payload(
        std::vector<double>{lengths[1], lengths[3], lengths[0], lengths[4],
                            lengths[2]},
        {1, 5});
    config.model_path = scratch.file("renumbered.npz");
    rgpot::testio::save_npz(config.model_path, arrays);
    auto want = lengths;
    want[5] = 1.0;
    CHECK(GPRPot(config).report().length_scales == want);

    // One value for every pair.
    arrays["length_scale"] = npy_payload(std::vector<double>{0.7}, {1, 1});
    rgpot::testio::save_npz(config.model_path, arrays);
    CHECK(GPRPot(config).report().length_scales == std::vector<double>(6, 0.7));
  }
  SECTION("with its frozen atoms") {
    config.model_path = scratch.state(kFrozen);
    const GPRPot slab(config);
    const auto atoms = given(log);
    CHECK(atoms.at("atomic_nrs") == "8 1 1 6");
    CHECK(atoms.at("is_frozen") == "0 0 1 1");
    CHECK(atoms.at("atom_types") == "0 1 1 2");
    // The file records no place for the O it left out, so that atom may be
    // anywhere; the two others may not.
    const std::vector<int> frozen = {0, 0, 1, 1, 1};
    auto y = queries(1, frozen).front();
    const double energy = ask(slab, kNumbers, y).energy;
    y[12] += 3.0;
    CHECK(ask(slab, kNumbers, y).energy == energy);
    y[9] += 0.1;
    refused([&] { ask(slab, kNumbers, y); }, GPRErrorCode::AtomMismatch,
            "the model has a frozen C at (1.4, 1.9, 0.6) Angstrom");
  }
  SECTION("under the solver of the configuration") {
    config.posterior_solver = GPRPosteriorSolver::Cholesky;
    config.jitter_variance = 1e-6;
    CHECK(GPRPot(config).report().length_scales == report.length_scales);
    const auto last = given(log);
    CHECK(whole(last, "use_hssvd_backend") == GPR_HSSVD_BACKEND_CHOLESKY);
    CHECK(real(last, "jitter_sigma2") == 1e-6);
  }
}

TEST_CASE("a trained state fixes its fit", "[standin]") {
  using Change = std::function<void(GPRConfig &)>;
  const std::vector<std::pair<Change, std::string>> cases = {
      {[](GPRConfig &c) {
         c.process = GPRProcess::StudentT;
         c.student_t_shape = 2.0;
         c.student_t_scale = 2.0;
       },
       "process student_t_shape student_t_scale"},
      {[](GPRConfig &c) {
         c.fit_objective = GPRFitObjective::MarginalLikelihood;
       },
       "fit_objective"},
      {[](GPRConfig &c) { c.prior_mean = GPRPriorMean::ZBL; }, "prior_mean"},
      {[](GPRConfig &c) { c.likelihood_noise_variance = 1e-8; },
       "likelihood_noise_variance"},
      {[](GPRConfig &c) { c.max_iterations = 10; }, "max_iterations"},
      {[](GPRConfig &c) {
         c.function_tolerance = 1e-4;
         c.solution_tolerance = 1e-4;
       },
       "function_tolerance solution_tolerance"},
      {[](GPRConfig &c) { c.frozen_activation_radius = 5.0; },
       "frozen_activation_radius"},
      {[](GPRConfig &c) {
         c.rff_features = -1;
         c.rff_force_tolerance_fraction = 0.1;
       },
       "rff_features rff_force_tolerance_fraction"},
      {[](GPRConfig &c) { c.use_rigid_null_deflation = true; },
       "use_rigid_null_deflation"},
  };
  for (const auto &[change, names] : cases) {
    GPRConfig config = withoutLibrary();
    config.model_path = "state.npz";
    change(config);
    INFO(names);
    CHECK_THROWS_MATCHES(
        GPRPot(config), std::invalid_argument,
        Catch::Matchers::Message("GPRPot: model_path names a finished fit, "
                                 "and the configuration sets " +
                                 names));
  }
}

TEST_CASE("a trained state that cannot be rebuilt is refused by name",
          "[standin]") {
  const Scratch scratch;
  GPRConfig config = withoutLibrary();
  config.model_path = scratch.file("state.npz");
  refused([&] { GPRPot{config}; }, GPRErrorCode::ModelFile,
          "GPRPot: cannot read trained state " + config.model_path);

  const auto fails = [&](const std::string &from, const std::string &name,
                         const std::vector<std::uint8_t> &payload,
                         const std::string &why) {
    INFO(name << ": " << why);
    Arrays changed = arraysOf(from);
    REQUIRE(changed.count(name) == 1);
    if (payload.empty()) {
      changed.erase(name);
    } else {
      changed[name] = payload;
    }
    rgpot::testio::save_npz(config.model_path, changed);
    refused([&] { GPRPot{config}; }, GPRErrorCode::ModelFile,
            "trained state " + config.model_path + ": " + why);
  };
  const std::string foreign = ", which the C interface of gpridge cannot "
                              "rebuild";
  fails(kMoving, "format_version", one(std::int64_t{2}),
        "has format version 2, and version 1 is read");
  fails(kMoving, "has_pair_kernel", flag(false),
        "holds rows without a fitted kernel");
  fails(kMoving, "model_profile", one(std::int64_t{1}),
        "has model profile 1" + foreign);
  fails(kMoving, "has_atomistic_length_scale", flag(true),
        "has an internal-coordinate kernel" + foreign);
  fails(kMoving, "pair_cutoff", one(4.0), "has a pair cutoff" + foreign);
  fails(kMoving, "const_sigma2", one(0.5),
        "has a constant covariance" + foreign);
  for (const char *name : {"sigma2", "magn_sigma2", "output_scale"}) {
    fails(kMoving, name, one(0.0),
          "has a scale, a variance or a length scale that is not positive");
  }
  fails(kMoving, "length_scale",
        npy_payload(std::vector<double>{1, 1, 1, -1, 1, 1}, {1, 6}),
        "has a scale, a variance or a length scale that is not positive");
  for (const char *name : {"R", "E", "G", "identity", "output_mean"}) {
    fails(kMoving, name, {}, std::string("holds no array ") + name);
  }
  fails(kMoving, "E", npy_payload(std::vector<double>{}, {0, 1}),
        "holds a kernel without rows");

  const std::string moving = identityOf(kMoving);
  const auto identity = [&](const std::string &from, const std::string &to,
                            const std::string &why) {
    fails(kMoving, "identity", text(edited(moving, from, to)), why);
  };
  identity("v1 2 0 0 0", "v2 2 0 0 0 1",
           "has a geodesic-heat kernel" + foreign);
  identity("v1 2 0 0 0", "v1 2 1 1 0", "has two prior means" + foreign);
  identity("v1 2 0 0 0", "v1 2 0 0 1",
           "has an internal-coordinate kernel" + foreign);
  identity("4 5 0 0 0", "4 5 9 0 0", "has a periodic cell" + foreign);
  const std::vector<std::pair<std::string, std::string>> malformed = {
      {"v1 ", "v3 "},                             // another version
      {"v1 2", "v1 1"},                           // another profile
      {"1 5 8 1 1 6 8", "1 5 8 1 1 6"},           // a value short
      {"1 5 8 1 1 6 8", "1 5 8 1 7 6 8"},         // one type, two elements
      {"1 5 8 1 1 6 8", "1 5 8 1 1 600 8"},       // no element
      {"1 5 8 1 1 6 8", "1 5 8 1 1 x 8"},         // no number
      {"1 5 0 1 1 2 0 0 0", "1 5 0 1 1 1 0 0 0"}, // other moving types
      {"1 5 0 1 1 2 0", "1 5 0 1 1 9 0"},         // a type out of range
      {"3 3 0 1 2 1 3 4 2 4 5", "3 3 0 1 2 1 3 4 2 4 6"}, // no length scale
      {"3 3 0 1 2 1 3 4 2 4 5", "3 3 0 1 2 0 3 4 2 4 5"}, // not symmetric
      {"3 3 0 1 2 1 3 4 2 4 5", "3 3 0 1 -1 1 3 4 -1 4 5"}, // O C lacks one
      {"3 3 ", "999999999 999999999 "},           // more than the text holds
  };
  for (const auto &[from, to] : malformed) {
    INFO(from << " -> " << to);
    identity(from, to, "has a malformed identity");
  }
  fails(kMoving, "identity", text(moving + " 1"), "has a malformed identity");
  fails(kFrozen, "identity",
        text(edited(identityOf(kFrozen), "v1 2 0 0 0", "v1 2 0 1 0")),
        "leaves frozen atoms out of the covariance, and its prior mean needs "
        "their positions, which the file does not record");
}

TEST_CASE("hyperparameters over other energies are refused", "[standin]") {
  // The stand-in shifts by the mean of the rows whatever the prior mean, so
  // the shift in the Morse state is not the one it derives.
  const Scratch scratch;
  GPRConfig config = standIn();
  config.model_path = scratch.state(kMorse);
  refused([&] { GPRPot{config}; }, GPRErrorCode::ModelFile,
          "its hyperparameters refer to an energy offset of ");
  auto arrays = arraysOf(kMoving);
  const double scale = stateOf(kMoving).at("output_scale").f64()[0];
  arrays["output_scale"] = one(scale * (1.0 + 1e-9));
  config.model_path = scratch.file("scaled.npz");
  rgpot::testio::save_npz(config.model_path, arrays);
  refused([&] { GPRPot{config}; }, GPRErrorCode::ModelFile,
          "its hyperparameters refer to an energy offset of ");
}

TEST_CASE("the key of a model follows what it answers with", "[standin]") {
  const auto set = rows(3);
  const GPRPot pot(standIn(), set);
  CHECK(pot.paramsKey() != 0);
  CHECK(pot.paramsKey() == GPRPot(standIn(), set).paramsKey());
  const std::vector<std::function<void(GPRConfig &, GPRTrainingSet &)>>
      changes = {
          [](GPRConfig &c, GPRTrainingSet &) { c.jitter_variance = 1e-5; },
          [](GPRConfig &c, GPRTrainingSet &) {
            c.likelihood_noise_variance = 1e-5;
          },
          [](GPRConfig &c, GPRTrainingSet &) {
            c.prior_mean = GPRPriorMean::ZBL;
          },
          [](GPRConfig &c, GPRTrainingSet &) { c.predict_variance = false; },
          [](GPRConfig &c, GPRTrainingSet &) {
            c.answer_outside_support = true;
          },
          [](GPRConfig &c, GPRTrainingSet &) { c.rff_features = 8; },
          [](GPRConfig &, GPRTrainingSet &s) { s.energies[1] += 1e-9; },
          [](GPRConfig &, GPRTrainingSet &s) { s.gradients[7] += 1e-9; },
          [](GPRConfig &, GPRTrainingSet &s) { s.positions[7] += 1e-9; },
          [](GPRConfig &, GPRTrainingSet &s) { s.atomic_numbers[3] = 7; },
      };
  std::vector<std::uint64_t> keys = {pot.paramsKey()};
  for (const auto &change : changes) {
    GPRConfig config = standIn();
    auto other = set;
    change(config, other);
    const auto key = GPRPot(config, other).paramsKey();
    CHECK(std::find(keys.begin(), keys.end(), key) == keys.end());
    keys.push_back(key);
  }
}
