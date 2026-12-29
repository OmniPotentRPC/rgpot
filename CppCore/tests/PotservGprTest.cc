// MIT License
// Copyright 2023--present rgpot developers
//
// The gpr arm through the RPC server: potserv with its GPR backend against a
// GPRPot in this process. RGPOT_GPRIDGE_FAKE names a stand-in for libgpridge,
// and the cases tagged [gpridge] go through gpridge itself.

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <string>
#include <utility>
#include <vector>

#include <capnp/ez-rpc.h>
#include <catch2/catch_all.hpp>
#include <kj/exception.h>

#include "gpr_test_support.hpp"
#include "potserv_process.hpp"
#include "rgpot/GPRPot/GPRPot.hpp"
#include "rgpot/rpc/GprConfigure.hpp"
#include "rgpot/rpc/Potentials.capnp.h"
#include "rgpot/units.hpp"

using Catch::Matchers::ContainsSubstring;
using rgpot::GPRPot;
using rgpot::tests::PotservProcess;
using namespace rgpot::testgpr;

namespace {

const PotservProcess &started(const PotservProcess &server) {
  INFO(server.output());
  REQUIRE(server.running());
  return server;
}

/// A potserv of @p type and a client of it.
class Served {
public:
  using Fill = std::function<void(::PotentialConfig::Builder)>;
  struct Applied {
    bool ok = false;
    std::string message;
  };
  struct Reply {
    double energy = 0.0;
    double uncertainty = 0.0;
    std::uint64_t samples = 1;
    bool forces_valid = false;
    std::vector<double> forces;
  };

  explicit Served(const std::string &type)
      : m_server(type), m_client("localhost", started(m_server).port()),
        m_pot(m_client.getMain<::Potential>()) {}

  Applied configure(const Fill &fill) {
    auto request = m_pot.configureRequest();
    fill(request.initConfig());
    const auto reply = request.send().wait(m_client.getWaitScope());
    return {reply.getOk(), reply.getMessage().cStr()};
  }

  Reply calculate(const std::vector<int> &numbers, const std::vector<double> &x,
                  const char *length = "angstrom", const char *energy = "eV") {
    auto request = m_pot.calculateRequest();
    fillInput(request.initFip(), numbers, x, length, energy);
    const auto reply = request.send().wait(m_client.getWaitScope());
    const auto result = reply.getResult();
    Reply out{result.getEnergy(), result.getEnergyUncertainty(),
              result.getEnergySamples(), result.getForcesValid(), {}};
    for (const double force : result.getForces()) {
      out.forces.push_back(force);
    }
    return out;
  }

  std::vector<double> product(const std::vector<int> &numbers,
                              const std::vector<double> &x,
                              const std::vector<double> &direction) {
    auto request = m_pot.calculateHvpRequest();
    fillInput(request.initFip(), numbers, x, "angstrom", "eV");
    request.setDirection(kj::arrayPtr(direction.data(), direction.size()));
    const auto reply = request.send().wait(m_client.getWaitScope());
    std::vector<double> out;
    for (const double value : reply.getProduct()) {
      out.push_back(value);
    }
    return out;
  }

  /// The reason the server gives for not answering.
  std::string refusal(const std::vector<int> &numbers,
                      const std::vector<double> &x) {
    try {
      calculate(numbers, x);
    } catch (const kj::Exception &error) {
      return error.getDescription().cStr();
    }
    FAIL("the call was answered");
    return {};
  }

private:
  static void fillInput(::ForceInput::Builder in,
                        const std::vector<int> &numbers,
                        const std::vector<double> &x, const char *length,
                        const char *energy) {
    in.setPos(kj::arrayPtr(x.data(), x.size()));
    in.setAtmnrs(kj::arrayPtr(numbers.data(), numbers.size()));
    in.setBox(kj::arrayPtr(kNoCell.data(), kNoCell.size()));
    in.setLengthUnit(length);
    in.setEnergyUnit(energy);
  }

  PotservProcess m_server;
  capnp::EzRpcClient m_client;
  ::Potential::Client m_pot;
};

/// Compares the reply for @p x with the answer of @p direct, bit for bit: the
/// server calls the same library on the same numbers.
void checkSame(Served &served, const GPRPot &direct,
               const std::vector<double> &x) {
  const auto want = ask(direct, kNumbers, x);
  const auto got = served.calculate(kNumbers, x);
  CHECK(got.energy == want.energy);
  CHECK(got.uncertainty == std::sqrt(want.variance));
  CHECK(got.samples == 0);
  CHECK(got.forces_valid);
  CHECK(got.forces == want.forces);
}

/// The arm for a model that the stand-in fits to the rows in @p path.
Served::Fill fitTo(const std::string &path) {
  return [=](::PotentialConfig::Builder config) {
    auto model = config.initGpr().initModel();
    model.setTrainingPath(path);
    model.setLibraryPath(requiredEnv("RGPOT_GPRIDGE_FAKE"));
  };
}

/// @p first, and then @p second on the arm it set.
Served::Fill both(const Served::Fill &first,
                  const std::function<void(::GprParams::Builder)> &second) {
  return [=](::PotentialConfig::Builder config) {
    first(config);
    second(config.getGpr());
  };
}

} // namespace

TEST_CASE("potserv answers for the model that configure names",
          "[potserv-gpr]") {
  const Scratch scratch;
  const std::string path = scratch.file("rows.npz");
  rgpot::testio::save_npz(path, archiveArrays(rows(3)));
  Served served("GPR");
  const auto x = queries(1).front();
  CHECK_THAT(served.refusal(kNumbers, x),
             ContainsSubstring("GPRPot: no model is loaded"));

  auto applied = served.configure(fitTo(path));
  INFO(applied.message);
  CHECK(applied.ok);
  CHECK(applied.message ==
        "rgpot params applied (gpr arm): 3 training geometries, 7 fit "
        "iterations, stop reason library, gpridge fake");
  rgpot::GPRConfig config;
  config.library_path = requiredEnv("RGPOT_GPRIDGE_FAKE");
  config.training_path = path;
  const GPRPot fitted(config);
  checkSame(served, fitted, x);

  // The energy and its standard deviation are in the unit of the caller.
  using rgpot::units::unit_conversion_factor;
  const double length = unit_conversion_factor("angstrom", "bohr");
  const double energy = unit_conversion_factor("eV", "hartree");
  const auto want = ask(fitted, kNumbers, x);
  const auto got = served.calculate(kNumbers, times(x, length), "bohr",
                                    "hartree");
  const auto near = [](double value) {
    return Catch::Matchers::WithinRel(value, 1e-12);
  };
  CHECK_THAT(got.energy, near(want.energy * energy));
  CHECK_THAT(got.uncertainty, near(std::sqrt(want.variance) * energy));
  for (std::size_t k = 0; k < x.size(); ++k) {
    CHECK_THAT(got.forces[k], near(want.forces[k] * energy / length));
  }

  std::vector<double> direction(x.size()), product(x.size());
  for (std::size_t k = 0; k < x.size(); ++k) {
    direction[k] = 0.5 - 0.1 * static_cast<double>(k);
  }
  fitted.hessianVectorImpl(
      {kNumbers.size(), x.data(), kNumbers.data(), kNoCell.data()},
      direction.data(), product.data());
  CHECK(served.product(kNumbers, x, direction) == product);

  SECTION("a fit that ran out of iterations says so") {
    applied = served.configure(both(fitTo(path), [](::GprParams::Builder gpr) {
      gpr.getModel().setMaxIterations(5);
    }));
    CHECK(applied.ok);
    CHECK_THAT(applied.message,
               ContainsSubstring("5 fit iterations, stop reason budget"));
  }
  SECTION("a model without a variance sends none") {
    applied = served.configure(both(fitTo(path), [](::GprParams::Builder gpr) {
      gpr.getModel().setPredictVariance(false);
    }));
    CHECK(applied.ok);
    const auto mute = served.calculate(kNumbers, x);
    CHECK(mute.energy == want.energy);
    CHECK(mute.uncertainty == 0.0);
  }
  SECTION("another model takes its place") {
    applied = served.configure([&](::PotentialConfig::Builder arm) {
      auto model = arm.initGpr().initModel();
      model.setModelPath(scratch.state("moving"));
      model.setLibraryPath(config.library_path);
    });
    INFO(applied.message);
    CHECK(applied.ok);
    CHECK(applied.message ==
          "rgpot params applied (gpr arm): 10 training geometries, trained "
          "state restored, gpridge fake");
    config.training_path.clear();
    config.model_path = scratch.state("moving");
    checkSame(served, GPRPot(config), x);
  }
}

TEST_CASE("a refused arm leaves the served model alone", "[potserv-gpr]") {
  const Scratch scratch;
  const std::string path = scratch.file("rows.npz");
  rgpot::testio::save_npz(path, archiveArrays(rows(3)));
  const auto good = fitTo(path);
  Served served("GPR");
  REQUIRE(served.configure(good).ok);
  const auto x = queries(1).front();
  const double energy = served.calculate(kNumbers, x).energy;

  const auto model = [&](const std::function<void(::GprModelParams::Builder)>
                             &change) {
    return both(good, [=](::GprParams::Builder gpr) {
      change(gpr.getModel());
    });
  };
  const std::string absent = "/nonexistent/libgpridge.so";
  const std::string old = requiredEnv("RGPOT_GPRIDGE_FAKE_MINOR12");
  const std::vector<std::pair<Served::Fill, std::string>> cases = {
      {[](::PotentialConfig::Builder config) { config.initMorse(); },
       "rgpot params arm morse not handled by GPRPot"},
      {[](::PotentialConfig::Builder config) { config.initGpr(); },
       "rejected: the gpr arm sets neither oracle nor model"},
      {[](::PotentialConfig::Builder config) {
         config.initGpr().initOracle().initBuiltin().setName("morse");
       },
       "rejected: the gpr arm sets oracle, and rgpot serves the fixed model"},
      {both(good,
            [](::GprParams::Builder gpr) { gpr.setCertifyBelowForce(0.1); }),
       "rejected: the gpr arm sets model, and a fixed model does not read "
       "certifyBelowForce"},
      {model([](auto params) { params.setLikelihoodNoiseVariance(-1.0); }),
       "rejected: GPRPot: likelihood_noise_variance is -1"},
      {model([](auto params) { params.setTrainingPath("/nonexistent/r.npz"); }),
       "rejected: GPRPot: cannot read training archive /nonexistent/r.npz"},
      {model([=](auto params) { params.setLibraryPath(absent); }),
       "rejected: GPRPot: libgpridge not loaded (tried " + absent + ")"},
      {model([=](auto params) { params.setLibraryPath(old); }),
       "gpridge C ABI 1.12, and this build needs 1.26 or a later 1.x"},
  };
  for (const auto &[fill, why] : cases) {
    const auto applied = served.configure(fill);
    INFO(applied.message);
    CHECK_FALSE(applied.ok);
    CHECK_THAT(applied.message, ContainsSubstring(why));
    CHECK(served.calculate(kNumbers, x).energy == energy);
  }
  const auto none = served.configure(
      [](::PotentialConfig::Builder config) { config.setNone(); });
  CHECK(none.ok);
  CHECK(none.message == "no-op (rgpot params: none)");
  CHECK(served.calculate(kNumbers, x).energy == energy);
}

TEST_CASE("a geometry that the model does not cover is an error",
          "[potserv-gpr]") {
  const Scratch scratch;
  const std::string path = scratch.file("rows.npz");
  rgpot::testio::save_npz(path, archiveArrays(rows(3)));
  Served served("GPR");
  REQUIRE(served.configure(fitTo(path)).ok);
  const auto x = queries(1).front();
  CHECK_THAT(served.refusal({8, 1, 1, 7, 8}, x),
             ContainsSubstring(
                 "GPRPot: atom 3 is N, which is not in the training set"));
  CHECK_THAT(served.refusal({8, 1, 6, 1, 8}, x),
             ContainsSubstring("atom 2 is C, and the model has H there"));
  auto far = x;
  far[0] -= 6.0;
  CHECK_THAT(served.refusal(kNumbers, far),
             ContainsSubstring("no training row is close to the geometry"));
  // The server is still there.
  CHECK(std::isfinite(served.calculate(kNumbers, x).energy));
}

TEST_CASE("potserv takes a trained state by name", "[potserv-gpr]") {
  const Scratch scratch;
  const std::string fake = requiredEnv("RGPOT_GPRIDGE_FAKE");
  const RestoreEnv library("GPRIDGE_LIBRARY", fake.c_str());
  rgpot::GPRConfig config;
  config.model_path = scratch.state("moving");
  {
    Served served("GPR:" + config.model_path);
    checkSame(served, GPRPot(config), queries(1).front());
  }
  const auto ends = [](const std::string &type, const std::string &why) {
    const PotservProcess server(type);
    CHECK(server.exitStatus() == 1);
    CHECK_THAT(server.output(), ContainsSubstring(why));
  };
  ends("GPR:/nonexistent/state.npz",
       "GPRPot: cannot read trained state /nonexistent/state.npz");
  ends("GPR:", "GPRPot: set one of model_path and training_path");
  library.set("/nonexistent/libgpridge.so");
  ends("GPR:" + config.model_path,
       "GPRPot: libgpridge not loaded (tried /nonexistent/libgpridge.so)");
}

TEST_CASE("gpridge answers through potserv", "[gpridge]") {
  const std::string library = gpridgeLibrary();
  const Scratch scratch;
  rgpot::GPRConfig config;
  config.library_path = library;
  config.training_path = scratch.file("rows.npz");
  rgpot::testio::save_npz(config.training_path, archiveArrays(rows(10)));
  const auto arm = [&](::PotentialConfig::Builder out) {
    auto model = out.initGpr().initModel();
    model.setLibraryPath(config.library_path);
    model.setTrainingPath(config.training_path);
    model.setModelPath(config.model_path);
  };
  Served served("GPR");
  SECTION("fitted to its rows") {}
  SECTION("restored from a trained state") {
    config.training_path.clear();
    config.model_path = scratch.state("moving");
  }
  const auto applied = served.configure(arm);
  INFO(applied.message);
  REQUIRE(applied.ok);
  const GPRPot direct(config);
  CHECK_THAT(applied.message,
             ContainsSubstring("gpridge " + direct.libraryVersion()));
  for (const auto &x : queries(3)) {
    checkSame(served, direct, x);
    CHECK(served.calculate(kNumbers, x).uncertainty > 0.0);
  }
}
