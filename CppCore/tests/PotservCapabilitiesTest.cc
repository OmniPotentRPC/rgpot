// MIT License
// Copyright 2023--present rgpot developers
//
// The arms of a PotentialConfig that potserv says a backend takes, against
// those that configure() does not refuse by name.

#include <string>
#include <vector>

#include <capnp/dynamic.h>
#include <capnp/ez-rpc.h>
#include <capnp/schema.h>
#include <catch2/catch_all.hpp>

#include "potserv_process.hpp"
#include "rgpot/rpc/Potentials.capnp.h"

namespace {

struct Backend {
  std::string name;
  std::vector<std::string> arms;
  bool in_every_build = true;
};

const std::vector<Backend> kBackends = {
    {"LJ", {}},
    {"NWChem", {"nwchem"}},
    {"CPMD", {"cpmd"}},
    {"CP2K", {"cp2k"}, false},
    {"Morse", {"morse"}},
    {"Composite", {"composite"}},
    {"MullerBrown", {"mullerBrown"}},
    {"QMCPACK", {"qmcpack"}},
    {"GPR", {"gpr"}},
    {"D2", {"d2"}},
    {"D2Cpmd", {"d2cpmd"}},
    {"D4", {"d4"}, false},
};

/// The arms that configure() takes, whether or not it accepts their defaults.
std::vector<std::string> armsTaken(::Potential::Client &pot,
                                   kj::WaitScope &scope) {
  std::vector<std::string> taken;
  for (const auto arm :
       capnp::Schema::from<::PotentialConfig>().getUnionFields()) {
    const std::string name = arm.getProto().getName().cStr();
    if (name == "none") {
      continue;
    }
    auto request = pot.configureRequest();
    capnp::DynamicStruct::Builder config = capnp::toDynamic(request.initConfig());
    REQUIRE(arm.getType().isStruct());
    config.init(arm);
    const auto reply = request.send().wait(scope);
    const std::string message = reply.getMessage().cStr();
    INFO(message);
    if (message.find("not supported by this backend") != std::string::npos ||
        message.find("not handled by") != std::string::npos) {
      CHECK_FALSE(reply.getOk());
      CHECK(message.find(name + " ") != std::string::npos);
    } else {
      taken.push_back(name);
    }
  }
  return taken;
}

} // namespace

TEST_CASE("potserv names the arm that its backend takes", "[potserv]") {
  const auto [backend, arms, in_every_build] =
      GENERATE(from_range(kBackends));
  INFO(backend);
  const rgpot::tests::PotservProcess server(backend);
  INFO(server.output());
  if (!in_every_build && server.exitStatus() == 1) {
    return;
  }
  REQUIRE(server.running());

  capnp::EzRpcClient client("localhost", server.port());
  auto pot = client.getMain<::Potential>();
  const auto reply =
      pot.getCapabilitiesRequest().send().wait(client.getWaitScope());
  std::vector<std::string> named;
  for (const auto kind : reply.getCapabilities().getConfigKinds()) {
    named.emplace_back(kind.cStr());
  }
  CHECK(named == arms);
  CHECK(armsTaken(pot, client.getWaitScope()) == named);
}

TEST_CASE("a backend without an arm names those that take one", "[potserv]") {
  const rgpot::tests::PotservProcess server("LJ");
  INFO(server.output());
  REQUIRE(server.running());
  capnp::EzRpcClient client("localhost", server.port());
  auto request = client.getMain<::Potential>().configureRequest();
  request.initConfig().initMorse();
  const auto reply = request.send().wait(client.getWaitScope());
  CHECK_FALSE(reply.getOk());
  const std::string message = reply.getMessage().cStr();
  for (const auto &[backend, arms, in_every_build] : kBackends) {
    if (!arms.empty() && in_every_build) {
      CHECK_THAT(message, Catch::Matchers::ContainsSubstring(" " + backend));
    }
  }
}

TEST_CASE("potserv refuses a setting of one request that no backend reads",
          "[potserv]") {
  // LJ has no charge setting. The children of a sum may have one.
  const bool neutral = GENERATE(true, false);
  const rgpot::tests::PotservProcess server(neutral ? "LJ" : "Composite");
  INFO(server.output());
  REQUIRE(server.running());
  capnp::EzRpcClient client("localhost", server.port());
  auto pot = client.getMain<::Potential>();
  const auto refusal = [&](auto set) -> std::string {
    auto request = pot.calculateRequest();
    auto fip = request.initFip();
    auto positions = fip.initPos(6);
    positions.set(3, 1.2);
    auto numbers = fip.initAtmnrs(2);
    numbers.set(0, 1);
    numbers.set(1, 1);
    fip.initBox(9);
    set(fip);
    try {
      request.send().wait(client.getWaitScope());
    } catch (const kj::Exception &error) {
      return error.getDescription().cStr();
    }
    return "";
  };
  using Catch::Matchers::ContainsSubstring;
  CHECK(refusal([](auto) {}).empty());
  CHECK_THAT(refusal([](auto fip) {
               fip.setHasCharge(true);
               fip.setCharge(1);
             }),
             ContainsSubstring("a charge per request is not supported"));
  CHECK_THAT(refusal([](auto fip) {
               fip.setHasMultiplicity(true);
               fip.setMultiplicity(3);
             }),
             ContainsSubstring("a multiplicity per request is not supported"));
  const std::string neutral_charge = refusal([](auto fip) {
    fip.setHasCharge(true);
    fip.setCharge(0);
  });
  const std::string singlet = refusal([](auto fip) {
    fip.setHasMultiplicity(true);
    fip.setMultiplicity(1);
  });
  if (neutral) {
    CHECK(neutral_charge.empty());
    CHECK(singlet.empty());
  } else {
    CHECK_THAT(neutral_charge,
               ContainsSubstring("a charge per request is not supported"));
    CHECK_THAT(singlet,
               ContainsSubstring("a multiplicity per request is not supported"));
  }
}
