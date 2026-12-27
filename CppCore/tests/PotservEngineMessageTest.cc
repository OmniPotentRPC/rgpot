// MIT License
// Copyright 2023--present rgpot developers
//
// What an engine library says with a successful result reaches a client in
// another process. potserv serves NWChem over the stand-in for libnwchemc that
// RGPOT_NWCHEM_ENGINE names. The stand-in takes its message from
// RGPOT_FAKE_ENGINE_NOTE.

#include <array>
#include <cstdint>
#include <memory>
#include <string>
#include <vector>

#include <capnp/ez-rpc.h>
#include <catch2/catch_all.hpp>

#include "RestoreEnv.hpp"
#include "potserv_process.hpp"
#include "rgpot/rpc/Potentials.capnp.h"
#include "rgpot/rpc/pot_bridge.h"

using rgpot::test_support::RestoreEnv;
using rgpot::tests::PotservProcess;

namespace {

constexpr std::array<double, 6> kPositions{0, 0, 0, 0, 0, 0.92};
constexpr std::array<int32_t, 2> kNumbers{1, 9};
constexpr std::array<double, 9> kBox{20, 0, 0, 0, 20, 0, 0, 0, 20};

const PotservProcess &started(const PotservProcess &server) {
  INFO(server.output());
  REQUIRE(server.running());
  return server;
}

using Bridge = std::unique_ptr<PotClient, decltype(&pot_client_free)>;

Bridge bridgeTo(const PotservProcess &server) {
  return {pot_client_init("localhost", started(server).port()),
          pot_client_free};
}

} // namespace

TEST_CASE("potserv sends the engine's message with every result",
          "[potserv][note]") {
  const RestoreEnv note("RGPOT_FAKE_ENGINE_NOTE", "ok (state not guarded)");
  const PotservProcess server("NWChem");
  // A second client gets what the first one has got already.
  for (int client = 0; client < 2; ++client) {
    capnp::EzRpcClient connection("localhost", started(server).port());
    auto pot = connection.getMain<::Potential>();
    for (int call = 0; call < 2; ++call) {
      auto request = pot.calculateRequest();
      auto in = request.initFip();
      in.setPos(kj::arrayPtr(kPositions.data(), kPositions.size()));
      in.setAtmnrs(kj::arrayPtr(kNumbers.data(), kNumbers.size()));
      in.setBox(kj::arrayPtr(kBox.data(), kBox.size()));
      const auto reply = request.send().wait(connection.getWaitScope());
      CHECK(std::string(reply.getResult().getEngineMessage().cStr()) ==
            "nwchemc: ok (state not guarded)");
      CHECK(reply.getResult().getEnergy() != 0.0);
    }
  }
}

TEST_CASE("potserv sends the engine's message with a Hessian",
          "[potserv][note][hessian]") {
  const RestoreEnv note("RGPOT_FAKE_ENGINE_NOTE", "ok (Hessian note)");
  const PotservProcess server("NWChem");
  capnp::EzRpcClient connection("localhost", started(server).port());
  auto pot = connection.getMain<::Potential>();
  const auto fill = [](::ForceInput::Builder in) {
    in.setPos(kj::arrayPtr(kPositions.data(), kPositions.size()));
    in.setAtmnrs(kj::arrayPtr(kNumbers.data(), kNumbers.size()));
    in.setBox(kj::arrayPtr(kBox.data(), kBox.size()));
  };
  // The frontend keeps the matrix of the last geometry, so the engine runs for
  // the first request only, a product or a Hessian.
  if (GENERATE(false, true)) {
    auto request = pot.calculateHvpRequest();
    fill(request.initFip());
    request.setDirection(kj::arrayPtr(kPositions.data(), kPositions.size()));
    request.send().wait(connection.getWaitScope());
  }
  for (int call = 0; call < 2; ++call) {
    auto request = pot.calculateHessianRequest();
    fill(request.initFip());
    const auto reply = request.send().wait(connection.getWaitScope());
    CHECK(reply.getResult().getHessian().size() == 36);
    CHECK(std::string(reply.getResult().getEngineMessage().cStr()) ==
          "nwchemc: ok (Hessian note)");
  }
}

TEST_CASE("the C bridge hands out the engine's message", "[potserv][note]") {
  const RestoreEnv note("RGPOT_FAKE_ENGINE_NOTE", "ok (state not guarded)");
  const PotservProcess server("NWChem");
  const Bridge client = bridgeTo(server);
  double energy = 0.0;
  std::array<double, 6> forces{};
  CHECK(std::string(pot_get_engine_message(client.get(), 0)).empty());
  REQUIRE(pot_calculate(client.get(), 2, kPositions.data(), kNumbers.data(),
                        kBox.data(), &energy, forces.data()) == 0);
  CHECK(std::string(pot_get_engine_message(client.get(), 0)) ==
        "nwchemc: ok (state not guarded)");
  CHECK(std::string(pot_get_last_error(client.get())).empty());
}

TEST_CASE("a plain ok is no message", "[potserv][note]") {
  const RestoreEnv note("RGPOT_FAKE_ENGINE_NOTE", nullptr);
  const PotservProcess server("NWChem");
  const Bridge client = bridgeTo(server);
  double energy = 0.0;
  std::array<double, 6> forces{};
  REQUIRE(pot_calculate(client.get(), 2, kPositions.data(), kNumbers.data(),
                        kBox.data(), &energy, forces.data()) == 0);
  CHECK(std::string(pot_get_engine_message(client.get(), 0)).empty());
}
