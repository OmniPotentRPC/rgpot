// MIT License
// Copyright 2023--present rgpot developers
//
// potserv refuses a request whose lists do not have the lengths of one system.

#include <string>
#include <vector>

#include <capnp/ez-rpc.h>
#include <catch2/catch_all.hpp>

#include "potserv_process.hpp"
#include "rgpot/rpc/Potentials.capnp.h"

namespace {

constexpr int kArgon = 18;

template <typename List>
void fill(List list, const std::vector<double> &values) {
  for (unsigned int i = 0; i < values.size(); ++i) {
    list.set(i, values[i]);
  }
}

/// The error text of a request for argon atoms, or "" for an answer.
std::string refusal(unsigned int atoms, const std::vector<double> &positions,
                    const std::vector<double> &box) {
  const rgpot::tests::PotservProcess server("LJ");
  INFO(server.output());
  REQUIRE(server.running());
  capnp::EzRpcClient client("localhost", server.port());
  auto request = client.getMain<::Potential>().calculateRequest();
  auto fip = request.initFip();
  fill(fip.initBox(static_cast<unsigned int>(box.size())), box);
  fill(fip.initPos(static_cast<unsigned int>(positions.size())), positions);
  auto numbers = fip.initAtmnrs(atoms);
  for (unsigned int i = 0; i < atoms; ++i) {
    numbers.set(i, kArgon);
  }
  try {
    request.send().wait(client.getWaitScope());
  } catch (const kj::Exception &error) {
    return error.getDescription().cStr();
  }
  return "";
}

const std::vector<double> kDimer = {20.0, 0, 0, 20.0, 0, 1.2};
const std::vector<double> kCube = {20.0, 0, 0, 0, 20.0, 0, 0, 0, 20.0};

} // namespace

TEST_CASE("potserv answers a request of the right lengths", "[potserv]") {
  CHECK(refusal(2, kDimer, kCube).empty());
}

TEST_CASE("potserv refuses a wrong number of coordinates", "[potserv]") {
  using Catch::Matchers::ContainsSubstring;
  auto positions = kDimer;
  positions.push_back(5.0);
  CHECK_THAT(
      refusal(2, positions, kCube),
      ContainsSubstring("positions: expected 6 values for 2 atoms, got 7"));
  CHECK_THAT(
      refusal(3, kDimer, kCube),
      ContainsSubstring("positions: expected 9 values for 3 atoms, got 6"));
}

TEST_CASE("potserv refuses a cell without nine values", "[potserv]") {
  for (const std::size_t size : {0U, 3U, 8U}) {
    const std::vector<double> box(kCube.begin(), kCube.begin() + size);
    CHECK_THAT(refusal(2, kDimer, box),
               Catch::Matchers::ContainsSubstring(
                   "box: expected 9 values, got " + std::to_string(size)));
  }
}
