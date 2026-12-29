// MIT License
// Copyright 2023--present rgpot developers
//
// potserv reads a request of many atoms to its end, against the same
// potential in this process. The sizes are above those at which reading a list
// of the request more than once exceeds the traversal limit of a message.

#include <array>
#include <cstddef>
#include <vector>

#include <capnp/ez-rpc.h>
#include <catch2/catch_all.hpp>

#include "potserv_process.hpp"
#include "rgpot/LennardJones/LJPot.hpp"
#include "rgpot/rpc/Potentials.capnp.h"

namespace {

/// Hydrogen atoms near the points of a cubic grid, in a cell around them.
struct Grid {
  Grid(std::size_t side, double spacing)
      : numbers(side * side * side, 1), positions(3 * numbers.size()) {
    for (std::size_t atom = 0; atom < numbers.size(); ++atom) {
      const std::array<std::size_t, 3> point{atom / (side * side),
                                             atom / side % side, atom % side};
      for (std::size_t axis = 0; axis < 3; ++axis) {
        positions[3 * atom + axis] =
            spacing * static_cast<double>(point[axis]) +
            0.01 * static_cast<double>((7 * atom + axis) % 5);
      }
    }
    box[0] = box[4] = box[8] = spacing * static_cast<double>(side) + 100.0;
  }

  void write(::ForceInput::Builder fip) const {
    fip.setPos(kj::arrayPtr(positions.data(), positions.size()));
    fip.setAtmnrs(kj::arrayPtr(numbers.data(), numbers.size()));
    fip.setBox(kj::arrayPtr(box.data(), box.size()));
  }

  std::vector<int> numbers;
  std::vector<double> positions;
  std::array<double, 9> box{};
};

bool same(const capnp::List<double>::Reader &sent,
          const std::vector<double> &expected) {
  if (sent.size() != expected.size()) {
    return false;
  }
  for (unsigned int i = 0; i < sent.size(); ++i) {
    if (sent[i] != expected[i]) {
      return false;
    }
  }
  return true;
}

} // namespace

TEST_CASE("potserv answers a Hessian-vector product of many atoms",
          "[potserv]") {
  // The second grid needs more than half of the largest message, and few of
  // its pairs are inside the cutoff of 15 Angstrom.
  const auto [side, spacing] = GENERATE(table<std::size_t, double>(
      {{std::size_t{12}, 1.2}, {std::size_t{100}, 14.5}}));
  const Grid grid(side, spacing);
  const std::size_t atoms = grid.numbers.size();
  std::vector<double> direction(3 * atoms);
  for (std::size_t i = 0; i < direction.size(); ++i) {
    direction[i] = 0.1 * static_cast<double>(i % 7) - 0.3;
  }
  std::vector<double> expected(3 * atoms);
  rgpot::LJPot local;
  local.hessianVectorImpl(
      {atoms, grid.positions.data(), grid.numbers.data(), grid.box.data()},
      direction.data(), expected.data());

  const rgpot::tests::PotservProcess server("LJ");
  INFO(server.output());
  REQUIRE(server.running());
  capnp::EzRpcClient client("localhost", server.port());
  auto request = client.getMain<::Potential>().calculateHvpRequest();
  grid.write(request.initFip());
  request.setDirection(kj::arrayPtr(direction.data(), direction.size()));
  const auto reply = request.send().wait(client.getWaitScope());
  CHECK(same(reply.getProduct(), expected));
}

TEST_CASE("potserv answers energy and forces of 1.3 million atoms",
          "[potserv]") {
  // Few pairs are inside the cutoff of 15 Angstrom at this spacing.
  const Grid grid(110, 14.5);
  const std::size_t atoms = grid.numbers.size();
  std::vector<double> expected(3 * atoms);
  const rgpot::ForceInput input{atoms, grid.positions.data(),
                                grid.numbers.data(), grid.box.data()};
  rgpot::ForceOut output{};
  output.F = expected.data();
  rgpot::LJPot local;
  local.forceBatch({.nSystems = 1, .in = &input, .out = &output});

  const rgpot::tests::PotservProcess server("LJ");
  INFO(server.output());
  REQUIRE(server.running());
  capnp::EzRpcClient client("localhost", server.port());
  auto request = client.getMain<::Potential>().calculateRequest();
  grid.write(request.initFip());
  const auto reply = request.send().wait(client.getWaitScope());
  CHECK(reply.getResult().getEnergy() == output.energy);
  CHECK(same(reply.getResult().getForces(), expected));
}
