// MIT License
// Copyright 2023--present rgpot developers
//
// The batch calls of rgpot::RpcClient against potserv: bit for bit the
// answers of single calls, in the order of the inputs.

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <utility>
#include <vector>

#include <catch2/catch_all.hpp>

#include "potserv_process.hpp"
#include "rgpot/rpc_client.hpp"

namespace {

/// Platinum clusters of two to six atoms, each distorted in its own way.
std::vector<rgpot::InputSpec> clusters(std::vector<std::vector<double>> &pos,
                                       std::vector<std::vector<int>> &types,
                                       std::vector<double> &box,
                                       std::size_t count) {
  pos.resize(count);
  types.resize(count);
  box = {30, 0, 0, 0, 30, 0, 0, 0, 30};
  std::vector<rgpot::InputSpec> inputs;
  for (std::size_t i = 0; i < count; ++i) {
    const std::size_t atoms = 2 + i % 5;
    for (std::size_t k = 0; k < 3 * atoms; ++k) {
      const std::size_t atom = k / 3;
      pos[i].push_back(2.7 * static_cast<double>((atom >> (k % 3)) & 1) +
                       0.1 * std::sin(static_cast<double>(31 * i + k)));
    }
    types[i].assign(atoms, 78);
    inputs.emplace_back(atoms, pos[i].data(), types[i].data(), box.data());
  }
  return inputs;
}

} // namespace

TEST_CASE("a batch over RPC returns the answers of single calls",
          "[rpc][batch]") {
  const rgpot::tests::PotservProcess server("Morse");
  INFO(server.output());
  REQUIRE(server.running());
  rgpot::RpcClient client("localhost", static_cast<uint16_t>(server.port()));

  std::vector<std::vector<double>> pos;
  std::vector<std::vector<int>> types;
  std::vector<double> box;
  const auto inputs = clusters(pos, types, box, 100);

  const auto batch = client.calculate_batch(inputs);
  REQUIRE(batch.size() == inputs.size());
  for (std::size_t i = 0; i < inputs.size(); ++i) {
    const auto single = client.calculate(inputs[i]);
    CHECK(batch[i].energy() == single.energy());
    CHECK(batch[i].energy() != 0.0);
    CHECK(batch[i].forces_vec() == single.forces_vec());
  }
  // Morse has no engine library that could say something.
  CHECK(rgpot::RpcClient::engine_message().empty());
  CHECK(rgpot::RpcClient::engine_message(inputs.size()).empty());
  CHECK(client.calculate_batch({}).empty());
}

TEST_CASE("a batch of Hessian products over RPC returns single products",
          "[rpc][batch]") {
  const rgpot::tests::PotservProcess server("Morse");
  INFO(server.output());
  REQUIRE(server.running());
  rgpot::RpcClient client("localhost", static_cast<uint16_t>(server.port()));

  std::vector<std::vector<double>> pos;
  std::vector<std::vector<int>> types;
  std::vector<double> box;
  auto inputs = clusters(pos, types, box, 30);
  std::vector<double> directions;
  for (const auto &x : pos) {
    for (std::size_t k = 0; k < x.size(); ++k) {
      directions.push_back(std::cos(static_cast<double>(directions.size())));
    }
  }

  const auto products = client.calculate_hvp_batch(inputs, directions);
  REQUIRE(products.size() == directions.size());
  auto from = directions.begin();
  std::size_t start = 0;
  for (std::size_t i = 0; i < inputs.size(); ++i) {
    const std::size_t size = pos[i].size();
    std::vector<rgpot::InputSpec> one;
    one.push_back(std::move(inputs[i]));
    const auto single =
        client.calculate_hvp_batch(one, std::vector<double>(from, from + size));
    const std::vector<double> part(products.begin() + start,
                                   products.begin() + start + size);
    CHECK(part == single);
    from += size;
    start += size;
  }

  std::vector<rgpot::InputSpec> none;
  CHECK_THROWS_WITH(
      client.calculate_hvp_batch(none, {1.0}),
      Catch::Matchers::ContainsSubstring("expected 0 direction values"));
}
