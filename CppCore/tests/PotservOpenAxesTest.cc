// MIT License
// Copyright 2023--present rgpot developers
//
// A box row that a request leaves open must give the energy, the forces, the
// Hessian and its product with a vector of a cell so long that no image is in
// range.

#include <array>
#include <cmath>
#include <string>
#include <vector>

#include <capnp/ez-rpc.h>
#include <catch2/catch_all.hpp>

#include "potserv_process.hpp"
#include "rgpot/rpc/OpenAxisPolicy.hpp"
#include "rgpot/rpc/Potentials.capnp.h"

namespace {

using Catch::Matchers::ContainsSubstring;
using Cell = std::array<double, 9>;
using Support = ::Capabilities::OpenAxisSupport;

struct Served {
  std::string potential;
  std::vector<int> numbers; //!< Of the four atoms.
};

struct Answer {
  double energy = 0.0;
  std::vector<double> forces;
};

/// Crosses the faces of kTight, so that images interact.
const std::vector<double> kPositions = {0.2, 0.1, 0.3, 2.6, 0.4, 0.2,
                                        5.1, 0.3, 3.1, 7.4, 1.2, 0.1};
/// Skewed, right handed, with every face closer than the cutoffs.
const Cell kTight = {8.9, 0, 0, 2.1, 7.8, 0, -1.3, 1.7, 5.0};

const std::vector<Served> kPeriodic = {
    {"LJ", {18, 18, 18, 18}},   {"Morse", {78, 78, 78, 78}},
    {"SWSi", {14, 14, 14, 14}}, {"D2", {6, 8, 6, 8}},
    {"D2Cpmd", {6, 8, 6, 8}},
#ifdef RGPOT_HAS_FORTRAN_POTS
    {"CuH2", {29, 29, 1, 1}},   {"EAMAl", {13, 13, 13, 13}},
#endif
};

void fill(::ForceInput::Builder fip, const std::vector<int> &numbers,
          const Cell &cell, const std::vector<bool> &flags) {
  auto pos = fip.initPos(static_cast<unsigned int>(kPositions.size()));
  for (unsigned int i = 0; i < pos.size(); ++i) {
    pos.set(i, kPositions[i]);
  }
  auto atmnrs = fip.initAtmnrs(static_cast<unsigned int>(numbers.size()));
  for (unsigned int i = 0; i < atmnrs.size(); ++i) {
    atmnrs.set(i, numbers[i]);
  }
  auto box = fip.initBox(9);
  for (unsigned int i = 0; i < 9; ++i) {
    box.set(i, cell[i]);
  }
  if (!flags.empty()) {
    auto list = fip.initPeriodic(static_cast<unsigned int>(flags.size()));
    for (unsigned int i = 0; i < list.size(); ++i) {
      list.set(i, flags[i]);
    }
  }
}

class Client {
public:
  explicit Client(const rgpot::tests::PotservProcess &server)
      : client_("localhost", server.port()),
        pot_(client_.getMain<::Potential>()) {}

  Answer force(const std::vector<int> &numbers, const Cell &cell,
               const std::vector<bool> &flags) {
    auto request = pot_.calculateRequest();
    fill(request.initFip(), numbers, cell, flags);
    const auto reply = request.send().wait(client_.getWaitScope());
    Answer answer{.energy = reply.getResult().getEnergy()};
    for (const double f : reply.getResult().getForces()) {
      answer.forces.push_back(f);
    }
    return answer;
  }

  std::vector<double> product(const std::vector<int> &numbers, const Cell &cell,
                              const std::vector<bool> &flags) {
    auto request = pot_.calculateHvpRequest();
    fill(request.initFip(), numbers, cell, flags);
    auto direction =
        request.initDirection(static_cast<unsigned int>(kPositions.size()));
    for (unsigned int i = 0; i < direction.size(); ++i) {
      direction.set(i, 0.1 * (i % 5) - 0.2);
    }
    const auto reply = request.send().wait(client_.getWaitScope());
    std::vector<double> product;
    for (const double p : reply.getProduct()) {
      product.push_back(p);
    }
    return product;
  }

  std::vector<double> hessian(const std::vector<int> &numbers, const Cell &cell,
                              const std::vector<bool> &flags) {
    auto request = pot_.calculateHessianRequest();
    fill(request.initFip(), numbers, cell, flags);
    const auto reply = request.send().wait(client_.getWaitScope());
    std::vector<double> hessian;
    for (const double h : reply.getResult().getHessian()) {
      hessian.push_back(h);
    }
    return hessian;
  }

  /// The text of the refusal, empty when the server answered.
  std::string refusal(const std::vector<int> &numbers,
                      const std::vector<bool> &flags, bool stress = false) {
    auto request = pot_.calculateRequest();
    auto fip = request.initFip();
    fill(fip, numbers, kTight, flags);
    fip.setWantStress(stress);
    try {
      request.send().wait(client_.getWaitScope());
    } catch (const kj::Exception &error) {
      return error.getDescription().cStr();
    }
    return {};
  }

  Support support() {
    return pot_.getCapabilitiesRequest()
        .send()
        .wait(client_.getWaitScope())
        .getCapabilities()
        .getOpenAxes();
  }

  bool analyticHvp() {
    const auto reply =
        pot_.getCapabilitiesRequest().send().wait(client_.getWaitScope());
    for (const auto operation : reply.getCapabilities().getOperations()) {
      if (operation == ::Capabilities::Operation::HESSIAN_VECTOR) {
        return true;
      }
    }
    return false;
  }

  ::Potential::Client &operator*() { return pot_; }
  kj::WaitScope &scope() { return client_.getWaitScope(); }

private:
  capnp::EzRpcClient client_;
  ::Potential::Client pot_;
};

void checkClose(const std::vector<double> &got,
                const std::vector<double> &want) {
  REQUIRE(got.size() == want.size());
  for (std::size_t i = 0; i < got.size(); ++i) {
    CHECK_THAT(got[i], Catch::Matchers::WithinAbs(want[i], 1e-9));
  }
}

/// kTight with its open rows made long. They keep their direction, which
/// must not matter.
Cell lengthened(const std::vector<bool> &flags) {
  Cell cell = kTight;
  for (std::size_t row = 0; row < 3; ++row) {
    for (std::size_t k = 0; k < 3; ++k) {
      cell[3 * row + k] *= flags[row] ? 1.0 : 64.0;
    }
  }
  return cell;
}

} // namespace

TEST_CASE("an open box row has no images", "[potserv][openaxes]") {
  const Served &served = GENERATE(from_range(kPeriodic));
  INFO(served.potential);
  const rgpot::tests::PotservProcess server(served.potential);
  INFO(server.output());
  REQUIRE(server.running());
  Client client(server);
  CHECK(client.support() == Support::SUPPORTED);
  const bool product = client.analyticHvp();

  const Answer repeated = client.force(served.numbers, kTight, {});
  const Answer flagged =
      client.force(served.numbers, kTight, {true, true, true});
  CHECK(flagged.energy == repeated.energy);
  CHECK(flagged.forces == repeated.forces);

  for (const std::vector<bool> &flags :
       {std::vector<bool>{false, false, false},
        std::vector<bool>{true, true, false},
        std::vector<bool>{false, true, true},
        std::vector<bool>{false, true, false}}) {
    CAPTURE(flags);
    const Answer open = client.force(served.numbers, kTight, flags);
    // D2Cpmd takes one image of a pair, and which one depends on the basis,
    // so only a cell without periodic rows has an independent reference.
    if (served.potential != "D2Cpmd" || !(flags[0] || flags[1] || flags[2])) {
      const Answer long_cell =
          client.force(served.numbers, lengthened(flags), {});
      CHECK_THAT(open.energy,
                 Catch::Matchers::WithinAbs(long_cell.energy, 1e-9));
      checkClose(open.forces, long_cell.forces);
      if (product) {
        checkClose(client.product(served.numbers, kTight, flags),
                   client.product(served.numbers, lengthened(flags), {}));
        checkClose(client.hessian(served.numbers, kTight, flags),
                   client.hessian(served.numbers, lengthened(flags), {}));
      }
    }
    CHECK(std::abs(open.energy - repeated.energy) > 1e-7);

    // The row of an open axis is not read.
    Cell cleared = kTight;
    for (std::size_t row = 0; row < 3; ++row) {
      for (std::size_t k = 0; k < 3 && !flags[row]; ++k) {
        cleared[3 * row + k] = 0.0;
      }
    }
    CHECK(client.force(served.numbers, cleared, flags).energy == open.energy);
  }
}

// The served Buckingham pair is zero, so its images change nothing.
TEST_CASE("an open row is longer than the cutoff in use", "[openaxes]") {
  using Kind = rgpot::rpc::OpenAxisPolicy::Kind;
  const rgpot::BuckinghamPot pair(rgpot::BuckinghamConfig{.cutoff = 7.5});
  const auto policy = rgpot::rpc::openAxisPolicy(pair);
  CHECK(policy.kind == Kind::Widen);
  CHECK(policy.range == 7.5);
}

TEST_CASE("a flag list has no entry or three", "[potserv][openaxes]") {
  const std::string potential = GENERATE("LJ", "LJCluster", "CPMD");
  const rgpot::tests::PotservProcess server(potential);
  INFO(server.output());
  REQUIRE(server.running());
  Client client(server);
  const std::vector<int> argon(4, 18);
  for (const std::size_t count : {1u, 2u, 4u, 9u}) {
    CHECK_THAT(client.refusal(argon, std::vector<bool>(count, true)),
               ContainsSubstring("expected no flag or one for each"));
  }
}

TEST_CASE("a potential without images takes any flags", "[potserv][openaxes]") {
  const rgpot::tests::PotservProcess server("LJCluster");
  INFO(server.output());
  REQUIRE(server.running());
  Client client(server);
  CHECK(client.support() == Support::SUPPORTED);
  const std::vector<int> argon(4, 18);
  const double energy = client.force(argon, kTight, {}).energy;
  CHECK(client.force(argon, kTight, {false, false, false}).energy == energy);
  CHECK(client.force(argon, kTight, {true, true, false}).energy == energy);
}

TEST_CASE("no stress comes from a cell with an open row",
          "[potserv][openaxes]") {
  const rgpot::tests::PotservProcess server("LJ");
  INFO(server.output());
  REQUIRE(server.running());
  Client client(server);
  const std::vector<int> argon(4, 18);
  CHECK(client.refusal(argon, {true, true, true}, true).empty());
  CHECK_THAT(client.refusal(argon, {true, true, false}, true),
             ContainsSubstring("stress needs a system that repeats"));
}

TEST_CASE("the answer follows the potential of configure()",
          "[potserv][openaxes]") {
  const rgpot::tests::PotservProcess server("Composite");
  INFO(server.output());
  REQUIRE(server.running());
  Client client(server);
  const std::vector<int> argon(4, 18);

  const auto configure = [&](auto &&describe) {
    auto request = (*client).configureRequest();
    describe(request.initConfig().initComposite());
    const auto reply = request.send().wait(client.scope());
    INFO(reply.getMessage().cStr());
    REQUIRE(reply.getOk());
  };

  configure([](::CompositeParams::Builder sum) {
    auto terms = sum.initTerms(2);
    terms[0].setName("pair");
    terms[0].initPot().initBuiltin().setName("lj");
    terms[1].setName("core");
    terms[1].initPot().initBuiltin().setName("zbl");
  });
  CHECK(client.support() == Support::SUPPORTED);
  const double open = client.force(argon, kTight, {false, false, false}).energy;
  CHECK_THAT(
      open,
      Catch::Matchers::WithinAbs(
          client.force(argon, lengthened({false, false, false}), {}).energy,
          1e-9));

  // A term solved in the box holds the whole sum in it.
  configure([](::CompositeParams::Builder sum) {
    auto terms = sum.initTerms(2);
    terms[0].setName("dft");
    terms[0].initPot().initCpmd();
    terms[1].setName("dispersion");
    terms[1].initPot().initBuiltin().setName("d2");
  });
  CHECK(client.support() == Support::SIMULATION_BOX);

#ifdef RGPOT_HAS_DFTD4
  // The charges of a periodic D4 have no finite range.
  configure([](::CompositeParams::Builder sum) {
    auto terms = sum.initTerms(1);
    terms[0].setName("dispersion");
    auto builtin = terms[0].initPot().initBuiltin();
    builtin.setName("d4");
    builtin.initConfig().initD4().setPeriodic(true);
  });
  CHECK(client.support() == Support::UNSUPPORTED);
  CHECK_THAT(client.refusal({6, 8, 6, 8}, {false, false, false}),
             ContainsSubstring("cannot leave a box row open"));
#endif
}
