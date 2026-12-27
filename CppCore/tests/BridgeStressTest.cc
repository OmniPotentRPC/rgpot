// MIT License
// Copyright 2023--present rgpot developers
#include <algorithm>
#include <atomic>
#include <capnp/ez-rpc.h>
#include <catch2/catch_all.hpp>
#include <chrono>
#include <cstdint>
#include <future>
#include <limits>
#include <memory>
#include <random>
#include <string>
#include <thread>
#include <vector>

// Include the C-API header
#include "rgpot/abi/Compat.hpp"
#include "rgpot/rpc/Potentials.capnp.h"
#include "rgpot/rpc/pot_bridge.h"

// Helper to connect to a running server process
const std::string HOST = "127.0.0.1";
const int PORT = 12345;

// Helper to generate random double data
std::vector<double> gen_random_data(size_t size) {
  static std::mt19937 rng(42);
  std::uniform_real_distribution<double> dist(-10.0, 10.0);
  std::vector<double> data(size);
  for (auto &v : data)
    v = dist(rng);
  return data;
}

TEST_CASE("Bridge Lifecycle and Robustness", "[bridge][core]") {

  SECTION("Handle NULL gracefully") {
    // Passing actual NULL to init should return NULL
    PotClient *client = pot_client_init(nullptr, 9999);
    CHECK(client == nullptr);

    // Passing NULL to other functions should not crash
    pot_client_free(nullptr);

    double eng = 0;
    double f[3] = {0};
    int32_t atmnrs[1] = {1};
    double pos[3] = {0, 0, 0};
    double box[9] = {1, 0, 0, 0, 1, 0, 0, 0, 1};
    CHECK(pot_calculate(nullptr, 1, pos, atmnrs, box, &eng, f) != 0);
  }

  SECTION("Lazy Connection Failure") {
    // A syntactically valid host returns a handle (Lazy Connection).
    // A closed loopback port refuses at once. A name that does not
    // resolve waits on DNS and can outlast the test timeout.
    PotClient *client = pot_client_init("127.0.0.1", 1);
    REQUIRE(client != nullptr);

    // The connection failure should be caught during the first calculation
    double eng = 0;
    double f[3] = {0};
    int32_t atmnrs[1] = {1};
    double pos[3] = {0, 0, 0};
    double box[9] = {1, 0, 0, 0, 1, 0, 0, 0, 1};

    int32_t res = pot_calculate(client, 1, pos, atmnrs, box, &eng, f);
    CHECK(res != 0); // Should fail because host is unreachable

    pot_client_free(client);
  }

  SECTION("Connect and Disconnect repeatedly") {
    // This checks for memory leaks in the init/free cycle
    for (int i = 0; i < 100; ++i) {
      PotClient *client = pot_client_init(HOST.c_str(), PORT);
      if (client) {
        // Just to be sure it's valid
        CHECK(pot_get_last_error(client)[0] == '\0');
        pot_client_free(client);
      } else {
        // If the server isn't running, this acts as a 'connection refused' test
        // don't fail the test, but we stop the loop
        WARN("Server not running at " << HOST << ":" << PORT
                                      << " - skipping lifecycle stress");
        break;
      }
    }
  }
}

TEST_CASE("Bridge input guards", "[bridge][guards]") {
  // pot_client_init is lazy, so a handle for an address nobody listens on is
  // enough: every guard below fires before the first network operation.
  PotClient *client = pot_client_init("127.0.0.1", 1);
  REQUIRE(client != nullptr);

  double eng = 0;
  double forces[3] = {0};
  int32_t atmnrs[1] = {1};
  double pos[3] = {0, 0, 0};
  double box[9] = {1, 0, 0, 0, 1, 0, 0, 0, 1};

  SECTION("negative natoms is rejected") {
    CHECK(pot_calculate(client, -1, pos, atmnrs, box, &eng, forces) == -1);
    CHECK(std::string(pot_get_last_error(client)) ==
          "natoms must be non-negative");
    CHECK(pot_calculate(client, std::numeric_limits<int32_t>::min(), pos,
                        atmnrs, box, &eng, forces) == -1);
  }

  SECTION("each null argument is rejected") {
    const std::string expected =
        "pos, atmnrs, box, out_energy and out_forces must be non-null";
    CHECK(pot_calculate(client, 1, nullptr, atmnrs, box, &eng, forces) == -1);
    CHECK(std::string(pot_get_last_error(client)) == expected);
    CHECK(pot_calculate(client, 1, pos, nullptr, box, &eng, forces) == -1);
    CHECK(std::string(pot_get_last_error(client)) == expected);
    CHECK(pot_calculate(client, 1, pos, atmnrs, nullptr, &eng, forces) == -1);
    CHECK(std::string(pot_get_last_error(client)) == expected);
    CHECK(pot_calculate(client, 1, pos, atmnrs, box, nullptr, forces) == -1);
    CHECK(std::string(pot_get_last_error(client)) == expected);
    CHECK(pot_calculate(client, 1, pos, atmnrs, box, &eng, nullptr) == -1);
    CHECK(std::string(pot_get_last_error(client)) == expected);
  }

  SECTION("natoms whose coordinate count overflows int32 is rejected") {
    const int32_t limit = std::numeric_limits<int32_t>::max() / 3;
    CHECK(pot_calculate(client, limit + 1, pos, atmnrs, box, &eng, forces) ==
          -1);
    CHECK(std::string(pot_get_last_error(client)) == "natoms is too large");
    CHECK(pot_calculate(client, std::numeric_limits<int32_t>::max(), pos,
                        atmnrs, box, &eng, forces) == -1);
    CHECK(std::string(pot_get_last_error(client)) == "natoms is too large");
  }

  SECTION("a guard failure is cleared by the next call") {
    CHECK(pot_calculate(client, -1, pos, atmnrs, box, &eng, forces) == -1);
    CHECK(pot_calculate(client, 0, nullptr, nullptr, nullptr, nullptr,
                        nullptr) == -1);
    CHECK(std::string(pot_get_last_error(client)) !=
          "natoms must be non-negative");
  }

  pot_client_free(client);
}

namespace {

// Passes the capabilities handshake, then answers calculate as scripted.
class ScriptedServer final : public Potential::Server {
public:
  enum class Mode { Answer, Fail, ShortForces };
  explicit ScriptedServer(Mode mode) : mode_(mode) {}

  kj::Promise<void> getCapabilities(GetCapabilitiesContext context) override {
    auto caps = context.getResults().initCapabilities();
    auto ops = caps.initOperations(2);
    ops.set(0, ::Capabilities::Operation::ENERGY);
    ops.set(1, ::Capabilities::Operation::FORCES);
    rgpot::abi::fill_compatibility(caps);
    return kj::READY_NOW;
  }

  kj::Promise<void> calculate(CalculateContext context) override {
    if (mode_ == Mode::Fail) {
      return KJ_EXCEPTION(FAILED, "intentional server exception");
    }
    auto result = context.getResults().initResult();
    result.setEnergy(1.5);
    result.initForces(mode_ == Mode::Answer
                          ? context.getParams().getFip().getPos().size()
                          : 3);
    return kj::READY_NOW;
  }

private:
  Mode mode_;
};

// The server shares this thread's event loop with the bridge client, which
// drives it while it waits for the reply.
struct InProcessServer {
  explicit InProcessServer(ScriptedServer::Mode mode, unsigned at = 0)
      : server(kj::heap<ScriptedServer>(mode), "127.0.0.1", at),
        port(server.getPort().wait(server.getWaitScope())) {}
  capnp::EzRpcServer server;
  unsigned port;
};

// Counts the calculations and answers none of them.
class SilentServer final : public Potential::Server {
public:
  SilentServer(std::atomic<int> &calls, kj::Own<kj::PromiseFulfiller<void>> got)
      : calls_(calls), got_(kj::mv(got)) {}

  kj::Promise<void> getCapabilities(GetCapabilitiesContext context) override {
    auto caps = context.getResults().initCapabilities();
    auto ops = caps.initOperations(2);
    ops.set(0, ::Capabilities::Operation::ENERGY);
    ops.set(1, ::Capabilities::Operation::FORCES);
    rgpot::abi::fill_compatibility(caps);
    return kj::READY_NOW;
  }

  kj::Promise<void> calculate(CalculateContext) override {
    ++calls_;
    got_->fulfill();
    return kj::NEVER_DONE;
  }

private:
  std::atomic<int> &calls_;
  kj::Own<kj::PromiseFulfiller<void>> got_;
};

// Two hydrogen atoms in a box.
struct Dimer {
  int32_t calculate(PotClient *client) {
    return pot_calculate(client, 2, pos, atmnrs, box, &energy, forces);
  }
  int32_t atmnrs[2] = {1, 1};
  double pos[6] = {0.0, 0.0, 0.0, 0.74, 0.0, 0.0};
  double box[9] = {10, 0, 0, 0, 10, 0, 0, 0, 10};
  double energy = 0;
  double forces[6] = {0};
};

} // namespace

TEST_CASE("Bridge reports server-side failures as errors",
          "[bridge][guards]") {
  int32_t atmnrs[2] = {1, 1};
  double pos[6] = {0.0, 0.0, 0.0, 0.74, 0.0, 0.0};
  double box[9] = {10, 0, 0, 0, 10, 0, 0, 0, 10};
  double eng = 0;
  double forces[6] = {0};

  SECTION("a server exception during calculate is described, not unknown") {
    InProcessServer server(ScriptedServer::Mode::Fail);
    PotClient *client =
        pot_client_init("127.0.0.1", static_cast<int32_t>(server.port));
    REQUIRE(client != nullptr);
    CHECK(pot_calculate(client, 2, pos, atmnrs, box, &eng, forces) == -1);
    const std::string err = pot_get_last_error(client);
    CHECK_THAT(err,
               Catch::Matchers::ContainsSubstring("intentional server exception"));
    CHECK(err != "Unknown C++ exception");
    pot_client_free(client);
  }

  SECTION("a reply with the wrong force count is rejected") {
    InProcessServer server(ScriptedServer::Mode::ShortForces);
    PotClient *client =
        pot_client_init("127.0.0.1", static_cast<int32_t>(server.port));
    REQUIRE(client != nullptr);
    CHECK(pot_calculate(client, 2, pos, atmnrs, box, &eng, forces) == -2);
    CHECK(std::string(pot_get_last_error(client)) ==
          "Server returned force array of incorrect size");
    pot_client_free(client);
  }
}

TEST_CASE("A bridge client outlives the server it talks to",
          "[bridge][reconnect]") {
  using Catch::Matchers::ContainsSubstring;
  Dimer dimer;

  SECTION("the server restarts between two calculations") {
    auto server =
        std::make_unique<InProcessServer>(ScriptedServer::Mode::Answer);
    const unsigned port = server->port;
    PotClient *client = pot_client_init("127.0.0.1", static_cast<int32_t>(port));
    REQUIRE(client != nullptr);
    CHECK(dimer.calculate(client) == 0);

    server.reset();
    CHECK(dimer.calculate(client) != 0);
    CHECK_THAT(pot_get_last_error(client), !Catch::Matchers::Equals(""));

    server = std::make_unique<InProcessServer>(ScriptedServer::Mode::Answer,
                                               port);
    CHECK(dimer.calculate(client) == 0);
    server.reset();
    server = std::make_unique<InProcessServer>(ScriptedServer::Mode::Answer,
                                               port);
    dimer.energy = 0;
    CHECK(dimer.calculate(client) == 0);
    INFO(pot_get_last_error(client));
    CHECK(dimer.energy == 1.5);
    pot_client_free(client);
  }

  SECTION("the server restarts between two batches") {
    auto server =
        std::make_unique<InProcessServer>(ScriptedServer::Mode::Answer);
    const unsigned port = server->port;
    PotClient *client = pot_client_init("127.0.0.1", static_cast<int32_t>(port));
    REQUIRE(client != nullptr);
    const int32_t natoms = 2;
    for (int round = 0; round < 3; ++round) {
      dimer.energy = 0;
      CHECK(pot_calculate_batch(client, 1, &natoms, dimer.pos, dimer.atmnrs,
                                dimer.box, &dimer.energy, dimer.forces) == 0);
      INFO(pot_get_last_error(client));
      CHECK(dimer.energy == 1.5);
      server.reset();
      server = std::make_unique<InProcessServer>(ScriptedServer::Mode::Answer,
                                                 port);
    }
    pot_client_free(client);
  }

  SECTION("the server ends during a calculation, which is not repeated") {
    std::atomic<int> calls{0};
    std::promise<unsigned> listening;
    std::thread host([&] {
      auto got = kj::newPromiseAndFulfiller<void>();
      capnp::EzRpcServer server(
          kj::heap<SilentServer>(calls, kj::mv(got.fulfiller)), "127.0.0.1", 0);
      listening.set_value(server.getPort().wait(server.getWaitScope()));
      got.promise.wait(server.getWaitScope());
      std::this_thread::sleep_for(std::chrono::milliseconds(100));
    });
    PotClient *client = pot_client_init(
        "127.0.0.1", static_cast<int32_t>(listening.get_future().get()));
    REQUIRE(client != nullptr);
    CHECK(dimer.calculate(client) == -1);
    host.join();
    CHECK_THAT(pot_get_last_error(client), ContainsSubstring("connection to"));
    CHECK(calls == 1);
    pot_client_free(client);
  }

  SECTION("a second thread is refused with a message") {
    InProcessServer server(ScriptedServer::Mode::Answer);
    PotClient *client =
        pot_client_init("127.0.0.1", static_cast<int32_t>(server.port));
    REQUIRE(client != nullptr);
    CHECK(dimer.calculate(client) == 0);
    int32_t status = 0;
    std::thread([&] { status = Dimer{}.calculate(client); }).join();
    CHECK(status == -1);
    CHECK_THAT(pot_get_last_error(client),
               ContainsSubstring("one client per thread"));
    CHECK(dimer.calculate(client) == 0);
    pot_client_free(client);
  }
}

namespace {

// Harmonic wells at the origin: E = sum x^2 / 2, F = -x and H v = v. A system
// that starts with atomic number 99 fails. Counts the requests that wait.
class HarmonicServer final : public Potential::Server {
public:
  struct Seen {
    int requests = 0;
    int waiting = 0;
    int most_waiting = 0;
  };
  HarmonicServer(Seen &seen, bool hvp) : seen_(seen), hvp_(hvp) {}

  kj::Promise<void> getCapabilities(GetCapabilitiesContext context) override {
    auto caps = context.getResults().initCapabilities();
    auto ops = caps.initOperations(hvp_ ? 3 : 2);
    ops.set(0, ::Capabilities::Operation::ENERGY);
    ops.set(1, ::Capabilities::Operation::FORCES);
    if (hvp_)
      ops.set(2, ::Capabilities::Operation::HESSIAN_VECTOR);
    rgpot::abi::fill_compatibility(caps);
    return kj::READY_NOW;
  }

  kj::Promise<void> calculate(CalculateContext context) override {
    return later([context]() mutable {
      const auto fip = context.getParams().getFip();
      KJ_REQUIRE(fip.getAtmnrs().size() == 0 || fip.getAtmnrs()[0] != 99,
                 "no such element");
      const auto pos = fip.getPos();
      auto result = context.getResults().initResult();
      // Systems of three atoms get a message, as from an engine.
      if (pos.size() == 9)
        result.setEngineMessage("onec: first\ntwoc: second");
      auto forces = result.initForces(pos.size());
      double energy = 0.5 * fip.getBox()[0];
      for (unsigned i = 0; i < pos.size(); ++i) {
        energy += 0.5 * pos[i] * pos[i];
        forces.set(i, -pos[i]);
      }
      result.setEnergy(energy);
    });
  }

  kj::Promise<void> calculateHvp(CalculateHvpContext context) override {
    return later([context]() mutable {
      context.getResults().setProduct(context.getParams().getDirection());
    });
  }

private:
  // Answers after the requests that arrived with this one.
  template <typename Answer> kj::Promise<void> later(Answer answer) {
    ++seen_.requests;
    seen_.most_waiting = std::max(seen_.most_waiting, ++seen_.waiting);
    return kj::evalLast([this, answer]() mutable {
      --seen_.waiting;
      answer();
    });
  }

  Seen &seen_;
  bool hvp_;
};

// Systems of 0 to 4 atoms, one after the other.
struct Systems {
  explicit Systems(int32_t count) {
    for (int32_t system = 0; system < count; ++system) {
      natoms.push_back(system % 5);
      for (int32_t atom = 0; atom < natoms.back(); ++atom) {
        atmnrs.push_back(1 + atom);
        for (int axis = 0; axis < 3; ++axis) {
          pos.push_back(0.1 * system + 0.7 * atom - 0.3 * axis);
          directions.push_back(1.0 / (1 + system + atom + axis));
        }
      }
      for (int i = 0; i < 9; ++i)
        box.push_back(i % 4 == 0 ? 10.0 + system : 0.0);
    }
    energies.assign(natoms.size(), -1.0);
    forces.assign(pos.size(), -1.0);
  }
  int32_t count() const { return static_cast<int32_t>(natoms.size()); }
  int32_t calculate(PotClient *client) {
    return pot_calculate_batch(client, count(), natoms.data(), pos.data(),
                               atmnrs.data(), box.data(), energies.data(),
                               forces.data());
  }
  int32_t hvp(PotClient *client) {
    return pot_calculate_hvp_batch(client, count(), natoms.data(), pos.data(),
                                   atmnrs.data(), box.data(),
                                   directions.data(), forces.data());
  }
  std::vector<int32_t> natoms, atmnrs;
  std::vector<double> pos, box, directions, energies, forces;
};

struct HarmonicBridge {
  explicit HarmonicBridge(bool hvp = true)
      : server(kj::heap<HarmonicServer>(seen, hvp), "127.0.0.1", 0),
        client(pot_client_init(
            "127.0.0.1", static_cast<int32_t>(
                             server.getPort().wait(server.getWaitScope())))) {}
  ~HarmonicBridge() { pot_client_free(client); }
  std::string error() const { return pot_get_last_error(client); }
  HarmonicServer::Seen seen;
  capnp::EzRpcServer server;
  PotClient *client;
};

} // namespace

TEST_CASE("A bridge batch gives the results of single calls",
          "[bridge][batch]") {
  HarmonicBridge bridge;
  Systems systems(200);
  REQUIRE(systems.calculate(bridge.client) == 0);
  CHECK(bridge.seen.requests == systems.count());
  CHECK(bridge.seen.most_waiting > 1);
  CHECK(bridge.seen.most_waiting <= 64);
  std::size_t first = 0;
  for (int32_t i = 0; i < systems.count(); ++i) {
    const auto atoms = static_cast<std::size_t>(systems.natoms[i]);
    double energy = 0;
    std::vector<double> forces(3 * atoms + 1);
    REQUIRE(pot_calculate(bridge.client, systems.natoms[i],
                          systems.pos.data() + 3 * first,
                          systems.atmnrs.data() + first,
                          systems.box.data() + 9 * i, &energy,
                          forces.data()) == 0);
    forces.pop_back();
    CHECK(systems.energies[i] == energy);
    CHECK(std::equal(forces.begin(), forces.end(),
                     systems.forces.begin() + 3 * first));
    first += atoms;
  }

  REQUIRE(systems.hvp(bridge.client) == 0);
  CHECK(systems.forces == systems.directions);
}

TEST_CASE("A bridge batch keeps the engine's message of each system",
          "[bridge][batch]") {
  HarmonicBridge bridge;
  const auto message = [&](int32_t system) {
    return std::string(pot_get_engine_message(bridge.client, system));
  };
  Systems systems(10);
  REQUIRE(systems.calculate(bridge.client) == 0);
  for (int32_t i = 0; i < systems.count(); ++i)
    CHECK(message(i) ==
          (systems.natoms[i] == 3 ? "onec: first\ntwoc: second" : ""));
  CHECK(message(-1).empty());
  CHECK(message(systems.count()).empty());
  CHECK(std::string(pot_get_engine_message(nullptr, 0)).empty());

  // A message belongs to the last calculation, whatever that returned.
  REQUIRE(systems.calculate(bridge.client) == 0);
  REQUIRE(systems.hvp(bridge.client) == 0);
  CHECK(message(3).empty());
  REQUIRE(systems.calculate(bridge.client) == 0);
  systems.natoms[7] = -1;
  REQUIRE(systems.calculate(bridge.client) != 0);
  CHECK(message(3).empty());
}

TEST_CASE("A bridge batch names the geometry that fails", "[bridge][batch]") {
  using Catch::Matchers::ContainsSubstring;
  using Catch::Matchers::StartsWith;
  HarmonicBridge bridge;
  Systems systems(100);
  const std::vector<double> untouched = systems.forces;

  SECTION("in the server") {
    std::size_t first = 0;
    for (int i = 0; i < 73; ++i)
      first += static_cast<std::size_t>(systems.natoms[i]);
    systems.atmnrs[first] = 99;
    CHECK(systems.calculate(bridge.client) == -1);
    CHECK_THAT(bridge.error(), StartsWith("geometry 73: "));
    CHECK_THAT(bridge.error(), ContainsSubstring("no such element"));
    systems.atmnrs[first] = 1;
    CHECK(systems.forces == untouched);
    CHECK(systems.calculate(bridge.client) == 0);
  }

  SECTION("before anything is sent") {
    systems.natoms[7] = -1;
    CHECK(systems.calculate(bridge.client) == -1);
    CHECK(bridge.error() == "geometry 7: natoms must be non-negative");
    CHECK(bridge.seen.requests == 0);
    CHECK(systems.forces == untouched);
  }
}

TEST_CASE("A bridge batch checks its arguments", "[bridge][batch]") {
  PotClient *client = pot_client_init("127.0.0.1", 1);
  REQUIRE(client != nullptr);
  Systems systems(2);
  CHECK(pot_calculate_batch(client, 0, nullptr, nullptr, nullptr, nullptr,
                            nullptr, nullptr) == 0);
  CHECK(pot_calculate_hvp_batch(client, 0, nullptr, nullptr, nullptr, nullptr,
                                nullptr, nullptr) == 0);
  CHECK(pot_calculate_batch(client, -1, nullptr, nullptr, nullptr, nullptr,
                            nullptr, nullptr) == -1);
  CHECK(std::string(pot_get_last_error(client)) ==
        "nsystems must be non-negative");
  CHECK(pot_calculate_batch(client, 2, systems.natoms.data(), nullptr,
                            systems.atmnrs.data(), systems.box.data(),
                            systems.energies.data(),
                            systems.forces.data()) == -1);
  CHECK(pot_calculate_hvp_batch(client, 2, systems.natoms.data(),
                                systems.pos.data(), systems.atmnrs.data(),
                                systems.box.data(), nullptr,
                                systems.forces.data()) == -1);
  CHECK(pot_calculate_batch(nullptr, 0, nullptr, nullptr, nullptr, nullptr,
                            nullptr, nullptr) == -1);
  pot_client_free(client);
}

TEST_CASE("A bridge product needs a server that has them", "[bridge][batch]") {
  HarmonicBridge bridge(false);
  Systems systems(3);
  CHECK(systems.calculate(bridge.client) == 0);
  CHECK(systems.hvp(bridge.client) == -3);
  CHECK_THAT(bridge.error(),
             Catch::Matchers::ContainsSubstring("operation is not served"));
  CHECK(bridge.seen.requests == systems.count());
}

TEST_CASE("Bridge Calculation Stress", "[bridge][perf]") {
  PotClient *client = pot_client_init(HOST.c_str(), PORT);
  if (!client) {
    SKIP("Server not available at " << HOST << ":" << PORT);
  }

  // Setup Dummy Data (H2 molecule-ish)
  int32_t natoms = 2;
  std::vector<int32_t> atmnrs = {1, 1};
  std::vector<double> pos = {0.0, 0.0, 0.0, 0.74, 0.0, 0.0};
  std::vector<double> box = {10, 0, 0, 0, 10, 0, 0, 0, 10};
  std::vector<double> forces(natoms * 3);
  double energy = 0;

  // pot_client_init is lazy: connection only opens on first calculate.
  // Without potserv (packaging/unit CI), skip rather than hard-fail.
  {
    int probe = pot_calculate(client, natoms, pos.data(), atmnrs.data(),
                              box.data(), &energy, forces.data());
    if (probe != 0) {
      std::string err = pot_get_last_error(client);
      pot_client_free(client);
      SKIP("potserv not reachable at " << HOST << ":" << PORT << ": " << err);
    }
  }

  SECTION("Sequential Load (1000 calls)") {
    for (int i = 0; i < 1000; ++i) {
      int res = pot_calculate(client, natoms, pos.data(), atmnrs.data(),
                              box.data(), &energy, forces.data());
      if (res != 0) {
        FAIL("RPC Failed: " << pot_get_last_error(client));
      }
    }
  }

  SECTION("Payload Size Stress (10k atoms)") {
    int32_t big_N = 10000;
    std::vector<int32_t> big_atmnrs(big_N, 1);
    auto big_pos = gen_random_data(big_N * 3);
    std::vector<double> big_forces(big_N * 3);

    int res = pot_calculate(client, big_N, big_pos.data(), big_atmnrs.data(),
                            box.data(), &energy, big_forces.data());

    CHECK(res == 0);
    if (res != 0) {
      UNSCOPED_INFO("Error: " << pot_get_last_error(client));
    }
  }

  pot_client_free(client);
}

TEST_CASE("Bridge Concurrency", "[bridge][threaded]") {
  // Spin up 4 threads, each with its OWN client (recommended usage)
  // Sharing one client across threads requires locking inside the bridge
  // or relying on Cap'n Proto thread-safety which is complex.

  std::atomic<int> success_count{0};
  const int NUM_THREADS = 4;
  const int CALLS_PER_THREAD = 250;

  auto worker = [&]() {
    PotClient *t_client = pot_client_init(HOST.c_str(), PORT);
    if (!t_client)
      return;

    int32_t natoms = 2;
    std::vector<int32_t> atmnrs = {1, 1};
    std::vector<double> pos = {0.0, 0.0, 0.0, 0.74, 0.0, 0.0};
    std::vector<double> box = {10, 0, 0, 0, 10, 0, 0, 0, 10};
    std::vector<double> forces(natoms * 3);
    double energy = 0;

    for (int i = 0; i < CALLS_PER_THREAD; ++i) {
      if (pot_calculate(t_client, natoms, pos.data(), atmnrs.data(), box.data(),
                        &energy, forces.data()) == 0) {
        success_count++;
      }
    }
    pot_client_free(t_client);
  };

  std::vector<std::thread> threads;
  for (int i = 0; i < NUM_THREADS; ++i)
    threads.emplace_back(worker);
  for (auto &t : threads)
    t.join();

  // If server is up, expect all calls to succeed
  // If server is down, count is 0, which is also a valid state for the test
  // code (don't crash) but ideally we want to see successes.
  if (success_count > 0) {
    CHECK(success_count == NUM_THREADS * CALLS_PER_THREAD);
  } else {
    WARN("Concurrency test skipped (server likely down)");
  }
}
