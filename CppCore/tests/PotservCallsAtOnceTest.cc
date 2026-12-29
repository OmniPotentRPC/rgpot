// MIT License
// Copyright 2023--present rgpot developers
//
// Several clients of one potserv at the same time, against a potserv that
// computes one call at a time, and the parts that CallsAtOnce.hpp gives it.

#include <array>
#include <atomic>
#include <barrier>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdlib>
#include <exception>
#include <functional>
#include <memory>
#include <mutex>
#include <random>
#include <set>
#include <stdexcept>
#include <string>
#include <thread>
#include <utility>
#include <vector>

#include <capnp/ez-rpc.h>
#include <capnp/message.h>
#include <catch2/catch_all.hpp>
#include <kj/debug.h>
#include <kj/exception.h>

#include "potserv_process.hpp"
#include "rgpot/rpc/CallsAtOnce.hpp"
#include "rgpot/rpc/ListenOnLocalhost.hpp"
#include "rgpot/rpc/Potentials.capnp.h"

using Catch::Matchers::ContainsSubstring;
using rgpot::tests::PotservProcess;

namespace {

constexpr std::size_t kClients = 6;
constexpr std::size_t kSteps = 6;

struct System {
  std::vector<double> x;
  std::vector<int> z;
  std::array<double, 9> cell{};
};

/// The numbers of a reply, or the reason there are none.
struct Answer {
  std::vector<double> numbers;
  std::string refusal;
  bool operator==(const Answer &) const = default;
};

using Configure = std::function<void(::PotentialConfig::Builder)>;

struct Backend {
  std::string name;
  std::vector<int> species;
  double spacing = 0.0; ///< Of a cubic lattice, or 0 for a model surface.
  std::size_t atoms = 0; ///< Of a model surface.
  bool in_every_build = true;
  bool far_reaching = false; ///< Sums images so far away that it is slow.
  Configure configure = nullptr;
};

void addTerm(::CompositeTerm::Builder term, const char *name, double weight) {
  term.setName(name);
  term.setWeight(weight);
  term.initPot().initBuiltin().setName(name);
}

const std::vector<Backend> kBackends = {
    {"LJ", {18}, 3.8},
    {"LJCluster", {18}, 3.8},
    {"Morse", {78}, 2.9},
    {"SWSi", {14}, 2.6},
    {"ZBL", {14, 6}, 1.8},
    {"Buckingham", {18}, 3.6},
    {"D2", {6, 1, 8}, 2.4, 0, true, true},
    {"D2Cpmd", {6, 1, 8}, 2.4, 0, true, true},
    {"D3", {6, 1, 8}, 2.4, 0, false, true},
    {"D4", {6, 1, 8}, 2.4, 0, false, true},
    {"CuH2", {29}, 2.6, 0, false},
    {"EAMAl", {13}, 2.9, 0, false},
    {"Eckart", {1}, 0.0, 1},
    {"MullerBrown", {1}, 0.0, 1},
    {"ModifiedMullerBrown", {1}, 0.0, 1},
    {"LEPS-HH2", {1}, 0.0, 3},
    {"LEPS-HCl2", {17}, 0.0, 3},
    {"LEPS-FH2", {9}, 0.0, 3},
    {"DoubleWell", {1}, 0.0, 1},
    {"CoupledProtonWell", {1}, 0.0, 1},
    {"Morse", {78}, 2.9, 0, true, false,
     [](::PotentialConfig::Builder config) {
       auto morse = config.initMorse();
       morse.setDe(0.5);
       morse.setA(1.4);
       morse.setRe(2.7);
       morse.setCutoff(6.0);
     }},
    {"Composite", {18}, 3.4, 0, true, true,
     [](::PotentialConfig::Builder config) {
       auto terms = config.initComposite().initTerms(3);
       addTerm(terms[0], "LJ", 1.0);
       addTerm(terms[1], "ZBL", 0.5);
       addTerm(terms[2], "D2", -0.25);
     }},
};

/// The system of @p client at @p step: every client has a size and a cell of
/// its own, and moves its atoms from step to step.
System systemOf(const Backend &backend, std::size_t client, std::size_t step) {
  std::mt19937 bits(static_cast<unsigned>(1000 * client + step));
  const auto unit = [&] { return bits() / 4294967296.0 - 0.5; };
  System out;
  if (backend.atoms != 0) {
    for (std::size_t i = 0; i < backend.atoms; ++i) {
      for (std::size_t axis = 0; axis < 3; ++axis) {
        out.x.push_back((axis == 0 ? 0.9 * static_cast<double>(i) : 0.0) +
                        0.4 * unit() + 0.05 * static_cast<double>(client));
      }
      out.z.push_back(backend.species.front());
    }
    out.cell = {20.0, 0.0, 0.0, 0.0, 20.0, 0.0, 0.0, 0.0, 20.0};
    return out;
  }
  const std::size_t edge = backend.far_reaching ? 1 : 4;
  const double vacuum = backend.far_reaching ? 15.0 : 0.0;
  const std::array<std::size_t, 3> cells{edge + client % 3, edge + 1,
                                         edge + client / 3};
  const double spacing =
      backend.spacing * (1.0 + 0.01 * static_cast<double>(client));
  for (std::size_t i = 0; i < cells[0]; ++i) {
    for (std::size_t j = 0; j < cells[1]; ++j) {
      for (std::size_t k = 0; k < cells[2]; ++k) {
        for (const std::size_t at : {i, j, k}) {
          out.x.push_back(spacing * (static_cast<double>(at) + 0.08 * unit()));
        }
        out.z.push_back(
            backend.species[(i + j + k + client) % backend.species.size()]);
      }
    }
  }
  if (backend.name == "CuH2") {
    out.z[out.z.size() - 2] = out.z.back() = 1;
  }
  for (std::size_t axis = 0; axis < 3; ++axis) {
    out.cell[4 * axis] = spacing * static_cast<double>(cells[axis]) + vacuum;
  }
  return out;
}

void fill(::ForceInput::Builder in, const System &system) {
  in.setPos(kj::arrayPtr(system.x.data(), system.x.size()));
  in.setAtmnrs(kj::arrayPtr(system.z.data(), system.z.size()));
  in.setBox(kj::arrayPtr(system.cell.data(), system.cell.size()));
}

template <class Ask> Answer answerOf(Ask ask) {
  Answer out;
  try {
    ask(out.numbers);
  } catch (const kj::Exception &error) {
    out.refusal = error.getDescription().cStr();
  }
  return out;
}

/// One connection to a server.
class Client {
public:
  explicit Client(int port)
      : m_client("localhost", static_cast<unsigned>(port)),
        m_pot(m_client.getMain<::Potential>()) {}

  void configure(const Configure &with) {
    auto request = m_pot.configureRequest();
    with(request.initConfig());
    const auto reply = request.send().wait(m_client.getWaitScope());
    if (!reply.getOk()) {
      throw std::runtime_error(reply.getMessage().cStr());
    }
  }

  Answer forces(const System &system) {
    return answerOf([&](std::vector<double> &out) {
      auto request = m_pot.calculateRequest();
      fill(request.initFip(), system);
      const auto reply = request.send().wait(m_client.getWaitScope());
      out.push_back(reply.getResult().getEnergy());
      for (const double force : reply.getResult().getForces()) {
        out.push_back(force);
      }
    });
  }

  Answer stress(const System &system) {
    return answerOf([&](std::vector<double> &out) {
      auto request = m_pot.calculateStressRequest();
      fill(request.initFip(), system);
      const auto reply = request.send().wait(m_client.getWaitScope());
      for (const double value : reply.getResult().getStress()) {
        out.push_back(value);
      }
    });
  }

  Answer product(const System &system) {
    return answerOf([&](std::vector<double> &out) {
      auto request = m_pot.calculateHvpRequest();
      fill(request.initFip(), system);
      auto direction =
          request.initDirection(static_cast<unsigned>(system.x.size()));
      for (unsigned i = 0; i < direction.size(); ++i) {
        direction.set(i, i % 3 == 0 ? 1.0 : -0.5);
      }
      const auto reply = request.send().wait(m_client.getWaitScope());
      for (const double value : reply.getProduct()) {
        out.push_back(value);
      }
    });
  }

  /// Every kind of call, the slow one at the first step only.
  std::array<Answer, 3> all(const System &system, std::size_t step) {
    return {forces(system), stress(system),
            step == 0 ? product(system) : Answer{}};
  }

private:
  capnp::EzRpcClient m_client;
  ::Potential::Client m_pot;
};

/// Runs @p work(i) on @p count threads and throws what one of them threw.
void together(std::size_t count, const std::function<void(std::size_t)> &work) {
  std::mutex mutex;
  std::exception_ptr failure;
  std::vector<std::thread> threads;
  for (std::size_t i = 0; i < count; ++i) {
    threads.emplace_back([&, i] {
      try {
        work(i);
      } catch (...) {
        const std::lock_guard lock(mutex);
        failure = std::current_exception();
      }
    });
  }
  for (auto &thread : threads) {
    thread.join();
  }
  if (failure) {
    std::rethrow_exception(failure);
  }
}

using Answers = std::vector<std::array<Answer, 3>>;

/// What a potserv that computes one call at a time says to the calls of every
/// client, in an order that no client of its own would send.
Answers oneAtATime(const Backend &backend, std::size_t clients) {
  const PotservProcess server(backend.name, {"--jobs", "1"});
  INFO(server.output());
  REQUIRE(server.running());
  CHECK_THAT(server.output(), !ContainsSubstring("calls at once"));
  Client client(server.port());
  if (backend.configure) {
    client.configure(backend.configure);
  }
  Answers out(clients * kSteps);
  for (std::size_t step = 0; step < kSteps; ++step) {
    for (std::size_t i = 0; i < clients; ++i) {
      out[i * kSteps + step] = client.all(systemOf(backend, i, step), step);
    }
  }
  return out;
}

/// An instance for the pool, which takes the scale of a Morse arm.
struct Scaled {
  double scale = 1.0;
  bool serial = false;

  void applyConfig(::PotentialConfig::Reader config,
                   ::Potential::ConfigureResults::Builder results) {
    results.setOk(config.isMorse() && config.getMorse().getDe() > 0.0);
    if (results.getOk()) {
      scale = config.getMorse().getDe();
      serial = config.getMorse().getA() > 100.0;
    }
  }
  [[nodiscard]] bool processSerial() const { return serial; }
};

/// A pool and its home thread, which ends with the object.
class Pool {
public:
  explicit Pool(std::size_t at_once)
      : m_pool(
            std::make_unique<Scaled>(),
            [this] {
              ++made;
              return std::make_unique<Scaled>();
            },
            at_once, m_home),
        m_thread([this] {
          try {
            m_home.serve();
          } catch (const kj::Exception &) {
          }
        }) {}
  ~Pool() {
    m_home.fail(KJ_EXCEPTION(FAILED, "over"));
    m_thread.join();
  }
  Pool(const Pool &) = delete;
  Pool &operator=(const Pool &) = delete;

  bool configure(double scale, bool serial) {
    capnp::MallocMessageBuilder question, answer;
    auto morse = question.initRoot<::PotentialConfig>().initMorse();
    morse.setDe(scale);
    morse.setA(serial ? 1000.0 : 1.0);
    auto results = answer.initRoot<::Potential::ConfigureResults>();
    m_pool.configure(question.getRoot<::PotentialConfig>().asReader(),
                     results);
    return results.getOk();
  }

  rgpot::rpc::InstancePool<Scaled> &operator*() { return m_pool; }
  [[nodiscard]] std::thread::id home() const { return m_thread.get_id(); }

  std::atomic<int> made{0};

private:
  rgpot::rpc::HomeThread m_home;
  rgpot::rpc::InstancePool<Scaled> m_pool;
  std::thread m_thread;
};

} // namespace

TEST_CASE("clients that call together get the answers of a serial server",
          "[potserv]") {
  const Backend backend = GENERATE(from_range(kBackends));
  INFO(backend.name);
  // The D3 and D4 libraries add up in the order their OpenMP threads end, so
  // two serial answers differ by round-off with more than one.
  ::setenv("OMP_NUM_THREADS", "1", 1);
  // Two calls at once make clients wait and share instances.
  const std::string jobs = GENERATE("8", "2");
  INFO("at most " << jobs << " at once");
  const PotservProcess server(backend.name, {"--jobs", jobs});
  INFO(server.output());
  if (!backend.in_every_build && server.exitStatus() == 1) {
    return;
  }
  REQUIRE(server.running());
  REQUIRE_THAT(server.output(), ContainsSubstring("Computing at most " + jobs +
                                                  " calls at once."));
  const Answers want = oneAtATime(backend, kClients);
  for (const auto &[forces, stress, product] : want) {
    INFO(forces.refusal);
    REQUIRE(forces.refusal.empty());
    REQUIRE(forces.numbers.size() > 3);
    REQUIRE(std::isfinite(forces.numbers.front()));
  }

  if (backend.configure) {
    Client(server.port()).configure(backend.configure);
  }
  Answers got(want.size());
  together(kClients, [&](std::size_t i) {
    std::unique_ptr<Client> client;
    for (std::size_t step = 0; step < kSteps; ++step) {
      // The last client connects for every step, as the C client does.
      if (!client || i + 1 == kClients) {
        client.reset();
        client = std::make_unique<Client>(server.port());
      }
      got[i * kSteps + step] = client->all(systemOf(backend, i, step), step);
    }
  });
  for (std::size_t i = 0; i < want.size(); ++i) {
    INFO("client " << i / kSteps << ", step " << i % kSteps);
    CHECK(got[i] == want[i]);
  }
}

TEST_CASE("a configuration reaches every client between two calls",
          "[potserv]") {
  const Backend &morse = kBackends[2];
  REQUIRE(morse.name == "Morse");
  const auto deep = [](double depth) {
    return [depth](::PotentialConfig::Builder config) {
      config.initMorse().setDe(depth);
    };
  };
  const std::vector<double> depths{0.25, 0.5, 1.0};
  std::vector<std::vector<Answer>> allowed(kClients);
  {
    const PotservProcess serial("Morse", {"--jobs", "1"});
    REQUIRE(serial.running());
    Client client(serial.port());
    for (const double depth : depths) {
      client.configure(deep(depth));
      for (std::size_t i = 0; i < kClients; ++i) {
        allowed[i].push_back(client.forces(systemOf(morse, i, 0)));
      }
    }
  }
  const PotservProcess server("Morse", {"--jobs", "4"});
  REQUIRE(server.running());
  Client other(server.port());
  other.configure(deep(depths[0]));

  std::atomic<bool> over{false};
  std::atomic<int> wrong{0};
  std::thread calls([&] {
    together(kClients, [&](std::size_t i) {
      Client client(server.port());
      const System system = systemOf(morse, i, 0);
      while (!over) {
        const Answer got = client.forces(system);
        wrong += got != allowed[i][0] && got != allowed[i][1] &&
                 got != allowed[i][2];
      }
    });
  });
  std::atomic<int> late{0};
  for (int round = 0; round < 60; ++round) {
    const std::size_t next = static_cast<std::size_t>(round) % depths.size();
    other.configure(deep(depths[next]));
    // A call that starts after the reply sees the new configuration.
    late += other.forces(systemOf(morse, 0, 0)) != allowed[0][next];
  }
  over = true;
  calls.join();
  CHECK(wrong == 0);
  CHECK(late == 0);

  // Every instance, whichever client gets it.
  together(kClients, [&](std::size_t i) {
    Client client(server.port());
    late += client.forces(systemOf(morse, i, 0)) != allowed[i].back();
  });
  CHECK(late == 0);
}

TEST_CASE("a backend that keeps its last answer computes one call at a time",
          "[potserv]") {
  // GPR and QMCPACK need no library to start.
  const std::string backend = GENERATE("GPR", "QMCPACK", "NWChem", "CPMD");
  const PotservProcess server(backend, {"--jobs", "8"});
  INFO(server.output());
  REQUIRE(server.running());
  CHECK_THAT(server.output(), !ContainsSubstring("calls at once"));
}

TEST_CASE("potserv refuses a --jobs it cannot use", "[potserv]") {
  const std::vector<std::string> options =
      GENERATE(std::vector<std::string>{"--jobs"},
               std::vector<std::string>{"--jobs", "0"},
               std::vector<std::string>{"--jobs", "-1"},
               std::vector<std::string>{"--jobs", "2x"},
               std::vector<std::string>{"2"});
  const PotservProcess server("LJ", options);
  CHECK_FALSE(server.running());
  CHECK(server.exitStatus() == 1);
  CHECK_THAT(server.output(), ContainsSubstring("--jobs"));
}

TEST_CASE("potserv reports distinct bound ports for live servers", "[potserv]") {
  const PotservProcess serial("LJ", {"--jobs", "1"});
  INFO(serial.output());
  REQUIRE(serial.running());
  const PotservProcess parallel("LJ", {"--jobs", "2"});
  INFO(parallel.output());
  REQUIRE(parallel.running());
  CHECK(serial.port() != parallel.port());
}

TEST_CASE("potserv answers on every address of localhost at its port",
          "[potserv]") {
  const std::string jobs = GENERATE("1", "2");
  CAPTURE(jobs);
  const PotservProcess server("LJ", {"--jobs", jobs});
  INFO(server.output());
  REQUIRE(server.running());
  addrinfo hints{};
  hints.ai_socktype = SOCK_STREAM;
  addrinfo *found = nullptr;
  REQUIRE(::getaddrinfo("localhost", std::to_string(server.port()).c_str(),
                        &hints, &found) == 0);
  for (const addrinfo *at = found; at != nullptr; at = at->ai_next) {
    const int fd = ::socket(at->ai_family, at->ai_socktype, at->ai_protocol);
    const bool connected =
        fd >= 0 && ::connect(fd, at->ai_addr, at->ai_addrlen) == 0;
    const int error = errno;
    if (fd >= 0) {
      ::close(fd);
    }
    // Without IPv6 the name can still have the address.
    CAPTURE(at->ai_family, error);
    CHECK((connected || fd < 0 || error == EADDRNOTAVAIL));
  }
  ::freeaddrinfo(found);
}

TEST_CASE("an address that cannot be bound does not stop the others",
          "[potserv]") {
  auto io = kj::setupAsyncIo();
  kj::Network &network = io.provider->getNetwork();
  // 192.0.2.1 is reserved for documentation, so no machine has it.
  auto some = rgpot::rpc::listenOnEvery(network, io.waitScope,
                                              {"192.0.2.1", "127.0.0.1"}, 0);
  CHECK(some->getPort() != 0);
  CHECK_THROWS_WITH(
      rgpot::rpc::listenOnEvery(network, io.waitScope, {"192.0.2.1"}, 0),
      ContainsSubstring("no address of this machine"));
}

TEST_CASE("the search for a common port ends", "[potserv]") {
  auto io = kj::setupAsyncIo();
  // The second socket never gets the port that the first one holds.
  CHECK_THROWS_WITH(
      rgpot::rpc::listenOnEvery(io.provider->getNetwork(), io.waitScope,
                                {"127.0.0.1", "127.0.0.1"}, 0),
      ContainsSubstring("no port is free on every address") &&
          ContainsSubstring("in use"));
}

TEST_CASE("potserv exits when its port is taken", "[potserv]") {
  const std::string jobs = GENERATE("1", "2");
  CAPTURE(jobs);
  const PotservProcess first("LJ", {"--jobs", jobs});
  REQUIRE(first.running());
  const PotservProcess second("LJ", {"--jobs", jobs}, first.port());
  CHECK(second.exitStatus() == 1);
  CHECK_THAT(second.output(), ContainsSubstring("in use"));
  CHECK_THAT(second.output(), !ContainsSubstring("Server running"));
}

TEST_CASE("the pool runs calls together, each on its own instance",
          "[calls_at_once]") {
  Pool pool(3);
  std::barrier all(3);
  std::mutex mutex;
  std::set<const Scaled *> used;
  together(3, [&](std::size_t i) {
    int client = 0;
    (*pool).run(&client, [&](Scaled &instance) {
      // Returns only when the three calls run at the same time.
      all.arrive_and_wait();
      const std::lock_guard lock(mutex);
      used.insert(&instance);
    });
    (void)i;
  });
  CHECK(used.size() == 3);
  CHECK(pool.made == 2);
}

TEST_CASE("the pool gives a client its instance back", "[calls_at_once]") {
  Pool pool(2);
  int one = 0, two = 0, three = 0;
  const auto instance = [&](const int &client) {
    const Scaled *used = nullptr;
    (*pool).run(&client, [&](Scaled &lent) { used = &lent; });
    return used;
  };
  const Scaled *const first = instance(one);
  const Scaled *const second = instance(two);
  CHECK(first != second);
  CHECK(instance(one) == first);
  CHECK(instance(two) == second);
  (*pool).forget(&one);
  CHECK(instance(three) == first);
  CHECK(pool.made == 1);
}

TEST_CASE("the pool stops making instances", "[calls_at_once]") {
  Pool pool(2);
  std::array<int, 50> clients{};
  for (const int &client : clients) {
    (*pool).run(&client, [](Scaled &) {});
  }
  CHECK(pool.made == 7);
}

TEST_CASE("the pool configures the instances it makes later",
          "[calls_at_once]") {
  Pool pool(4);
  REQUIRE(pool.configure(3.0, false));
  CHECK_FALSE(pool.configure(-1.0, false));
  std::barrier all(4);
  std::atomic<int> right{0};
  together(4, [&](std::size_t) {
    int client = 0;
    (*pool).run(&client, [&](Scaled &instance) {
      all.arrive_and_wait();
      right += instance.scale == 3.0;
    });
  });
  CHECK(right == 4);
}

TEST_CASE("the pool moves calls to the home thread once they must not overlap",
          "[calls_at_once]") {
  Pool pool(4);
  REQUIRE(pool.configure(2.0, true));
  std::atomic<int> running{0}, overlaps{0}, elsewhere{0};
  together(4, [&](std::size_t) {
    int client = 0;
    for (int i = 0; i < 20; ++i) {
      (*pool).run(&client, [&](Scaled &) {
        overlaps += running++ != 0;
        elsewhere += std::this_thread::get_id() != pool.home();
        std::this_thread::sleep_for(std::chrono::microseconds(50));
        --running;
      });
    }
  });
  CHECK(overlaps == 0);
  CHECK(elsewhere == 0);
  CHECK(pool.made == 0);

  // What a call throws reaches its client, also from the home thread.
  int client = 0;
  CHECK_THROWS_WITH((*pool).run(&client,
                                [](Scaled &) {
                                  throw std::runtime_error("no answer");
                                }),
                    ContainsSubstring("no answer"));
  CHECK_THROWS_WITH((*pool).run(&client,
                                [](Scaled &) { KJ_FAIL_REQUIRE("refused"); }),
                    ContainsSubstring("refused"));
  REQUIRE(pool.configure(2.0, false));
  (*pool).run(&client, [&](Scaled &) {
    CHECK(std::this_thread::get_id() != pool.home());
  });
}
