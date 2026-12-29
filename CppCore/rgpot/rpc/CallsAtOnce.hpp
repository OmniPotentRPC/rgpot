#pragma once
// MIT License
// Copyright 2023--present rgpot developers

/**
 * @brief The parts of potserv that compute several calls at once.
 *
 * Every connection is served by a thread of its own, with its own event loop,
 * so a call is read, computed and answered on one thread and a lone client
 * waits for no other. A call borrows a potential from an @c InstancePool,
 * which lends an instance to one call at a time.
 *
 * A configuration that makes the potential process-serial (an engine term in a
 * composite) moves every later call to the thread of @c main, where a serial
 * potserv computes too. Threads hand work over through @c std::mutex and
 * @c std::condition_variable only: no event loop is touched by two threads.
 *
 * POSIX only. Elsewhere potserv computes one call at a time.
 */

#ifndef _WIN32

#include <algorithm>
#include <condition_variable>
#include <cstddef>
#include <cstdint>
#include <deque>
#include <functional>
#include <memory>
#include <mutex>
#include <stdexcept>
#include <string>
#include <system_error>
#include <utility>
#include <vector>

#include <cerrno>

#include <fcntl.h>
#include <pthread.h>
#include <sys/resource.h>
#include <unistd.h>

#include <capnp/message.h>
#include <capnp/rpc-twoparty.h>
#include <capnp/rpc.h>
#include <capnp/serialize.h>
#include <kj/async-io.h>
#include <kj/debug.h>
#include <kj/exception.h>

#include "rgpot/rpc/Potentials.capnp.h"

namespace rgpot::rpc {

/// Runs work for other threads on the thread that calls @c serve.
///
/// An exception goes to the other thread as a copy: the one that kj throws
/// aborts the process when a thread other than its own destroys it.
class HomeThread {
public:
  /// Runs @p work on the home thread and waits for it. What it throws is
  /// thrown here, as a @c kj::Exception.
  void run(const std::function<void()> &work) {
    Job job{&work, nullptr, false};
    std::unique_lock lock(m_mutex);
    m_jobs.push_back(&job);
    m_posted.notify_one();
    m_done.wait(lock, [&] { return job.done; });
    lock.unlock();
    KJ_IF_MAYBE(error, job.error) {
      kj::throwFatalException(kj::mv(*error));
    }
  }

  /// Makes @c serve throw @p error.
  void fail(kj::Exception error) {
    const std::lock_guard lock(m_mutex);
    m_failure = kj::mv(error);
    m_posted.notify_one();
  }

  /// Runs what is posted until @c fail is called.
  [[noreturn]] void serve() {
    std::unique_lock lock(m_mutex);
    for (;;) {
      m_posted.wait(
          lock, [&] { return m_failure != nullptr || !m_jobs.empty(); });
      KJ_IF_MAYBE(failure, m_failure) {
        kj::throwFatalException(kj::mv(*failure));
      }
      Job *job = m_jobs.front();
      m_jobs.pop_front();
      lock.unlock();
      job->error = kj::runCatchingExceptions([&] { (*job->work)(); });
      lock.lock();
      job->done = true;
      m_done.notify_all();
    }
  }

private:
  struct Job {
    const std::function<void()> *work;
    kj::Maybe<kj::Exception> error;
    bool done;
  };
  std::mutex m_mutex;
  std::condition_variable m_posted, m_done;
  std::deque<Job *> m_jobs;
  kj::Maybe<kj::Exception> m_failure;
};

/**
 * @brief Instances of one potential, each lent to one call at a time.
 *
 * A client keeps the instance it used last while that one is free, so a
 * neighbour list serves the system it was built for. At most @c atOnce calls
 * run together. The pool holds a few more instances than that, for clients
 * that take turns.
 *
 * @tparam Served has @c applyConfig(PotentialConfig::Reader,
 * ConfigureResults::Builder) and @c processSerial().
 */
template <class Served> class InstancePool {
public:
  using Make = std::function<std::unique_ptr<Served>()>;
  using ConfigureResults = ::Potential::ConfigureResults;

  /// @p first is an instance as @p make builds it.
  InstancePool(std::unique_ptr<Served> first, Make make, std::size_t atOnce,
               HomeThread &home)
      : m_make(std::move(make)), m_at_once(atOnce), m_home(home) {
    m_slots.push_back(std::make_unique<Slot>());
    m_slots.back()->served = std::move(first);
  }

  /// Runs @p call on an instance no other call has.
  template <class Call> void run(const void *client, Call &&call) {
    const Lease lease(*this, client);
    if (lease.at_home) {
      m_home.run([&] { call(*lease.slot->served); });
    } else {
      call(*lease.slot->served);
    }
  }

  /// Applies @p config once no call runs. Later calls see it, whichever
  /// instance they get.
  void configure(const ::PotentialConfig::Reader &config,
                 ConfigureResults::Builder results) {
    const Pause pause(*this);
    // Engines are created, and process-serial ones called, on one thread.
    m_home.run([&] {
      Slot &kept = *m_slots.front();
      kept.served->applyConfig(config, results);
      if (config.which() == ::PotentialConfig::NONE || !results.getOk()) {
        return;
      }
      ::capnp::MallocMessageBuilder copy;
      copy.setRoot(config);
      if constexpr (requires(Served &served, ::PotentialConfig::Builder stored) {
                      served.replayConfig(stored);
                    }) {
        kept.served->replayConfig(copy.getRoot<::PotentialConfig>());
      }
      auto words = std::make_shared<kj::Array<::capnp::word>>(
          ::capnp::messageToFlatArray(copy));
      const bool serial = kept.served->processSerial();
      std::vector<std::unique_ptr<Slot>> outdated;
      const std::lock_guard lock(m_mutex);
      while (m_slots.size() > 1) {
        outdated.push_back(std::move(m_slots.back()));
        m_slots.pop_back();
      }
      m_config = std::move(words);
      m_serial = serial;
    });
  }

  /// The client is gone, and its instance is free for a new one.
  void forget(const void *client) {
    const std::lock_guard lock(m_mutex);
    for (const auto &slot : m_slots) {
      if (slot->client == client) {
        slot->client = nullptr;
      }
    }
  }

private:
  struct Slot {
    std::unique_ptr<Served> served; ///< Null while its first call builds it.
    const void *client = nullptr;
    std::uint64_t used = 0;
    bool busy = false;
  };

  /// Instances kept for each call that may run.
  static constexpr std::size_t kInstancesPerCall = 4;

  struct Lease {
    Lease(InstancePool &from, const void *client) : pool(from) {
      std::shared_ptr<const kj::Array<::capnp::word>> config;
      {
        std::unique_lock lock(pool.m_mutex);
        pool.m_free.wait(lock, [&] {
          return !pool.m_paused &&
                 pool.m_running < (pool.m_serial ? 1 : pool.m_at_once);
        });
        slot = pool.choose(client);
        slot->client = client;
        slot->used = ++pool.m_clock;
        slot->busy = true;
        ++pool.m_running;
        at_home = pool.m_serial;
        config = pool.m_config;
      }
      if (!slot->served) {
        try {
          slot->served = pool.build(config.get());
        } catch (...) {
          giveBack();
          throw;
        }
      }
    }
    ~Lease() { giveBack(); }
    Lease(const Lease &) = delete;
    Lease &operator=(const Lease &) = delete;

    void giveBack() {
      const std::lock_guard lock(pool.m_mutex);
      slot->busy = false;
      if (--pool.m_running == 0) {
        pool.m_idle.notify_all();
      }
      pool.m_free.notify_one();
    }

    InstancePool &pool;
    Slot *slot = nullptr;
    bool at_home = false;
  };

  /// Holds new calls back, and waits for those that run.
  struct Pause {
    explicit Pause(InstancePool &of) : pool(of) {
      std::unique_lock lock(pool.m_mutex);
      pool.m_idle.wait(lock, [&] { return !pool.m_paused; });
      pool.m_paused = true;
      pool.m_idle.wait(lock, [&] { return pool.m_running == 0; });
    }
    ~Pause() {
      const std::lock_guard lock(pool.m_mutex);
      pool.m_paused = false;
      pool.m_idle.notify_all();
      pool.m_free.notify_all();
    }
    Pause(const Pause &) = delete;
    Pause &operator=(const Pause &) = delete;

    InstancePool &pool;
  };

  /// The client's own instance, else the one a client that left used last,
  /// else a new one, else the one unused for longest. Called with the lock.
  Slot *choose(const void *client) {
    Slot *left = nullptr;
    Slot *oldest = nullptr;
    for (const auto &slot : m_slots) {
      if (slot->busy) {
        continue;
      }
      if (slot->client == client) {
        return slot.get();
      }
      if (slot->client == nullptr && (!left || slot->used > left->used)) {
        left = slot.get();
      }
      if (!oldest || slot->used < oldest->used) {
        oldest = slot.get();
      }
    }
    if (left) {
      return left;
    }
    if (!m_serial && m_slots.size() < kInstancesPerCall * m_at_once) {
      m_slots.push_back(std::make_unique<Slot>());
      return m_slots.back().get();
    }
    // Fewer than m_at_once instances are busy, so one is free.
    return oldest;
  }

  /// A new instance with the configuration that the others have.
  std::unique_ptr<Served> build(const kj::Array<::capnp::word> *config) const {
    auto served = m_make();
    if (config != nullptr) {
      ::capnp::ReaderOptions whole;
      whole.traversalLimitInWords = ~std::uint64_t{0};
      ::capnp::FlatArrayMessageReader message(*config, whole);
      ::capnp::MallocMessageBuilder answer;
      auto results = answer.initRoot<ConfigureResults>();
      served->applyConfig(message.getRoot<::PotentialConfig>(), results);
      if (!results.getOk()) {
        throw std::runtime_error(
            "a further instance refused the configuration: " +
            std::string(results.getMessage().cStr()));
      }
    }
    return served;
  }

  const Make m_make;
  const std::size_t m_at_once;
  HomeThread &m_home;

  std::mutex m_mutex;
  std::condition_variable m_free; ///< A call may start.
  std::condition_variable m_idle; ///< No call runs, or a pause is over.
  std::vector<std::unique_ptr<Slot>> m_slots;
  std::shared_ptr<const kj::Array<::capnp::word>> m_config;
  std::size_t m_running = 0;
  std::uint64_t m_clock = 0;
  bool m_paused = false;
  bool m_serial = false;
};

/// Serves each connection on a thread, which then waits for another one.
class ConnectionThreads {
public:
  using Bootstrap = std::function<::capnp::Capability::Client()>;

  /// @p bootstrap runs on the thread of each connection.
  explicit ConnectionThreads(Bootstrap bootstrap)
      : m_bootstrap(std::move(bootstrap)) {}

  /// Takes ownership of the socket @p fd.
  void serve(int fd) {
    {
      const std::lock_guard lock(m_mutex);
      if (!m_waiting.empty()) {
        // The thread that ended a connection last has the warmest caches.
        Waiting *next = m_waiting.back();
        m_waiting.pop_back();
        next->fd = fd;
        next->given.notify_one();
        return;
      }
    }
    auto start = std::make_unique<Start>(Start{this, fd});
    pthread_attr_t attributes;
    ::pthread_attr_init(&attributes);
    ::pthread_attr_setdetachstate(&attributes, PTHREAD_CREATE_DETACHED);
    ::pthread_attr_setstacksize(&attributes, stackSize());
    pthread_t thread;
    const int failed =
        ::pthread_create(&thread, &attributes, &threadMain, start.get());
    ::pthread_attr_destroy(&attributes);
    if (failed != 0) {
      ::close(fd);
      throw std::system_error(failed, std::generic_category(),
                              "no thread for a connection");
    }
    (void)start.release();
  }

private:
  struct Start {
    ConnectionThreads *threads;
    int fd;
  };
  struct Waiting {
    std::condition_variable given;
    int fd = -1;
  };

  /// The stack the main thread may have, which is where a serial potserv runs
  /// a kernel. The default of a thread is smaller on some systems.
  static std::size_t stackSize() {
    constexpr std::size_t least = std::size_t{16} << 20;
    constexpr std::size_t most = std::size_t{256} << 20;
    rlimit limit{};
    if (::getrlimit(RLIMIT_STACK, &limit) != 0) {
      return least;
    }
    const auto page = static_cast<std::size_t>(::sysconf(_SC_PAGESIZE));
    const auto wanted = static_cast<std::size_t>(
        std::min<rlim_t>(limit.rlim_cur, static_cast<rlim_t>(most)));
    return std::max(least, wanted / page * page);
  }

  static void *threadMain(void *argument) {
    const std::unique_ptr<Start> start(static_cast<Start *>(argument));
    start->threads->serveInTurn(start->fd);
    return nullptr;
  }

  void serveInTurn(int fd) {
    try {
      auto io = kj::setupAsyncIo();
      for (;; fd = next()) {
        const int taken = std::exchange(fd, -1);
        try {
          serveOne(io, taken);
        } catch (const kj::Exception &error) {
          if (error.getType() != kj::Exception::Type::DISCONNECTED) {
            KJ_LOG(ERROR, "a connection failed", error);
          }
        }
      }
    } catch (const kj::Exception &error) {
      // Out of descriptors for an event loop. The client sees a closed
      // connection and the other clients go on.
      KJ_LOG(ERROR, "no event loop for a connection", error);
      if (fd >= 0) {
        ::close(fd);
      }
    }
  }

  void serveOne(kj::AsyncIoContext &io, int fd) {
    auto stream = io.lowLevelProvider->wrapSocketFd(
        fd, kj::LowLevelAsyncIoProvider::TAKE_OWNERSHIP |
                kj::LowLevelAsyncIoProvider::ALREADY_CLOEXEC |
                kj::LowLevelAsyncIoProvider::ALREADY_NONBLOCK);
    ::capnp::TwoPartyVatNetwork network(
        *stream, ::capnp::rpc::twoparty::Side::SERVER);
    auto system = ::capnp::makeRpcServer(network, m_bootstrap());
    network.onDisconnect().wait(io.waitScope);
  }

  int next() {
    Waiting mine;
    std::unique_lock lock(m_mutex);
    m_waiting.push_back(&mine);
    mine.given.wait(lock, [&] { return mine.fd >= 0; });
    return mine.fd;
  }

  const Bootstrap m_bootstrap;
  std::mutex m_mutex;
  std::vector<Waiting *> m_waiting;
};

/// Accepts connections on @p host and @p port for @p threads, and does not
/// return. @p listening receives the bound port, including when @p port is
/// zero. The function throws only before it starts accepting connections.
[[noreturn]] inline void acceptFor(ConnectionThreads &threads, const char *host,
                                   unsigned port,
                                   const std::function<void(unsigned)> &listening) {
  auto io = kj::setupAsyncIo();
  auto address =
      io.provider->getNetwork().parseAddress(host, port).wait(io.waitScope);
  auto listener = address->listen();
  listening(listener->getPort());
  for (;;) {
    try {
      auto connection = listener->accept().wait(io.waitScope);
      const int shared = KJ_REQUIRE_NONNULL(connection->getFd());
      const int own = ::fcntl(shared, F_DUPFD_CLOEXEC, 0);
      if (own < 0) {
        throw std::system_error(errno, std::generic_category(),
                                "no descriptor for a connection");
      }
      // Leaves this event loop before the other thread watches the socket.
      connection = nullptr;
      threads.serve(own);
      continue;
    } catch (const kj::Exception &error) {
      KJ_LOG(ERROR, "a connection was not accepted", error);
    } catch (const std::system_error &error) {
      KJ_LOG(ERROR, "a connection was not accepted", error.what());
    }
    // Out of descriptors or threads: some come back when a client leaves.
    ::usleep(100000);
  }
}

} // namespace rgpot::rpc

#endif // !_WIN32
