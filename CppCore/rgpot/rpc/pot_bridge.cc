// MIT License
// Copyright 2023--present rgpot developers

/**
 * @brief Implementation of the C API bridge for the RPC client.
 *
 * This file implements the C-compatible wrapper for the Cap'n Proto RPC client.
 * It manages the lifecycle of the EzRpcClient and handles error reporting
 * through a simple string-based interface.
 */

#include "pot_bridge.h"
#include "Potentials.capnp.h"
#include "rgpot/abi/Handshake.hpp"
#include <algorithm>
#include <capnp/ez-rpc.h>
#include <capnp/message.h>
#include <cstdio>
#include <deque>
#include <kj/common.h>
#include <limits>
#include <memory>
#include <mutex>
#include <optional>
#include <set>
#include <string>
#include <thread>
#include <utility>
#include <vector>

/**
 * @class PotClient
 * @details
 * Container for the C++ objects required to manage an RPC session. It is
 * exposed to C as an opaque pointer. The connection opens on the first call
 * and is dropped when it breaks, so that the next call opens another one.
 */
struct PotClient {
  /// One connection to the server, bound to the event loop of its thread.
  struct Connection {
    explicit Connection(const std::string &address)
        : rpc_client(address),
          capability(rpc_client.getMain().castAs<Potential>()) {}

    capnp::EzRpcClient rpc_client; //!< The Cap'n Proto RPC client.
    Potential::Client capability;  //!< The capability for potential calls.
    std::thread::id owner = std::this_thread::get_id();
    bool server_checked = false; //!< True once the server passed the handshake.
    bool hvp_checked = false;    //!< The same for Hessian-vector products.
  };

  explicit PotClient(std::string where) : address(std::move(where)) {}

  std::string address;                    //!< `host:port` of the server.
  std::unique_ptr<Connection> connection; //!< Empty until the next call.
  std::mutex in_call;                     //!< Held for the length of a call.
  std::string last_error;       //!< Buffer for the most recent error message.
  std::vector<std::string> engine_messages; //!< One for each system.
  bool has_orbital_key = false; //!< Whether following requests name a key.
  int64_t orbital_key = 0;      //!< Image or bead key sent with each request.
};

namespace {

/// What a call asks of the server.
enum class Asks { Forces, HessianVector };

/// Asks the server of @p connection for its capabilities, once for each of
/// @p asks. Returns why it cannot serve this client, or an empty string.
std::string refusal(const PotClient &client, PotClient::Connection &connection,
                    Asks asks) {
  bool &checked =
      asks == Asks::Forces ? connection.server_checked : connection.hvp_checked;
  if (checked)
    return "";
  auto expectation =
      rgpot::abi::force_input_expectation(client.has_orbital_key);
  if (asks == Asks::HessianVector)
    expectation.required_operations = {
        ::Capabilities::Operation::HESSIAN_VECTOR};
  const std::string why = rgpot::abi::check_server(
      connection.capability, connection.rpc_client.getWaitScope(), expectation);
  if (why.empty()) {
    checked = true;
    return "";
  }
  if (client.has_orbital_key && why.find("protocol minor") != std::string::npos)
    return "ForceInput orbital key requires RPC protocol minor " +
           std::to_string(rgpot::abi::kOrbitalKeyIntroducedMinor) +
           ": server refused: " + why;
  return "server refused: " + why;
}

/// The largest system whose coordinates an `int32_t` counts.
constexpr int32_t kMaxAtoms = std::numeric_limits<int32_t>::max() / 3;

/// Why @p natoms is no system size, or an empty string.
std::string sizeError(int32_t natoms) {
  if (natoms < 0)
    return "natoms must be non-negative";
  if (natoms > kMaxAtoms)
    return "natoms is too large";
  return "";
}

/**
 * Runs @p work on the connection of @p client, which is opened when there is
 * none and dropped when it breaks. Every error ends in `last_error`.
 *
 * @p work takes the connection and a flag. It sets the flag while an exception
 * would mean that no request of this call reached a server.
 */
template <typename Work>
int32_t onConnection(PotClient &client, Asks asks, Work work) {
  try {
    if (client.connection &&
        client.connection->owner != std::this_thread::get_id()) {
      client.last_error = "this client belongs to the thread of its first "
                          "calculation; use one client per thread";
      return -1;
    }
    // A connection that the last call left may be closed by now, for example
    // because the server restarted. The second round then has a new one.
    for (;;) {
      const bool reused = client.connection != nullptr;
      if (!reused)
        client.connection =
            std::make_unique<PotClient::Connection>(client.address);
      const std::string why = refusal(client, *client.connection, asks);
      if (!why.empty()) {
        client.connection.reset();
        if (reused)
          continue;
        client.last_error = why;
        return -3;
      }

      bool nothingSent = false;
      try {
        return work(*client.connection, nothingSent);
      } catch (const kj::Exception &error) {
        if (error.getType() != kj::Exception::Type::DISCONNECTED)
          throw;
        client.last_error = "connection to " + client.address +
                            " lost: " + error.getDescription().cStr();
      }
      client.connection.reset();
      // A server may have worked on a request that was sent, so the caller
      // decides whether to ask again.
      if (!(reused && nothingSent))
        return -1;
      client.last_error.clear();
    }
  } catch (const kj::Exception &error) {
    client.last_error = error.getDescription().cStr();
    return -1;
  } catch (const std::exception &error) {
    client.last_error = error.what();
    return -1;
  } catch (...) {
    client.last_error = "Unknown C++ exception";
    return -1;
  }
}

/// Writes one system into a request.
void writeSystem(const PotClient &client, ::ForceInput::Builder fip,
                 int32_t natoms, const double *pos, const int32_t *atmnrs,
                 const double *box) {
  // kj::arrayPtr creates a "view" (pointer + size) with NO copying. Cap'n Proto
  // performs a bulk memcpy from it into the memory segment of the message.
  fip.setPos(kj::arrayPtr(pos, static_cast<size_t>(natoms) * 3));
  fip.setAtmnrs(kj::arrayPtr(atmnrs, static_cast<size_t>(natoms)));
  fip.setBox(kj::arrayPtr(box, 9));
  if (client.has_orbital_key) {
    fip.setHasOrbitalKey(true);
    fip.setOrbitalKey(client.orbital_key);
  }
}

/// Copies a list of 3 values per atom, or returns false for another length.
bool takeVectors(const capnp::List<double>::Reader &from, int32_t natoms,
                 double *to) {
  if (from.size() != static_cast<size_t>(natoms) * 3)
    return false;
  for (capnp::uint i = 0; i < from.size(); ++i)
    to[i] = from[i];
  return true;
}

/// Forgets what the last calculation of @p client left.
void begin(PotClient &client) {
  client.last_error.clear();
  client.engine_messages.clear();
}

/// Keeps what the engines said with each system of a finished calculation, and
/// shows each line once in this process.
void keepMessages(PotClient &client, std::vector<std::string> messages) {
  // Leaked, so that a calculation during static destruction can still use it.
  static auto &mutex = *new std::mutex;
  static auto &shown = *new std::set<std::string>;
  const std::lock_guard<std::mutex> lock(mutex);
  for (const std::string &message : messages) {
    for (size_t at = 0; at < message.size();) {
      const size_t end = std::min(message.find('\n', at), message.size());
      const auto [line, inserted] = shown.insert(message.substr(at, end - at));
      if (inserted) {
        std::fprintf(stderr, "rgpot: %s\n", line->c_str());
        std::fflush(stderr);
      }
      at = end + 1;
    }
  }
  client.engine_messages = std::move(messages);
}

/// The requests of a batch that wait for their answer are limited in number
/// and in bytes, so that a batch of any length holds little memory.
constexpr size_t kMaxInFlight = 64;
constexpr size_t kMaxBytesInFlight = size_t{8} << 20;
/// Requests that leave together, so that the server starts on the first ones
/// while the client writes the others.
constexpr size_t kSentTogether = 8;

/**
 * Sends one request for each of @p nsystems systems and takes the answers in
 * order. @p send makes the request for a system from its index and the index
 * of its first atom. @p take copies an answer and returns false when its
 * length is wrong.
 */
template <typename Send, typename Take>
int32_t runBatch(PotClient &client, Asks asks, int32_t nsystems,
                 const int32_t *natoms, const char *wrongSize, Send send,
                 Take take) {
  using Promise = decltype(send(std::declval<PotClient::Connection &>(),
                                int32_t{}, size_t{}));
  return onConnection(
      client, asks,
      [&](PotClient::Connection &connection, bool &nothingSent) -> int32_t {
        auto &scope = connection.rpc_client.getWaitScope();
        std::deque<Promise> waiting;
        size_t bytes = 0, atomsSent = 0, atomsTaken = 0;
        int32_t next = 0;
        const auto size = [&](int32_t system) {
          return static_cast<size_t>(natoms[system]) *
                 (6 * sizeof(double) + sizeof(int32_t));
        };
        for (int32_t system = 0; system < nsystems; ++system) {
          if (waiting.size() <= kMaxInFlight / 2) {
            size_t unsent = 0;
            while (
                next < nsystems && waiting.size() < kMaxInFlight &&
                (waiting.empty() || bytes + size(next) <= kMaxBytesInFlight)) {
              waiting.push_back(send(connection, next, atomsSent));
              bytes += size(next);
              atomsSent += static_cast<size_t>(natoms[next]);
              ++next;
              // As in pot_calculate, a rejection without a wait means that
              // the connection was closed before this batch.
              if (next == 1)
                nothingSent = waiting.front().poll(scope);
              if (++unsent == kSentTogether) {
                scope.poll();
                unsent = 0;
              }
            }
          }
          try {
            auto response = waiting.front().wait(scope);
            nothingSent = false;
            if (!take(response, system, atomsTaken)) {
              client.last_error =
                  "geometry " + std::to_string(system) + ": " + wrongSize;
              return -2;
            }
          } catch (const kj::Exception &error) {
            if (error.getType() == kj::Exception::Type::DISCONNECTED)
              throw;
            client.last_error = "geometry " + std::to_string(system) + ": " +
                                error.getDescription().cStr();
            return -1;
          }
          waiting.pop_front();
          bytes -= size(system);
          atomsTaken += static_cast<size_t>(natoms[system]);
        }
        return 0;
      });
}

/// The atoms of all systems of a batch, or an empty value and `last_error`.
std::optional<size_t> batchAtoms(PotClient &client, int32_t nsystems,
                                 const int32_t *natoms) {
  size_t atoms = 0;
  for (int32_t system = 0; system < nsystems; ++system) {
    const std::string why = sizeError(natoms[system]);
    if (!why.empty()) {
      client.last_error = "geometry " + std::to_string(system) + ": " + why;
      return std::nullopt;
    }
    atoms += static_cast<size_t>(natoms[system]);
  }
  return atoms;
}

} // namespace

// Helper macros to enforce safety without clutter
#define CATCH_AND_REPORT(client, default_ret)                                  \
  catch (const std::exception &e) {                                            \
    if (client)                                                                \
      client->last_error = e.what();                                           \
    return default_ret;                                                        \
  }                                                                            \
  catch (...) {                                                                \
    if (client)                                                                \
      client->last_error = "Unknown C++ exception";                            \
    return default_ret;                                                        \
  }

extern "C" {

/**
 * @details
 * Keeps the address made of @a host and @a port. The first calculation opens
 * the connection, so a server that cannot be reached is reported there.
 */
PotClient *pot_client_init(const char *host, int32_t port) {
  // We cannot use the client struct for storage yet, so we use a temporary
  if (!host)
    return nullptr;
  try {
    return new PotClient(std::string(host) + ":" + std::to_string(port));
  } catch (...) {
    // In init, we return nullptr. The caller must assume initialization failed.
    // TODO(rg): Advanced logging could go to a thread-local static
    return nullptr;
  }
}

/**
 * @details
 * Performs a standard @c delete on the client pointer. This triggers
 * the @c PotClient destructor, which closes the connection.
 */
void pot_client_free(PotClient *client) {
  if (!client) {
    return;
  }
  try {
    delete client;
  } catch (...) {
    // C ABI must not leak exceptions across extern "C". There is no status
    // channel on free, so swallow and return.
  }
}

int32_t pot_client_select_orbitals(PotClient *client, int64_t key) {
  if (!client)
    return -1;
  const std::lock_guard<std::mutex> guard(client->in_call);
  client->last_error.clear();
  client->has_orbital_key = true;
  client->orbital_key = key;
  if (client->connection) {
    client->connection->server_checked = false;
    client->connection->hvp_checked = false;
  }
  return 0;
}

/**
 * @details
 * This function performs the following steps:
 * 1. Resets the @c last_error buffer.
 * 2. Opens a connection, unless the last call left one.
 * 3. Initializes a calculation request.
 * 4. Maps the input pointers to @c kj::arrayPtr views to avoid
 * unnecessary copying before serialization.
 * 5. Waits for the RPC promise to resolve.
 * 6. Validates the size of the returned force array.
 * 7. Copies the results into the provided output buffers.
 *
 * @warning The server must return a force array matching @a natoms * 3.
 * If the sizes do not match, a non-zero error code is returned.
 */
int32_t pot_calculate(PotClient *client, int32_t natoms, const double *pos,
                      const int32_t *atmnrs, const double *box,
                      double *out_energy, double *out_forces) {

  // Safety Checks
  if (!client)
    return -1;
  const std::lock_guard<std::mutex> guard(client->in_call);
  begin(*client);
  client->last_error = sizeError(natoms);
  if (!client->last_error.empty())
    return -1;
  if (!pos || !atmnrs || !box || !out_energy || !out_forces) {
    client->last_error =
        "pos, atmnrs, box, out_energy and out_forces must be non-null";
    return -1;
  }

  return onConnection(
      *client, Asks::Forces,
      [&](PotClient::Connection &connection, bool &nothingSent) -> int32_t {
        auto &waitScope = connection.rpc_client.getWaitScope();
        auto req = connection.capability.calculateRequest();
        writeSystem(*client, req.initFip(), natoms, pos, atmnrs, box);

        // A rejection without a wait means that the connection was closed
        // before this request.
        auto promise = req.send();
        nothingSent = promise.poll(waitScope);
        auto response = promise.wait(waitScope);
        auto result = response.getResult();

        *out_energy = result.getEnergy();
        if (!takeVectors(result.getForces(), natoms, out_forces)) {
          client->last_error = "Server returned force array of incorrect size";
          return -2;
        }
        keepMessages(*client, {result.getEngineMessage().cStr()});
        return 0;
      });
}

/**
 * @details
 * Every system is a request of its own on the one connection, sent without
 * waiting for the answers before it. The results are copied to the output
 * buffers once all of them are there.
 */
int32_t pot_calculate_batch(PotClient *client, int32_t nsystems,
                            const int32_t *natoms, const double *pos,
                            const int32_t *atmnrs, const double *box,
                            double *out_energies, double *out_forces) {
  if (!client)
    return -1;
  const std::lock_guard<std::mutex> guard(client->in_call);
  begin(*client);
  if (nsystems < 0) {
    client->last_error = "nsystems must be non-negative";
    return -1;
  }
  if (nsystems == 0)
    return 0;
  if (!natoms || !pos || !atmnrs || !box || !out_energies || !out_forces) {
    client->last_error = "natoms, pos, atmnrs, box, out_energies and "
                         "out_forces must be non-null";
    return -1;
  }
  try {
    const auto atoms = batchAtoms(*client, nsystems, natoms);
    if (!atoms)
      return -1;
    std::vector<double> energies(static_cast<size_t>(nsystems));
    std::vector<double> forces(3 * *atoms);
    std::vector<std::string> messages(static_cast<size_t>(nsystems));
    const int32_t status = runBatch(
        *client, Asks::Forces, nsystems, natoms,
        "Server returned force array of incorrect size",
        [&](PotClient::Connection &connection, int32_t system, size_t first) {
          auto req = connection.capability.calculateRequest();
          writeSystem(*client, req.initFip(), natoms[system], pos + 3 * first,
                      atmnrs + first, box + 9 * static_cast<size_t>(system));
          return req.send();
        },
        [&](auto &response, int32_t system, size_t first) {
          auto result = response.getResult();
          energies[static_cast<size_t>(system)] = result.getEnergy();
          messages[static_cast<size_t>(system)] =
              result.getEngineMessage().cStr();
          return takeVectors(result.getForces(), natoms[system],
                             forces.data() + 3 * first);
        });
    if (status == 0) {
      std::copy(energies.begin(), energies.end(), out_energies);
      std::copy(forces.begin(), forces.end(), out_forces);
      keepMessages(*client, std::move(messages));
    }
    return status;
  }
  CATCH_AND_REPORT(client, -1)
}

int32_t pot_calculate_hvp_batch(PotClient *client, int32_t nsystems,
                                const int32_t *natoms, const double *pos,
                                const int32_t *atmnrs, const double *box,
                                const double *directions,
                                double *out_products) {
  if (!client)
    return -1;
  const std::lock_guard<std::mutex> guard(client->in_call);
  begin(*client);
  if (nsystems < 0) {
    client->last_error = "nsystems must be non-negative";
    return -1;
  }
  if (nsystems == 0)
    return 0;
  if (!natoms || !pos || !atmnrs || !box || !directions || !out_products) {
    client->last_error = "natoms, pos, atmnrs, box, directions and "
                         "out_products must be non-null";
    return -1;
  }
  try {
    const auto atoms = batchAtoms(*client, nsystems, natoms);
    if (!atoms)
      return -1;
    std::vector<double> products(3 * *atoms);
    const int32_t status = runBatch(
        *client, Asks::HessianVector, nsystems, natoms,
        "Server returned Hessian-vector product of incorrect size",
        [&](PotClient::Connection &connection, int32_t system, size_t first) {
          auto req = connection.capability.calculateHvpRequest();
          writeSystem(*client, req.initFip(), natoms[system], pos + 3 * first,
                      atmnrs + first, box + 9 * static_cast<size_t>(system));
          req.setDirection(kj::arrayPtr(
              directions + 3 * first, static_cast<size_t>(natoms[system]) * 3));
          return req.send();
        },
        [&](auto &response, int32_t system, size_t first) {
          return takeVectors(response.getProduct(), natoms[system],
                             products.data() + 3 * first);
        });
    if (status == 0)
      std::copy(products.begin(), products.end(), out_products);
    return status;
  }
  CATCH_AND_REPORT(client, -1)
}

const char *pot_get_engine_message(PotClient *client, int32_t system) {
  if (!client || system < 0 ||
      static_cast<size_t>(system) >= client->engine_messages.size()) {
    return "";
  }
  return client->engine_messages[static_cast<size_t>(system)].c_str();
}

/**
 * @details
 * Checks if a valid client handle is provided and if the @c last_error
 * buffer contains data. If no error is recorded, an empty string is returned.
 */
const char *pot_get_last_error(PotClient *client) {
  if (!client || client->last_error.empty()) {
    return "";
  }
  return client->last_error.c_str();
}

} // extern "C"
