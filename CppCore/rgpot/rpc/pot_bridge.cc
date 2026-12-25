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
#include <kj/common.h>
#include <limits>
#include <memory>
#include <mutex>
#include <string>
#include <thread>
#include <utility>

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
  };

  explicit PotClient(std::string where) : address(std::move(where)) {}

  std::string address;                    //!< `host:port` of the server.
  std::unique_ptr<Connection> connection; //!< Empty until the next call.
  std::mutex in_call;                     //!< Held for the length of a call.
  std::string last_error;       //!< Buffer for the most recent error message.
  bool has_orbital_key = false; //!< Whether following requests name a key.
  int64_t orbital_key = 0;      //!< Image or bead key sent with each request.
};

namespace {

/// Asks the server of @p connection for its capabilities, once.
/// Returns why it cannot serve this client, or an empty string.
std::string refusal(const PotClient &client,
                    PotClient::Connection &connection) {
  if (connection.server_checked)
    return "";
  const auto expectation =
      rgpot::abi::force_input_expectation(client.has_orbital_key);
  const std::string why = rgpot::abi::check_server(
      connection.capability, connection.rpc_client.getWaitScope(), expectation);
  if (why.empty()) {
    connection.server_checked = true;
    return "";
  }
  if (client.has_orbital_key && why.find("protocol minor") != std::string::npos)
    return "ForceInput orbital key requires RPC protocol minor " +
           std::to_string(rgpot::abi::kOrbitalKeyIntroducedMinor) +
           ": server refused: " + why;
  return "server refused: " + why;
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
  if (client->connection)
    client->connection->server_checked = false;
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
  client->last_error.clear();
  if (natoms < 0) {
    client->last_error = "natoms must be non-negative";
    return -1;
  }
  if (!pos || !atmnrs || !box || !out_energy || !out_forces) {
    client->last_error =
        "pos, atmnrs, box, out_energy and out_forces must be non-null";
    return -1;
  }
  constexpr int32_t kMaxAtoms = std::numeric_limits<int32_t>::max() / 3;
  if (natoms > kMaxAtoms) {
    client->last_error = "natoms is too large";
    return -1;
  }

  try {
    if (client->connection &&
        client->connection->owner != std::this_thread::get_id()) {
      client->last_error = "this client belongs to the thread of its first "
                           "calculation; use one client per thread";
      return -1;
    }
    // A connection that the last call left may be closed by now, for example
    // because the server restarted. The second round then has a new one.
    for (;;) {
      const bool reused = client->connection != nullptr;
      if (!reused)
        client->connection =
            std::make_unique<PotClient::Connection>(client->address);
      auto &connection = *client->connection;
      const std::string why = refusal(*client, connection);
      if (!why.empty()) {
        client->connection.reset();
        if (reused)
          continue;
        client->last_error = why;
        return -3;
      }

      auto &waitScope = connection.rpc_client.getWaitScope();
      bool answeredAtOnce = false;
      try {
        auto req = connection.capability.calculateRequest();
        auto fip = req.initFip();

        // kj::arrayPtr creates a "view" (pointer + size) with NO copying.
        // It is essentially a span.
        auto pos_view = kj::arrayPtr(pos, static_cast<size_t>(natoms) * 3);
        auto atm_view = kj::arrayPtr(atmnrs, natoms);
        auto box_view = kj::arrayPtr(box, 9);

        // Cap'n Proto sees these views and performs a bulk memcpy
        // directly into the message builder's memory segment.
        fip.setPos(pos_view);
        fip.setAtmnrs(atm_view);
        fip.setBox(box_view);
        if (client->has_orbital_key) {
          fip.setHasOrbitalKey(true);
          fip.setOrbitalKey(client->orbital_key);
        }

        // ---------------------------------------------------------

        // Execute RPC
        auto promise = req.send();
        answeredAtOnce = promise.poll(waitScope);
        auto response = promise.wait(waitScope);
        auto result = response.getResult();

        *out_energy = result.getEnergy();

        // ---------------------------------------------------------
        // RETRIEVAL - Bulk Copy Back
        // ---------------------------------------------------------

        auto res_forces = result.getForces();

        // Strict runtime check to ensure server didn't return garbage size
        if (res_forces.size() != static_cast<size_t>(natoms) * 3) {
          client->last_error = "Server returned force array of incorrect size";
          return -2;
        }

        for (size_t i = 0; i < res_forces.size(); ++i) {
          out_forces[i] = res_forces[i];
        }

        return 0;
      } catch (const kj::Exception &error) {
        if (error.getType() != kj::Exception::Type::DISCONNECTED)
          throw;
        client->last_error = "connection to " + client->address +
                             " lost: " + error.getDescription().cStr();
      }
      client->connection.reset();
      // Without a wait the connection was closed before the request, which no
      // server got. After a wait a server may have worked on it, so the caller
      // decides whether to ask again.
      if (!(reused && answeredAtOnce))
        return -1;
      client->last_error.clear();
    }
  } catch (const kj::Exception &error) {
    client->last_error = error.getDescription().cStr();
    return -1;
  }
  CATCH_AND_REPORT(client, -1)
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
