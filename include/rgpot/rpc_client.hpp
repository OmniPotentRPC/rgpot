#pragma once
// MIT License
// Copyright 2023--present rgpot developers

/**
 * @file rpc_client.hpp
 * @author rgpot Developers
 * @date 2026-02-15
 * @brief Move-only RAII wrapper around the rgpot Cap'n Proto RPC client.
 *
 * Provides @c rgpot::RpcClient, a thin C++ handle that connects to a
 * remote rgpot server and proxies @c calculate() calls over Cap'n Proto
 * RPC.  The class is only available when the Rust core is compiled with
 * the @c rpc feature. The build defines the @c RGPOT_HAS_RPC preprocessor
 * macro (Meson adds it with @c with_rust_core); @c rgpot.h only tests it.
 *
 * # Example
 * @code
 * #ifdef RGPOT_HAS_RPC
 * rgpot::RpcClient client("localhost", 12345);
 *
 * double pos[] = {0,0,0, 1,0,0};
 * int    atm[] = {1, 1};
 * double box[] = {10,0,0, 0,10,0, 0,0,10};
 * rgpot::InputSpec input(2, pos, atm, box);
 *
 * auto result = client.calculate(input);
 * double energy = result.energy();
 * #endif
 * @endcode
 *
 * @ingroup rgpot_cpp
 */

#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

#include "c_api.hpp"
#include "errors.hpp"
#include "types.hpp"

#ifdef RGPOT_HAS_RPC

namespace rgpot {

/**
 * @class RpcClient
 * @brief Move-only RAII wrapper around @c rgpot_rpc_client_t.
 * @ingroup rgpot_cpp
 *
 * Owns an opaque RPC client handle allocated by the Rust core.  The first
 * calculation opens a connection, later ones use it again, and one that
 * finds it closed opens a new one.  Destruction closes it via
 * @c rgpot_rpc_client_free().  Several threads may call one client at the
 * same time.  The class is non-copyable; move semantics transfer ownership
 * of the connection.
 */
class RpcClient final {
public:
  /**
   * @brief Create a client of a remote rgpot server.
   *
   * Calls @c rgpot_rpc_client_new() and throws on failure. It does not
   * connect: a server that cannot be reached fails the first calculation.
   *
   * @param host Hostname or IP address of the server.
   * @param port TCP port the server listens on.
   * @throws rgpot::Error if the client cannot be created.
   */
  RpcClient(const std::string &host, uint16_t port) {
    handle_ = rgpot_rpc_client_new(host.c_str(), port);
    if (!handle_) {
      const char *msg = rgpot_last_error();
      throw Error(msg ? msg : "failed to create RPC client");
    }
  }

  /**
   * @brief Destructor — disconnects and frees the Rust-side client.
   *
   * Safe to call on a moved-from handle (internal pointer is @c nullptr).
   */
  ~RpcClient() {
    if (handle_) {
      rgpot_rpc_client_free(handle_);
    }
  }

  /**
   * @brief Move constructor — transfers connection ownership.
   * @param other Client to move from; left in a null state.
   */
  RpcClient(RpcClient &&other) noexcept : handle_(other.handle_) {
    other.handle_ = nullptr;
  }

  /**
   * @brief Move assignment — releases current connection, transfers
   *        ownership.
   * @param other Client to move from; left in a null state.
   * @return Reference to @c *this.
   */
  RpcClient &operator=(RpcClient &&other) noexcept {
    if (this != &other) {
      if (handle_) {
        rgpot_rpc_client_free(handle_);
      }
      handle_ = other.handle_;
      other.handle_ = nullptr;
    }
    return *this;
  }

  RpcClient(const RpcClient &) = delete;
  RpcClient &operator=(const RpcClient &) = delete;

  /**
   * @brief Select the image or bead whose orbitals following calls should use.
   */
  void select_orbitals(std::int64_t key) {
    detail::check_status(rgpot_rpc_client_select_orbitals(handle_, key));
  }

  /**
   * @brief Perform a remote force/energy calculation.
   *
   * Serialises the input via Cap'n Proto, sends the request to the
   * server, and deserialises the response into a @c CalcResult.
   *
   * @param input The atomic configuration to evaluate.
   * @return A @c CalcResult containing energy, variance, and forces.
   * @throws rgpot::Error on RPC transport or server-side failure.
   */
  CalcResult calculate(const InputSpec &input) {
    CalcResult result;
    auto status =
        rgpot_rpc_calculate(handle_, &input.c_struct(), &result.c_struct());
    detail::check_status(status);
    return result;
  }

  /**
   * @brief What an engine library said with a result of the last calculation
   * that this thread made through an @c RpcClient.
   *
   * @param geometry Index of the input in a batch, 0 for a single calculation.
   * @return One line `<engine>: <message>` for each message. Empty when the
   *         engine said nothing, when the server is too old to tell and after
   *         a calculation that failed.
   */
  static std::string engine_message(std::size_t geometry = 0) {
    return rgpot_rpc_engine_message(geometry);
  }

  /**
   * @brief Calculate many geometries in one call.
   *
   * The requests go to the server without waiting for the replies before
   * them, so many cheap calculations pay for one round trip. Any server that
   * serves @c calculate() serves a batch.
   *
   * @param inputs The atomic configurations, which may differ in size.
   * @return One @c CalcResult for each input, in the same order.
   * @throws rgpot::Error on RPC transport or server-side failure. The message
   *         names the first configuration that failed, counted from 0.
   */
  std::vector<CalcResult> calculate_batch(const std::vector<InputSpec> &inputs) {
    const auto views = c_structs(inputs);
    std::vector<rgpot_force_out_t> outputs(inputs.size(),
                                           rgpot_force_out_create());
    std::vector<CalcResult> results(inputs.size());
    detail::check_status(rgpot_rpc_calculate_batch(
        handle_, views.data(), outputs.data(), views.size()));
    for (std::size_t i = 0; i < outputs.size(); ++i) {
      results[i].c_struct() = outputs[i];
    }
    return results;
  }

  /**
   * @brief Compute many analytic Hessian-vector products in one call.
   *
   * @param inputs One atomic configuration for each product.
   * @param directions One direction for each input, one after the other, with
   *        three values for each atom.
   * @return The products in the order of @p directions.
   * @throws rgpot::Error when the sizes disagree, the server offers no
   *         analytic product, or the transport or the server fails.
   */
  std::vector<double>
  calculate_hvp_batch(const std::vector<InputSpec> &inputs,
                      const std::vector<double> &directions) {
    std::size_t atoms = 0;
    for (const auto &input : inputs) {
      atoms += input.n_atoms();
    }
    if (directions.size() != 3 * atoms) {
      throw Error("calculate_hvp_batch: expected " + std::to_string(3 * atoms) +
                  " direction values, got " +
                  std::to_string(directions.size()));
    }
    const auto views = c_structs(inputs);
    std::vector<double> products(directions.size());
    detail::check_status(rgpot_rpc_calculate_hvp_batch(
        handle_, views.data(), directions.data(), products.data(),
        views.size()));
    return products;
  }

private:
  /// The C structs of @p inputs side by side. They borrow the tensors.
  static std::vector<rgpot_force_input_t>
  c_structs(const std::vector<InputSpec> &inputs) {
    std::vector<rgpot_force_input_t> views;
    views.reserve(inputs.size());
    for (const auto &input : inputs) {
      views.push_back(input.c_struct());
    }
    return views;
  }

  rgpot_rpc_client_t *handle_ = nullptr; //!< Owned opaque RPC client handle.
};

} // namespace rgpot

#endif // RGPOT_HAS_RPC
