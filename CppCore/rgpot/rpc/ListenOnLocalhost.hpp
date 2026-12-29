#pragma once
// MIT License
// Copyright 2023--present rgpot developers

/**
 * @brief The listening sockets of potserv.
 *
 * @c localhost is often two addresses, 127.0.0.1 and [::1]. KJ binds every
 * address of a name on its own, so port zero gives each address another port
 * and @c getPort() names only the first. The functions here give all addresses
 * one port.
 */

#include <iostream>
#include <string>
#include <utility>
#include <vector>

#include <kj/async-io.h>
#include <kj/debug.h>

namespace rgpot::rpc {

/// How often port zero looks for a number that is free on every address.
inline constexpr int kPortTries = 64;

/// Listens on every one of @p hosts at one port: @p port, or with zero a port
/// that the system picks. A host that this machine cannot bind at all, such as
/// [::1] without IPv6, is left out with a note on standard error. Throws when
/// no host can be bound, when @p port is taken on one of them, and when no
/// common port was found in @c kPortTries tries.
inline kj::Own<kj::ConnectionReceiver>
listenOnEvery(kj::Network &network, kj::WaitScope &scope,
              const std::vector<std::string> &hosts, unsigned port) {
  const auto listen = [&](const std::string &host, unsigned number) {
    return network.parseAddress(host.c_str(), number).wait(scope)->listen();
  };

  std::vector<std::string> usable;
  std::string why;
  for (const std::string &host : hosts) {
    try {
      listen(host, 0);
      usable.push_back(host);
    } catch (const kj::Exception &error) {
      why = error.getDescription().cStr();
      std::cerr << "potserv: not listening on " << host << ": " << why
                << std::endl;
    }
  }
  KJ_REQUIRE(!usable.empty(), "no address of this machine to listen on",
             why.c_str());

  const auto listenOnAll = [&](unsigned wanted) {
    kj::Vector<kj::Own<kj::ConnectionReceiver>> sockets;
    unsigned number = wanted;
    for (const std::string &host : usable) {
      sockets.add(listen(host, number));
      number = sockets.front()->getPort();
    }
    return kj::newAggregateConnectionReceiver(sockets.releaseAsArray());
  };
  if (port != 0) {
    return listenOnAll(port);
  }
  for (int left = kPortTries; left > 0; --left) {
    try {
      return listenOnAll(0);
    } catch (const kj::Exception &error) {
      why = error.getDescription().cStr();
    }
  }
  KJ_FAIL_REQUIRE("no port is free on every address of localhost; name one",
                  kPortTries, why.c_str());
}

/// @c listenOnEvery for the addresses of @c localhost.
inline kj::Own<kj::ConnectionReceiver>
listenOnLocalhost(kj::Network &network, kj::WaitScope &scope, unsigned port) {
  // KJ prints the addresses of a name as "127.0.0.1:0,[::1]:0".
  const kj::String printed =
      network.parseAddress("localhost", 0).wait(scope)->toString();
  std::vector<std::string> hosts;
  std::string rest = printed.cStr();
  while (!rest.empty()) {
    const auto comma = rest.find(',');
    const std::string one = rest.substr(0, comma);
    hosts.push_back(one.substr(0, one.rfind(':')));
    rest = comma == std::string::npos ? "" : rest.substr(comma + 1);
  }
  return listenOnEvery(network, scope, hosts, port);
}

} // namespace rgpot::rpc
