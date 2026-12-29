// MIT License
// Copyright 2023--present rgpot developers
//
// potserv accepts the name Buckingham and serves the default pair.

#include <string>

#include <catch2/catch_all.hpp>

#include "potserv_process.hpp"

TEST_CASE("potserv accepts Buckingham", "[potserv][Buckingham]") {
  const rgpot::tests::PotservProcess server("Buckingham");
  INFO(server.output());
  REQUIRE(server.running());
  REQUIRE(server.output().find("Loading Buckingham potential...") !=
          std::string::npos);
}
