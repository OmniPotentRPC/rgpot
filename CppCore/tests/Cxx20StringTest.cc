// MIT License
// Copyright 2023--present rgpot developers

// MinGW force-includes mingw_cxx20_string.hpp. extern template class
// basic_string would leave starts_with undefined. This case is the
// link guard.

#include <string>

#include <catch2/catch_all.hpp>

TEST_CASE("C++20 string prefix and suffix link") {
  const std::string text("abc");
  REQUIRE(text.starts_with("ab"));
  REQUIRE(text.starts_with('a'));
  REQUIRE(text.ends_with("bc"));
  REQUIRE(text.ends_with('c'));
}
