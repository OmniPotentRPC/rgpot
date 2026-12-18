// MIT License
// Copyright 2023--present rgpot developers

#include <catch2/catch_tostring.hpp>
#include <string_view>

int main() {
  return Catch::StringMaker<std::string_view>::convert("rgpot").empty();
}
