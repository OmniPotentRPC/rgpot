// MIT License
// Copyright 2023--present rgpot developers

#include "rgpot/detail/EngineNote.hpp"

#include <algorithm>
#include <cstdio>
#include <mutex>
#include <set>
#include <string>
#include <utility>

namespace rgpot::abi {

void showEngineMessage(const char *engine, const char *message) {
  // Leaked, so that an evaluation during static destruction can still use it.
  static auto &mutex = *new std::mutex;
  static auto &shown = *new std::set<std::pair<std::string, std::string>>;
  const std::lock_guard<std::mutex> lock(mutex);
  const auto [entry, inserted] = shown.emplace(engine, message);
  if (!inserted) {
    return;
  }
  std::string text = entry->second;
  std::replace_if(
      text.begin(), text.end(),
      [](unsigned char c) { return c < 0x20 || c == 0x7f; }, ' ');
  std::fprintf(stderr, "rgpot: %s: %s\n", entry->first.c_str(), text.c_str());
  std::fflush(stderr);
}

} // namespace rgpot::abi
