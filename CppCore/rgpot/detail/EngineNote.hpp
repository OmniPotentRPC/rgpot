#pragma once
// MIT License
// Copyright 2023--present rgpot developers

#include <algorithm>
#include <cstddef>
#include <cstdio>
#include <mutex>
#include <set>
#include <string>
#include <string_view>
#include <utility>

namespace rgpot::detail {

/// Shows a message that an engine library returned with a successful result,
/// as one line `rgpot: <engine>: <message>` on standard error. An empty
/// message and "ok" say nothing and are not shown. Any other message is shown
/// once per process for each engine, however many instances and threads
/// receive it.
inline void noteEngineMessage(std::string_view engine,
                              std::string_view message) {
  if (message.empty() || message == "ok") {
    return;
  }
  // Leaked, so that an evaluation during static destruction can still use it.
  static auto &mutex = *new std::mutex;
  static auto &shown = *new std::set<std::pair<std::string, std::string>>;
  const std::lock_guard<std::mutex> lock(mutex);
  const auto [entry, inserted] =
      shown.emplace(std::string(engine), std::string(message));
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

/// The same for the fixed message array of a C result, which a full message
/// leaves without a terminating NUL.
template <std::size_t N>
void noteEngineMessage(std::string_view engine, const char (&message)[N]) {
  const char *end = std::find(message, message + N, '\0');
  noteEngineMessage(engine, std::string_view(message, static_cast<std::size_t>(
                                                          end - message)));
}

} // namespace rgpot::detail
