// MIT License
// Copyright 2023--present rgpot developers

#include "rgpot/detail/EngineNote.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdio>
#include <mutex>
#include <set>
#include <string>
#include <utility>

namespace rgpot::abi {

namespace {

thread_local std::string *collected = nullptr;

/// The length of the UTF-8 character that starts at @p at, or 0 when none
/// does.
std::size_t characterLength(const std::string &text, std::size_t at) {
  const auto byte = [&](std::size_t i) {
    return i < text.size() ? static_cast<unsigned char>(text[i]) : 0u;
  };
  const unsigned lead = byte(at);
  if (lead < 0x80) {
    return 1;
  }
  const std::size_t length = lead >= 0xC2 && lead <= 0xDF   ? 2
                             : lead >= 0xE0 && lead <= 0xEF ? 3
                             : lead >= 0xF0 && lead <= 0xF4 ? 4
                                                            : 0;
  // The first continuation byte excludes long forms, surrogates and what lies
  // above U+10FFFF.
  const unsigned low = lead == 0xE0 ? 0xA0 : lead == 0xF0 ? 0x90 : 0x80;
  const unsigned high = lead == 0xED ? 0x9F : lead == 0xF4 ? 0x8F : 0xBF;
  for (std::size_t i = 1; i < length; ++i) {
    const unsigned next = byte(at + i);
    if (next < (i == 1 ? low : 0x80) || next > (i == 1 ? high : 0xBF)) {
      return 0;
    }
  }
  return length;
}

/// @p text with a question mark for every byte that is no UTF-8. A message
/// that fills its array can end within a character.
std::string asUtf8(std::string text) {
  for (std::size_t at = 0; at < text.size();) {
    const std::size_t length = characterLength(text, at);
    if (length == 0) {
      text[at] = '?';
    }
    at += std::max<std::size_t>(length, 1);
  }
  return text;
}

} // namespace

std::string *collectEngineMessages(std::string *lines) {
  return std::exchange(collected, lines);
}

void showEngineMessage(const char *engine, const char *message) {
  std::string line = std::string(engine) + ": " + message;
  std::replace_if(
      line.begin(), line.end(),
      [](unsigned char c) { return c < 0x20 || c == 0x7f; }, ' ');
  if (collected != nullptr) {
    const std::string text = asUtf8(line);
    // Two terms of a sum can use one engine, which says the same twice.
    if (('\n' + *collected + '\n').find('\n' + text + '\n') ==
        std::string::npos) {
      *collected += (collected->empty() ? "" : "\n") + text;
    }
  }

  // Leaked, so that an evaluation during static destruction can still use it.
  static auto &mutex = *new std::mutex;
  static auto &shown = *new std::set<std::string>;
  const std::lock_guard<std::mutex> lock(mutex);
  if (shown.insert(line).second) {
    std::fprintf(stderr, "rgpot: %s\n", line.c_str());
    std::fflush(stderr);
  }
}

} // namespace rgpot::abi
