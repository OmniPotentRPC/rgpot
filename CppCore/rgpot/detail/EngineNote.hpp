#pragma once
// MIT License
// Copyright 2023--present rgpot developers

#include <algorithm>
#include <cstddef>
#include <string>
#include <string_view>

#include "rgpot/rgpot_api.h"

#if defined(_WIN32)
#define RGPOT_ENGINE_NOTE_API
#else
#define RGPOT_ENGINE_NOTE_API __attribute__((visibility("default")))
#endif

namespace rgpot::abi {

/// Writes one line `rgpot: <engine>: <message>` to standard error, the first
/// time that a process passes this engine and message. librgpot defines it
/// for itself and for the engine plugins, which contain frontends of their
/// own, so that both share one list of the messages already shown.
RGPOT_ENGINE_NOTE_API void showEngineMessage(const char *engine,
                                             const char *message);

/// From now on appends to @p lines what engines say to the calling thread, one
/// line `<engine>: <message>` in UTF-8 for each message, also for one that was
/// shown before. Null stops it. Returns what was in place before.
RGPOT_API std::string *collectEngineMessages(std::string *lines);

} // namespace rgpot::abi

namespace rgpot::detail {

/// Keeps what engines say to this thread while it is in scope.
class EngineMessages {
public:
  EngineMessages() : m_before(abi::collectEngineMessages(&m_lines)) {}
  ~EngineMessages() { abi::collectEngineMessages(m_before); }
  EngineMessages(const EngineMessages &) = delete;
  EngineMessages &operator=(const EngineMessages &) = delete;

  /// One line for each message, without a newline at the end.
  [[nodiscard]] const std::string &lines() const { return m_lines; }

private:
  std::string m_lines;
  std::string *m_before;
};

/// Shows a message that an engine library returned with a successful result.
/// An empty message and "ok" say nothing and are not shown. Any other message
/// is shown once per process for each engine, however many instances and
/// threads receive it.
inline void noteEngineMessage(std::string_view engine,
                              std::string_view message) {
  if (!message.empty() && message != "ok") {
    abi::showEngineMessage(std::string(engine).c_str(),
                           std::string(message).c_str());
  }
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
