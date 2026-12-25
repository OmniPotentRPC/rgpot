#pragma once
// MIT License
// Copyright 2023--present rgpot developers

/**
 * @brief The fields of a params message that a backend has no use for.
 */

#include <stdexcept>
#include <string>

namespace rgpot::rpc {

/// Collects the fields that were set and that the backend does not read, so
/// that it refuses them instead of running another calculation than the one
/// asked for.
class UnreadFields {
public:
  void add(bool given, const char *name) {
    if (given) {
      m_names += (m_names.empty() ? "" : ", ") + std::string(name);
    }
  }

  /// Throws std::invalid_argument "<reader> does not take <params> <fields>".
  void refuse(const std::string &reader, const std::string &params) const {
    if (!m_names.empty()) {
      throw std::invalid_argument(reader + " does not take " + params + " " + m_names);
    }
  }

private:
  std::string m_names;
};

} // namespace rgpot::rpc
