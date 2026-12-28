#pragma once
// MIT License
// Copyright 2023--present rgpot developers

#include "rgpot/ParamHash.hpp"

#include <cstdint>
#include <filesystem>
#include <string>
#include <system_error>

namespace rgpot {

/**
 * @brief The file behind a path, for a result-cache key.
 *
 * An engine library or a model file can be replaced at its path while a
 * stored cache stays. The size and the modification time tell the new file
 * from the old one without reading it. A copy that keeps both is not seen.
 */
struct FileRecord {
  /// The path with links resolved, or as given when it names no file.
  std::string path;
  std::uint64_t size = 0;
  std::int64_t modified = 0;

  bool operator==(const FileRecord &) const = default;

  void addTo(Fnv1a &key) const noexcept {
    key.str(path);
    key.u64(size);
    key.i64(modified);
  }
};

/// Records the file that @p given names now.
inline FileRecord fileRecord(const std::filesystem::path &given) {
  namespace fs = std::filesystem;
  const auto text = [](const fs::path &path) {
    const auto utf8 = path.u8string();
    return std::string(utf8.begin(), utf8.end());
  };
  std::error_code error;
  const fs::path file = fs::canonical(given, error);
  if (error) {
    return {.path = text(given)};
  }
  FileRecord record{.path = text(file)};
  if (const auto size = fs::file_size(file, error); !error) {
    record.size = size;
  }
  if (const auto time = fs::last_write_time(file, error); !error) {
    record.modified = static_cast<std::int64_t>(time.time_since_epoch().count());
  }
  return record;
}

} // namespace rgpot
