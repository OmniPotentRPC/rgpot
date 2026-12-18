#pragma once
// MIT License
// Copyright 2023--present rgpot developers

#include <string>

namespace rgpot::spec {

/// A directory that already ends in '/' or '\\' is concatenated as
/// written, unless it starts with the \\?\ prefix. On Windows a bare
/// drive such as C: stays drive-relative: C:engine.dll names that
/// drive's working directory, and C:/engine.dll names the drive root,
/// which LoadLibrary rejects. A \\?\ directory has every '/' rewritten
/// to '\\'. Trailing separators are removed and exactly one '\\' is
/// placed before the file name. That prefix does not treat '/' as a
/// separator, and a doubled '\\' does not load. Every other directory,
/// including an ordinary UNC path, is joined with '/'. POSIX keeps
/// that slash.
inline std::string join_plugin_dir(const std::string &dir, const char *file) {
  if (dir.empty()) {
    return file;
  }
#if defined(_WIN32) || defined(_WIN64)
  if (dir.size() >= 4 && dir[0] == '\\' && dir[1] == '\\' && dir[2] == '?' &&
      dir[3] == '\\') {
    std::string normalized = dir;
    for (char &ch : normalized) {
      if (ch == '/') {
        ch = '\\';
      }
    }
    while (!normalized.empty() && normalized.back() == '\\') {
      normalized.pop_back();
    }
    normalized.push_back('\\');
    return normalized + file;
  }
#endif
  const char last = dir.back();
  if (last == '/' || last == '\\') {
    return dir + file;
  }
#if defined(_WIN32) || defined(_WIN64)
  if (dir.size() == 2 && dir[1] == ':' &&
      ((dir[0] >= 'A' && dir[0] <= 'Z') || (dir[0] >= 'a' && dir[0] <= 'z'))) {
    return dir + file;
  }
#endif
  return dir + "/" + file;
}

} // namespace rgpot::spec
