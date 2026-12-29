// MIT License
// Copyright 2023--present rgpot developers
//
// Move one library that a build copied beside this executable out of the
// way, and put it back. A missing-library case names an environment path
// that does not exist, and the beside candidate has to miss as well.
// The name is the one the loader opens on this platform.

#pragma once

#include "rgpot/plugin/DynLib.hpp"

#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <stdexcept>
#include <string>
#include <system_error>
#include <vector>

#if defined(__linux__)
#include <unistd.h>
#elif defined(__APPLE__)
#include <mach-o/dyld.h>
#elif defined(_WIN32)
#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN
#endif
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
// minwindef.h defines far and near as empty legacy macros.
#undef far
#undef near
#endif

namespace rgpot::test {

/// linkcell.dll / minimage.dll on Windows, lib*.dylib on macOS, lib*.so
/// elsewhere. The loaders use this same stem and extension.
inline std::string besideLibraryName(const char *stem) {
#ifdef _WIN32
  return std::string(stem) + rgpot::plugin::dynlib::so_extension();
#else
  return std::string("lib") + stem + rgpot::plugin::dynlib::so_extension();
#endif
}

/// The library of the prefix this build installs into, or an empty string
/// when nothing is installed there. The loaders look at it last.
inline std::string installedLibrary(const char *stem) {
#ifdef RGPOT_INSTALL_LIBDIR
  const std::string path = RGPOT_INSTALL_LIBDIR + besideLibraryName(stem);
  std::error_code ec;
  if (std::filesystem::exists(path, ec)) {
    return path;
  }
#else
  (void)stem;
#endif
  return {};
}

inline std::string executablePath() {
#if defined(__linux__)
  // readlink writes at most the buffer size and does not say whether the
  // path continued. A full buffer is retried with a larger one.
  std::vector<char> buf(256);
  for (;;) {
    const ssize_t n = ::readlink("/proc/self/exe", buf.data(), buf.size());
    if (n < 0) {
      return {};
    }
    if (static_cast<std::size_t>(n) < buf.size()) {
      return std::string(buf.data(), static_cast<std::size_t>(n));
    }
    if (buf.size() >= (std::size_t{1} << 20)) {
      return {};
    }
    buf.resize(buf.size() * 2);
  }
#elif defined(__APPLE__)
  char probe[1];
  std::uint32_t size = 1;
  if (_NSGetExecutablePath(probe, &size) == 0) {
    return probe;
  }
  std::vector<char> buf(size);
  if (_NSGetExecutablePath(buf.data(), &size) != 0) {
    return {};
  }
  std::error_code ec;
  const std::filesystem::path resolved =
      std::filesystem::canonical(buf.data(), ec);
  if (ec) {
    return buf.data();
  }
  return resolved.string();
#elif defined(_WIN32)
  std::vector<wchar_t> buf(MAX_PATH);
  for (;;) {
    const DWORD n = ::GetModuleFileNameW(
        nullptr, buf.data(), static_cast<DWORD>(buf.size()));
    if (n == 0) {
      return {};
    }
    if (n < buf.size()) {
      return std::filesystem::path(buf.data(), buf.data() + n).string();
    }
    if (buf.size() >= (std::size_t{1} << 20)) {
      return {};
    }
    buf.resize(buf.size() * 2);
  }
#else
  return {};
#endif
}

class HideBeside {
 public:
  explicit HideBeside(const char *name) {
    const std::string exe = executablePath();
    if (exe.empty() || name == nullptr || name[0] == '\0') {
      return;
    }
    live_ = std::filesystem::path(exe).parent_path() / name;
    std::error_code ec;
    if (!std::filesystem::is_regular_file(live_, ec)) {
      live_.clear();
      return;
    }
    held_ = live_;
    held_ += ".held";
    std::filesystem::rename(live_, held_, ec);
    if (ec) {
      throw std::runtime_error("hiding " + live_.string() + " failed: " +
                               ec.message());
    }
  }

  HideBeside(const HideBeside &) = delete;
  HideBeside &operator=(const HideBeside &) = delete;

  ~HideBeside() {
    if (held_.empty()) {
      return;
    }
    std::error_code ec;
    std::filesystem::rename(held_, live_, ec);
    if (!ec) {
      return;
    }
    std::fprintf(stderr, "restoring %s failed: %s\n", live_.string().c_str(),
                 ec.message().c_str());
    std::abort();
  }

 private:
  std::filesystem::path live_;
  std::filesystem::path held_;
};

}  // namespace rgpot::test
