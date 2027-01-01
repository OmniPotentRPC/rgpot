#pragma once
// MIT License
// Copyright 2023--present rgpot developers

#include "rgpot/plugin/DynLib.hpp"

#include <cstddef>
#include <cstdio>
#include <cstring>

#if defined(__linux__)
#include <sys/auxv.h>
#include <unistd.h>
#endif

namespace rgpot::plugin {

/// The directory of the image (program or shared library) that holds
/// `address`, with a trailing separator, into `out`. `out` is empty when the
/// platform cannot say or the path does not fit.
///
/// For a program started through a symbolic link, macOS gives the directory of
/// the program and not of the link. Linux gives the directory of the link while
/// the name it was started with leads there, and otherwise that of the program.
///
/// It takes no std::string, because the minimage loader must not have one.
inline void imageDirectory(const void *address, char *out,
                           std::size_t cap) noexcept {
  if (cap == 0) {
    return;
  }
  out[0] = '\0';
#ifdef _WIN32
  HMODULE module = nullptr;
  if (!GetModuleHandleExA(GET_MODULE_HANDLE_EX_FLAG_FROM_ADDRESS |
                              GET_MODULE_HANDLE_EX_FLAG_UNCHANGED_REFCOUNT,
                          static_cast<LPCSTR>(address), &module)) {
    return;
  }
  const DWORD len = GetModuleFileNameA(module, out, static_cast<DWORD>(cap));
  if (len == 0 || len >= cap) {
    out[0] = '\0';
    return;
  }
#else
  Dl_info info{};
  if (dladdr(address, &info) == 0 || info.dli_fname == nullptr) {
    return;
  }
  const int len = std::snprintf(out, cap, "%s", info.dli_fname);
  if (len < 0 || static_cast<std::size_t>(len) >= cap) {
    out[0] = '\0';
    return;
  }
#if defined(__linux__)
  // For the program itself dladdr gives argv[0]. The shell sets that to the
  // bare name for a program it finds on PATH, and a relative one stops
  // naming the file once the program changes its directory.
  if (std::strchr(out, '/') == nullptr || access(out, F_OK) != 0) {
    Dl_info program{};
    const void *headers = reinterpret_cast<const void *>(getauxval(AT_PHDR));
    if (headers != nullptr && dladdr(headers, &program) != 0 &&
        program.dli_fbase == info.dli_fbase) {
      const ssize_t n = readlink("/proc/self/exe", out, cap - 1);
      out[n > 0 && static_cast<std::size_t>(n) < cap - 1 ? n : 0] = '\0';
    }
  }
#endif
#endif
  char *slash = std::strrchr(out, '/');
#ifdef _WIN32
  char *back = std::strrchr(out, '\\');
  if (back != nullptr && (slash == nullptr || back > slash)) {
    slash = back;
  }
#endif
  if (slash == nullptr) {
    out[0] = '\0';
    return;
  }
  slash[1] = '\0';
}

} // namespace rgpot::plugin
