#pragma once
// MIT License
// Copyright 2023--present rgpot developers

#ifdef _WIN32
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

/// Whether the test runs under Wine, whose ntdll exports wine_get_version. A
/// native ntdll does not. WINEPREFIX and WINELOADERNOEXEC are no evidence.
inline bool running_under_wine() {
#ifdef _WIN32
  const HMODULE ntdll = GetModuleHandleA("ntdll.dll");
  return ntdll && GetProcAddress(ntdll, "wine_get_version");
#else
  return false;
#endif
}

} // namespace rgpot::test
