#pragma once
// MIT License
// Copyright 2023--present rgpot developers
//
// A host may parse a library version string and treat a string it does not
// recognize as a stricter runtime. The native text names this library.
// RGPOT_HOST_RELEASE set to exactly 1 asks for the release token a host
// grammar already accepts. The energy and the forces do not read this choice.

#include <cstddef>
#include <cstdio>

namespace rgpot::gromacs {

inline constexpr const char kHostReleaseEnv[] = "RGPOT_HOST_RELEASE";
inline constexpr const char kHostReleaseToken[] = "CP2K version 2026.1";

inline bool host_release_requested(const char *value) noexcept {
  return value != nullptr && value[0] == '1' && value[1] == '\0';
}

inline void write_reported_version(char *dest, int length, const char *request,
                                   const char *project_version) noexcept {
  if (dest == nullptr || length <= 0) {
    return;
  }
  if (host_release_requested(request)) {
    std::snprintf(dest, static_cast<std::size_t>(length), "%s", kHostReleaseToken);
    return;
  }
  std::snprintf(dest, static_cast<std::size_t>(length), "rgpot %s",
                project_version != nullptr ? project_version : "");
}

} // namespace rgpot::gromacs
