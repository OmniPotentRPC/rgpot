// MIT License
// Copyright 2023--present rgpot developers

#include "host_version.hpp"
#include "libcp2k.h"

#include <climits>
#include <cstdio>
#include <cstdlib>
#include <cstring>

namespace {

int fail(const char *msg) {
  std::fprintf(stderr, "host release: %s\n", msg);
  return 1;
}

bool filled_with_x(const char *buf, std::size_t n) {
  for (std::size_t i = 0; i < n; ++i) {
    if (buf[i] != 'x') {
      return false;
    }
  }
  return true;
}

} // namespace

int main() {
  using rgpot::gromacs::host_release_requested;
  using rgpot::gromacs::kHostReleaseEnv;
  using rgpot::gromacs::kHostReleaseToken;
  using rgpot::gromacs::write_reported_version;

  if (std::strcmp(kHostReleaseEnv, "RGPOT_HOST_RELEASE") != 0) {
    return fail("env name");
  }
  if (std::strcmp(kHostReleaseToken, "CP2K version 2026.1") != 0) {
    return fail("token");
  }
  if (host_release_requested(nullptr) || host_release_requested("") ||
      host_release_requested("0") || host_release_requested("01") ||
      host_release_requested("10") || host_release_requested("1 ") ||
      host_release_requested("true")) {
    return fail("request must be exactly 1");
  }
  if (!host_release_requested("1")) {
    return fail("1 selects the token");
  }

  char buf[100];
  std::memset(buf, 'x', sizeof(buf));
  write_reported_version(buf, 0, "1", "3.8.0");
  if (!filled_with_x(buf, sizeof(buf))) {
    return fail("length zero writes nothing");
  }
  write_reported_version(buf, -1, "1", "3.8.0");
  if (!filled_with_x(buf, sizeof(buf))) {
    return fail("length -1 writes");
  }
  write_reported_version(buf, INT_MIN, "1", "3.8.0");
  if (!filled_with_x(buf, sizeof(buf))) {
    return fail("length INT_MIN writes");
  }
  write_reported_version(nullptr, 8, "1", "3.8.0");
  write_reported_version(nullptr, -1, "1", "3.8.0");
  write_reported_version(nullptr, INT_MIN, "1", "3.8.0");

  write_reported_version(buf, 100, nullptr, "3.8.0");
  if (std::strcmp(buf, "rgpot 3.8.0") != 0) {
    return fail("native");
  }
  write_reported_version(buf, 100, "0", "3.8.0");
  if (std::strcmp(buf, "rgpot 3.8.0") != 0) {
    return fail("other value stays native");
  }
  write_reported_version(buf, 100, "1", "3.8.0");
  if (std::strcmp(buf, "CP2K version 2026.1") != 0) {
    return fail("host token");
  }
  write_reported_version(buf, 8, "1", "3.8.0");
  if (std::strcmp(buf, "CP2K ve") != 0) {
    return fail("token is cut to fit");
  }
  write_reported_version(buf, 8, nullptr, "3.8.0");
  if (std::strcmp(buf, "rgpot 3") != 0) {
    return fail("native text is cut to fit");
  }

  if (unsetenv(kHostReleaseEnv) != 0) {
    return fail("clear host release");
  }
  std::memset(buf, 'x', sizeof(buf));
  cp2k_get_version(buf, static_cast<int>(sizeof(buf)));
  if (std::strncmp(buf, "rgpot ", 6) != 0) {
    return fail("export native");
  }
  if (setenv(kHostReleaseEnv, "1", 1) != 0) {
    return fail("set host release");
  }
  std::memset(buf, 'x', sizeof(buf));
  cp2k_get_version(buf, static_cast<int>(sizeof(buf)));
  if (std::strcmp(buf, "CP2K version 2026.1") != 0) {
    return fail("export token");
  }
  std::memset(buf, 'x', sizeof(buf));
  cp2k_get_version(buf, 8);
  if (std::strcmp(buf, "CP2K ve") != 0) {
    return fail("export token is cut to fit");
  }
  std::memset(buf, 'x', sizeof(buf));
  cp2k_get_version(buf, 0);
  if (!filled_with_x(buf, sizeof(buf))) {
    return fail("export length zero writes");
  }
  cp2k_get_version(buf, -1);
  if (!filled_with_x(buf, sizeof(buf))) {
    return fail("export length -1 writes");
  }
  cp2k_get_version(buf, INT_MIN);
  if (!filled_with_x(buf, sizeof(buf))) {
    return fail("export length INT_MIN writes");
  }
  cp2k_get_version(nullptr, 8);
  cp2k_get_version(nullptr, -1);
  cp2k_get_version(nullptr, INT_MIN);
  if (setenv(kHostReleaseEnv, "true", 1) != 0) {
    return fail("set other value");
  }
  cp2k_get_version(buf, static_cast<int>(sizeof(buf)));
  if (std::strncmp(buf, "rgpot ", 6) != 0) {
    return fail("export other value stays native");
  }
  if (unsetenv(kHostReleaseEnv) != 0) {
    return fail("clear host release");
  }
  return 0;
}
