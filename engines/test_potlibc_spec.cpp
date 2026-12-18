// MIT License
// Copyright 2023--present rgpot developers
//
// potlibc is a pot_spec name that dlopens libpotlibc_engine.so.
// These cases run with no potlibc install: one reports a missing plugin,
// and one drives a fixture library that speaks the engine ABI.

#include "pot_spec.hpp"
#include "potlibc_join.hpp"

#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <stdexcept>
#include <string>
#if defined(_WIN32)
#include "rgpot/abi/DynLib.hpp"
#include "rgpot/engine_c_abi.h"

#include <climits>
#include <process.h>
#else
#include <unistd.h>
#endif

namespace {

int set_env(const char *name, const char *value) {
#if defined(_WIN32)
  return _putenv_s(name, value == nullptr ? "" : value);
#else
  if (value == nullptr) {
    return unsetenv(name);
  }
  return setenv(name, value, 1);
#endif
}

const char *plugin_filename() {
#if defined(_WIN32)
  return "potlibc_engine.dll";
#elif defined(__APPLE__)
  return "libpotlibc_engine.dylib";
#else
  return "libpotlibc_engine.so";
#endif
}

int fail(const std::string &why) {
  std::fprintf(stderr, "potlibc_spec: %s\n", why.c_str());
  return 1;
}

class Env {
public:
  Env(const char *name, const char *value) : name_(name) {
    const char *old = std::getenv(name);
    if (old != nullptr) {
      had_ = true;
      old_ = old;
    }
    if (set_env(name, value) != 0) {
      std::fprintf(stderr, "potlibc_spec: could not set %s\n", name);
      std::exit(1);
    }
  }

  ~Env() {
    if (had_) {
      set_env(name_.c_str(), old_.c_str());
    } else {
      set_env(name_.c_str(), nullptr);
    }
  }

  Env(const Env &) = delete;
  Env &operator=(const Env &) = delete;

private:
  std::string name_;
  std::string old_;
  bool had_ = false;
};

bool has(const std::string &text, const char *needle) {
  return text.find(needle) != std::string::npos;
}

int expect_error(const rgpot::spec::Built &built, const char *needle) {
  if (built.pot) {
    return fail(std::string("expected an error containing ") + needle);
  }
  if (!has(built.error, needle)) {
    return fail(built.error + " (missing '" + needle + "')");
  }
  return 0;
}

int expect_joined(const char *dir, const char *file, const char *want) {
  const std::string got = rgpot::spec::join_plugin_dir(dir, file);
  if (got != want) {
    return fail(std::string(dir) + " + " + file + " joined as " + got);
  }
  return 0;
}

#if defined(_WIN32)
std::wstring acp_wide(const std::string &text) {
  if (text.empty() || text.size() > static_cast<std::size_t>(INT_MAX)) {
    return {};
  }
  const int bytes = static_cast<int>(text.size());
  const int needed =
      MultiByteToWideChar(CP_ACP, 0, text.data(), bytes, nullptr, 0);
  if (needed <= 0) {
    return {};
  }
  std::wstring wide(static_cast<std::size_t>(needed), L'\0');
  const int written = MultiByteToWideChar(CP_ACP, 0, text.data(), bytes,
                                          wide.data(), needed);
  if (written != needed) {
    return {};
  }
  return wide;
}

// Meson passes the fixture as a host path. Wine maps the Unix root to Z:.
std::string windows_source(std::string path) {
  if (!path.empty() && path[0] == '/') {
    path.insert(0, "Z:");
  }
  for (char &ch : path) {
    if (ch == '/') {
      ch = '\\';
    }
  }
  return path;
}

// LoadLibraryA rejects a \\?\ path of 261 characters or more. The
// directory search opens that joined name through DynLib.
int load_long_extended_path(const std::string &fixture) {
  const char *file = "potlibc_engine.dll";
  std::string directory = "\\\\?\\C:\\rgpot-long\\";
  directory += std::to_string(GetCurrentProcessId());
  directory.push_back('-');
  // 287 is past the LoadLibraryA limit. The last component stays under
  // the 255-character Windows component limit.
  constexpr std::size_t joined_len = 287;
  const std::size_t dir_len = joined_len - 1 - std::strlen(file);
  if (directory.size() >= dir_len) {
    return fail("the long directory prefix is already too long");
  }
  directory.append(dir_len - directory.size(), 'b');
  const auto slash = directory.find_last_of('\\');
  if (slash == std::string::npos || directory.size() - slash - 1 > 255) {
    return fail("the long directory component exceeds 255 characters");
  }
  const std::string joined = rgpot::spec::join_plugin_dir(directory, file);
  const std::string expect = directory + "\\" + file;
  if (joined != expect || joined.size() < 261) {
    return fail("joined long path is " + std::to_string(joined.size()) +
                " characters: " + joined);
  }
  const std::wstring root = acp_wide("\\\\?\\C:\\rgpot-long");
  if (root.empty() || (CreateDirectoryW(root.c_str(), nullptr) == 0 &&
                       GetLastError() != ERROR_ALREADY_EXISTS)) {
    return fail("could not create C:\\rgpot-long");
  }
  const std::wstring wide_dir = acp_wide(directory);
  if (wide_dir.empty() || (CreateDirectoryW(wide_dir.c_str(), nullptr) == 0 &&
                           GetLastError() != ERROR_ALREADY_EXISTS)) {
    return fail("could not create the long directory");
  }
  const std::wstring wide_src = acp_wide(windows_source(fixture));
  const std::wstring wide_dst = acp_wide(joined);
  if (wide_src.empty() || wide_dst.empty() ||
      CopyFileW(wide_src.c_str(), wide_dst.c_str(), FALSE) == 0) {
    return fail("could not copy the fixture onto the long path (" +
                std::to_string(GetLastError()) + ")");
  }
  {
    rgpot::DynLib lib;
    try {
      lib.open(joined, false);
    } catch (const std::exception &err) {
      return fail(err.what());
    }
    using AbiVersion = int (*)();
    const auto abi = lib.sym<AbiVersion>("rgpot_engine_abi_version");
    if (abi() != RGPOT_ENGINE_ABI_VERSION) {
      return fail("the long path loaded the wrong engine ABI");
    }
  }
  const Env full("RGPOT_POTLIBC_ENGINE", nullptr);
  const Env dir("POTLIBC_PLUGIN_DIR", directory.c_str());
  const rgpot::spec::Built built =
      rgpot::spec::build("potlibc", {{"id", "fixture"}}, 0.0);
  if (!built.pot) {
    return fail(built.error);
  }
  const double pos[3] = {1.0, -1.0, 0.5};
  const int z[1] = {1};
  const double box[9] = {10, 0, 0, 0, 10, 0, 0, 0, 10};
  double forces[3] = {};
  rgpot::ForceOut got{};
  got.F = forces;
  const rgpot::ForceInput in{1, pos, z, box, false};
  built.eval(in, &got);
  if (got.energy != 0.5 || forces[0] != -1.0 || forces[1] != 1.0 ||
      forces[2] != -0.5) {
    return fail("a long \\\\?\\ path did not load the fixture");
  }
  DeleteFileW(wide_dst.c_str());
  RemoveDirectoryW(wide_dir.c_str());
  return 0;
}
#endif

} // namespace

int main(int argc, char **argv) {
  if (argc != 2) {
    std::fprintf(stderr, "usage: test_potlibc_spec <fixture-library>\n");
    return 2;
  }
  const std::string fixture = argv[1];
  if (rgpot::spec::names().find("potlibc") == std::string::npos) {
    return fail("names() has no potlibc");
  }

  {
    const Env full("RGPOT_POTLIBC_ENGINE", nullptr);
    const Env dir("POTLIBC_PLUGIN_DIR", nullptr);
    const rgpot::spec::Built missing =
        rgpot::spec::build("potlibc", {{"id", "h3lsth"}}, 0.0);
    if (expect_error(missing, "RGPOT_POTLIBC_ENGINE") != 0 ||
        expect_error(missing, "POTLIBC_PLUGIN_DIR") != 0) {
      return 1;
    }
    const rgpot::spec::Built no_id = rgpot::spec::build("potlibc", {}, 0.0);
    if (expect_error(no_id, "potlibc needs id") != 0) {
      return 1;
    }
    const std::string too_long(128, 'a');
    const rgpot::spec::Built over =
        rgpot::spec::build("potlibc", {{"id", too_long}}, 0.0);
    if (expect_error(over, "longer than 127") != 0) {
      return 1;
    }
    const rgpot::spec::Built color = rgpot::spec::build(
        "potlibc", {{"id", "fixture"}, {"color", "red"}}, 0.0);
    if (expect_error(color, "takes no option color") != 0) {
      return 1;
    }
    const rgpot::spec::Built negative =
        rgpot::spec::build("potlibc", {{"id", "fixture"}, {"atoms", "-1"}}, 0.0);
    if (expect_error(negative, "atoms must be >= 0") != 0) {
      return 1;
    }
  }

  {
    const Env full("RGPOT_POTLIBC_ENGINE", "/no/such/libpotlibc_engine.so");
    const Env dir("POTLIBC_PLUGIN_DIR", nullptr);
    const rgpot::spec::Built missing =
        rgpot::spec::build("potlibc", {{"id", "h3lsth"}}, 0.0);
    if (expect_error(missing, "did not open") != 0 ||
        expect_error(missing, "/no/such/libpotlibc_engine.so") != 0) {
      return 1;
    }
  }

  {
    const Env full("RGPOT_POTLIBC_ENGINE", fixture.c_str());
    const Env dir("POTLIBC_PLUGIN_DIR", "/no/such/plugin-dir");
    const rgpot::spec::Built unknown =
        rgpot::spec::build("potlibc", {{"id", "h3lsth"}}, 0.0);
    if (expect_error(unknown, "unknown potlibc surface h3lsth") != 0) {
      return 1;
    }
    const rgpot::spec::Built counted =
        rgpot::spec::build("potlibc", {{"id", "fixture"}, {"atoms", "99"}}, 0.0);
    if (expect_error(counted, "atom count 99 is refused") != 0) {
      return 1;
    }

    const rgpot::spec::Built built =
        rgpot::spec::build("POTLIBC", {{"id", "fixture"}}, 0.0);
    if (!built.pot) {
      return fail(built.error);
    }
    if (built.pot->caps().stress || built.pot->caps().periodic) {
      return fail("potlibc advertised stress or periodic boundaries");
    }
    const double pos[6] = {0.5, 1.0, -2.0, 0.25, 0.0, 0.0};
    const int z[2] = {1, 1};
    const double box[9] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    double forces[6] = {};
    rgpot::ForceOut out{};
    out.F = forces;
    const rgpot::ForceInput in{2, pos, z, box, false};
    built.eval(in, &out);
    double expect_forces[6];
    double expect_energy = 0.0;
    for (int i = 0; i < 6; ++i) {
      expect_energy += pos[i];
      expect_forces[i] = -pos[i];
    }
    if (out.energy != expect_energy || out.variance != 0.0 ||
        out.has_stress != 0 ||
        std::memcmp(forces, expect_forces, sizeof forces) != 0) {
      return fail("fixture energy or forces were converted or dropped");
    }

    double null_forces[6] = {};
    rgpot::ForceOut null_out{};
    null_out.F = null_forces;
    const rgpot::ForceInput no_cell{2, pos, z, nullptr, false};
    try {
      built.eval(no_cell, &null_out);
      return fail("a null cell was accepted");
    } catch (const std::invalid_argument &err) {
      if (std::strstr(err.what(), "cell") == nullptr) {
        return fail(err.what());
      }
    }
  }

  const std::filesystem::path plugin_dir =
      std::filesystem::temp_directory_path() /
      ("rgpot-potlibc-spec-" +
       std::to_string(static_cast<long long>(
#if defined(_WIN32)
           _getpid()
#else
           getpid()
#endif
           )));
  std::filesystem::create_directories(plugin_dir);
  const std::filesystem::path copied = plugin_dir / plugin_filename();
  std::filesystem::copy_file(fixture, copied,
                             std::filesystem::copy_options::overwrite_existing);
  const std::string plugin_dir_text = plugin_dir.string();
  {
    const std::string bare = std::filesystem::path(fixture).filename().string();
    const Env full("RGPOT_POTLIBC_ENGINE", bare.c_str());
    const Env dir("POTLIBC_PLUGIN_DIR", plugin_dir_text.c_str());
    const rgpot::spec::Built refused =
        rgpot::spec::build("potlibc", {{"id", "fixture"}}, 0.0);
    if (expect_error(refused, "bare library name") != 0) {
      return 1;
    }
    if (has(refused.error, "did not open") ||
        has(refused.error, plugin_dir_text.c_str())) {
      return fail(
          "a bare library name was opened or fell back to POTLIBC_PLUGIN_DIR");
    }
  }
  {
    const Env full("RGPOT_POTLIBC_ENGINE", plugin_filename());
    const Env dir("POTLIBC_PLUGIN_DIR", plugin_dir_text.c_str());
    const rgpot::spec::Built refused =
        rgpot::spec::build("potlibc", {{"id", "fixture"}}, 0.0);
    if (expect_error(refused, "bare library name") != 0) {
      return 1;
    }
    if (has(refused.error, "did not open")) {
      return fail("a bare soname was passed to dlopen");
    }
  }
  {
    const Env full("RGPOT_POTLIBC_ENGINE", "C:potlibc_engine.dll");
    const Env dir("POTLIBC_PLUGIN_DIR", plugin_dir_text.c_str());
    const rgpot::spec::Built refused =
        rgpot::spec::build("potlibc", {{"id", "fixture"}}, 0.0);
    if (expect_error(refused, "bare library name") != 0 ||
        expect_error(refused, "C:potlibc_engine.dll") != 0) {
      return 1;
    }
    if (has(refused.error, "did not open") ||
        has(refused.error, plugin_dir_text.c_str())) {
      return fail("C:potlibc_engine.dll was opened or fell back to "
                  "POTLIBC_PLUGIN_DIR");
    }
  }
  {
    const Env full("RGPOT_POTLIBC_ENGINE", nullptr);
    const Env dir("POTLIBC_PLUGIN_DIR", plugin_dir_text.c_str());
    const rgpot::spec::Built built =
        rgpot::spec::build("potlibc", {{"id", "fixture"}, {"atoms", "3"}}, 0.0);
    if (!built.pot) {
      return fail(built.error);
    }
    const double pos[3] = {1.0, -1.0, 0.5};
    const int z[1] = {1};
    const double box[9] = {10, 0, 0, 0, 10, 0, 0, 0, 10};
    double forces[3] = {};
    rgpot::ForceOut out{};
    out.F = forces;
    const rgpot::ForceInput in{1, pos, z, box, false};
    built.eval(in, &out);
    if (out.energy != 0.5 || forces[0] != -1.0 || forces[1] != 1.0 ||
        forces[2] != -0.5) {
      return fail("POTLIBC_PLUGIN_DIR did not load the fixture");
    }
  }
  {
    std::string slashed = plugin_dir_text;
    const char sep =
#if defined(_WIN32)
        slashed.find('\\') != std::string::npos ? '\\' :
#endif
                                                 '/';
    if (slashed.back() != '/' && slashed.back() != '\\') {
      slashed.push_back(sep);
    }
    const Env full("RGPOT_POTLIBC_ENGINE", nullptr);
    const Env dir("POTLIBC_PLUGIN_DIR", slashed.c_str());
    const rgpot::spec::Built built =
        rgpot::spec::build("potlibc", {{"id", "fixture"}}, 0.0);
    if (!built.pot) {
      return fail(built.error);
    }
    const double pos[3] = {1.0, -1.0, 0.5};
    const int z[1] = {1};
    const double box[9] = {10, 0, 0, 0, 10, 0, 0, 0, 10};
    double forces[3] = {};
    rgpot::ForceOut out{};
    out.F = forces;
    const rgpot::ForceInput in{1, pos, z, box, false};
    built.eval(in, &out);
    if (out.energy != 0.5 || forces[0] != -1.0 || forces[1] != 1.0 ||
        forces[2] != -0.5) {
      return fail("a trailing separator hid the engine");
    }
  }
#if defined(_WIN32)
  {
    const std::filesystem::path alt = plugin_dir / "fallback";
    std::filesystem::create_directories(alt);
    const std::filesystem::path bogus = alt / "potlibc_engine.dll";
    std::FILE *out = std::fopen(bogus.string().c_str(), "wb");
    if (out == nullptr) {
      return fail("could not write a bogus potlibc_engine.dll");
    }
    std::fputs("not a dll\n", out);
    std::fclose(out);
    std::filesystem::copy_file(
        fixture, alt / "libpotlibc_engine.dll",
        std::filesystem::copy_options::overwrite_existing);
    const Env full("RGPOT_POTLIBC_ENGINE", nullptr);
    const Env dir("POTLIBC_PLUGIN_DIR", alt.string().c_str());
    const rgpot::spec::Built built =
        rgpot::spec::build("potlibc", {{"id", "fixture"}}, 0.0);
    if (!built.pot) {
      return fail(built.error);
    }
    const double pos[3] = {1.0, -1.0, 0.5};
    const int z[1] = {1};
    const double box[9] = {10, 0, 0, 0, 10, 0, 0, 0, 10};
    double forces[3] = {};
    rgpot::ForceOut got{};
    got.F = forces;
    const rgpot::ForceInput in{1, pos, z, box, false};
    built.eval(in, &got);
    if (got.energy != 0.5 || forces[0] != -1.0 || forces[1] != 1.0 ||
        forces[2] != -0.5) {
      return fail("a bogus potlibc_engine.dll hid libpotlibc_engine.dll");
    }
  }
  {
    const std::filesystem::path neither = plugin_dir / "neither";
    std::filesystem::create_directories(neither);
    for (const char *name : {"potlibc_engine.dll", "libpotlibc_engine.dll"}) {
      std::FILE *out = std::fopen((neither / name).string().c_str(), "wb");
      if (out == nullptr) {
        return fail("could not write a bogus engine");
      }
      std::fputs("not a dll\n", out);
      std::fclose(out);
    }
    const Env full("RGPOT_POTLIBC_ENGINE", nullptr);
    const Env dir("POTLIBC_PLUGIN_DIR", neither.string().c_str());
    const rgpot::spec::Built refused =
        rgpot::spec::build("potlibc", {{"id", "fixture"}}, 0.0);
    if (expect_error(refused, "did not open") != 0 ||
        expect_error(refused, "/potlibc_engine.dll") != 0 ||
        expect_error(refused, "libpotlibc_engine.dll") != 0) {
      return 1;
    }
  }
  if (expect_joined("C:", "potlibc_engine.dll", "C:potlibc_engine.dll") != 0 ||
      expect_joined("C:", "libpotlibc_engine.dll",
                    "C:libpotlibc_engine.dll") != 0 ||
      expect_joined("c:", "potlibc_engine.dll", "c:potlibc_engine.dll") != 0) {
    return 1;
  }
  if (expect_joined("\\\\?\\C:\\nosuch", "potlibc_engine.dll",
                    "\\\\?\\C:\\nosuch\\potlibc_engine.dll") != 0 ||
      expect_joined("\\\\?\\C:\\nosuch", "libpotlibc_engine.dll",
                    "\\\\?\\C:\\nosuch\\libpotlibc_engine.dll") != 0) {
    return 1;
  }
  if (expect_joined("\\\\?\\UNC\\server\\share", "potlibc_engine.dll",
                    "\\\\?\\UNC\\server\\share\\potlibc_engine.dll") != 0 ||
      expect_joined("\\\\?\\UNC\\server\\share", "libpotlibc_engine.dll",
                    "\\\\?\\UNC\\server\\share\\libpotlibc_engine.dll") != 0) {
    return 1;
  }
  if (expect_joined("\\\\?\\C:/dir", "potlibc_engine.dll",
                    "\\\\?\\C:\\dir\\potlibc_engine.dll") != 0 ||
      expect_joined("\\\\?\\C:/dir", "libpotlibc_engine.dll",
                    "\\\\?\\C:\\dir\\libpotlibc_engine.dll") != 0 ||
      expect_joined("\\\\?\\C:/dir/", "potlibc_engine.dll",
                    "\\\\?\\C:\\dir\\potlibc_engine.dll") != 0 ||
      expect_joined("\\\\?\\C:/dir/", "libpotlibc_engine.dll",
                    "\\\\?\\C:\\dir\\libpotlibc_engine.dll") != 0 ||
      expect_joined("\\\\?\\C:\\dir\\", "potlibc_engine.dll",
                    "\\\\?\\C:\\dir\\potlibc_engine.dll") != 0 ||
      expect_joined("\\\\?\\C:\\dir\\", "libpotlibc_engine.dll",
                    "\\\\?\\C:\\dir\\libpotlibc_engine.dll") != 0 ||
      expect_joined("\\\\?\\UNC\\server/share", "potlibc_engine.dll",
                    "\\\\?\\UNC\\server\\share\\potlibc_engine.dll") != 0 ||
      expect_joined("\\\\?\\UNC\\server/share", "libpotlibc_engine.dll",
                    "\\\\?\\UNC\\server\\share\\libpotlibc_engine.dll") != 0) {
    return 1;
  }
  if (expect_joined("\\\\server\\share", "potlibc_engine.dll",
                    "\\\\server\\share/potlibc_engine.dll") != 0 ||
      expect_joined("\\\\server\\share", "libpotlibc_engine.dll",
                    "\\\\server\\share/libpotlibc_engine.dll") != 0) {
    return 1;
  }
  if (expect_joined("C:\\nosuch\\", "potlibc_engine.dll",
                    "C:\\nosuch\\potlibc_engine.dll") != 0 ||
      expect_joined("C:/nosuch/", "potlibc_engine.dll",
                    "C:/nosuch/potlibc_engine.dll") != 0) {
    return 1;
  }
  if (load_long_extended_path(fixture) != 0) {
    return 1;
  }
#endif
  if (expect_joined("/opt/potlibc", "libpotlibc_engine.so",
                    "/opt/potlibc/libpotlibc_engine.so") != 0 ||
      expect_joined("/opt/potlibc/", "libpotlibc_engine.so",
                    "/opt/potlibc/libpotlibc_engine.so") != 0) {
    return 1;
  }
#if !defined(_WIN32)
  if (expect_joined("C:", "potlibc_engine.dll", "C:/potlibc_engine.dll") != 0 ||
      expect_joined("\\\\?\\C:\\nosuch", "potlibc_engine.dll",
                    "\\\\?\\C:\\nosuch/potlibc_engine.dll") != 0) {
    return 1;
  }
#endif
  // release() leaves the engine mapped, so Windows can refuse the delete
  // after the checks have passed.
  std::error_code remove_error;
  std::filesystem::remove_all(plugin_dir, remove_error);
  return 0;
}
