// MIT License
// Copyright 2023--present rgpot developers
//
// The directory a loader takes from an address in the program itself. The
// test starts its own executable again under names a shell can give it.

#include <cstdlib>
#include <filesystem>
#include <string>

#include <catch2/catch_all.hpp>

#include <sys/wait.h>
#include <unistd.h>

#include "hide_beside.hpp"
#include "rgpot/plugin/ImageDirectory.hpp"

namespace {

constexpr const char *kExpected = "RGPOT_TEST_IMAGE_DIRECTORY";

void inProgram() {}

std::string directoryOf(const void *address) {
  char out[4096];
  rgpot::plugin::imageDirectory(address, out, sizeof out);
  return out;
}

/// The exit status of this executable's [child] case, started from `cwd`
/// under the name `argv0`. The case moves to / and expects `expected`.
int startedAs(const std::filesystem::path &program, const std::string &argv0,
              const std::filesystem::path &cwd, const std::string &expected) {
  const pid_t child = fork();
  if (child == 0) {
    if (chdir(cwd.c_str()) == 0 &&
        setenv(kExpected, expected.c_str(), 1) == 0) {
      execl(program.c_str(), argv0.c_str(), "[child]",
            static_cast<char *>(nullptr));
    }
    _exit(127);
  }
  int status = 0;
  if (child < 0 || waitpid(child, &status, 0) != child || !WIFEXITED(status)) {
    return -1;
  }
  return WEXITSTATUS(status);
}

} // namespace

TEST_CASE("the program's directory is known under each name", "[loader]") {
  const std::filesystem::path self = rgpot::test::executablePath();
  REQUIRE(self.is_absolute());
  const std::filesystem::path dir = self.parent_path();
  const std::string name = self.filename().string();
  const std::string own = dir.string() + "/";
  CHECK(startedAs(self, self.string(), "/", own) == 0);
  // A program found on PATH gets its bare name.
  CHECK(startedAs(self, name, "/", own) == 0);
  // A relative name no longer leads to the file after the move to /.
  CHECK(startedAs(self, "./" + name, dir, own) == 0);
}

TEST_CASE("a link to the program keeps the directory of the link",
          "[loader]") {
  const std::filesystem::path self = rgpot::test::executablePath();
  const std::filesystem::path dir =
      std::filesystem::temp_directory_path() /
      ("rgpot-image-directory-" + std::to_string(getpid()));
  std::filesystem::create_directory(dir);
  std::filesystem::create_symlink(self, dir / "program");
  const int status = startedAs(dir / "program", (dir / "program").string(),
                               "/", dir.string() + "/");
  std::filesystem::remove_all(dir);
  CHECK(status == 0);
}

TEST_CASE("a shared library keeps its own directory", "[loader]") {
  Dl_info info{};
  const void *address = dlsym(RTLD_DEFAULT, "getpid");
  REQUIRE(address != nullptr);
  REQUIRE(dladdr(address, &info) != 0);
  const std::string file = info.dli_fname;
  if (file.find('/') == std::string::npos) {
    SKIP("libc is part of the program");
  }
  CHECK(directoryOf(address) == file.substr(0, file.rfind('/') + 1));
}

TEST_CASE("a path that does not fit gives no directory", "[loader]") {
  char out[4] = {'x', 'x', 'x', '\0'};
  rgpot::plugin::imageDirectory(reinterpret_cast<const void *>(&inProgram),
                                out, sizeof out);
  CHECK(std::string(out).empty());
}

TEST_CASE("the directory this program was told to expect", "[.][child]") {
  const char *expected = std::getenv(kExpected);
  REQUIRE(expected != nullptr);
  REQUIRE(chdir("/") == 0);
  CHECK(directoryOf(reinterpret_cast<const void *>(&inProgram)) == expected);
}
