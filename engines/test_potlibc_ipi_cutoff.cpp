// MIT License
// Copyright 2023--present rgpot developers
//
// potlibc publishes cutoff 0 and is not periodic. A positive --cutoff
// still used to tile a narrow cell before the plugin ran. On a 1 Angstrom
// cell that repetition returned 1.784 instead of 3.40e-02. The driver
// now exits with an error and does not connect.

#include <cerrno>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fcntl.h>
#include <string>
#include <sys/wait.h>
#include <unistd.h>
#include <utility>
#include <vector>

namespace {

struct Outcome {
  int code = 127;
  std::string err;
};

Outcome run(const std::string &driver, const std::vector<std::string> &args,
            const std::vector<std::pair<std::string, std::string>> &env) {
  int fds[2];
  if (pipe(fds) != 0) {
    return {127, "pipe failed"};
  }
  const pid_t pid = fork();
  if (pid < 0) {
    close(fds[0]);
    close(fds[1]);
    return {127, "fork failed"};
  }
  if (pid == 0) {
    if (dup2(fds[1], STDERR_FILENO) < 0) {
      _exit(127);
    }
    close(fds[0]);
    close(fds[1]);
    const int sink = open("/dev/null", O_WRONLY);
    if (sink >= 0) {
      dup2(sink, STDOUT_FILENO);
      close(sink);
    }
    unsetenv("POTLIBC_PLUGIN_DIR");
    for (const auto &item : env) {
      if (item.second.empty()) {
        unsetenv(item.first.c_str());
      } else if (setenv(item.first.c_str(), item.second.c_str(), 1) != 0) {
        _exit(127);
      }
    }
    std::vector<char *> argv;
    argv.push_back(const_cast<char *>(driver.c_str()));
    for (const std::string &arg : args) {
      argv.push_back(const_cast<char *>(arg.c_str()));
    }
    argv.push_back(nullptr);
    execv(driver.c_str(), argv.data());
    std::fprintf(stderr, "exec failed: %s\n", std::strerror(errno));
    _exit(127);
  }
  close(fds[1]);
  Outcome out;
  char buf[512];
  ssize_t n = 0;
  while ((n = read(fds[0], buf, sizeof buf)) > 0) {
    out.err.append(buf, static_cast<size_t>(n));
  }
  close(fds[0]);
  int status = 0;
  if (waitpid(pid, &status, 0) < 0) {
    out.code = 127;
    out.err += "wait failed";
    return out;
  }
  if (WIFEXITED(status)) {
    out.code = WEXITSTATUS(status);
  }
  return out;
}

int fail(const std::string &why) {
  std::fprintf(stderr, "potlibc_ipi_cutoff: %s\n", why.c_str());
  return 1;
}

bool has(const std::string &text, const char *needle) {
  return text.find(needle) != std::string::npos;
}

std::vector<std::string> base_args(const std::string &sock) {
  return {"-u", "-a", sock, "--connect-timeout", "0"};
}

} // namespace

int main(int argc, char **argv) {
  if (argc != 3) {
    std::fprintf(stderr,
                 "usage: test_potlibc_ipi_cutoff <rgpot-ipi-driver> <fixture>\n");
    return 2;
  }
  const std::string driver = argv[1];
  const std::string fixture = argv[2];
  const std::string sock =
      "/tmp/rgpot-potlibc-cutoff-" + std::to_string(static_cast<long>(getpid()));
  const std::vector<std::pair<std::string, std::string>> engine = {
      {"RGPOT_POTLIBC_ENGINE", fixture},
  };

  {
    std::vector<std::string> args = {
        "--pot", "potlibc id fixture", "--species", "H", "--cutoff", "1",
    };
    const std::vector<std::string> tail = base_args(sock);
    args.insert(args.end(), tail.begin(), tail.end());
    const Outcome got = run(driver, args, engine);
    if (got.code == 0) {
      return fail("a positive --cutoff exited 0:\n" + got.err);
    }
    if (got.code != 2) {
      return fail("a positive --cutoff exited " + std::to_string(got.code) +
                  "\n" + got.err);
    }
    if (!has(got.err, "publishes cutoff 0") ||
        !has(got.err, "positive --cutoff") || !has(got.err, "tile")) {
      return fail("positive --cutoff message was:\n" + got.err);
    }
    if (has(got.err, "cannot connect")) {
      return fail("a positive --cutoff reached the socket:\n" + got.err);
    }
  }

  {
    std::vector<std::string> args = {
        "-m", "potlibc", "-o", "id=fixture", "--species", "H", "--cutoff", "5",
    };
    const std::vector<std::string> tail = base_args(sock + "-m");
    args.insert(args.end(), tail.begin(), tail.end());
    const Outcome got = run(driver, args, engine);
    if (got.code != 2 || !has(got.err, "positive --cutoff")) {
      return fail("-m potlibc --cutoff 5 exited " + std::to_string(got.code) +
                  "\n" + got.err);
    }
  }

  {
    std::vector<std::string> args = {
        "--pot", "potlibc id fixture", "--species", "H", "--cutoff", "0",
    };
    const std::vector<std::string> tail = base_args(sock + "-zero");
    args.insert(args.end(), tail.begin(), tail.end());
    const Outcome got = run(driver, args, engine);
    if (got.code == 2 && has(got.err, "positive --cutoff")) {
      return fail("cutoff 0 was refused:\n" + got.err);
    }
    if (!has(got.err, "cannot connect")) {
      return fail("cutoff 0 did not reach the socket (exit " +
                  std::to_string(got.code) + "):\n" + got.err);
    }
  }

  {
    std::vector<std::string> args = {
        "-m", "EMT", "--species", "Cu", "--cutoff", "5",
    };
    const std::vector<std::string> tail = base_args(sock + "-emt");
    args.insert(args.end(), tail.begin(), tail.end());
    const Outcome got = run(driver, args, {});
    if (has(got.err, "positive --cutoff") || has(got.err, "publishes cutoff 0")) {
      return fail("EMT rejected a positive --cutoff:\n" + got.err);
    }
    if (!has(got.err, "cannot connect")) {
      return fail("EMT --cutoff 5 did not reach the socket (exit " +
                  std::to_string(got.code) + "):\n" + got.err);
    }
  }
  return 0;
}
