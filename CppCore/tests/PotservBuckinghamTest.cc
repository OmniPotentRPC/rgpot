// MIT License
// Copyright 2023--present rgpot developers
//
// potserv accepts the name Buckingham and serves the default pair.

#include <catch2/catch_all.hpp>

#include <chrono>
#include <cstdlib>
#include <filesystem>
#include <string>
#include <thread>

#include <arpa/inet.h>
#include <netinet/in.h>
#include <signal.h>
#include <sys/select.h>
#include <sys/socket.h>
#include <sys/wait.h>
#include <unistd.h>

namespace {

std::filesystem::path potservPath() {
  if (const char *env = std::getenv("RGPOT_POTSERV")) {
    return env;
  }
  char buf[4096];
  const ssize_t n = ::readlink("/proc/self/exe", buf, sizeof(buf) - 1);
  if (n <= 0) {
    return {};
  }
  buf[n] = '\0';
  return std::filesystem::path(buf).parent_path() / "potserv";
}

int freePort() {
  const int fd = ::socket(AF_INET, SOCK_STREAM, 0);
  if (fd < 0) {
    return -1;
  }
  sockaddr_in addr{};
  addr.sin_family = AF_INET;
  addr.sin_addr.s_addr = htonl(INADDR_LOOPBACK);
  addr.sin_port = 0;
  if (::bind(fd, reinterpret_cast<sockaddr *>(&addr), sizeof(addr)) != 0) {
    ::close(fd);
    return -1;
  }
  socklen_t len = sizeof(addr);
  if (::getsockname(fd, reinterpret_cast<sockaddr *>(&addr), &len) != 0) {
    ::close(fd);
    return -1;
  }
  const int port = ntohs(addr.sin_port);
  ::close(fd);
  return port;
}

} // namespace

TEST_CASE("potserv accepts Buckingham", "[potserv][Buckingham]") {
  const auto bin = potservPath();
  REQUIRE(std::filesystem::is_regular_file(bin));
  const int port = freePort();
  REQUIRE(port > 0);

  int pipefd[2];
  REQUIRE(::pipe(pipefd) == 0);
  const pid_t pid = ::fork();
  REQUIRE(pid >= 0);
  if (pid == 0) {
    ::dup2(pipefd[1], STDOUT_FILENO);
    ::dup2(pipefd[1], STDERR_FILENO);
    ::close(pipefd[0]);
    ::close(pipefd[1]);
    const std::string port_s = std::to_string(port);
    ::execl(bin.c_str(), "potserv", port_s.c_str(), "Buckingham",
            static_cast<char *>(nullptr));
    _exit(127);
  }
  ::close(pipefd[1]);

  std::string out;
  const auto deadline =
      std::chrono::steady_clock::now() + std::chrono::seconds(15);
  char buf[512];
  bool running = false;
  while (std::chrono::steady_clock::now() < deadline) {
    fd_set set;
    FD_ZERO(&set);
    FD_SET(pipefd[0], &set);
    timeval tv{};
    tv.tv_sec = 0;
    tv.tv_usec = 200000;
    const int ready = ::select(pipefd[0] + 1, &set, nullptr, nullptr, &tv);
    if (ready > 0) {
      const ssize_t n = ::read(pipefd[0], buf, sizeof(buf));
      if (n <= 0) {
        break;
      }
      out.append(buf, static_cast<std::size_t>(n));
      if (out.find("Server running on port ") != std::string::npos &&
          out.find(" with Buckingham potential.") != std::string::npos) {
        running = true;
        break;
      }
    }
    int status = 0;
    if (::waitpid(pid, &status, WNOHANG) == pid) {
      break;
    }
  }

  ::kill(pid, SIGTERM);
  int status = 0;
  bool reaped = false;
  for (int i = 0; i < 50; ++i) {
    if (::waitpid(pid, &status, WNOHANG) == pid) {
      reaped = true;
      break;
    }
    std::this_thread::sleep_for(std::chrono::milliseconds(20));
  }
  if (!reaped) {
    ::kill(pid, SIGKILL);
    ::waitpid(pid, &status, 0);
  }
  ::close(pipefd[0]);

  INFO(out);
  REQUIRE(running);
  REQUIRE(out.find("Loading Buckingham potential...") != std::string::npos);
}
