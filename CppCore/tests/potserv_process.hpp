#pragma once
// MIT License
// Copyright 2023--present rgpot developers
//
// The potserv of this build as a child process. RGPOT_POTSERV names it, and
// without that variable it is the one beside the test. POSIX only.

#include <chrono>
#include <cstdlib>
#include <filesystem>
#include <string>
#include <system_error>
#include <thread>
#include <vector>

#include <netdb.h>
#include <netinet/in.h>
#include <signal.h>
#include <sys/select.h>
#include <sys/socket.h>
#include <sys/wait.h>
#include <unistd.h>

#include <catch2/catch_all.hpp>

namespace rgpot::tests {

/// `potserv <port> TYPE OPTIONS`, which ends with the object.
///
/// The constructor returns once the server accepts connections or has ended.
/// It takes a free port unless the caller names one.
class PotservProcess {
public:
  explicit PotservProcess(const std::string &type,
                          const std::vector<std::string> &options = {},
                          int port_to_use = 0) {
    const std::filesystem::path program = path();
    REQUIRE(std::filesystem::is_regular_file(program));
    m_port = port_to_use > 0 ? port_to_use : freePort();
    REQUIRE(m_port > 0);
    const std::string port = std::to_string(m_port);
    // The loader reports a program by the name it was started with, and
    // potserv looks for liblinkcell in the directory of that name.
    std::vector<const char *> arguments{program.c_str(), port.c_str(),
                                        type.c_str()};
    for (const std::string &option : options) {
      arguments.push_back(option.c_str());
    }
    arguments.push_back(nullptr);
    int ends[2];
    REQUIRE(::pipe(ends) == 0);
    m_pid = ::fork();
    if (m_pid == 0) {
      ::dup2(ends[1], STDOUT_FILENO);
      ::dup2(ends[1], STDERR_FILENO);
      ::close(ends[0]);
      ::close(ends[1]);
      ::execv(program.c_str(), const_cast<char *const *>(arguments.data()));
      ::_exit(127);
    }
    ::close(ends[1]);
    m_pipe = ends[0];
    awaitStart("Server running on port " + port + " with " + type +
               " potential.");
  }

  ~PotservProcess() {
    if (m_pid > 0) {
      ::kill(m_pid, SIGTERM);
      for (int i = 0; i < 50 && !ended(); ++i) {
        std::this_thread::sleep_for(std::chrono::milliseconds(20));
      }
    }
    if (m_pid > 0) {
      ::kill(m_pid, SIGKILL);
      ::waitpid(m_pid, nullptr, 0);
    }
    ::close(m_pipe);
  }

  PotservProcess(const PotservProcess &) = delete;
  PotservProcess &operator=(const PotservProcess &) = delete;

  /// Whether the server accepted a connection.
  [[nodiscard]] bool running() const { return m_running; }
  [[nodiscard]] int port() const { return m_port; }
  /// What it wrote to both streams until the constructor returned.
  [[nodiscard]] const std::string &output() const { return m_output; }
  /// The status it exited with, or -1.
  [[nodiscard]] int exitStatus() const { return m_status; }

private:
  static std::filesystem::path path() {
    if (const char *env = std::getenv("RGPOT_POTSERV")) {
      return env;
    }
    std::error_code ignored;
    return std::filesystem::read_symlink("/proc/self/exe", ignored)
               .parent_path() /
           "potserv";
  }

  static int freePort() {
    const int fd = ::socket(AF_INET, SOCK_STREAM, 0);
    if (fd < 0) {
      return -1;
    }
    sockaddr_in addr{};
    addr.sin_family = AF_INET;
    addr.sin_addr.s_addr = htonl(INADDR_LOOPBACK);
    socklen_t len = sizeof(addr);
    const bool bound =
        ::bind(fd, reinterpret_cast<sockaddr *>(&addr), sizeof(addr)) == 0 &&
        ::getsockname(fd, reinterpret_cast<sockaddr *>(&addr), &len) == 0;
    ::close(fd);
    return bound ? ntohs(addr.sin_port) : -1;
  }

  /// Waits for @p line, which the server prints once its port is bound, and
  /// for a connection to it.
  void awaitStart(const std::string &line) {
    const auto deadline =
        std::chrono::steady_clock::now() + std::chrono::seconds(60);
    while (std::chrono::steady_clock::now() < deadline) {
      const bool over = ended();
      drain();
      if (over) {
        return;
      }
      if (m_output.find(line) != std::string::npos && accepts()) {
        m_running = true;
        return;
      }
      std::this_thread::sleep_for(std::chrono::milliseconds(20));
    }
  }

  /// Appends what the pipe holds.
  void drain() {
    for (;;) {
      fd_set set;
      FD_ZERO(&set);
      FD_SET(m_pipe, &set);
      timeval none{};
      char buffer[512];
      if (::select(m_pipe + 1, &set, nullptr, nullptr, &none) <= 0) {
        return;
      }
      const ssize_t n = ::read(m_pipe, buffer, sizeof(buffer));
      if (n <= 0) {
        return;
      }
      m_output.append(buffer, static_cast<std::size_t>(n));
    }
  }

  [[nodiscard]] bool accepts() const {
    addrinfo hints{};
    hints.ai_socktype = SOCK_STREAM;
    addrinfo *found = nullptr;
    if (::getaddrinfo("localhost", std::to_string(m_port).c_str(), &hints,
                      &found) != 0) {
      return false;
    }
    bool connected = false;
    for (const addrinfo *at = found; at != nullptr && !connected;
         at = at->ai_next) {
      const int fd = ::socket(at->ai_family, at->ai_socktype, at->ai_protocol);
      if (fd >= 0) {
        connected = ::connect(fd, at->ai_addr, at->ai_addrlen) == 0;
        ::close(fd);
      }
    }
    ::freeaddrinfo(found);
    return connected;
  }

  /// Whether the process is over, whose status is then taken.
  bool ended() {
    int status = 0;
    if (m_pid > 0 && ::waitpid(m_pid, &status, WNOHANG) == m_pid) {
      m_pid = -1;
      m_status = WIFEXITED(status) ? WEXITSTATUS(status) : -1;
    }
    return m_pid <= 0;
  }

  pid_t m_pid = -1;
  int m_pipe = -1;
  int m_port = -1;
  int m_status = -1;
  bool m_running = false;
  std::string m_output;
};

} // namespace rgpot::tests
