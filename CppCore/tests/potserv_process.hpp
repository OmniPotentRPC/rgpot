#pragma once
// MIT License
// Copyright 2023--present rgpot developers
//
// The potserv of this build as a child process. RGPOT_POTSERV names it, and
// without that variable it is the one beside the test. POSIX only.

#include <charconv>
#include <chrono>
#include <cstdlib>
#include <filesystem>
#include <string>
#include <string_view>
#include <system_error>
#include <thread>
#include <vector>

#include <netdb.h>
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
/// The server binds its own port before it announces it to the client.
class PotservProcess {
public:
  explicit PotservProcess(const std::string &type,
                          const std::vector<std::string> &options = {},
                          int port_to_use = 0) {
    const std::filesystem::path program = path();
    REQUIRE(std::filesystem::is_regular_file(program));
    const std::string port = std::to_string(port_to_use);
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
    awaitStart(type, port_to_use);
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

  // The pipe can split the startup line at any byte. Require the complete
  // suffix and, for an explicit port, the exact number the caller requested.
  bool reportedPort(std::string_view suffix, int requested) {
    constexpr std::string_view prefix = "Server running on port ";
    const auto line = m_output.rfind(prefix);
    if (line == std::string::npos) {
      return false;
    }
    const char *begin = m_output.data() + line + prefix.size();
    const char *end = m_output.data() + m_output.size();
    unsigned port = 0;
    const auto [last, error] = std::from_chars(begin, end, port);
    if (error != std::errc{} || port == 0 || port > 65535 ||
        (requested != 0 && port != static_cast<unsigned>(requested)) ||
        !std::string_view(last, end - last).starts_with(suffix)) {
      return false;
    }
    m_port = static_cast<int>(port);
    return true;
  }

  void awaitStart(const std::string &type, int requested) {
    const std::string suffix = " with " + type + " potential.";
    const auto deadline =
        std::chrono::steady_clock::now() + std::chrono::seconds(60);
    while (std::chrono::steady_clock::now() < deadline) {
      const bool over = ended();
      drain();
      if (over) {
        return;
      }
      if (reportedPort(suffix, requested) && accepts()) {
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
