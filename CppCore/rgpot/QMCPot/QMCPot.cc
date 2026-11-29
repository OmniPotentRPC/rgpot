// MIT License
// Copyright 2023--present rgpot developers

#include "rgpot/QMCPot/QMCPot.hpp"

#include "rgpot/ParamHash.hpp"
#include "rgpot/stress.hpp"
#include "rgpot/units.hpp"

#include <algorithm>
#include <cerrno>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <limits>
#include <sstream>
#include <system_error>

#include <fcntl.h>
#include <sys/stat.h>
#include <sys/types.h>
#include <sys/wait.h>
#include <unistd.h>

namespace rgpot {

namespace fs = std::filesystem;

namespace {

constexpr const char *kDeckName = "rgpot_qmc.in.xml";
constexpr const char *kStdoutName = "rgpot_qmc.out";
constexpr const char *kStderrName = "rgpot_qmc.err";
constexpr const char *kScalarSuffix = ".scalar.dat";
// How much of the process's stderr and stdout an error message carries.
constexpr std::size_t kTailBytes = 2048;

bool isExecutableFile(const fs::path &path) {
  struct stat st {};
  if (::stat(path.c_str(), &st) != 0) {
    return false;
  }
  return S_ISREG(st.st_mode) && ::access(path.c_str(), X_OK) == 0;
}

/// Absolute path of the executable @p requested names, or empty. A name with
/// a directory part is taken as it stands, a bare name is looked up on PATH.
std::string findExecutable(const std::string &requested) {
  if (requested.find('/') != std::string::npos) {
    std::error_code ec;
    const fs::path path = fs::absolute(requested, ec);
    return (!ec && isExecutableFile(path)) ? path.string() : std::string();
  }
  const char *search = std::getenv("PATH");
  if (search == nullptr || requested.empty()) {
    return {};
  }
  std::istringstream entries(search);
  std::string dir;
  while (std::getline(entries, dir, ':')) {
    if (dir.empty()) {
      continue;
    }
    std::error_code ec;
    const fs::path path = fs::absolute(fs::path(dir) / requested, ec);
    if (!ec && isExecutableFile(path)) {
      return path.string();
    }
  }
  return {};
}

int openAbove(int fd) {
  // The child maps these onto 0, 1 and 2, so keep them clear of those.
  if (fd > 2 || fd < 0) {
    return fd;
  }
  const int moved = ::fcntl(fd, F_DUPFD_CLOEXEC, 3);
  ::close(fd);
  return moved;
}

struct ChildStatus {
  bool exited = false;
  int exit_code = 0;
  int signal = 0;
  std::string problem; // the process could not be started or waited for
};

/// Runs @p args in @p cwd with the standard streams on files and waits for
/// it. args[0] is an absolute path. Only async-signal-safe calls run between
/// fork and exec, so a threaded caller is safe.
ChildStatus runChild(const std::vector<std::string> &args,
                     const std::string &cwd, const std::string &out_path,
                     const std::string &err_path) {
  ChildStatus status;
  const int in_fd = openAbove(::open("/dev/null", O_RDONLY | O_CLOEXEC));
  const int out_fd = openAbove(::open(
      out_path.c_str(), O_WRONLY | O_CREAT | O_TRUNC | O_CLOEXEC, 0644));
  const int err_fd = openAbove(::open(
      err_path.c_str(), O_WRONLY | O_CREAT | O_TRUNC | O_CLOEXEC, 0644));
  if (in_fd < 0 || out_fd < 0 || err_fd < 0) {
    status.problem = std::string("could not open the standard streams: ") +
                     std::strerror(errno);
    for (const int fd : {in_fd, out_fd, err_fd}) {
      if (fd >= 0) {
        ::close(fd);
      }
    }
    return status;
  }
  std::vector<char *> argv;
  argv.reserve(args.size() + 1);
  for (const std::string &arg : args) {
    argv.push_back(const_cast<char *>(arg.c_str()));
  }
  argv.push_back(nullptr);
  const long open_max = ::sysconf(_SC_OPEN_MAX);
  const int fd_limit =
      static_cast<int>(open_max > 0 ? std::min(open_max, 65536L) : 1024L);
  const pid_t pid = ::fork();
  if (pid < 0) {
    status.problem = std::string("fork failed: ") + std::strerror(errno);
  } else if (pid == 0) {
    if (::dup2(in_fd, 0) < 0 || ::dup2(out_fd, 1) < 0 ||
        ::dup2(err_fd, 2) < 0 || ::chdir(cwd.c_str()) != 0) {
      ::_exit(126);
    }
    // The run must not hold the caller's sockets or files open.
    for (int fd = 3; fd < fd_limit; ++fd) {
      ::close(fd);
    }
    ::execv(argv[0], argv.data());
    ::_exit(127);
  }
  ::close(in_fd);
  ::close(out_fd);
  ::close(err_fd);
  if (pid < 0) {
    return status;
  }
  int wait_status = 0;
  pid_t got;
  do {
    got = ::waitpid(pid, &wait_status, 0);
  } while (got < 0 && errno == EINTR);
  if (got != pid) {
    status.problem = std::string("waitpid failed: ") + std::strerror(errno);
  } else if (WIFEXITED(wait_status)) {
    status.exited = true;
    status.exit_code = WEXITSTATUS(wait_status);
  } else if (WIFSIGNALED(wait_status)) {
    status.signal = WTERMSIG(wait_status);
  } else {
    status.problem = "waitpid returned an unexpected status";
  }
  return status;
}

bool endsWith(const std::string &text, const char *suffix) {
  const std::size_t n = std::strlen(suffix);
  return text.size() >= n && text.compare(text.size() - n, n, suffix) == 0;
}

/// The series number of `<prefix>.sNNN.scalar.dat`, or -1 for another name.
long seriesOf(const std::string &name) {
  if (!endsWith(name, kScalarSuffix)) {
    return -1;
  }
  const std::string stem = name.substr(0, name.size() - std::strlen(kScalarSuffix));
  const auto dot = stem.rfind(".s");
  if (dot == std::string::npos || dot + 2 >= stem.size()) {
    return -1;
  }
  long series = 0;
  for (std::size_t i = dot + 2; i < stem.size(); ++i) {
    if (stem[i] < '0' || stem[i] > '9') {
      return -1;
    }
    series = series * 10 + (stem[i] - '0');
  }
  return series;
}

} // namespace

QMCPot::QMCPot() : Potential(PotType::QMC) {}

QMCPot::QMCPot(const QMCConfig &config)
    : Potential(PotType::QMC), m_config(config) {
  if (config.command.empty() || config.command.front().empty()) {
    throw std::invalid_argument("QMCPot: command is required");
  }
  if (config.deck_template_path.empty()) {
    throw std::invalid_argument("QMCPot: deckTemplatePath is required");
  }
  if (config.method != "vmc" && config.method != "dmc") {
    throw std::invalid_argument("QMCPot: method '" + config.method +
                                "' is not one of vmc, dmc");
  }
  if (!std::isfinite(config.time_step) || config.time_step < 0.0) {
    throw std::invalid_argument(
        "QMCPot: timeStep must be a finite number that is not negative");
  }
  if (!std::isfinite(config.target_energy_uncertainty) ||
      config.target_energy_uncertainty < 0.0) {
    throw std::invalid_argument(
        "QMCPot: targetEnergyUncertainty must be a finite number that is "
        "not negative");
  }
  try {
    m_to_ev = units::unit_conversion_factor(config.energy_unit, "eV");
  } catch (const std::exception &error) {
    throw std::invalid_argument("QMCPot: energyUnit '" + config.energy_unit +
                                "' is not an energy: " + error.what());
  }
  {
    std::ifstream file(config.deck_template_path, std::ios::binary);
    if (!file) {
      throw QMCError("QMCPot: could not read the deck template " +
                     config.deck_template_path);
    }
    std::ostringstream all;
    all << file.rdbuf();
    m_template = all.str();
  }
  if (m_template.find("@RGPOT_POSITIONS@") == std::string::npos) {
    throw std::invalid_argument("QMCPot: the deck template " +
                                config.deck_template_path +
                                " holds no @RGPOT_POSITIONS@ token");
  }
  m_executable = findExecutable(config.command.front());
  if (m_executable.empty()) {
    throw QMCError("QMCPot: no executable found for '" +
                   config.command.front() + "'");
  }

  std::error_code ec;
  fs::path parent = config.work_dir.empty() ? fs::temp_directory_path(ec)
                                            : fs::path(config.work_dir);
  if (!ec) {
    parent = fs::absolute(parent, ec);
  }
  if (!ec) {
    fs::create_directories(parent, ec);
  }
  if (ec) {
    throw QMCError("QMCPot: working directory " + parent.string() + ": " +
                   ec.message());
  }
  std::string pattern = (parent / "rgpot-qmc-XXXXXX").string();
  if (::mkdtemp(pattern.data()) == nullptr) {
    throw QMCError("QMCPot: could not create a directory under " +
                   parent.string() + ": " + std::strerror(errno));
  }
  m_run_dir = pattern;
  m_configured = true;
}

QMCPot::~QMCPot() {
  if (!m_run_dir.empty()) {
    std::error_code ignored;
    fs::remove_all(m_run_dir, ignored);
  }
}

uint64_t QMCPot::paramsKey() const noexcept {
  Fnv1a fp;
  fp.u64(kKernelVersion);
  for (const std::string &arg : m_config.command) {
    fp.str(arg);
  }
  fp.str(m_template);
  fp.str(m_config.method);
  fp.u64(m_config.walkers);
  fp.f64(m_config.time_step);
  fp.f64(m_config.target_energy_uncertainty);
  fp.u64(m_config.max_blocks);
  fp.u64(m_config.equilibration_blocks);
  fp.str(m_config.energy_unit);
  fp.str(m_config.orbital_file_template);
  return fp.h;
}

void QMCPot::forceImpl(const ForceInput &in, ForceOut *out) const {
  if (!m_configured) {
    throw QMCError("QMCPot: no configuration; send the qmcpack arm of "
                   "PotentialConfig through configure before calculate");
  }
  const std::size_t n = in.nAtoms;

  qmc::DeckValues values;
  values.method = m_config.method;
  values.walkers = m_config.walkers;
  values.time_step = m_config.time_step;
  values.target_uncertainty = m_config.target_energy_uncertainty;
  values.blocks = m_config.max_blocks;
  values.orbital_key = m_orbital_key;
  values.orbital_file_template = m_config.orbital_file_template;
  const std::string deck =
      qmc::renderDeck(m_template, values, n, in.pos, in.atmnrs, in.box);

  const fs::path run_dir(m_run_dir);
  const std::string deck_path = (run_dir / kDeckName).string();
  const std::string stdout_path = (run_dir / kStdoutName).string();
  const std::string stderr_path = (run_dir / kStderrName).string();

  const auto fail = [&](const std::string &what) {
    return QMCError("QMCPot: " + what + "\n  deck: " + deck_path +
                    "\n  stderr tail:\n" +
                    qmc::fileTail(stderr_path, kTailBytes) +
                    "\n  stdout tail:\n" +
                    qmc::fileTail(stdout_path, kTailBytes));
  };

  // A file of an earlier call must never pass for this one.
  std::error_code ec;
  std::vector<fs::path> stale;
  for (const fs::directory_entry &entry : fs::directory_iterator(run_dir, ec)) {
    stale.push_back(entry.path());
  }
  if (ec) {
    throw QMCError("QMCPot: could not list " + m_run_dir + ": " +
                   ec.message());
  }
  for (const fs::path &path : stale) {
    std::error_code remove_ec;
    fs::remove_all(path, remove_ec);
    if (remove_ec) {
      throw QMCError("QMCPot: could not remove stale " + path.string() +
                     ": " + remove_ec.message());
    }
  }
  {
    std::ofstream file(deck_path, std::ios::binary | std::ios::trunc);
    file << deck;
    file.flush();
    if (!file) {
      throw QMCError("QMCPot: could not write " + deck_path);
    }
  }

  std::vector<std::string> args;
  args.reserve(m_config.command.size());
  args.push_back(m_executable);
  for (std::size_t i = 1; i < m_config.command.size(); ++i) {
    args.push_back(
        qmc::renderArgument(m_config.command[i], kDeckName, m_run_dir));
  }
  const ChildStatus child = runChild(args, m_run_dir, stdout_path, stderr_path);
  if (!child.problem.empty()) {
    throw fail(child.problem);
  }
  if (!child.exited) {
    throw fail("the command was killed by signal " +
               std::to_string(child.signal));
  }
  if (child.exit_code != 0) {
    throw fail("the command exited with status " +
               std::to_string(child.exit_code) +
               (child.exit_code == 127 ? " (the executable could not be run)"
                                       : ""));
  }

  // The last series is the production run of the deck.
  long last_series = -1;
  std::vector<std::string> found;
  for (const fs::directory_entry &entry : fs::directory_iterator(run_dir, ec)) {
    const std::string name = entry.path().filename().string();
    const long series = seriesOf(name);
    if (series < 0) {
      continue;
    }
    if (series > last_series) {
      last_series = series;
      found.clear();
    }
    if (series == last_series) {
      found.push_back(name);
    }
  }
  if (ec || found.empty()) {
    throw fail("the command finished without writing a scalar.dat in " +
               m_run_dir);
  }
  if (found.size() != 1) {
    std::sort(found.begin(), found.end());
    throw fail("the last series has " + std::to_string(found.size()) +
               " scalar.dat files (" + found.front() + ", ...); a run "
               "with several twists or groups is not supported");
  }
  std::string text;
  {
    std::ifstream file(run_dir / found.front(), std::ios::binary);
    if (!file) {
      throw fail("could not read " + found.front());
    }
    std::ostringstream all;
    all << file.rdbuf();
    text = all.str();
  }
  qmc::EnergyEstimate estimate;
  try {
    estimate = qmc::estimateEnergy(qmc::parseScalarDat(text),
                                   m_config.equilibration_blocks);
  } catch (const std::runtime_error &error) {
    throw fail(std::string(error.what()) + " (" + found.front() + ")");
  }
  if (!estimate.plateau) {
    throw fail("the blocking estimate of " + found.front() +
               " reaches no plateau: " + std::to_string(estimate.blocks) +
               " blocks after " + std::to_string(estimate.equilibration) +
               " discarded are too few for the correlation of the series");
  }

  m_last = estimate;
  out->energy = estimate.mean * m_to_ev;
  const double sigma = estimate.standard_error * m_to_ev;
  out->variance = sigma * sigma;
  std::fill(out->F, out->F + 3 * n, std::numeric_limits<double>::quiet_NaN());
  clearStress(out);
}

} // namespace rgpot
