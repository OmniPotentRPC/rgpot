// MIT License
// Copyright 2023--present rgpot developers

// rgpot::makePotential: the in-process arms against the potentials built
// directly, the plugin arm over the classical engine, the orca arm over a
// stand-in for the released liborcac and, when one is given, liborcac from
// the archive of its wrap, and the arms this build cannot construct.
// RGPOT_FACTORY_CLASSICAL_ENGINE, RGPOT_FACTORY_ORCAC_FAKE and
// RGPOT_FACTORY_ORCAC_LEGACY name the stand-in libraries.

#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include <capnp/message.h>
#include <capnp/serialize.h>
#include <catch2/catch_all.hpp>
#include <unistd.h>

#include "RestoreEnv.hpp"
#include "rgpot/EnginePot/EnginePot.hpp"
#include "rgpot/LennardJones/LJPot.hpp"
#include "rgpot/Morse/MorsePot.hpp"
#include "rgpot/ORCACPot/ORCACPot.hpp"
#include "rgpot/ORCACPot/orcac.h"
#include "rgpot/PotentialFactory.hpp"
#include "rgpot/abi/EngineDlopen.hpp"
#include "rgpot/types/AtomMatrix.hpp"
#include "rgpot/units.hpp"

using Catch::Matchers::ContainsSubstring;
using Catch::Matchers::WithinAbs;
using Catch::Matchers::WithinRel;
using rgpot::test_support::RestoreEnv;
using rgpot::types::AtomMatrix;

namespace {

const AtomMatrix kPositions{{0.0, 0.0, 0.0},
                            {1.1, 0.0, 0.0},
                            {0.0, 1.2, 0.0},
                            {0.3, 0.4, 1.3}};
const std::vector<int> kZ{18, 18, 18, 18};
const std::array<std::array<double, 3>, 3> kBox{
    {{20.0, 0.0, 0.0}, {0.0, 20.0, 0.0}, {0.0, 0.0, 20.0}}};

std::vector<capnp::word> flat(capnp::MessageBuilder &message) {
  const auto words = capnp::messageToFlatArray(message);
  // capnp::word deletes its copy constructor. Copy the bytes into
  // value-initialized, word-aligned storage, as PotentialFactory does.
  std::vector<capnp::word> out(words.size());
  if (words.size() != 0) {
    std::memcpy(out.data(), words.begin(), words.size() * sizeof(capnp::word));
  }
  return out;
}

void requireSame(rgpot::PotentialBase &got, rgpot::PotentialBase &want) {
  auto [e1, f1, v1] = got(kPositions, kZ, kBox);
  auto [e2, f2, v2] = want(kPositions, kZ, kBox);
  (void)v1;
  (void)v2;
  REQUIRE(e2 != 0.0);
  REQUIRE_THAT(e1, WithinRel(e2, 1e-14));
  for (std::size_t i = 0; i < static_cast<std::size_t>(f2.size()); ++i) {
    REQUIRE_THAT(f1.data()[i], WithinAbs(f2.data()[i], 1e-12));
  }
}

const char *requiredEnv(const char *name) {
  const char *value = std::getenv(name);
  if (value == nullptr || *value == '\0') {
    FAIL(std::string(name) + " is not set");
  }
  return value;
}

/// BuiltinParams naming @p name, as the classical engine reads it.
std::vector<capnp::word> builtinMessage(const char *name) {
  capnp::MallocMessageBuilder message;
  message.initRoot<::BuiltinParams>().setName(name);
  return flat(message);
}

std::string slurp(const std::filesystem::path &path) {
  std::ifstream in(path);
  std::stringstream ss;
  ss << in.rdbuf();
  return ss.str();
}

/// A file name of this process under the temporary directory.
std::filesystem::path scratchFile(const std::string &stem) {
  return std::filesystem::temp_directory_path() /
         (stem + "_" + std::to_string(static_cast<long>(getpid())));
}

/// The stand-in writes "kind <name>" and then the message as hex.
struct OrcacLog {
  std::string kind;
  std::vector<capnp::word> words;
};

int hexNibble(char c) {
  if (c >= '0' && c <= '9')
    return c - '0';
  if (c >= 'a' && c <= 'f')
    return c - 'a' + 10;
  return -1;
}

OrcacLog readOrcacLog(const std::filesystem::path &path) {
  const std::string text = slurp(path);
  const auto nl = text.find('\n');
  REQUIRE(nl != std::string::npos);
  REQUIRE(text.compare(0, 5, "kind ") == 0);
  OrcacLog out;
  out.kind = text.substr(5, nl - 5);
  if (!out.kind.empty() && out.kind.back() == '\r')
    out.kind.pop_back();
  std::string hex = text.substr(nl + 1);
  while (!hex.empty() && (hex.back() == '\n' || hex.back() == '\r'))
    hex.pop_back();
  REQUIRE(hex.size() % (2 * sizeof(capnp::word)) == 0);
  std::vector<unsigned char> bytes(hex.size() / 2);
  for (std::size_t i = 0; i < bytes.size(); ++i) {
    const int hi = hexNibble(hex[2 * i]);
    const int lo = hexNibble(hex[2 * i + 1]);
    REQUIRE(hi >= 0);
    REQUIRE(lo >= 0);
    bytes[i] = static_cast<unsigned char>((hi << 4) | lo);
  }
  // capnp::word has no copy or move constructor, so a vector of it takes its
  // size when it is made; growing one does not compile with libc++.
  out.words = std::vector<capnp::word>(bytes.size() / sizeof(capnp::word));
  if (!out.words.empty())
    std::memcpy(out.words.data(), bytes.data(), bytes.size());
  return out;
}

} // namespace

TEST_CASE("the lj arm builds the LJPot its parameters name", "[factory]") {
  capnp::MallocMessageBuilder message;
  auto lj = message.initRoot<::PotentialConfig>().initLj();
  lj.setU0(0.0104);
  lj.setPsi(1.1);
  lj.setCutoff(6.5);
  lj.setSwitchWidth(0.75);
  const auto bytes = flat(message);

  rgpot::LJPot direct(
      rgpot::LJConfig{.u0 = 0.0104, .cutoff = 6.5, .psi = 1.1, .switch_width = 0.75});

  auto fromReader = rgpot::makePotential(message.getRoot<::PotentialConfig>().asReader());
  REQUIRE(fromReader->getType() == rgpot::PotType::LJ);
  requireSame(*fromReader, direct);

  auto fromBytes = rgpot::makePotential(bytes.data(), bytes.size() * sizeof(capnp::word));
  REQUIRE(fromBytes->getType() == rgpot::PotType::LJ);
  requireSame(*fromBytes, direct);
}

TEST_CASE("the morse arm builds the MorsePot its parameters name", "[factory]") {
  capnp::MallocMessageBuilder message;
  auto morse = message.initRoot<::PotentialConfig>().initMorse();
  morse.setDe(0.5);
  morse.setA(1.3);
  morse.setRe(1.15);
  morse.setCutoff(7.0);
  morse.setSwitchWidth(0.5);
  const auto bytes = flat(message);

  rgpot::MorsePot direct(rgpot::MorseConfig{
      .De = 0.5, .a = 1.3, .re = 1.15, .cutoff = 7.0, .switch_width = 0.5});

  auto fromReader = rgpot::makePotential(message.getRoot<::PotentialConfig>().asReader());
  REQUIRE(fromReader->getType() == rgpot::PotType::Morse);
  requireSame(*fromReader, direct);

  auto fromBytes = rgpot::makePotential(bytes.data(), bytes.size() * sizeof(capnp::word));
  requireSame(*fromBytes, direct);
}

TEST_CASE("the plugin arm loads an engine library with the opaque payload",
          "[factory][plugin]") {
  const std::string classical = requiredEnv("RGPOT_FACTORY_CLASSICAL_ENGINE");
  const auto payload = builtinMessage("lj");
  rgpot::LJPot direct;

  SECTION("from libraryPath") {
    capnp::MallocMessageBuilder message;
    auto plugin = message.initRoot<::PotentialConfig>().initPlugin();
    plugin.setPluginName("classical");
    plugin.setLibraryPath(classical);
    plugin.setOpaquePayload(kj::arrayPtr(reinterpret_cast<const kj::byte *>(payload.data()),
                                         payload.size() * sizeof(capnp::word)));
    auto pot = rgpot::makePotential(message.getRoot<::PotentialConfig>().asReader());
    auto *engine = dynamic_cast<rgpot::EnginePot *>(pot.get());
    REQUIRE(engine != nullptr);
    REQUIRE(engine->libraryPath() == classical);
    REQUIRE(pot->getType() == rgpot::PotType::Engine);
    requireSame(*pot, direct);
  }

  SECTION("from pluginName through RGPOT_<NAME>_ENGINE") {
    RestoreEnv env("RGPOT_CLASSICAL_ENGINE", classical.c_str());
    capnp::MallocMessageBuilder message;
    auto plugin = message.initRoot<::PotentialConfig>().initPlugin();
    plugin.setPluginName("classical");
    plugin.setOpaquePayload(kj::arrayPtr(reinterpret_cast<const kj::byte *>(payload.data()),
                                         payload.size() * sizeof(capnp::word)));
    const auto bytes = flat(message);
    auto pot = rgpot::makePotential(bytes.data(), bytes.size() * sizeof(capnp::word));
    auto *engine = dynamic_cast<rgpot::EnginePot *>(pot.get());
    REQUIRE(engine != nullptr);
    REQUIRE(engine->libraryPath() == classical);
    REQUIRE(engine->label() == "plugin classical");
    requireSame(*pot, direct);
  }

  SECTION("an engine that refuses the payload is reported") {
    const auto wrong = builtinMessage("no_such_potential");
    capnp::MallocMessageBuilder message;
    auto plugin = message.initRoot<::PotentialConfig>().initPlugin();
    plugin.setLibraryPath(classical);
    plugin.setOpaquePayload(kj::arrayPtr(reinterpret_cast<const kj::byte *>(wrong.data()),
                                         wrong.size() * sizeof(capnp::word)));
    REQUIRE_THROWS_WITH(rgpot::makePotential(message.getRoot<::PotentialConfig>().asReader()),
                        ContainsSubstring("rgpot_engine_create failed"));
  }
}

TEST_CASE("versioned_library_name follows the host soname", "[factory][orca]") {
  using rgpot::abi::CandidateOptions;
  using rgpot::abi::SonameFormat;

  REQUIRE(ORCAC_ABI_VERSION == 1);

  // Exercise all three platform formats on every host so the Darwin and
  // Windows branches are compiled and verified on Linux as well.
  REQUIRE(rgpot::abi::versioned_library_name("orcac", ORCAC_ABI_VERSION,
                                             SonameFormat::Darwin) ==
          "liborcac.1.dylib");
  REQUIRE(rgpot::abi::versioned_library_name("orcac", 2,
                                             SonameFormat::Darwin) ==
          "liborcac.2.dylib");
  REQUIRE(rgpot::abi::versioned_library_name("cpmdc", 1,
                                             SonameFormat::Darwin) ==
          "libcpmdc.1.dylib");
  REQUIRE(rgpot::abi::versioned_library_name("qe", 1, SonameFormat::Darwin) ==
          "libqe.1.dylib");
  REQUIRE(rgpot::abi::versioned_library_name("lammpc", 1,
                                             SonameFormat::Darwin) ==
          "liblammpc.1.dylib");

  REQUIRE(rgpot::abi::versioned_library_name("orcac", ORCAC_ABI_VERSION,
                                             SonameFormat::Elf) ==
          "liborcac.so.1");
  REQUIRE(rgpot::abi::versioned_library_name("orcac", 2, SonameFormat::Elf) ==
          "liborcac.so.2");
  REQUIRE(rgpot::abi::versioned_library_name("cpmdc", 1, SonameFormat::Elf) ==
          "libcpmdc.so.1");
  REQUIRE(rgpot::abi::versioned_library_name("qe", 1, SonameFormat::Elf) ==
          "libqe.so.1");
  REQUIRE(rgpot::abi::versioned_library_name("lammpc", 1, SonameFormat::Elf) ==
          "liblammpc.so.1");

  REQUIRE(rgpot::abi::versioned_library_name("orcac", ORCAC_ABI_VERSION,
                                             SonameFormat::Windows)
              .empty());
  REQUIRE(
      rgpot::abi::versioned_library_name("cpmdc", 1, SonameFormat::Windows)
          .empty());
  REQUIRE(
      rgpot::abi::versioned_library_name("qe", 1, SonameFormat::Windows)
          .empty());
  REQUIRE(
      rgpot::abi::versioned_library_name("lammpc", 1, SonameFormat::Windows)
          .empty());

  for (const auto fmt :
       {SonameFormat::Elf, SonameFormat::Darwin, SonameFormat::Windows}) {
    REQUIRE(rgpot::abi::versioned_library_name("orcac", 0, fmt).empty());
    REQUIRE(rgpot::abi::versioned_library_name("orcac", -1, fmt).empty());
    REQUIRE(rgpot::abi::versioned_library_name("", 1, fmt).empty());
  }

  const std::string soname =
      rgpot::abi::versioned_library_name("orcac", ORCAC_ABI_VERSION);
#if defined(__APPLE__)
  REQUIRE(rgpot::abi::host_soname_format() == SonameFormat::Darwin);
  REQUIRE(soname == "liborcac.1.dylib");
#elif defined(_WIN32)
  REQUIRE(rgpot::abi::host_soname_format() == SonameFormat::Windows);
  REQUIRE(soname.empty());
#else
  REQUIRE(rgpot::abi::host_soname_format() == SonameFormat::Elf);
  REQUIRE(soname == "liborcac.so.1");
#endif

  const CandidateOptions orcac_opts{.soversion = ORCAC_ABI_VERSION};
  REQUIRE(rgpot::abi::engine_candidates("orcac", "", {}, orcac_opts,
                                        SonameFormat::Darwin) ==
          std::vector<std::string>{"liborcac.1.dylib", "liborcac.so",
                                   "./liborcac.so", "liborcac.dylib",
                                   "./liborcac.dylib", "orcac.dll"});
  REQUIRE(rgpot::abi::engine_candidates("orcac", "", {}, orcac_opts,
                                        SonameFormat::Elf) ==
          std::vector<std::string>{"liborcac.so.1", "liborcac.so",
                                   "./liborcac.so", "liborcac.dylib",
                                   "./liborcac.dylib", "orcac.dll"});
  REQUIRE(rgpot::abi::engine_candidates("orcac", "", {}, orcac_opts,
                                        SonameFormat::Windows) ==
          std::vector<std::string>{"liborcac.so", "./liborcac.so",
                                   "liborcac.dylib", "./liborcac.dylib",
                                   "orcac.dll"});
  {
    rgpot::test_support::RestoreEnv env("ORCAC_LIBRARY", "/custom/liborcac.dylib");
    rgpot::test_support::RestoreEnv other("RGPOT_ORCAC_ENGINE", nullptr);
    REQUIRE(rgpot::abi::engine_candidates(
                "orcac", "", {"ORCAC_LIBRARY", "RGPOT_ORCAC_ENGINE"},
                orcac_opts, SonameFormat::Darwin) ==
            std::vector<std::string>{"/custom/liborcac.dylib",
                                     "liborcac.1.dylib", "liborcac.so",
                                     "./liborcac.so", "liborcac.dylib",
                                     "./liborcac.dylib", "orcac.dll"});
  }

  const auto named =
      rgpot::abi::engine_candidates("orcac", "", {}, orcac_opts);
  REQUIRE_FALSE(named.empty());
  if (soname.empty()) {
    REQUIRE(named.front() == "liborcac.so");
  } else {
    REQUIRE(named.front() == soname);
  }
  const std::vector<std::string> unversioned{"liblammpc.so", "./liblammpc.so",
                                             "liblammpc.dylib",
                                             "./liblammpc.dylib", "lammpc.dll"};
  for (const auto fmt :
       {SonameFormat::Elf, SonameFormat::Darwin, SonameFormat::Windows}) {
    REQUIRE(rgpot::abi::engine_candidates("lammpc", "", {}, CandidateOptions{},
                                          fmt) == unversioned);
  }
  REQUIRE(rgpot::abi::engine_candidates("lammpc", "", {}) == unversioned);
}

TEST_CASE("the orca arm builds an ORCACPot over the released liborcac", "[factory][orca]") {
  const std::string fake = requiredEnv("RGPOT_FACTORY_ORCAC_FAKE");
  const auto log = scratchFile("rgpot_orcac_fake_log");
  RestoreEnv log_env("ORCAC_FAKE_ENGINE_LOG", log.c_str());
  std::filesystem::remove(log);

  capnp::MallocMessageBuilder message;
  auto config = message.initRoot<::PotentialConfig>();
  auto orca = config.initOrca();
  orca.setMethod("UKS PBE0");
  orca.setBasis("def2-SVP");
  orca.setKeywords("TightSCF D4");
  orca.setCharge(-1);
  orca.setMultiplicity(2);
  orca.setNprocs(4);
  orca.setMaxcoreMb(2000);
  orca.setTimeoutS(120.0);
  orca.setExecutable("/opt/orca/orca");
  orca.setScratchDir("/scratch/orca");
  // Passed through: liborcac lowers common, and the arm's basis wins.
  config.initCommon().setBasisSet("def2-TZVP");

  SECTION("ORCAC_LIBRARY names the library") {
    RestoreEnv env("ORCAC_LIBRARY", fake.c_str());
    RestoreEnv other("RGPOT_ORCAC_ENGINE", nullptr);
    auto pot = rgpot::makePotential(config.asReader());
    auto *orcac = dynamic_cast<rgpot::ORCACPot *>(pot.get());
    REQUIRE(orcac != nullptr);
    REQUIRE(pot->getType() == rgpot::PotType::ORCAC);
    REQUIRE(orcac->loadError().empty());
    REQUIRE(orcac->available());
    REQUIRE(orcac->libraryPath() == fake);
    REQUIRE(orcac->engineVersion() == "0.1.1-fake");

    const auto logged = readOrcacLog(log);
    REQUIRE(logged.kind == "config");
    capnp::FlatArrayMessageReader reader(
        kj::ArrayPtr<const capnp::word>(logged.words.data(), logged.words.size()));
    const auto root = reader.getRoot<::PotentialConfig>();
    const auto seen = root.getOrca();
    REQUIRE(std::string(seen.getMethod().cStr()) == "UKS PBE0");
    REQUIRE(std::string(seen.getBasis().cStr()) == "def2-SVP");
    REQUIRE(std::string(seen.getKeywords().cStr()) == "TightSCF D4");
    REQUIRE(std::string(seen.getExecutable().cStr()) == "/opt/orca/orca");
    REQUIRE(std::string(seen.getScratchDir().cStr()) == "/scratch/orca");
    REQUIRE(seen.getCharge() == -1);
    REQUIRE(seen.getMultiplicity() == 2);
    REQUIRE(seen.getNprocs() == 4);
    REQUIRE(seen.getMaxcoreMb() == 2000);
    REQUIRE(seen.getTimeoutS() == 120.0);
    REQUIRE(seen.getRestart());
    REQUIRE_FALSE(seen.getKeepFiles());
    REQUIRE(std::string(root.getCommon().getBasisSet().cStr()) == "def2-TZVP");

    // The fake's energy is -0.25 Hartree per atom and its gradient is
    // 0.1 * (i + 1) Hartree/Bohr; the force is the negative gradient.
    auto [e, f, v] = (*pot)(kPositions, kZ, kBox);
    (void)v;
    REQUIRE_THAT(e, WithinRel(-0.25 * 4.0 * rgpot::units::HARTREE_TO_EV, 1e-14));
    for (std::size_t i = 0; i < static_cast<std::size_t>(f.size()); ++i) {
      REQUIRE_THAT(f.data()[i], WithinRel(-0.1 * static_cast<double>(i + 1) *
                                              rgpot::units::HARTREE_BOHR_TO_EV_ANGSTROM,
                                          1e-14));
    }
  }

  SECTION("RGPOT_ORCAC_ENGINE names the library") {
    RestoreEnv env("ORCAC_LIBRARY", nullptr);
    RestoreEnv other("RGPOT_ORCAC_ENGINE", fake.c_str());
    auto pot = rgpot::makePotential(config.asReader());
    auto *orcac = dynamic_cast<rgpot::ORCACPot *>(pot.get());
    REQUIRE(orcac != nullptr);
    REQUIRE(orcac->libraryPath() == fake);
    REQUIRE(orcac->available());
  }

  SECTION("keywords that span lines are passed verbatim") {
    RestoreEnv env("ORCAC_LIBRARY", fake.c_str());
    orca.setMethod("r2SCAN-3c");
    orca.setBasis("");
    orca.setKeywords("! TightSCF\n%scf\n  maxiter 200\nend\n");
    orca.setRestart(false);
    auto pot = rgpot::makePotential(config.asReader());
    auto *orcac = dynamic_cast<rgpot::ORCACPot *>(pot.get());
    REQUIRE(orcac != nullptr);
    REQUIRE(orcac->available());
    const auto logged = readOrcacLog(log);
    REQUIRE(logged.kind == "config");
    capnp::FlatArrayMessageReader reader(
        kj::ArrayPtr<const capnp::word>(logged.words.data(), logged.words.size()));
    const auto seen = reader.getRoot<::PotentialConfig>().getOrca();
    REQUIRE(std::string(seen.getMethod().cStr()) == "r2SCAN-3c");
    REQUIRE(std::string(seen.getBasis().cStr()).empty());
    REQUIRE(std::string(seen.getKeywords().cStr()) == "! TightSCF\n%scf\n  maxiter 200\nend\n");
    REQUIRE_FALSE(seen.getRestart());
  }

  SECTION("ORCACPot takes an ORCACConfig directly") {
    rgpot::ORCACConfig c;
    c.method = "HF";
    c.basis = "STO-3G";
    c.engine_path = fake;
    rgpot::ORCACPot pot(std::move(c));
    REQUIRE(pot.available());
    REQUIRE(pot.libraryPath() == fake);
    const auto logged = readOrcacLog(log);
    REQUIRE(logged.kind == "params");
    capnp::FlatArrayMessageReader reader(
        kj::ArrayPtr<const capnp::word>(logged.words.data(), logged.words.size()));
    const auto seen = reader.getRoot<::ORCAParams>();
    REQUIRE(std::string(seen.getMethod().cStr()) == "HF");
    REQUIRE(std::string(seen.getBasis().cStr()) == "STO-3G");
    REQUIRE(std::string(seen.getKeywords().cStr()).empty());
    REQUIRE(seen.getCharge() == 0);
    REQUIRE(seen.getMultiplicity() == 1);
    REQUIRE(seen.getNprocs() == 1);
    REQUIRE(seen.getMaxcoreMb() == 1024);
    REQUIRE(seen.getTimeoutS() == 3600.0);
    REQUIRE(seen.getRestart());
    REQUIRE_FALSE(seen.getKeepFiles());
  }

  SECTION("a session orcac refuses is reported") {
    RestoreEnv env("ORCAC_LIBRARY", fake.c_str());
    orca.setMultiplicity(0);
    auto pot = rgpot::makePotential(config.asReader());
    auto *orcac = dynamic_cast<rgpot::ORCACPot *>(pot.get());
    REQUIRE(orcac != nullptr);
    REQUIRE_FALSE(orcac->available());
    REQUIRE_THAT(orcac->loadError(), ContainsSubstring("multiplicity must be at least 1"));
  }

  SECTION("keepFiles is passed through") {
    RestoreEnv env("ORCAC_LIBRARY", fake.c_str());
    orca.setKeepFiles(true);
    auto pot = rgpot::makePotential(config.asReader());
    auto *orcac = dynamic_cast<rgpot::ORCACPot *>(pot.get());
    REQUIRE(orcac != nullptr);
    REQUIRE(orcac->available());
    REQUIRE(orcac->config().keep_files);
    const auto logged = readOrcacLog(log);
    capnp::FlatArrayMessageReader reader(
        kj::ArrayPtr<const capnp::word>(logged.words.data(), logged.words.size()));
    REQUIRE(reader.getRoot<::PotentialConfig>().getOrca().getKeepFiles());
  }

  SECTION("blocks cannot be expressed") {
    rgpot::ORCACConfig c;
    c.method = "HF";
    c.blocks = "%scf\nend\n";
    c.engine_path = fake;
    rgpot::ORCACPot pot(std::move(c));
    REQUIRE_FALSE(pot.available());
    REQUIRE_THAT(pot.loadError(), ContainsSubstring("blocks") && ContainsSubstring("keywords"));
  }

  SECTION("two sessions at once") {
    RestoreEnv env("ORCAC_LIBRARY", fake.c_str());
    auto first = rgpot::makePotential(config.asReader());
    auto second = rgpot::makePotential(config.asReader());
    REQUIRE(dynamic_cast<rgpot::ORCACPot *>(first.get())->available());
    REQUIRE(dynamic_cast<rgpot::ORCACPot *>(second.get())->available());
    auto [e1, f1, v1] = (*first)(kPositions, kZ, kBox);
    auto [e2, f2, v2] = (*second)(kPositions, kZ, kBox);
    (void)v1;
    (void)v2;
    REQUIRE(e1 == e2);
    REQUIRE(f1.size() == f2.size());
    for (std::size_t i = 0; i < static_cast<std::size_t>(f1.size()); ++i) {
      REQUIRE(f1.data()[i] == f2.data()[i]);
    }
  }

#if !defined(_WIN32)
  SECTION("the cache key tells a library replaced at its path") {
    namespace fs = std::filesystem;
    const fs::path library = scratchFile("rgpot_orcac_replaced");
    fs::copy_file(fake, library, fs::copy_options::overwrite_existing);
    RestoreEnv env("ORCAC_LIBRARY", library.c_str());
    const auto key = [&] {
      auto pot = rgpot::makePotential(config.asReader());
      REQUIRE(dynamic_cast<rgpot::ORCACPot *>(pot.get())->available());
      return pot->paramsKey();
    };
    const auto of_first = key();
    REQUIRE(key() == of_first);
    fs::remove(library);
    fs::copy_file(fake, library);
    // The two copies can fall in one tick of the file system's clock.
    fs::last_write_time(library,
                        fs::last_write_time(library) + std::chrono::seconds(2));
    REQUIRE(key() != of_first);
    fs::remove(library);
  }
#endif

  SECTION("a failed run is reported") {
    RestoreEnv env("ORCAC_LIBRARY", fake.c_str());
    RestoreEnv fail("ORCAC_FAKE_FAIL", "3");
    auto pot = rgpot::makePotential(config.asReader());
    REQUIRE(dynamic_cast<rgpot::ORCACPot *>(pot.get())->available());
    REQUIRE_THROWS_WITH((*pot)(kPositions, kZ, kBox),
                        ContainsSubstring("orca exited with status 3"));
  }

  SECTION("a library without the session calls is refused") {
    const std::string classical = requiredEnv("RGPOT_FACTORY_CLASSICAL_ENGINE");
    RestoreEnv env("ORCAC_LIBRARY", classical.c_str());
    auto pot = rgpot::makePotential(config.asReader());
    auto *orcac = dynamic_cast<rgpot::ORCACPot *>(pot.get());
    REQUIRE(orcac != nullptr);
    REQUIRE_FALSE(orcac->available());
    REQUIRE_THAT(orcac->loadError(), ContainsSubstring("orcac none") &&
                                         ContainsSubstring("orcac_session_create") &&
                                         ContainsSubstring("orcac 0.1.1"));
  }

  SECTION("an older interface that still reports ABI 1 is refused") {
    const std::string legacy = requiredEnv("RGPOT_FACTORY_ORCAC_LEGACY");
    RestoreEnv env("ORCAC_LIBRARY", legacy.c_str());
    auto pot = rgpot::makePotential(config.asReader());
    auto *orcac = dynamic_cast<rgpot::ORCACPot *>(pot.get());
    REQUIRE(orcac != nullptr);
    REQUIRE_FALSE(orcac->available());
    REQUIRE_THAT(orcac->loadError(), ContainsSubstring("0.0.0-frozen") &&
                                         ContainsSubstring("orcac_session_create") &&
                                         ContainsSubstring("orcac 0.1.1"));
  }

  SECTION("an explicit engine_path is the only library tried") {
    rgpot::ORCACConfig c;
    c.method = "HF";
    c.engine_path = "/nonexistent/liborcac.so";
    rgpot::ORCACPot pot(std::move(c));
    REQUIRE_FALSE(pot.available());
    REQUIRE(pot.libraryPath().empty());
    REQUIRE_THAT(pot.loadError(),
                 ContainsSubstring("liborcac not loaded (tried /nonexistent/liborcac.so)"));
    REQUIRE_THROWS_WITH(pot(kPositions, kZ, kBox),
                        ContainsSubstring("ORCACPot: liborcac not loaded"));
  }

  SECTION("without liborcac the error names what was tried") {
    RestoreEnv env("ORCAC_LIBRARY", "/nonexistent/liborcac.so");
    RestoreEnv other("RGPOT_ORCAC_ENGINE", nullptr);
    auto pot = rgpot::makePotential(config.asReader());
    auto *orcac = dynamic_cast<rgpot::ORCACPot *>(pot.get());
    REQUIRE(orcac != nullptr);
    // A liborcac on the loader path is found by the default names after
    // ORCAC_LIBRARY.
    if (!orcac->libraryPath().empty()) {
      REQUIRE(orcac->libraryPath() != "/nonexistent/liborcac.so");
      SKIP("a default liborcac is on the loader path: " + orcac->libraryPath());
    }
    REQUIRE_FALSE(orcac->available());
    const std::string soname =
        rgpot::abi::versioned_library_name("orcac", ORCAC_ABI_VERSION);
#if defined(_WIN32)
    const char *candidate = "liborcac.so";
#else
    REQUIRE_FALSE(soname.empty());
    const char *candidate = soname.c_str();
#endif
    REQUIRE_THAT(orcac->loadError(), ContainsSubstring("liborcac not loaded") &&
                                         ContainsSubstring("/nonexistent/liborcac.so") &&
                                         ContainsSubstring(candidate));
    REQUIRE_THROWS_WITH((*pot)(kPositions, kZ, kBox),
                        ContainsSubstring("ORCACPot: liborcac not loaded"));
  }
  std::filesystem::remove(log);
}

// RGPOT_FACTORY_ORCAC_REAL names a liborcac built from subprojects/orcac.wrap
// and RGPOT_FACTORY_ORCAC_DATA its tests/data. fake_orca.sh copies
// orca6_water.engrad when ORCAC_FAKE_ENGRAD names it: energy
// -76.326775405024 Eh and the gradient below. The absolute bounds are the
// ones that file's parse test uses, 1e-12 on the energy and 1e-15 on each
// gradient component.
TEST_CASE("the orca arm runs the released liborcac", "[factory][orca][orcac-main]") {
  const char *real = std::getenv("RGPOT_FACTORY_ORCAC_REAL");
  const char *data = std::getenv("RGPOT_FACTORY_ORCAC_DATA");
  if (real == nullptr || *real == '\0' || data == nullptr || *data == '\0') {
    SKIP("RGPOT_FACTORY_ORCAC_REAL and RGPOT_FACTORY_ORCAC_DATA are not set");
  }
  const AtomMatrix water{{0.0, 0.0, 0.1173}, {0.0, 0.7572, -0.4692}, {0.0, -0.7572, -0.4692}};
  const std::vector<int> z{8, 1, 1};
  // tests/data/orca6_water.engrad, Hartree/Bohr, atom-major.
  const std::array<double, 9> grad{0.0, 0.0, 0.012473810462, -0.009128373315, 0.0,
                                   -0.006236905231, 0.009128373315, 0.0, -0.006236905231};
  const auto scratch = scratchFile("rgpot_orcac_main");
  std::filesystem::create_directories(scratch);
  const auto engrad = std::filesystem::path(data) / "orca6_water.engrad";
  RestoreEnv engrad_env("ORCAC_FAKE_ENGRAD", engrad.c_str());
  RestoreEnv env("ORCAC_LIBRARY", real);

  auto make = [&](double timeout_s) {
    capnp::MallocMessageBuilder message;
    auto orca = message.initRoot<::PotentialConfig>().initOrca();
    orca.setMethod("HF");
    orca.setBasis("STO-3G");
    orca.setKeywords("TightSCF");
    orca.setExecutable((std::filesystem::path(data) / "fake_orca.sh").string());
    orca.setScratchDir(scratch.string());
    orca.setNprocs(2);
    orca.setMaxcoreMb(400);
    orca.setTimeoutS(timeout_s);
    return rgpot::makePotential(message.getRoot<::PotentialConfig>().asReader());
  };

  {
    auto pot = make(30.0);
    auto *orcac = dynamic_cast<rgpot::ORCACPot *>(pot.get());
    REQUIRE(orcac != nullptr);
    INFO(orcac->loadError());
    REQUIRE(orcac->available());
    REQUIRE(orcac->libraryPath() == real);
    REQUIRE(orcac->engineVersion() == "0.1.2");

    auto other = make(30.0);
    REQUIRE(dynamic_cast<rgpot::ORCACPot *>(other.get())->available());

    for (int call = 0; call < 2; ++call) {
      auto [e, f, v] = (*pot)(water, z, kBox);
      (void)v;
      const double e_h = e / rgpot::units::HARTREE_TO_EV;
      REQUIRE_THAT(e_h, WithinAbs(-76.326775405024, 1e-12));
      for (std::size_t i = 0; i < grad.size(); ++i) {
        const double f_h = f.data()[i] / rgpot::units::HARTREE_BOHR_TO_EV_ANGSTROM;
        REQUIRE_THAT(f_h, WithinAbs(-grad[i], 1e-15));
      }
    }
    auto [e2, f2, v2] = (*other)(water, z, kBox);
    (void)f2;
    (void)v2;
    REQUIRE_THAT(e2 / rgpot::units::HARTREE_TO_EV, WithinAbs(-76.326775405024, 1e-12));
  }

  {
    RestoreEnv fail("ORCAC_FAKE_FAIL", "3");
    auto pot = make(30.0);
    REQUIRE(dynamic_cast<rgpot::ORCACPot *>(pot.get())->available());
    REQUIRE_THROWS_WITH((*pot)(water, z, kBox), ContainsSubstring("orca exited with status 3"));
  }

  {
    RestoreEnv sleep_env("ORCAC_FAKE_SLEEP", "30");
    auto pot = make(0.5);
    REQUIRE(dynamic_cast<rgpot::ORCACPot *>(pot.get())->available());
    REQUIRE_THROWS_WITH((*pot)(water, z, kBox), ContainsSubstring("timed out after 0.5 s"));
  }
  std::filesystem::remove_all(scratch);
}

TEST_CASE("arms this build cannot construct are refused by name", "[factory]") {
  capnp::MallocMessageBuilder message;
  auto config = message.initRoot<::PotentialConfig>();

  SECTION("none") {
    config.setNone();
    REQUIRE_THROWS_MATCHES(rgpot::makePotential(config.asReader()), std::invalid_argument,
                           Catch::Matchers::MessageMatches(ContainsSubstring("(none)")));
  }
  SECTION("gpr") {
    config.initGpr();
    REQUIRE_THROWS_MATCHES(rgpot::makePotential(config.asReader()), std::invalid_argument,
                           Catch::Matchers::MessageMatches(ContainsSubstring("gpr arm")));
  }
  SECTION("external") {
    config.initExternal();
    REQUIRE_THROWS_AS(rgpot::makePotential(config.asReader()), std::invalid_argument);
  }
  SECTION("eamTable is in the schema of this build") {
    config.initEamTable();
    REQUIRE_THROWS_MATCHES(
        rgpot::makePotential(config.asReader()), std::invalid_argument,
        Catch::Matchers::MessageMatches(ContainsSubstring("eamTable arm") &&
                                        !ContainsSubstring("newer than")));
  }
#ifndef RGPOT_HAS_CP2K
  SECTION("cp2k without -Dwith_cp2k") {
    config.initCp2k();
    REQUIRE_THROWS_MATCHES(
        rgpot::makePotential(config.asReader()), std::invalid_argument,
        Catch::Matchers::MessageMatches(ContainsSubstring("cp2k arm") &&
                                        ContainsSubstring("-Dwith_cp2k=true")));
  }
#endif
#ifndef RGPOT_HAS_EXPR
  SECTION("expr without -Dwith_expr") {
    config.initExpr();
    REQUIRE_THROWS_MATCHES(
        rgpot::makePotential(config.asReader()), std::invalid_argument,
        Catch::Matchers::MessageMatches(ContainsSubstring("-Dwith_expr=true")));
  }
#endif
  SECTION("a mopac field MOPACPot cannot take") {
    config.initMopac().setSolver(1);
    REQUIRE_THROWS_MATCHES(rgpot::makePotential(config.asReader()), std::invalid_argument,
                           Catch::Matchers::MessageMatches(ContainsSubstring("solver")));
  }
  SECTION("bytes that are not a message") {
    const std::array<unsigned char, 5> junk{1, 2, 3, 4, 5};
    REQUIRE_THROWS_AS(rgpot::makePotential(junk.data(), junk.size()), std::invalid_argument);
  }
}
