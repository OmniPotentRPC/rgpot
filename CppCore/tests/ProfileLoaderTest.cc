// MIT License
// Copyright 2023--present rgpot developers

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>

#include <capnp/message.h>
#include <capnp/serialize.h>
#include <kj/array.h>

#include <cctype>
#include <chrono>
#include <cstdlib>
#include <filesystem>
#include <string>
#include <system_error>
#include <vector>

#include "released_peers.hpp"
#include "rgpot/abi/Compat.hpp"
#include "rgpot/abi/ProfileLoader.hpp"
#include "rgpot/rpc/Potentials.capnp.h"

using Catch::Matchers::WithinAbs;

namespace {

std::string fake_engine_path() {
  const char *path = std::getenv("RGPOT_CPMD_ENGINE");
  REQUIRE(path != nullptr);
  return path;
}

std::vector<unsigned char> flat_bytes(::capnp::MallocMessageBuilder &msg) {
  auto words = ::capnp::messageToFlatArray(msg);
  const auto bytes = words.asBytes();
  return std::vector<unsigned char>(bytes.begin(), bytes.end());
}

std::vector<unsigned char> make_config() {
  ::capnp::MallocMessageBuilder msg;
  auto config = msg.initRoot<::PotentialConfig>();
  auto cpmd = config.initCpmd();
  cpmd.setFunctional("BLYP");
  cpmd.setCutOffRy(70.0);
  return flat_bytes(msg);
}

std::vector<unsigned char> make_force_input(double cell_zz) {
  ::capnp::MallocMessageBuilder msg;
  auto input = msg.initRoot<::ForceInput>();
  auto pos = input.initPos(9);
  const double coords[9] = {0.0, 0.0, 0.0, 0.96, 0.0, 0.0, -0.24, 0.93, 0.0};
  for (unsigned int i = 0; i < 9; ++i)
    pos.set(i, coords[i]);
  auto atmnrs = input.initAtmnrs(3);
  atmnrs.set(0, 8);
  atmnrs.set(1, 1);
  atmnrs.set(2, 1);
  auto box = input.initBox(9);
  for (unsigned int i = 0; i < 9; ++i)
    box.set(i, 0.0);
  box.set(0, 10.0);
  box.set(4, 10.0);
  box.set(8, cell_zz);
  input.setLengthUnit("angstrom");
  input.setEnergyUnit("eV");
  return flat_bytes(msg);
}

void set_env(const char *name, const char *value) {
#ifdef _WIN32
  _putenv_s(name, value != nullptr ? value : "");
#else
  if (value != nullptr)
    setenv(name, value, 1);
  else
    unsetenv(name);
#endif
}

// Sets the two cpmdc hint variables for one scope and restores them after.
class CpmdcHints {
public:
  CpmdcHints(const char *library, const char *engine) {
    for (int i = 0; i < 2; ++i) {
      const char *old = std::getenv(kNames[i]);
      had_[i] = old != nullptr;
      if (had_[i])
        old_[i] = old;
    }
    set_env(kNames[0], library);
    set_env(kNames[1], engine);
  }
  ~CpmdcHints() {
    for (int i = 0; i < 2; ++i)
      set_env(kNames[i], had_[i] ? old_[i].c_str() : nullptr);
  }
  CpmdcHints(const CpmdcHints &) = delete;
  CpmdcHints &operator=(const CpmdcHints &) = delete;

private:
  static constexpr const char *kNames[2] = {"CPMDC_LIBRARY",
                                            "RGPOT_CPMDC_ENGINE"};
  bool had_[2] = {false, false};
  std::string old_[2];
};

// Two copies of one engine, reached through a symlink that the test
// retargets while the first ProfileLoader is still alive.
struct EngineLink {
  std::filesystem::path path;

  EngineLink() {
    const auto stamp = std::chrono::steady_clock::now().time_since_epoch();
    path = std::filesystem::temp_directory_path() /
           ("rgpot_profile_link_" + std::to_string(stamp.count()));
    std::filesystem::create_directories(path);
  }
  ~EngineLink() {
    std::error_code ignored;
    std::filesystem::remove_all(path, ignored);
  }
  EngineLink(const EngineLink &) = delete;
  EngineLink &operator=(const EngineLink &) = delete;

  std::string copy_as(const std::string &name,
                      const std::string &source) const {
    const auto at = path / name;
    std::filesystem::copy_file(source, at);
    return at.string();
  }

  std::string link(const std::string &name, const std::string &target) const {
    const auto at = path / name;
    std::error_code ignored;
    std::filesystem::remove(at, ignored);
    std::filesystem::create_symlink(target, at);
    return at.string();
  }
};

} // namespace

TEST_CASE("ProfileLoader tries an explicit path alone", "[abi][profile]") {
  CpmdcHints hints("/env/libcpmdc.so", "/engine/libcpmdc.so");
  const auto names =
      rgpot::abi::ProfileLoader::candidates("cpmdc", "/opt/libcpmdc.so");
  REQUIRE(names == std::vector<std::string>{"/opt/libcpmdc.so"});
}

TEST_CASE("ProfileLoader tries set hints without the default names",
          "[abi][profile]") {
  {
    CpmdcHints hints("/env/libcpmdc.so", "/engine/libcpmdc.so");
    REQUIRE(
        rgpot::abi::ProfileLoader::candidates("cpmdc", "") ==
        std::vector<std::string>{"/env/libcpmdc.so", "/engine/libcpmdc.so"});
  }
  {
    CpmdcHints hints(nullptr, nullptr);
    const auto names = rgpot::abi::ProfileLoader::candidates("cpmdc", "");
    REQUIRE(names.front() == "libcpmdc.so");
    REQUIRE(names.size() == 5);
  }
}

TEST_CASE("ProfileLoader does not pass a failed hint to the default names",
          "[abi][profile]") {
  const std::string missing = "./libcpmdc_missing_for_test.so";
  CpmdcHints hints(missing.c_str(), nullptr);
  rgpot::abi::ProfileLoader loader;
  std::string why;
  try {
    loader.load("cpmdc");
  } catch (const std::runtime_error &ex) {
    why = ex.what();
  }
  REQUIRE(why.rfind("libcpmdc not loaded; " + missing + ": ", 0) == 0);
  REQUIRE(why.find("; libcpmdc.so:") == std::string::npos);
  REQUIRE_FALSE(loader.loaded());

  CpmdcHints good(fake_engine_path().c_str(), nullptr);
  loader.load("cpmdc");
  REQUIRE(loader.loaded());
}

TEST_CASE("ProfileLoader resolves the full minimum profile from one prefix",
          "[abi][profile]") {
  rgpot::abi::ProfileLoader loader;
  loader.load("cpmdc", fake_engine_path());
  REQUIRE(loader.loaded());
  REQUIRE(loader.prefix() == "cpmdc");
  REQUIRE(loader.abi_version() == 0);
  REQUIRE(loader.available() == 1);
  REQUIRE(std::string(loader.version()).find("fake") != std::string::npos);
  REQUIRE(std::string(loader.last_error()).empty());
}

TEST_CASE("ProfileLoader capabilities round-trips a Capabilities message",
          "[abi][profile]") {
  rgpot::abi::ProfileLoader loader;
  loader.load("cpmdc", fake_engine_path());

  const auto caps_bytes = loader.capabilities();
  REQUIRE(caps_bytes.size() % sizeof(::capnp::word) == 0);
  auto words = kj::arrayPtr(
      reinterpret_cast<const ::capnp::word *>(caps_bytes.data()),
      caps_bytes.size() / sizeof(::capnp::word));
  ::capnp::FlatArrayMessageReader reader(words);
  auto caps = reader.getRoot<::Capabilities>();

  REQUIRE(std::string(caps.getBackendName().cStr()) == "cpmdc");
  REQUIRE(caps.getAvailable());
  auto ops = caps.getOperations();
  REQUIRE(ops.size() == 3);
  REQUIRE(ops[0] == ::Capabilities::Operation::ENERGY);
  REQUIRE(ops[1] == ::Capabilities::Operation::FORCES);
  REQUIRE(ops[2] == ::Capabilities::Operation::GRADIENT);
  auto kinds = caps.getConfigKinds();
  REQUIRE(kinds.size() == 1);
  REQUIRE(std::string(kinds[0].cStr()) == "cpmd");
}

TEST_CASE("ProfileLoader drives a config -> session -> step evaluation",
          "[abi][profile]") {
  rgpot::abi::ProfileLoader loader;
  loader.load("cpmdc", fake_engine_path());

  const auto config = make_config();
  const double cell_zz = 12.5;
  const auto step = make_force_input(cell_zz);

  REQUIRE(loader.configure(config.data(), config.size()) == 0);

  void *session =
      loader.session_create_from_config(config.data(), config.size());
  REQUIRE(session != nullptr);
  REQUIRE(loader.session_configure(session, config.data(), config.size()) ==
          0);

  const size_t need =
      loader.potential_result_size_for_force_input(step.data(), step.size());
  REQUIRE(need > 0);
  std::vector<unsigned char> out(need);
  size_t wrote = 0;
  auto result = loader.session_calculate_result(session, step.data(),
                                                step.size(), out.data(),
                                                out.size(), &wrote);
  REQUIRE(result.ok == 1);
  REQUIRE(wrote > 0);
  loader.session_destroy(session);

  auto words = kj::arrayPtr(
      reinterpret_cast<const ::capnp::word *>(out.data()),
      wrote / sizeof(::capnp::word));
  ::capnp::FlatArrayMessageReader reader(words);
  auto decoded = reader.getRoot<::PotentialResult>();
  REQUIRE_THAT(decoded.getEnergy(), WithinAbs(0.75 + 0.001 * cell_zz, 1e-12));
  REQUIRE(decoded.getForces().size() == 9);

  std::vector<unsigned char> out_one_shot(need);
  size_t wrote_one_shot = 0;
  auto one_shot = loader.calculate_result_from_config(
      config.data(), config.size(), step.data(), step.size(),
      out_one_shot.data(), out_one_shot.size(), &wrote_one_shot);
  REQUIRE(one_shot.ok == 1);
  REQUIRE(wrote_one_shot == wrote);
  loader.finalize();
}

TEST_CASE("ProfileLoader rejects a library missing the profile symbols",
          "[abi][profile]") {
  rgpot::abi::ProfileLoader loader;
  REQUIRE_THROWS_AS(loader.load("nwchemc", fake_engine_path()),
                    std::runtime_error);
}

TEST_CASE("ProfileLoader open_candidates follows a retargeted link",
          "[abi][profile]") {
  // NWChem and CPMD open through ProfileLoader::open_candidates. held stays
  // alive across the retarget, so the first mapping is still resident.
  EngineLink dir;
  const std::string first = dir.copy_as("first.so", fake_engine_path());
  const std::string second = dir.copy_as("second.so", fake_engine_path());
  const std::string moving = dir.link("moving.so", first);

  rgpot::abi::ProfileLoader held;
  std::string err;
  REQUIRE(held.open_candidates("cpmdc", {moving}, &err));
  REQUIRE(held.version != nullptr);
  const void *const held_handle = held.lib().native_handle();
  REQUIRE(held_handle != nullptr);

  dir.link("moving.so", second);
  rgpot::abi::ProfileLoader moved;
  REQUIRE(moved.open_candidates("cpmdc", {moving}, &err));
  REQUIRE(moved.lib().native_handle() != held_handle);
  REQUIRE(moved.loaded_path() ==
          std::filesystem::canonical(second).string());
  REQUIRE(held.lib().native_handle() == held_handle);
  REQUIRE(std::string(held.version()) == std::string(moved.version()));
}

namespace {

// Capabilities builder with the host's own compatibility fields plus the
// required operations, edited by the caller to break exactly one of them.
template <typename Edit>
std::string verdict(Edit edit, const rgpot::abi::Expectation &want = {}) {
  ::capnp::MallocMessageBuilder msg;
  auto caps = msg.initRoot<::Capabilities>();
  rgpot::abi::fill_compatibility(caps);
  auto ops = caps.initOperations(2);
  ops.set(0, ::Capabilities::Operation::ENERGY);
  ops.set(1, ::Capabilities::Operation::FORCES);
  edit(caps);
  return rgpot::abi::check_capabilities(caps.asReader(), want);
}

} // namespace

TEST_CASE("Capabilities handshake accepts matching metadata",
          "[abi][profile][compat]") {
  REQUIRE(verdict([](::Capabilities::Builder) {}).empty());
}

TEST_CASE("Capabilities handshake does not check unstated metadata",
          "[abi][profile][compat]") {
  ::capnp::MallocMessageBuilder msg;
  auto caps = msg.initRoot<::Capabilities>();
  auto ops = caps.initOperations(2);
  ops.set(0, ::Capabilities::Operation::ENERGY);
  ops.set(1, ::Capabilities::Operation::FORCES);
  REQUIRE(rgpot::abi::check_capabilities(caps.asReader()).empty());
}

TEST_CASE("Capabilities handshake rejection matrix",
          "[abi][profile][compat]") {
  using B = ::Capabilities::Builder;
  struct Row {
    const char *name;
    std::string why;
    const char *needle;
  };
  const Row rows[] = {
      {"family", verdict([](B c) { c.setProtocolFamily("other.family"); }),
       "protocol family"},
      {"major", verdict([](B c) { c.setProtocolMajor(2); }), "protocol major"},
      {"schema", verdict([](B c) { c.setSchemaId("0xdeadbeef"); }),
       "schema id"},
      {"dlpack major", verdict([](B c) { c.setDlpackMajor(2); }),
       "DLPack major"},
      {"dlpack minor", verdict([](B c) {
         c.setDlpackMajor(1);
         c.setDlpackMinor(9);
       }),
       "DLPack minor"},
      {"operation", verdict([](B c) { c.initOperations(1).set(0, ::Capabilities::Operation::ENERGY); }),
       "operation"},
  };
  for (const auto &row : rows) {
    INFO(row.name);
    REQUIRE_FALSE(row.why.empty());
    REQUIRE(row.why.find(row.needle) != std::string::npos);
  }

  rgpot::abi::Expectation strict;
  constexpr uint16_t above = rgpot::abi::kProtocolMinor + 1;
  strict.protocol_minor_min = above;
  REQUIRE(verdict([](B) {}, strict).find("protocol minor") !=
          std::string::npos);
  REQUIRE(verdict([](B c) { c.setProtocolMinor(above); }, strict).empty());
  REQUIRE(rgpot::abi::force_input_expectation(false).protocol_minor_min == 0);
  REQUIRE(rgpot::abi::force_input_expectation(true).protocol_minor_min ==
          rgpot::abi::kOrbitalKeyIntroducedMinor);
}

TEST_CASE("Capabilities handshake does not compare the eindir bridge",
          "[abi][profile][compat]") {
  using B = ::Capabilities::Builder;
  REQUIRE(verdict([](B c) { rgpot::tests::stateReleasedBridge(c); }).empty());
  REQUIRE(verdict([](B c) {
            c.setBridgeAbiMajor(2);
            c.setBridgeAbiMinor(9);
            c.setBridgeLayout(7);
            c.setBridgeFeatures(1ULL << 40);
          }).empty());
}

TEST_CASE("This build states no eindir or DLPack revision",
          "[abi][profile][compat]") {
  ::capnp::MallocMessageBuilder msg;
  auto caps = msg.initRoot<::Capabilities>();
  rgpot::abi::fill_compatibility(caps);
  REQUIRE(rgpot::tests::statedRevisions(caps.asReader()) ==
          std::vector<std::uint64_t>(6));
}

TEST_CASE("Protocol minor 2 adds the stress request and minor 1 peers still load",
          "[abi][profile][compat]") {
  using B = ::Capabilities::Builder;
  STATIC_REQUIRE(rgpot::abi::kProtocolMinor == 2);
  STATIC_REQUIRE(rgpot::abi::kStressProtocolMinor == 2);

  rgpot::abi::Expectation force_only;
  rgpot::abi::Expectation stress;
  stress.protocol_minor_min = rgpot::abi::kStressProtocolMinor;

  REQUIRE(verdict([](B) {}, force_only).empty());
  REQUIRE(verdict([](B c) { c.setProtocolMinor(1); }, force_only).empty());
  REQUIRE(verdict([](B c) { c.setProtocolMinor(2); }, stress).empty());
  REQUIRE(verdict([](B c) { c.setProtocolMinor(1); }, stress) ==
          "protocol minor 1 is below the required 2");
}

TEST_CASE("Capabilities handshake accepts a schema id with an optional 0x prefix",
          "[abi][profile][compat]") {
  const std::string stored = rgpot::abi::kSchemaId;
  REQUIRE(stored.rfind("0x", 0) == 0);
  const std::string bare = stored.substr(2);
  REQUIRE(bare != stored);
  REQUIRE(verdict([&](::Capabilities::Builder caps) { caps.setSchemaId(bare); })
              .empty());

  std::string upper = stored;
  for (char &ch : upper)
    ch = static_cast<char>(std::toupper(static_cast<unsigned char>(ch)));
  REQUIRE(upper != stored);
  REQUIRE(verdict([&](::Capabilities::Builder caps) { caps.setSchemaId(upper); })
              .empty());

  std::string prefixed = "0X";
  for (char ch : bare)
    prefixed.push_back(
        static_cast<char>(std::toupper(static_cast<unsigned char>(ch))));
  REQUIRE(verdict([&](::Capabilities::Builder caps) {
            caps.setSchemaId(prefixed);
          }).empty());

  const auto mismatch =
      verdict([](::Capabilities::Builder caps) { caps.setSchemaId("deadbeef"); });
  REQUIRE(mismatch.find("schema id") != std::string::npos);
}

TEST_CASE("checked_load accepts the fake engine, whose capabilities are "
          "filled by the producer helper",
          "[abi][profile][compat]") {
  rgpot::abi::ProfileLoader loader;
  rgpot::abi::checked_load(loader, "cpmdc", fake_engine_path());
  REQUIRE(loader.loaded());

  ::capnp::MallocMessageBuilder probe;
  auto bytes = loader.capabilities();
  auto words = kj::arrayPtr(
      reinterpret_cast<const ::capnp::word *>(bytes.data()),
      bytes.size() / sizeof(::capnp::word));
  ::capnp::FlatArrayMessageReader reader(words);
  auto caps = reader.getRoot<::Capabilities>();
  REQUIRE(std::string(caps.getProtocolFamily().cStr()) ==
          rgpot::abi::kProtocolFamily);
  REQUIRE(caps.getProtocolMajor() == rgpot::abi::kProtocolMajor);
  REQUIRE(caps.getProtocolMinor() == rgpot::abi::kProtocolMinor);
  REQUIRE(std::string(caps.getSchemaId().cStr()) == rgpot::abi::kSchemaId);
#ifdef RGPOT_SCHEMA_HAS_BUILD_IDENTITY
  REQUIRE(std::string(caps.getBuildVersion().cStr()) == RGPOT_BUILD_VERSION);
  REQUIRE_FALSE(std::string(caps.getBuildVersion().cStr()).empty());
  REQUIRE(std::string(caps.getBuildRevision().cStr()) == RGPOT_BUILD_REVISION);
#endif
}

TEST_CASE("checked_load refuses an incompatible backend before dispatch",
          "[abi][profile][compat]") {
  rgpot::abi::ProfileLoader loader;
  rgpot::abi::Expectation other;
  other.family = "someone.else";
  REQUIRE_THROWS_WITH(
      rgpot::abi::checked_load(loader, "cpmdc", fake_engine_path(), other),
      Catch::Matchers::ContainsSubstring("backend refused: protocol family"));
  REQUIRE_FALSE(loader.loaded());
}

#include <capnp/ez-rpc.h>

namespace {

// A server built before Potential.getCapabilities existed: only calculate is
// overridden, so the generated default answers UNIMPLEMENTED.
class OldServer final : public Potential::Server {
public:
  kj::Promise<void> calculate(CalculateContext) override {
    return kj::READY_NOW;
  }
};

class CapabilitiesServer final : public Potential::Server {
public:
  explicit CapabilitiesServer(bool other_family = false)
      : other_family_(other_family) {}
  kj::Promise<void> calculate(CalculateContext) override {
    return kj::READY_NOW;
  }
  kj::Promise<void> getCapabilities(GetCapabilitiesContext context) override {
    auto caps = context.getResults().initCapabilities();
    auto ops = caps.initOperations(2);
    ops.set(0, ::Capabilities::Operation::ENERGY);
    ops.set(1, ::Capabilities::Operation::FORCES);
    rgpot::abi::fill_compatibility(caps);
    if (other_family_)
      caps.setProtocolFamily("other.family");
    return kj::READY_NOW;
  }

private:
  bool other_family_;
};

// Answers what a server of rgpot 4.0.0 answered.
class ReleasedServer final : public Potential::Server {
public:
  kj::Promise<void> getCapabilities(GetCapabilitiesContext context) override {
    const auto words = rgpot::tests::server400Message();
    ::capnp::FlatArrayMessageReader message(
        kj::arrayPtr(words.data(), words.size()));
    const auto caps = message.getRoot<::Capabilities>();
    REQUIRE(std::string(caps.getBackendVersion().cStr()) == "4.0.0");
    REQUIRE(rgpot::tests::statedRevisions(caps) ==
            std::vector<std::uint64_t>{1, 0, 1, 3, 1, 0});
    context.getResults().setCapabilities(caps);
    return kj::READY_NOW;
  }
};

template <typename Server> std::string server_verdict(Server server) {
  capnp::EzRpcServer rpc_server(kj::heap<Server>(std::move(server)),
                                "127.0.0.1", 0);
  auto &wait_scope = rpc_server.getWaitScope();
  const unsigned port = rpc_server.getPort().wait(wait_scope);
  capnp::EzRpcClient rpc_client("127.0.0.1", port);
  auto cap = rpc_client.getMain<Potential>();
  return rgpot::abi::check_server(cap, rpc_client.getWaitScope());
}

} // namespace

TEST_CASE("check_server accepts a server that reports compatible capabilities",
          "[abi][compat][rpc]") {
  REQUIRE(server_verdict(CapabilitiesServer()).empty());
}

TEST_CASE("check_server accepts a server of rgpot 4.0.0",
          "[abi][compat][rpc]") {
  REQUIRE(server_verdict(ReleasedServer()).empty());
}

TEST_CASE("check_server refuses a server without getCapabilities and names it",
          "[abi][compat][rpc]") {
  const std::string why = server_verdict(OldServer());
  REQUIRE(why.find("Potential.getCapabilities") != std::string::npos);
  REQUIRE(why.find("upgrade the server") != std::string::npos);
}

TEST_CASE("check_server refuses a server with another protocol family",
          "[abi][compat][rpc]") {
  const std::string why = server_verdict(CapabilitiesServer(true));
  REQUIRE(why.find("protocol family") != std::string::npos);
}
