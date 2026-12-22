// MIT License
// Copyright 2023--present rgpot developers
//
// The reader of NumPy archives, over a golden that NumPy wrote and over
// archives written here byte for byte.

#include <cmath>
#include <cstdint>
#include <filesystem>
#include <string>
#include <vector>

#include <catch2/catch_all.hpp>

#include "npy_io.hpp"
#include "rgpot/NpzReader.hpp"

namespace fs = std::filesystem;
namespace npz = rgpot::npz;
using Catch::Matchers::ContainsSubstring;
using Catch::Matchers::MessageMatches;
using rgpot::testio::npy_payload;
using rgpot::testio::ZipMember;

namespace {

struct Scratch {
  fs::path dir;
  Scratch() {
    dir = fs::temp_directory_path() /
          ("rgpot-npz-" + std::to_string(Catch::rngSeed()) + "-" +
           std::to_string(reinterpret_cast<std::uintptr_t>(this)));
    fs::create_directories(dir);
  }
  ~Scratch() {
    std::error_code ignored;
    fs::remove_all(dir, ignored);
  }
  Scratch(const Scratch &) = delete;
  Scratch &operator=(const Scratch &) = delete;

  std::string write(const std::vector<std::uint8_t> &bytes) const {
    const std::string path = (dir / "case.npz").string();
    rgpot::testio::write_bytes(path, bytes);
    return path;
  }
  std::string archive(const std::vector<ZipMember> &members) const {
    return write(rgpot::testio::zip_archive(members));
  }
};

std::map<std::string, npz::Array> load(const std::string &path) {
  return npz::load_npz(path, "Reader", "archive");
}

/// A payload with the given header text, of format version 1.0.
std::vector<std::uint8_t> with_header(const std::string &header,
                                      std::size_t data_bytes,
                                      std::uint8_t major = 1) {
  std::vector<std::uint8_t> out = {0x93, 'N', 'U', 'M', 'P', 'Y', major, 0};
  out.push_back(static_cast<std::uint8_t>(header.size()));
  out.push_back(static_cast<std::uint8_t>(header.size() >> 8));
  if (major > 1) {
    out.push_back(0);
    out.push_back(0);
  }
  out.insert(out.end(), header.begin(), header.end());
  out.resize(out.size() + data_bytes, 0);
  return out;
}

const std::vector<double> kSix = {1, 2, 3, 4, 5, 6};

} // namespace

TEST_CASE("the CRC-32 of the check string is the published value",
          "[npz]") {
  const std::string text = "123456789";
  CHECK(rgpot::zip::crc32(reinterpret_cast<const std::uint8_t *>(text.data()),
                          text.size()) == 0xcbf43926u);
  CHECK(rgpot::zip::crc32(nullptr, 0) == 0u);
}

TEST_CASE("an archive that NumPy wrote is read", "[npz]") {
  const auto got = load("CppCore/tests/data/expr/geometry.npz");
  REQUIRE(got.size() == 3);
  CHECK(got.at("positions").shape == std::vector<std::size_t>{2, 3});
  CHECK(got.at("positions").f64() ==
        std::vector<double>{0.0, 0.0, 0.0, 1.5, 0.0, 0.0});
  CHECK(got.at("numbers").shape == std::vector<std::size_t>{2});
  CHECK(got.at("numbers").f64() == std::vector<double>{18.0, 18.0});
  CHECK(got.at("box").shapeText() == "(3, 3)");
  CHECK(got.at("box").f64() ==
        std::vector<double>{40.0, 0.0, 0.0, 0.0, 40.0, 0.0, 0.0, 0.0, 40.0});
}

TEST_CASE("each element type is read as it is stored", "[npz]") {
  const Scratch scratch;
  const std::int64_t wide = std::int64_t{1} << 40;
  // The records of a current NumPy, which reserves ZIP64 sizes for a member
  // before it knows them.
  const auto got = load(scratch.archive({
      {"matrix.npy",
       npy_payload(std::vector<double>{1.5, -2.25, 3.0, 0.1, 1e-300, -0.0},
                   {2, 3}),
       0, true},
      {"scalar.npy", npy_payload(std::vector<double>{0.1}, {}), 0, true},
      {"flags.npy", npy_payload("|b1", {2}, {1, 0}), 0, true},
      {"small.npy", npy_payload("|i1", {2}, {0xfd, 0x7f}), 0, true},
      {"letters.npy", npy_payload("|u1", {6}, {'v', '1', ' ', '2', ' ', '0'}),
       0, true},
      {"counts.npy", npy_payload(std::vector<std::int32_t>{-7, 8}, {2}), 0,
       true},
      {"large.npy", npy_payload(std::vector<std::int64_t>{-wide, wide}, {2, 1}),
       0, true},
      {"empty.npy", npy_payload(std::vector<double>{}, {0, 3}), 0, true},
      {"narrow.npy", npy_payload("<f4", {1}, {0, 0, 0, 0x3f}), 0, true},
  }));
  REQUIRE(got.size() == 9);

  const auto &matrix = got.at("matrix");
  CHECK(matrix.shape == std::vector<std::size_t>{2, 3});
  CHECK(matrix.shapeText() == "(2, 3)");
  const auto m = matrix.f64();
  CHECK(m == std::vector<double>{1.5, -2.25, 3.0, 0.1, 1e-300, -0.0});
  CHECK(std::signbit(m[5]));

  CHECK(got.at("scalar").shape.empty());
  CHECK(got.at("scalar").f64() == std::vector<double>{0.1});
  CHECK(got.at("flags").integers() == std::vector<std::int64_t>{1, 0});
  CHECK(got.at("small").integers() == std::vector<std::int64_t>{-3, 127});
  CHECK(got.at("letters").text() == "v1 2 0");
  CHECK(got.at("counts").integers() == std::vector<std::int64_t>{-7, 8});
  CHECK(got.at("large").integers() == std::vector<std::int64_t>{-wide, wide});
  CHECK(got.at("empty").shape == std::vector<std::size_t>{0, 3});
  CHECK(got.at("empty").f64().empty());

  // Values are never converted between types.
  CHECK(got.at("narrow").descr == "<f4");
  CHECK_THROWS_MATCHES(
      got.at("narrow").f64(), std::runtime_error,
      MessageMatches(ContainsSubstring("narrow.npy holds <f4, not "
                                       "little-endian float64")));
  CHECK_THROWS_MATCHES(got.at("counts").f64(), std::runtime_error,
                       MessageMatches(ContainsSubstring("holds <i4")));
  CHECK_THROWS_MATCHES(got.at("matrix").integers(), std::runtime_error,
                       MessageMatches(ContainsSubstring("holds <f8")));
  CHECK_THROWS_MATCHES(got.at("flags").text(), std::runtime_error,
                       MessageMatches(ContainsSubstring("holds |b1")));
}

TEST_CASE("the test writer and the reader agree", "[npz]") {
  const Scratch scratch;
  const std::string path = (scratch.dir / "round.npz").string();
  rgpot::testio::save_npz(
      path, {{"R", npy_payload(kSix, {2, 3})},
             {"z", npy_payload(std::vector<std::int64_t>{8, 1}, {2})}});
  const auto got = load(path);
  REQUIRE(got.size() == 2);
  CHECK(got.at("R").f64() == kSix);
  CHECK(got.at("z").integers() == std::vector<std::int64_t>{8, 1});
}

TEST_CASE("format versions 2 and 3 carry a four byte header length",
          "[npz]") {
  const std::string header =
      "{'descr': '<f8', 'fortran_order': False, 'shape': (2,), }\n";
  for (const std::uint8_t major : {2, 3}) {
    const auto array = npz::parse_npy(with_header(header, 16, major), "x");
    CHECK(array.shape == std::vector<std::size_t>{2});
  }
}

TEST_CASE("an archive that cannot be read whole is refused by name",
          "[npz]") {
  const Scratch scratch;
  const auto good = npy_payload(kSix, {2, 3});
  auto refused = [](const std::string &path, const std::string &what) {
    CHECK_THROWS_MATCHES(load(path), std::runtime_error,
                         MessageMatches(ContainsSubstring(what)));
  };

  SECTION("no such file") {
    refused((scratch.dir / "absent.npz").string(),
            "Reader: cannot read archive ");
  }
  SECTION("not an archive") {
    refused(scratch.write({1, 2, 3}), "no ZIP central directory");
  }
  SECTION("no arrays") { refused(scratch.archive({}), "holds no arrays"); }
  SECTION("compressed") {
    refused(scratch.archive({{"R.npy", good, 8}}),
            "member R.npy is compressed; write the archive with numpy.savez, "
            "not numpy.savez_compressed");
  }
  SECTION("damaged") {
    auto bytes = rgpot::testio::zip_archive({{"R.npy", good}});
    // The last data byte precedes the central directory.
    const auto at = bytes.size() - 22 - 46 - 5 - 1;
    bytes[at] ^= 0x01u;
    refused(scratch.write(bytes), "CRC-32 of member R.npy does not match");
  }
  SECTION("a member twice") {
    refused(scratch.archive({{"R.npy", good}, {"R.npy", good}}),
            "holds member R.npy twice");
  }
  SECTION("a member that is no array") {
    refused(scratch.archive({{"readme.txt", {'h', 'i'}}}),
            "member readme.txt is not a NumPy array");
    refused(scratch.archive({{"R.npy", {'h', 'i'}}}),
            "R.npy is not a NumPy array");
  }
  SECTION("cut short") {
    auto bytes = rgpot::testio::zip_archive({{"R.npy", good}});
    bytes.erase(bytes.begin() + 40, bytes.begin() + 60);
    CHECK_THROWS_AS(load(scratch.write(bytes)), std::runtime_error);
  }
}

TEST_CASE("an array the reader does not take is refused by name", "[npz]") {
  auto refused = [](const std::vector<std::uint8_t> &payload,
                    const std::string &what) {
    CHECK_THROWS_MATCHES(npz::parse_npy(payload, "R.npy"), std::runtime_error,
                         MessageMatches(ContainsSubstring("R.npy " + what)));
  };
  auto header = [](const std::string &descr, const std::string &order,
                   const std::string &shape) {
    return "{'descr': " + descr + ", 'fortran_order': " + order +
           ", 'shape': " + shape + ", }\n";
  };
  refused(with_header(header("'<f8'", "True", "(2, 3)"), 48),
          "is in Fortran order");
  refused(with_header(header("[('a', '<f8')]", "False", "(2,)"), 16),
          "has a structured type");
  refused(with_header(header("'<c16'", "False", "(2,)"), 32),
          "holds <c16, which is not read");
  refused(with_header(header("'|O'", "False", "(2,)"), 16),
          "holds |O, which is not read");
  refused(with_header(header("'<f8'", "False", "(2,)"), 24),
          "has 24 bytes of data, and shape (2,) of <f8 takes 16");
  refused(with_header(header("'<f8'", "False", "(2, -1)"), 0),
          "has a malformed shape");
  refused(with_header(header("'<f8'", "False",
                             "(99999999999999999999999, 2)"),
                      0),
          "has an extent out of range");
  refused(with_header(header("'<f8'", "False",
                             "(4294967296, 4294967296, 8)"),
                      0),
          "has a shape out of range");
  refused(with_header("{'descr': '<f8', 'shape': (2,), }\n", 16),
          "has a malformed header");
  refused(with_header("{'descr': '<f8', 'fortran_order': False, 'shape': "
                      "(2,), 'extra': 1}\n",
                      16),
          "has an unexpected header key extra");
  refused(with_header("{'descr': '<f8", 0), "has a malformed header");
  refused(with_header(header("'<f8'", "False", "(2,)"), 16, 4),
          "has NumPy format version 4");
  auto cut = with_header(header("'<f8'", "False", "(2,)"), 0);
  cut.resize(20);
  refused(cut, "is truncated");
  refused({0x93, 'N', 'U', 'M'}, "is not a NumPy array");

  // Big-endian doubles parse, and are refused where values are read.
  const auto swapped =
      npz::parse_npy(with_header(header("'>f8'", "False", "(2,)"), 16), "R");
  CHECK_THROWS_MATCHES(swapped.f64(), std::runtime_error,
                       MessageMatches(ContainsSubstring("holds >f8")));
}
