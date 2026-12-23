#pragma once
// MIT License
// Copyright 2023--present rgpot developers

/**
 * @brief Arrays of a NumPy .npy file or of an archive numpy.savez wrote.
 *
 * Reads format versions 1 to 3 in C order. The members of an archive are
 * stored, not compressed, as numpy.savez writes them, and are checked against
 * their CRC-32. The RPC client build compiles this header as C++17. Not a
 * supported interface.
 */

#include <cstddef>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <limits>
#include <map>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include "rgpot/ZipReader.hpp"

namespace rgpot {
namespace npz {

/// One array: its element type as NumPy names it, its shape and its bytes.
struct Array {
  std::string label; ///< Where it was read from, for messages.
  std::string descr;
  std::vector<std::size_t> shape;
  std::vector<uint8_t> bytes;

  /// Elements; one for a scalar.
  [[nodiscard]] std::size_t size() const {
    std::size_t n = 1;
    for (const std::size_t extent : shape)
      n *= extent;
    return n;
  }

  /// The values of a little-endian float64 array.
  [[nodiscard]] std::vector<double> f64() const {
    if (descr != "<f8")
      fail("holds " + descr + ", not little-endian float64 (<f8)");
    std::vector<double> out(size());
    for (std::size_t i = 0; i < out.size(); ++i) {
      const uint64_t bits = zip::rd64(bytes.data() + 8 * i);
      std::memcpy(&out[i], &bits, sizeof bits);
    }
    return out;
  }

  /// The values of a boolean or integer array.
  [[nodiscard]] std::vector<int64_t> integers() const {
    std::vector<int64_t> out(size());
    const uint8_t *p = bytes.data();
    if (descr == "|b1" || descr == "|u1") {
      for (std::size_t i = 0; i < out.size(); ++i)
        out[i] = p[i];
    } else if (descr == "|i1") {
      for (std::size_t i = 0; i < out.size(); ++i)
        out[i] = static_cast<int8_t>(p[i]);
    } else if (descr == "<i4") {
      for (std::size_t i = 0; i < out.size(); ++i)
        out[i] = static_cast<int32_t>(zip::rd32(p + 4 * i));
    } else if (descr == "<i8") {
      for (std::size_t i = 0; i < out.size(); ++i)
        out[i] = static_cast<int64_t>(zip::rd64(p + 8 * i));
    } else {
      fail("holds " + descr + ", not booleans or little-endian integers");
    }
    return out;
  }

  /// The characters of a byte array.
  [[nodiscard]] std::string text() const {
    if (descr != "|u1")
      fail("holds " + descr + ", not bytes (|u1)");
    return std::string(bytes.begin(), bytes.end());
  }

  [[nodiscard]] std::string shapeText() const {
    std::string out = "(";
    for (std::size_t i = 0; i < shape.size(); ++i)
      out += (i != 0 ? ", " : "") + std::to_string(shape[i]);
    return out + (shape.size() == 1 ? ",)" : ")");
  }

  [[noreturn]] void fail(const std::string &what) const {
    throw std::runtime_error(label + " " + what);
  }
};

/// The dictionary literal of a .npy header, in the subset NumPy writes for
/// a plain array.
class HeaderScanner {
public:
  HeaderScanner(std::string_view text, const std::string &label)
      : m_text(text), m_label(label) {}

  void scan(Array &array) {
    bool have_descr = false, have_order = false, have_shape = false;
    expect('{');
    while (!accept('}')) {
      const std::string key = quoted();
      expect(':');
      if (key == "descr" && !have_descr) {
        if (peek() == '[')
          fail("has a structured type");
        array.descr = quoted();
        have_descr = true;
      } else if (key == "fortran_order" && !have_order) {
        if (word() != "False")
          fail("is in Fortran order; save a C-ordered array");
        have_order = true;
      } else if (key == "shape" && !have_shape) {
        array.shape = extents();
        have_shape = true;
      } else {
        fail("has an unexpected header key " + key);
      }
      if (!accept(',')) {
        expect('}');
        break;
      }
    }
    if (peek() != '\0' || !have_descr || !have_order || !have_shape)
      fail("has a malformed header");
  }

private:
  [[noreturn]] void fail(const std::string &what) const {
    throw std::runtime_error(m_label + " " + what);
  }

  char peek() {
    while (m_at < m_text.size() &&
           (m_text[m_at] == ' ' || m_text[m_at] == '\n'))
      ++m_at;
    return m_at < m_text.size() ? m_text[m_at] : '\0';
  }

  bool accept(char c) {
    if (peek() != c)
      return false;
    ++m_at;
    return true;
  }

  void expect(char c) {
    if (!accept(c))
      fail("has a malformed header");
  }

  std::string quoted() {
    const char quote = peek();
    if (quote != '\'' && quote != '"')
      fail("has a malformed header");
    const std::size_t end = m_text.find(quote, m_at + 1);
    if (end == std::string_view::npos)
      fail("has a malformed header");
    std::string out(m_text.substr(m_at + 1, end - m_at - 1));
    m_at = end + 1;
    return out;
  }

  std::string word() {
    std::string out;
    for (char c = peek(); (c >= 'a' && c <= 'z') || (c >= 'A' && c <= 'Z');
         c = m_at < m_text.size() ? m_text[m_at] : '\0') {
      out.push_back(c);
      ++m_at;
    }
    return out;
  }

  std::vector<std::size_t> extents() {
    std::vector<std::size_t> out;
    expect('(');
    while (!accept(')')) {
      if (peek() < '0' || peek() > '9')
        fail("has a malformed shape");
      std::size_t value = 0;
      for (; m_at < m_text.size() && m_text[m_at] >= '0' && m_text[m_at] <= '9';
           ++m_at) {
        const auto digit = static_cast<std::size_t>(m_text[m_at] - '0');
        if (value > (std::numeric_limits<std::size_t>::max() - digit) / 10)
          fail("has an extent out of range");
        value = 10 * value + digit;
      }
      out.push_back(value);
      if (!accept(',')) {
        expect(')');
        break;
      }
    }
    return out;
  }

  std::string_view m_text;
  std::string m_label;
  std::size_t m_at = 0;
};

/// The array of one .npy payload. @p label names it in messages.
inline Array parse_npy(const std::vector<uint8_t> &data, std::string label) {
  Array array;
  array.label = std::move(label);
  if (data.size() < 10 || std::memcmp(data.data(), "\x93NUMPY", 6) != 0)
    array.fail("is not a NumPy array");
  const uint8_t major = data[6];
  if (major < 1 || major > 3)
    array.fail("has NumPy format version " + std::to_string(major) +
               ", and versions 1 to 3 are read");
  const std::size_t prefix = major == 1 ? 10 : 12;
  if (data.size() < prefix)
    array.fail("is truncated");
  const std::size_t header =
      major == 1 ? zip::rd16(data.data() + 8) : zip::rd32(data.data() + 8);
  if (header > data.size() - prefix)
    array.fail("is truncated");
  HeaderScanner(std::string_view(
                    reinterpret_cast<const char *>(data.data()) + prefix,
                    header),
                array.label)
      .scan(array);

  // Booleans, integers and reals of 1 to 8 bytes: byte order, kind, size.
  const std::string &d = array.descr;
  if (d.size() != 3 ||
      std::string_view("biuf").find(d[1]) == std::string_view::npos ||
      d[2] < '1' || d[2] > '8')
    array.fail("holds " + d + ", which is not read");
  std::size_t need = static_cast<std::size_t>(d[2] - '0');
  for (const std::size_t extent : array.shape) {
    if (extent != 0 && need > std::numeric_limits<std::size_t>::max() / extent)
      array.fail("has a shape out of range");
    need *= extent;
  }
  const std::size_t start = prefix + header;
  if (data.size() - start != need)
    array.fail("has " + std::to_string(data.size() - start) +
               " bytes of data, and shape " + array.shapeText() + " of " + d +
               " takes " + std::to_string(need));
  array.bytes.assign(data.begin() + static_cast<std::ptrdiff_t>(start),
                     data.end());
  return array;
}

/// The array of one .npy file.
inline Array load_npy(const std::filesystem::path &path) {
  std::ifstream in(path, std::ios::binary);
  if (!in)
    throw std::runtime_error("cannot read " + path.string());
  in.seekg(0, std::ios::end);
  std::vector<uint8_t> data(static_cast<std::size_t>(in.tellg()));
  in.seekg(0);
  if (!data.empty() && !in.read(reinterpret_cast<char *>(data.data()),
                                static_cast<std::streamsize>(data.size())))
    throw std::runtime_error("short read of " + path.string());
  return parse_npy(data, path.string());
}

/// Every array of an archive, by member name without .npy. Messages start
/// with "<owner>: <kind> <path>".
inline std::map<std::string, Array> load_npz(const std::filesystem::path &path,
                                             const std::string &owner,
                                             const std::string &kind) {
  zip::ZipReader archive(path, owner, kind);
  std::map<std::string, Array> out;
  for (const auto &entry : archive.entries()) {
    constexpr std::string_view suffix = ".npy";
    if (entry.name.size() <= suffix.size() ||
        entry.name.compare(entry.name.size() - suffix.size(), suffix.size(),
                           suffix) != 0)
      archive.fail("member " + entry.name + " is not a NumPy array");
    if (entry.method != 0)
      archive.fail("member " + entry.name +
                   " is compressed; write the archive with numpy.savez, not "
                   "numpy.savez_compressed");
    const std::string key =
        entry.name.substr(0, entry.name.size() - suffix.size());
    Array array = parse_npy(archive.read_stored(entry),
                            owner + ": " + kind + " " + path.string() + ": " +
                                entry.name);
    if (!out.emplace(key, std::move(array)).second)
      archive.fail("holds member " + entry.name + " twice");
  }
  if (out.empty())
    archive.fail("holds no arrays");
  return out;
}

} // namespace npz
} // namespace rgpot
