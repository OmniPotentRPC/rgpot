#pragma once
// MIT License
// Copyright 2023--present rgpot developers

/**
 * @brief Members of a ZIP archive through its central directory.
 *
 * Shared by the AOTI packages of UmaPot and the NumPy archives of
 * NpzReader.hpp. Reads ZIP64 and streamed (data descriptor) records, and
 * bounds every offset by the file. Not a supported interface.
 */

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <optional>
#include <ostream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace rgpot {
namespace zip {

inline constexpr uint32_t kZipLocal = 0x04034b50u;
inline constexpr uint32_t kZipCentral = 0x02014b50u;

inline uint16_t rd16(const uint8_t *p) {
  return static_cast<uint16_t>(p[0] | (uint16_t(p[1]) << 8));
}

inline uint32_t rd32(const uint8_t *p) {
  return uint32_t(p[0]) | (uint32_t(p[1]) << 8) | (uint32_t(p[2]) << 16) |
         (uint32_t(p[3]) << 24);
}

inline uint64_t rd64(const uint8_t *p) {
  return uint64_t(rd32(p)) | (uint64_t(rd32(p + 4)) << 32);
}

/// CRC-32 as a ZIP record stores it (reflected polynomial 0xedb88320).
inline uint32_t crc32(const uint8_t *data, std::size_t size) {
  constexpr auto table = [] {
    std::array<uint32_t, 256> t{};
    for (uint32_t i = 0; i < 256; ++i) {
      uint32_t c = i;
      for (int bit = 0; bit < 8; ++bit)
        c = (c & 1u) != 0 ? 0xedb88320u ^ (c >> 1) : c >> 1;
      t[i] = c;
    }
    return t;
  }();
  uint32_t c = 0xffffffffu;
  for (std::size_t i = 0; i < size; ++i)
    c = table[(c ^ data[i]) & 0xffu] ^ (c >> 8);
  return c ^ 0xffffffffu;
}

struct ZipEntry {
  std::string name;
  uint16_t method{0};
  uint16_t flags{0};
  uint32_t crc{0};
  uint64_t csize{0};
  uint64_t usize{0};
  uint64_t local{0};

  /// Neither compressed nor encrypted, so the payload is the member.
  [[nodiscard]] bool stored() const {
    return method == 0 && (flags & 1u) == 0 && csize == usize;
  }
};

// The central directory owns sizes and offsets, including ZIP64 and
// streamed (data descriptor) records whose local header holds zeros.
class ZipReader {
public:
  /// Messages read "<owner>: <kind> <path>: <what>", for example owner
  /// "UmaPot" and kind "AOTI package".
  ZipReader(const std::filesystem::path &path, std::string owner,
            std::string kind)
      : m_path(path), m_owner(std::move(owner)), m_kind(std::move(kind)) {
    m_in.open(path, std::ios::binary);
    if (!m_in)
      throw std::runtime_error(m_owner + ": cannot read " + m_kind + " " +
                               path.string());
    m_in.seekg(0, std::ios::end);
    m_size = static_cast<uint64_t>(m_in.tellg());
    read_directory();
  }

  const std::vector<ZipEntry> &entries() const { return m_entries; }

  uint64_t data_offset(const ZipEntry &e) {
    const auto hdr = read(e.local, 30);
    if (rd32(hdr.data()) != kZipLocal)
      fail("invalid local header for " + e.name);
    const uint64_t off =
        e.local + 30 + rd16(hdr.data() + 26) + rd16(hdr.data() + 28);
    require(off, e.csize);
    return off;
  }

  std::vector<uint8_t> read(uint64_t off, uint64_t len) {
    require(off, len);
    std::vector<uint8_t> buf(static_cast<std::size_t>(len));
    m_in.clear();
    m_in.seekg(static_cast<std::streamoff>(off));
    if (len && !m_in.read(reinterpret_cast<char *>(buf.data()),
                          static_cast<std::streamsize>(len)))
      fail("short read");
    return buf;
  }

  /// The bytes of a stored member, checked against its CRC-32.
  std::vector<uint8_t> read_stored(const ZipEntry &e) {
    if (!e.stored())
      fail("member " + e.name + " is compressed or encrypted");
    auto payload = read(data_offset(e), e.csize);
    if (crc32(payload.data(), payload.size()) != e.crc)
      fail("CRC-32 of member " + e.name + " does not match");
    return payload;
  }

  void copy(uint64_t off, uint64_t len, std::ostream &out) {
    require(off, len);
    m_in.clear();
    m_in.seekg(static_cast<std::streamoff>(off));
    std::vector<char> buf(1u << 20);
    while (len > 0) {
      const auto take =
          static_cast<std::size_t>(std::min<uint64_t>(len, buf.size()));
      if (!m_in.read(buf.data(), static_cast<std::streamsize>(take)))
        fail("short read");
      if (!out.write(buf.data(), static_cast<std::streamsize>(take)))
        throw std::runtime_error(m_owner + ": short write while unpacking " +
                                 m_path.string());
      len -= take;
    }
  }

  [[noreturn]] void fail(const std::string &what) const {
    throw std::runtime_error(m_owner + ": " + m_kind + " " + m_path.string() +
                             ": " + what);
  }

private:
  void require(uint64_t off, uint64_t len) const {
    if (off > m_size || len > m_size - off)
      fail("truncated ZIP record");
  }

  void read_directory() {
    if (m_size < 22)
      fail("no ZIP central directory");
    const uint64_t tail_len = std::min<uint64_t>(m_size, 65557);
    const uint64_t tail_off = m_size - tail_len;
    const auto tail = read(tail_off, tail_len);
    std::optional<uint64_t> eocd;
    for (uint64_t at = tail_len - 22;; --at) {
      if (rd32(tail.data() + at) == 0x06054b50u &&
          uint64_t(rd16(tail.data() + at + 20)) == tail_len - at - 22) {
        eocd = at;
        break;
      }
      if (at == 0)
        break;
    }
    if (!eocd)
      fail("no ZIP central directory");
    const uint8_t *e = tail.data() + *eocd;
    if (rd16(e + 4) != 0 || rd16(e + 6) != 0)
      fail("split ZIP archives are unsupported");
    uint64_t count = rd16(e + 10);
    uint64_t dir_size = rd32(e + 12);
    uint64_t dir_off = rd32(e + 16);
    if (count == 0xffffu || dir_size == 0xffffffffu ||
        dir_off == 0xffffffffu) {
      if (*eocd < 20 || rd32(e - 20) != 0x07064b50u)
        fail("missing ZIP64 locator");
      const auto z = read(rd64(e - 12), 56);
      if (rd32(z.data()) != 0x06064b50u || rd32(z.data() + 16) != 0 ||
          rd32(z.data() + 20) != 0)
        fail("invalid ZIP64 directory");
      count = rd64(z.data() + 32);
      dir_size = rd64(z.data() + 40);
      dir_off = rd64(z.data() + 48);
    }
    const auto dir = read(dir_off, dir_size);
    // A record takes at least 46 bytes, which bounds the count by the
    // directory before it sizes an allocation.
    if (count > dir.size() / 46)
      fail("invalid ZIP central entry");
    std::size_t pos = 0;
    m_entries.reserve(static_cast<std::size_t>(count));
    for (uint64_t i = 0; i < count; ++i) {
      if (dir.size() - pos < 46 || rd32(dir.data() + pos) != kZipCentral)
        fail("invalid ZIP central entry");
      const uint8_t *c = dir.data() + pos;
      ZipEntry entry;
      entry.flags = rd16(c + 8);
      entry.method = rd16(c + 10);
      entry.crc = rd32(c + 16);
      entry.csize = rd32(c + 20);
      entry.usize = rd32(c + 24);
      const uint16_t namelen = rd16(c + 28);
      const uint16_t extralen = rd16(c + 30);
      const uint16_t commentlen = rd16(c + 32);
      entry.local = rd32(c + 42);
      const std::size_t record = 46u + namelen + extralen + commentlen;
      if (record > dir.size() - pos)
        fail("truncated ZIP central entry");
      entry.name.assign(reinterpret_cast<const char *>(c + 46), namelen);
      if (entry.usize == 0xffffffffu || entry.csize == 0xffffffffu ||
          entry.local == 0xffffffffu) {
        const uint8_t *extra = c + 46 + namelen;
        const uint8_t *extra_end = extra + extralen;
        bool found = false;
        while (extra_end - extra >= 4) {
          const uint16_t kind = rd16(extra);
          const uint16_t len = rd16(extra + 2);
          extra += 4;
          if (len > extra_end - extra)
            fail("truncated ZIP extra field");
          if (kind == 1) {
            const uint8_t *field = extra;
            const uint8_t *field_end = extra + len;
            auto expand = [&](uint64_t &value) {
              if (value != 0xffffffffu)
                return;
              if (field_end - field < 8)
                fail("truncated ZIP64 size");
              value = rd64(field);
              field += 8;
            };
            expand(entry.usize);
            expand(entry.csize);
            expand(entry.local);
            found = true;
            break;
          }
          extra += len;
        }
        if (!found)
          fail("missing ZIP64 sizes");
      }
      m_entries.push_back(std::move(entry));
      pos += record;
    }
  }

  std::filesystem::path m_path;
  std::string m_owner;
  std::string m_kind;
  std::ifstream m_in;
  uint64_t m_size{0};
  std::vector<ZipEntry> m_entries;
};

} // namespace zip
} // namespace rgpot
