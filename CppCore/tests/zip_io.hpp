#pragma once
// ZIP archives for tests: members written as given, one central directory
// record each.

#include <cstdint>
#include <string>
#include <vector>

#include "rgpot/ZipReader.hpp"

namespace rgpot::testio {

struct ZipMember {
  std::string name;
  std::vector<std::uint8_t> data;
  std::uint16_t method = 0; ///< Recorded only; the data is not transformed.
  /// Sizes in a ZIP64 field of the local header, as numpy.savez writes them.
  bool zip64 = false;
};

inline std::vector<std::uint8_t>
zip_archive(const std::vector<ZipMember> &members) {
  std::vector<std::uint8_t> z;
  auto push16 = [](std::vector<std::uint8_t> &v, std::uint16_t x) {
    v.push_back(std::uint8_t(x));
    v.push_back(std::uint8_t(x >> 8));
  };
  auto push32 = [](std::vector<std::uint8_t> &v, std::uint32_t x) {
    for (int i = 0; i < 4; ++i)
      v.push_back(std::uint8_t(x >> (8 * i)));
  };
  std::vector<std::uint8_t> central;
  for (const auto &m : members) {
    const auto offset = static_cast<std::uint32_t>(z.size());
    const auto size = static_cast<std::uint32_t>(m.data.size());
    const auto namelen = static_cast<std::uint16_t>(m.name.size());
    const std::uint32_t crc = zip::crc32(m.data.data(), m.data.size());
    const std::uint16_t version = m.zip64 ? 45 : 20;
    push32(z, zip::kZipLocal);
    push16(z, version);
    push16(z, 0);
    push16(z, m.method);
    push16(z, 0);
    push16(z, 0);
    push32(z, crc);
    push32(z, m.zip64 ? 0xffffffffu : size);
    push32(z, m.zip64 ? 0xffffffffu : size);
    push16(z, namelen);
    push16(z, m.zip64 ? 20 : 0);
    z.insert(z.end(), m.name.begin(), m.name.end());
    if (m.zip64) {
      push16(z, 1);
      push16(z, 16);
      for (int i = 0; i < 2; ++i) {
        push32(z, size);
        push32(z, 0);
      }
    }
    z.insert(z.end(), m.data.begin(), m.data.end());
    push32(central, zip::kZipCentral);
    push16(central, version);
    push16(central, version);
    push16(central, 0);
    push16(central, m.method);
    push16(central, 0);
    push16(central, 0);
    push32(central, crc);
    push32(central, size);
    push32(central, size);
    push16(central, namelen);
    push16(central, 0);
    push16(central, 0);
    push16(central, 0);
    push16(central, 0);
    push32(central, 0);
    push32(central, offset);
    central.insert(central.end(), m.name.begin(), m.name.end());
  }
  const auto central_off = static_cast<std::uint32_t>(z.size());
  z.insert(z.end(), central.begin(), central.end());
  push32(z, 0x06054b50u);
  push16(z, 0);
  push16(z, 0);
  push16(z, static_cast<std::uint16_t>(members.size()));
  push16(z, static_cast<std::uint16_t>(members.size()));
  push32(z, static_cast<std::uint32_t>(central.size()));
  push32(z, central_off);
  push16(z, 0);
  return z;
}

} // namespace rgpot::testio
