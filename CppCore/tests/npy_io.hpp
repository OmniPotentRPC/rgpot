#pragma once
// .npy / uncompressed .npz fixtures: read over NpzReader.hpp, written as
// numpy.save and numpy.savez lay them out.

#include <cstdint>
#include <fstream>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>

#include "rgpot/NpzReader.hpp"
#include "zip_io.hpp"

namespace rgpot::testio {

struct NpyArray {
  std::vector<std::size_t> shape;
  std::vector<double> data; // row-major float64
};

inline NpyArray load_npy(const std::string &path) {
  const auto array = rgpot::npz::load_npy(path);
  return {array.shape, array.f64()};
}

/// One .npy payload of format version 1.0. @p descr is the element type as
/// NumPy names it and @p bytes the C-ordered data.
inline std::vector<std::uint8_t>
npy_payload(const std::string &descr, const std::vector<std::size_t> &shape,
            const std::vector<std::uint8_t> &bytes) {
  std::ostringstream hdr;
  hdr << "{'descr': '" << descr << "', 'fortran_order': False, 'shape': (";
  for (std::size_t i = 0; i < shape.size(); ++i) {
    if (i) {
      hdr << ", ";
    }
    hdr << shape[i];
  }
  if (shape.size() == 1) {
    hdr << ",";
  }
  hdr << "), }";
  std::string header = hdr.str();
  while ((10 + header.size()) % 64 != 63) {
    header.push_back(' ');
  }
  header.push_back('\n');
  std::vector<std::uint8_t> out = {0x93, 'N', 'U', 'M', 'P', 'Y', 1, 0};
  out.push_back(static_cast<std::uint8_t>(header.size()));
  out.push_back(static_cast<std::uint8_t>(header.size() >> 8));
  out.insert(out.end(), header.begin(), header.end());
  out.insert(out.end(), bytes.begin(), bytes.end());
  return out;
}

/// The same for doubles, int64, int32 or uint8 values.
template <class T>
std::vector<std::uint8_t> npy_payload(const std::vector<T> &data,
                                      const std::vector<std::size_t> &shape) {
  std::size_t n = 1;
  for (auto d : shape) {
    n *= d;
  }
  if (data.size() != n) {
    throw std::runtime_error("npy_payload: size mismatch");
  }
  const char *descr = std::is_same_v<T, double>         ? "<f8"
                      : std::is_same_v<T, std::int64_t> ? "<i8"
                      : std::is_same_v<T, std::int32_t> ? "<i4"
                                                        : "|u1";
  static_assert(std::is_same_v<T, double> || std::is_same_v<T, std::int64_t> ||
                std::is_same_v<T, std::int32_t> ||
                std::is_same_v<T, std::uint8_t>);
  const auto *first = reinterpret_cast<const std::uint8_t *>(data.data());
  return npy_payload(descr, shape,
                     std::vector<std::uint8_t>(first, first + n * sizeof(T)));
}

inline void write_bytes(const std::string &path,
                        const std::vector<std::uint8_t> &bytes) {
  std::ofstream out(path, std::ios::binary | std::ios::trunc);
  out.write(reinterpret_cast<const char *>(bytes.data()),
            static_cast<std::streamsize>(bytes.size()));
  if (!out) {
    throw std::runtime_error("cannot write " + path);
  }
}

inline void save_npy(const std::string &path, const std::vector<double> &data,
                     const std::vector<std::size_t> &shape) {
  write_bytes(path, npy_payload(data, shape));
}

inline std::map<std::string, NpyArray> load_npz(const std::string &path) {
  std::map<std::string, NpyArray> out;
  for (const auto &[name, array] :
       rgpot::npz::load_npz(path, "golden master", "archive")) {
    out.emplace(name, NpyArray{array.shape, array.f64()});
  }
  return out;
}

/// An archive of .npy payloads, by member name without the suffix.
inline void
save_npz(const std::string &path,
         const std::map<std::string, std::vector<std::uint8_t>> &arrays) {
  std::vector<ZipMember> members;
  for (const auto &[name, payload] : arrays) {
    members.push_back({name + ".npy", payload});
  }
  write_bytes(path, zip_archive(members));
}

} // namespace rgpot::testio
