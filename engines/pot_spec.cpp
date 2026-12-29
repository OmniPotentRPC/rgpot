// MIT License
// Copyright 2023--present rgpot developers

#include "pot_spec.hpp"
#include "finite_result.hpp"
#include "potlibc_join.hpp"

#include "rgpot/Born/BornPot.hpp"
#include "rgpot/Buckingham/BuckinghamPot.hpp"
#include "rgpot/EAM/EAMPot.hpp"
#include "rgpot/EMT/EMTPot.hpp"
#include "rgpot/LennardJones/LJPot.hpp"
#include "rgpot/MEAM/MEAMPot.hpp"
#include "rgpot/Mie/MiePot.hpp"
#include "rgpot/Morse/MorsePot.hpp"
#include "rgpot/StillingerWeber/SWPot.hpp"
#include "rgpot/QSC/QSCPot.hpp"
#include "rgpot/StillingerWeber/SWSi.hpp"
#include "rgpot/SuttonChen/SuttonChenScales.hpp"
#include "rgpot/Tersoff/TersoffSiC.hpp"
#include "rgpot/abi/DynLib.hpp"
#include "rgpot/abi/EngineDlopen.hpp"
#include "rgpot/elements.hpp"
#include "rgpot/ZBL/ZBLPot.hpp"
#include "rgpot/engine_c_abi.h"
#include "rgpot/potlibc_engine.h"
#include "rgpot/stress.hpp"
#ifdef RGPOT_HAS_EAM_TABLE
#include "rgpot/EAMTable/EAMTablePot.hpp"
#endif
#ifdef RGPOT_HAS_FORTRAN_POTS
#include "rgpot/fortran/FortranPots.hpp"
#endif
#ifdef RGPOT_POT_SPEC_HAS_CPMD
#include "rgpot/CPMDPot/CPMDPot.hpp"

#include <capnp/serialize.h>
#include <kj/array.h>
#endif

#include <algorithm>
#include <cctype>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <limits>
#include <mutex>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace rgpot::spec {

namespace {

std::vector<std::string> split_elements(const std::string &text) {
  std::vector<std::string> out;
  std::string cur;
  auto flush = [&] {
    std::size_t a = 0;
    std::size_t b = cur.size();
    while (a < b && (cur[a] == ' ' || cur[a] == '\t')) {
      ++a;
    }
    while (b > a && (cur[b - 1] == ' ' || cur[b - 1] == '\t')) {
      --b;
    }
    if (b > a) {
      out.emplace_back(cur.substr(a, b - a));
    }
    cur.clear();
  };
  for (char ch : text) {
    if (ch == ',') {
      flush();
    } else {
      cur.push_back(ch);
    }
  }
  flush();
  return out;
}

int buckinghamZ(const std::string &token) {
  if (token.empty()) {
    throw std::invalid_argument("Buckingham: table is missing an atomic number");
  }
  const bool digits = std::all_of(token.begin(), token.end(), [](unsigned char ch) {
    return std::isdigit(static_cast<unsigned char>(ch)) != 0;
  });
  if (digits) {
    const int z = std::stoi(token);
    if (z <= 0) {
      throw std::invalid_argument("Buckingham: atomic numbers must be positive");
    }
    return z;
  }
  const int z = elements::atomicNumber(token);
  if (z == 0) {
    throw std::invalid_argument("Buckingham: unknown element " + token);
  }
  return z;
}

std::vector<BuckinghamConfig::Pair> buckinghamPairs(const std::string &table) {
  std::vector<BuckinghamConfig::Pair> out;
  std::size_t cursor = 0;
  while (cursor < table.size()) {
    const std::size_t comma = table.find(',', cursor);
    const std::string item = table.substr(cursor, comma == std::string::npos ? std::string::npos
                                                                             : comma - cursor);
    cursor = comma == std::string::npos ? table.size() : comma + 1;
    if (item.empty()) {
      throw std::invalid_argument("Buckingham: table item is Z1-Z2:A:rho:C");
    }
    const std::size_t dash = item.find('-');
    const std::size_t c1 = item.find(':');
    const std::size_t c2 = c1 == std::string::npos ? std::string::npos : item.find(':', c1 + 1);
    const std::size_t c3 = c2 == std::string::npos ? std::string::npos : item.find(':', c2 + 1);
    if (dash == std::string::npos || c1 == std::string::npos || c2 == std::string::npos ||
        c3 == std::string::npos || !(dash < c1) || item.find(':', c3 + 1) != std::string::npos) {
      throw std::invalid_argument("Buckingham: table item is Z1-Z2:A:rho:C");
    }
    auto number = [&](std::size_t begin, std::size_t end) {
      const std::string text = item.substr(begin, end - begin);
      std::size_t used = 0;
      double value = 0.0;
      try {
        value = std::stod(text, &used);
      } catch (const std::exception &) {
        used = 0;
      }
      if (used == 0 || used != text.size()) {
        throw std::invalid_argument("Buckingham: table coefficient is not a number");
      }
      return value;
    };
    BuckinghamConfig::Pair pair;
    pair.z1 = buckinghamZ(item.substr(0, dash));
    pair.z2 = buckinghamZ(item.substr(dash + 1, c1 - dash - 1));
    pair.A = number(c1 + 1, c2);
    pair.rho = number(c2 + 1, c3);
    pair.C = number(c3 + 1, item.size());
    out.push_back(pair);
  }
  if (out.empty()) {
    throw std::invalid_argument("Buckingham: table is empty");
  }
  return out;
}

int bornSpecies(const std::string &token) {
  if (token.empty()) {
    throw std::invalid_argument("Born: table item is Z1-Z2:A:rho:sigma:C:D");
  }
  const bool digits = std::all_of(token.begin(), token.end(), [](unsigned char c) {
    return std::isdigit(c) != 0;
  });
  if (digits) {
    int z = 0;
    try {
      z = std::stoi(token);
    } catch (const std::exception &) {
      z = 0;
    }
    if (z <= 0) {
      throw std::invalid_argument("Born: atomic number is not positive: " + token);
    }
    return z;
  }
  const int z = rgpot::elements::atomicNumber(token);
  if (z <= 0) {
    throw std::invalid_argument("Born: unknown element " + token);
  }
  return z;
}

double bornNumber(const std::string &token) {
  std::size_t end = 0;
  double out = 0.0;
  try {
    out = std::stod(token, &end);
  } catch (const std::exception &) {
    end = 0;
  }
  if (end == 0 || end != token.size()) {
    throw std::invalid_argument("Born: table item is Z1-Z2:A:rho:sigma:C:D");
  }
  return out;
}

std::vector<rgpot::BornConfig::Pair> bornPairs(const std::string &table) {
  std::vector<rgpot::BornConfig::Pair> out;
  if (table.empty()) {
    return out;
  }
  std::size_t begin = 0;
  while (begin <= table.size()) {
    const std::size_t comma = table.find(',', begin);
    const std::string item =
        table.substr(begin, comma == std::string::npos ? std::string::npos : comma - begin);
    std::vector<std::string> parts;
    std::size_t at = 0;
    while (true) {
      const std::size_t colon = item.find(':', at);
      parts.push_back(item.substr(at, colon == std::string::npos ? std::string::npos : colon - at));
      if (colon == std::string::npos) {
        break;
      }
      at = colon + 1;
    }
    if (parts.size() != 6) {
      throw std::invalid_argument("Born: table item is Z1-Z2:A:rho:sigma:C:D");
    }
    const std::size_t dash = parts[0].find('-');
    if (dash == std::string::npos || dash == 0 || dash + 1 >= parts[0].size() ||
        parts[0].find('-', dash + 1) != std::string::npos) {
      throw std::invalid_argument("Born: table item is Z1-Z2:A:rho:sigma:C:D");
    }
    rgpot::BornConfig::Pair row;
    row.z1 = bornSpecies(parts[0].substr(0, dash));
    row.z2 = bornSpecies(parts[0].substr(dash + 1));
    row.A = bornNumber(parts[1]);
    row.rho = bornNumber(parts[2]);
    row.sigma = bornNumber(parts[3]);
    row.C = bornNumber(parts[4]);
    row.D = bornNumber(parts[5]);
    out.push_back(row);
    if (comma == std::string::npos) {
      break;
    }
    begin = comma + 1;
  }
  return out;
}


int mieZ(const std::string &token) {
  if (token.empty()) {
    throw std::invalid_argument("Mie: table is missing an atomic number");
  }
  const bool digits = std::all_of(token.begin(), token.end(), [](unsigned char ch) {
    return std::isdigit(static_cast<unsigned char>(ch)) != 0;
  });
  if (digits) {
    int z = 0;
    try {
      z = std::stoi(token);
    } catch (const std::out_of_range &) {
      throw std::invalid_argument("Mie: atomic number is out of range: " + token);
    }
    if (z <= 0) {
      throw std::invalid_argument("Mie: atomic numbers must be positive");
    }
    return z;
  }
  const int z = rgpot::elements::atomicNumber(token);
  if (z == 0) {
    throw std::invalid_argument("Mie: unknown element " + token);
  }
  return z;
}

std::vector<MieConfig::Pair> miePairs(const std::string &table) {
  std::vector<MieConfig::Pair> out;
  std::size_t cursor = 0;
  bool after_comma = false;
  while (cursor < table.size()) {
    if (after_comma) {
      while (cursor < table.size() && (table[cursor] == ' ' || table[cursor] == '\t')) {
        ++cursor;
      }
    }
    if (cursor >= table.size()) {
      break;
    }
    const std::size_t comma = table.find(',', cursor);
    const std::string item =
        table.substr(cursor, comma == std::string::npos ? std::string::npos : comma - cursor);
    after_comma = comma != std::string::npos;
    cursor = comma == std::string::npos ? table.size() : comma + 1;
    if (item.empty()) {
      throw std::invalid_argument("Mie: table item is Z1-Z2:epsilon:sigma:n:m");
    }
    const std::size_t dash = item.find('-');
    const std::size_t c1 = item.find(':');
    const std::size_t c2 = c1 == std::string::npos ? std::string::npos : item.find(':', c1 + 1);
    const std::size_t c3 = c2 == std::string::npos ? std::string::npos : item.find(':', c2 + 1);
    const std::size_t c4 = c3 == std::string::npos ? std::string::npos : item.find(':', c3 + 1);
    if (dash == std::string::npos || c1 == std::string::npos || c2 == std::string::npos ||
        c3 == std::string::npos || c4 == std::string::npos || !(dash < c1) ||
        item.find(':', c4 + 1) != std::string::npos) {
      throw std::invalid_argument("Mie: table item is Z1-Z2:epsilon:sigma:n:m");
    }
    auto number = [&](std::size_t begin, std::size_t end) {
      const std::string text = item.substr(begin, end - begin);
      std::size_t used = 0;
      double value = 0.0;
      try {
        value = std::stod(text, &used);
      } catch (const std::exception &) {
        used = 0;
      }
      if (used == 0 || used != text.size()) {
        throw std::invalid_argument("Mie: table coefficient is not a number");
      }
      return value;
    };
    MieConfig::Pair pair;
    pair.z1 = mieZ(item.substr(0, dash));
    pair.z2 = mieZ(item.substr(dash + 1, c1 - dash - 1));
    pair.epsilon = number(c1 + 1, c2);
    pair.sigma = number(c2 + 1, c3);
    pair.n = number(c3 + 1, c4);
    pair.m = number(c4 + 1, item.size());
    out.push_back(pair);
  }
  if (out.empty()) {
    throw std::invalid_argument("Mie: table is empty");
  }
  return out;
}


std::string lower(std::string s) {
  std::transform(s.begin(), s.end(), s.begin(),
                 [](unsigned char c) { return std::tolower(c); });
  return s;
}

/// Options of one potential. Every key must be read once, so a key the
/// potential does not take is reported instead of ignored.
class Reader {
public:
  Reader(const std::string &name, const Options &options)
      : name_(name), options_(options), used_(options.size(), false) {}

  const std::string *find(const std::string &key) {
    const std::string *hit = nullptr;
    for (std::size_t k = 0; k < options_.size(); ++k) {
      if (lower(options_[k].first) == key) {
        if (hit != nullptr) {
          throw std::invalid_argument(name_ + ": " + key + " is given twice");
        }
        hit = &options_[k].second;
        used_[k] = true;
      }
    }
    return hit;
  }

  double real(const std::string &key, double fallback) {
    const std::string *v = find(key);
    if (v == nullptr) {
      return fallback;
    }
    std::size_t end = 0;
    double out = 0.0;
    try {
      out = std::stod(*v, &end);
    } catch (const std::exception &) {
      end = 0;
    }
    if (end == 0 || end != v->size()) {
      throw std::invalid_argument(name_ + ": " + key +
                                  " is not a number: " + *v);
    }
    return out;
  }

  int integer(const std::string &key, int fallback) {
    const double v = real(key, fallback);
    if (v != static_cast<double>(static_cast<int>(v))) {
      throw std::invalid_argument(name_ + ": " + key + " must be an integer");
    }
    return static_cast<int>(v);
  }

  std::string text(const std::string &key, const std::string &fallback) {
    const std::string *v = find(key);
    return v == nullptr ? fallback : *v;
  }

  bool flag(const std::string &key, bool fallback) {
    const std::string *v = find(key);
    if (v == nullptr) {
      return fallback;
    }
    const std::string f = lower(*v);
    if (f == "true" || f == "1" || f == "yes" || f == "on") {
      return true;
    }
    if (f == "false" || f == "0" || f == "no" || f == "off") {
      return false;
    }
    throw std::invalid_argument(name_ + ": " + key +
                                " is not a boolean: " + *v);
  }

  void finish() const {
    for (std::size_t k = 0; k < options_.size(); ++k) {
      if (!used_[k]) {
        throw std::invalid_argument(name_ + " takes no option " +
                                    options_[k].first);
      }
    }
  }

private:
  std::string name_;
  const Options &options_;
  std::vector<bool> used_;
};

#ifdef RGPOT_HAS_EAM_TABLE
EAMTableFormat tableFormat(const std::string &format, const std::string &path) {
  const std::string f = lower(format);
  if (f == "funcfl" || f == "eam") {
    return EAMTableFormat::Funcfl;
  }
  if (f == "setfl" || f == "alloy" || f == "eam/alloy") {
    return EAMTableFormat::Setfl;
  }
  if (f == "fs" || f == "eam/fs") {
    return EAMTableFormat::FinnisSinclair;
  }
  if (!f.empty()) {
    throw std::invalid_argument(
        "EAMTable: format is funcfl, setfl or fs, not " + format);
  }
  auto ends = [&](const std::string &tail) {
    return path.size() >= tail.size() &&
           lower(path.substr(path.size() - tail.size())) == tail;
  };
  if (ends(".eam.alloy") || ends(".setfl")) {
    return EAMTableFormat::Setfl;
  }
  if (ends(".eam.fs")) {
    return EAMTableFormat::FinnisSinclair;
  }
  if (ends(".eam")) {
    return EAMTableFormat::Funcfl;
  }
  throw std::invalid_argument("EAMTable: give format funcfl, setfl or fs for " +
                              path);
}
#endif

void requireFinite(const ForceInput &in, const ForceOut &out) {
  if (const char *what = notFinite(out.energy, out.F, in.nAtoms)) {
    throw std::runtime_error(what);
  }
}

template <typename P, typename... A> Built own(A &&...args) {
  auto pot = std::make_unique<P>(std::forward<A>(args)...);
  const P *kernel = pot.get();
  Built out;
  out.eval = [kernel](const ForceInput &in, ForceOut *res) {
    guardForceCall(in, res, kernelNeedsCell(*kernel));
    kernel->forceImpl(in, res);
    requireFinite(in, *res);
  };
  if constexpr (PerAtomPotential<P>) {
    out.perAtom = [kernel](const ForceInput &in, ForceOut *res,
                           const PerAtomOut &atoms) {
      invokeForcePerAtom(*kernel, in, res, atoms);
      requireFinite(in, *res);
    };
  }
  if constexpr (LocalPotential<P>) {
    out.locality = kernel->locality();
  }
  if constexpr (StagedPotential<P>) {
    if (out.locality.finite()) {
      out.densityStage = [kernel](const HalfList &list, double *densities) {
        kernel->densityStage(list, densities);
      };
      out.forceStage = [kernel](const HalfList &list, const double *densities,
                                double *forces, StageTally *tally) {
        kernel->forceStage(list, densities, forces, tally);
      };
    }
  }
  out.pot = std::move(pot);
  return out;
}

template <typename P, typename C> Built ownCut(const C &c) {
  Built out = own<P>(c);
  out.cutoff = c.cutoff;
  return out;
}

#ifdef RGPOT_POT_SPEC_HAS_CPMD
Built cpmd(const std::string &path) {
  if (path.empty()) {
    throw std::invalid_argument("CPMD needs params <serialized CPMDParams>");
  }
  std::ifstream input(path, std::ios::binary | std::ios::ate);
  if (!input) {
    throw std::invalid_argument("CPMD cannot open params file " + path);
  }
  const std::streamoff bytes = input.tellg();
  if (bytes <= 0 ||
      bytes % static_cast<std::streamoff>(sizeof(::capnp::word)) != 0) {
    throw std::invalid_argument("CPMD params file is not a flat Cap'n Proto message: " +
                                path);
  }
  input.seekg(0);
  std::vector<::capnp::word> words(
      static_cast<size_t>(bytes) / sizeof(::capnp::word));
  input.read(reinterpret_cast<char *>(words.data()),
             static_cast<std::streamsize>(bytes));
  if (!input) {
    throw std::invalid_argument("CPMD cannot read params file " + path);
  }
  auto view = kj::arrayPtr<const ::capnp::word>(words.data(), words.size());
  ::capnp::FlatArrayMessageReader reader(view);
  auto pot = std::make_unique<CPMDPot>(reader.getRoot<::CPMDParams>());
  if (!pot->available()) {
    throw std::invalid_argument(
        "CPMD could not load libcpmdc; set enginePath in CPMDParams or CPMDC_LIBRARY");
  }
  const CPMDPot *kernel = pot.get();
  Built out;
  out.eval = [kernel](const ForceInput &in, ForceOut *res) {
    kernel->forceImpl(in, res);
    requireFinite(in, *res);
  };
  out.pot = std::move(pot);
  return out;
}
#endif

const char *potlibc_plugin_filename() {
#if defined(_WIN32) || defined(_WIN64)
  return "potlibc_engine.dll";
#elif defined(__APPLE__)
  return "libpotlibc_engine.dylib";
#else
  return "libpotlibc_engine.so";
#endif
}

/// Meson names the engine potlibc_engine.dll with MSVC and
/// libpotlibc_engine.dll with MinGW. The directory fallback tries both.
void potlibc_directory_names(const char **names, size_t *count) {
#if defined(_WIN32) || defined(_WIN64)
  names[0] = "potlibc_engine.dll";
  names[1] = "libpotlibc_engine.dll";
  *count = 2;
#else
  names[0] = potlibc_plugin_filename();
  *count = 1;
#endif
}

const char *potlibc_plugin_names_text() {
#if defined(_WIN32) || defined(_WIN64)
  return "potlibc_engine.dll or libpotlibc_engine.dll";
#else
  return potlibc_plugin_filename();
#endif
}

/// RGPOT_POTLIBC_ENGINE names the engine file. When it is set and
/// non-empty it is the only candidate. A name with no '/' or '\\' has
/// no directory. That includes a bare soname and a drive-relative
/// Windows path such as C:potlibc_engine.dll, which the loader would
/// take from that drive's working directory. The name is refused before
/// dlopen, and POTLIBC_PLUGIN_DIR is not tried.
/// POTLIBC_PLUGIN_DIR is the directory of the engine file only when the
/// engine path is unset. On Windows that directory is searched for
/// potlibc_engine.dll and then libpotlibc_engine.dll. Each candidate is
/// opened, and a file that does not load does not hide the next.
struct PotlibcLibrary {
  std::vector<std::string> paths;
  const char *variable;
};

bool bare_library_name(const char *path) {
  return !rgpot::abi::has_directory_separator(path);
}

PotlibcLibrary locate_potlibc_library() {
  if (const char *full = std::getenv("RGPOT_POTLIBC_ENGINE")) {
    if (full[0] != '\0') {
      if (bare_library_name(full)) {
        throw std::invalid_argument(
            std::string("potlibc: RGPOT_POTLIBC_ENGINE=") + full +
            " is a bare library name; pass a path to the file. "
            "POTLIBC_PLUGIN_DIR is not used");
      }
      return {{full}, "RGPOT_POTLIBC_ENGINE"};
    }
  }
  if (const char *dir = std::getenv("POTLIBC_PLUGIN_DIR")) {
    if (dir[0] != '\0') {
      const char *names[2];
      size_t count = 0;
      potlibc_directory_names(names, &count);
      std::vector<std::string> paths;
      paths.reserve(count);
      for (size_t i = 0; i < count; ++i) {
        paths.push_back(join_plugin_dir(dir, names[i]));
      }
      return {std::move(paths), "POTLIBC_PLUGIN_DIR"};
    }
  }
  throw std::invalid_argument(
      std::string("potlibc: set RGPOT_POTLIBC_ENGINE to the ") +
      potlibc_plugin_names_text() +
      " path, or POTLIBC_PLUGIN_DIR to the directory that contains it");
}

using PotlibcCreateFn = RgpotEnginePot *(*)(const void *, size_t, char *,
                                            size_t);
using PotlibcDestroyFn = void (*)(RgpotEnginePot *);
using PotlibcForceFn = int (*)(RgpotEnginePot *, long, const double *,
                               const int *, double *, double *, double *,
                               const double *, rgpot_engine_coord_transform,
                               void *);
using PotlibcLastErrorFn = size_t (*)(const RgpotEnginePot *, char *, size_t);
using PotlibcAbiFn = int (*)();

/// One catalog surface behind libpotlibc_engine.so.
/// Positions are Angstrom and results are eV and eV/Angstrom. The plugin
/// converts to Bohr and Hartree. The cell pointer is required by the
/// engine ABI. The plugin does not fold coordinates into that cell.
class PotlibcSurface : public Potential<PotlibcSurface> {
public:
  PotlibcSurface(PotlibcLibrary library, RgpotPotlibcConfigV2 config)
      : Potential(PotType::Engine), id_(config.surface_id),
        atoms_(config.atom_count) {
    DynLib lib;
    std::string tried;
    for (const std::string &candidate : library.paths) {
      try {
        lib.open(candidate, false);
        path_ = candidate;
        break;
      } catch (const std::exception &err) {
        if (!tried.empty()) {
          tried += "; ";
        }
        tried += candidate;
        tried += " (";
        tried += err.what();
        tried += ")";
      }
    }
    if (path_.empty()) {
      throw std::invalid_argument(std::string("potlibc: ") + library.variable +
                                  " names " + tried + ", which did not open");
    }
    create_ = lib.sym_optional<PotlibcCreateFn>("rgpot_engine_create");
    destroy_ = lib.sym_optional<PotlibcDestroyFn>("rgpot_engine_destroy");
    force_ = lib.sym_optional<PotlibcForceFn>("rgpot_engine_force");
    last_error_ =
        lib.sym_optional<PotlibcLastErrorFn>("rgpot_engine_last_error");
    const auto abi = lib.sym_optional<PotlibcAbiFn>("rgpot_engine_abi_version");
    const auto available = lib.sym_optional<PotlibcAbiFn>("rgpot_engine_available");
    if (create_ == nullptr || destroy_ == nullptr || force_ == nullptr) {
      throw std::invalid_argument(
          "potlibc: " + path_ +
          " is missing rgpot_engine_create, rgpot_engine_destroy or "
          "rgpot_engine_force");
    }
    if (abi != nullptr && abi() != RGPOT_ENGINE_ABI_VERSION) {
      throw std::invalid_argument(
          "potlibc: " + path_ + " speaks engine ABI " + std::to_string(abi()) +
          ", this rgpot speaks " + std::to_string(RGPOT_ENGINE_ABI_VERSION));
    }
    if (available != nullptr && available() == 0) {
      throw std::invalid_argument("potlibc: " + path_ +
                                  " reports that its runtime is unavailable");
    }
    // Keep the mapping for the process lifetime. A potlibc surface may own
    // Fortran state that must outlive the last instance.
    lib.release();
    char err[1024] = {};
    pot_ = create_(&config, sizeof config, err, sizeof err);
    if (pot_ == nullptr) {
      throw std::invalid_argument(
          std::string("potlibc: rgpot_engine_create failed: ") +
          (err[0] != '\0' ? err : "no reason given"));
    }
  }

  ~PotlibcSurface() override {
    if (pot_ != nullptr && destroy_ != nullptr) {
      destroy_(pot_);
    }
  }

  PotlibcSurface(const PotlibcSurface &) = delete;
  PotlibcSurface &operator=(const PotlibcSurface &) = delete;

  void forceImpl(const ForceInput &in, ForceOut *out) const override {
    std::lock_guard<std::mutex> lock(mutex_);
    if (out == nullptr || out->F == nullptr || in.pos == nullptr ||
        in.atmnrs == nullptr || in.box == nullptr) {
      throw std::invalid_argument(
          "potlibc: the engine call needs positions, species, forces and a "
          "cell");
    }
    if (in.nAtoms > static_cast<size_t>(std::numeric_limits<long>::max())) {
      throw std::invalid_argument(
          "potlibc: atom count does not fit the engine ABI");
    }
    double energy = 0.0;
    double variance = 0.0;
    const int rc =
        force_(pot_, static_cast<long>(in.nAtoms), in.pos, in.atmnrs, out->F,
               &energy, &variance, in.box, nullptr, nullptr);
    if (rc != RGPOT_ENGINE_OK) {
      std::string why;
      if (last_error_ != nullptr) {
        char buf[1024] = {};
        last_error_(pot_, buf, sizeof buf);
        why = buf;
      }
      throw std::runtime_error(
          "potlibc: rgpot_engine_force returned " + std::to_string(rc) +
          (why.empty() ? std::string() : ": " + why));
    }
    out->energy = energy;
    out->variance = variance;
    clearStress(out);
  }

  [[nodiscard]] PotCaps caps() const noexcept override {
    PotCaps out;
    out.reentrancy = Reentrancy::PerInstance;
    out.periodic = false;
    out.stress = false;
    return out;
  }

  [[nodiscard]] uint64_t paramsKey() const noexcept override {
    uint64_t hash = UINT64_C(14695981039346656037);
    for (unsigned char byte : id_) {
      hash ^= byte;
      hash *= UINT64_C(1099511628211);
    }
    const uint64_t atoms = atoms_;
    for (size_t i = 0; i < sizeof atoms; ++i) {
      hash ^= static_cast<unsigned char>(atoms >> (8 * i));
      hash *= UINT64_C(1099511628211);
    }
    return hash;
  }

private:
  std::string id_;
  uint64_t atoms_;
  std::string path_;
  PotlibcCreateFn create_ = nullptr;
  PotlibcDestroyFn destroy_ = nullptr;
  PotlibcForceFn force_ = nullptr;
  PotlibcLastErrorFn last_error_ = nullptr;
  RgpotEnginePot *pot_ = nullptr;
  mutable std::mutex mutex_;
};

Built potlibc(Reader &r) {
  const std::string id = r.text("id", "");
  const int atoms = r.integer("atoms", 0);
  r.finish();
  if (id.empty()) {
    throw std::invalid_argument("potlibc needs id <catalog id>");
  }
  if (id.size() >= RGPOT_POTLIBC_SURFACE_ID_CAPACITY) {
    throw std::invalid_argument(
        "potlibc: id is longer than 127 characters");
  }
  if (atoms < 0) {
    throw std::invalid_argument("potlibc: atoms must be >= 0");
  }
  RgpotPotlibcConfigV2 config{};
  config.magic = RGPOT_POTLIBC_CONFIG_MAGIC;
  config.size = sizeof config;
  config.version = RGPOT_POTLIBC_CONFIG_VERSION;
  config.reserved = 0;
  config.atom_count = static_cast<uint64_t>(atoms);
  std::snprintf(config.surface_id, sizeof config.surface_id, "%s", id.c_str());
  return own<PotlibcSurface>(locate_potlibc_library(), config);
}

Built make(const std::string &key, Reader &r, double fallback) {
#ifdef RGPOT_POT_SPEC_HAS_CPMD
  if (key == "cpmd") {
    return cpmd(r.text("params", ""));
  }
#endif
  if (key == "lj") {
    LJConfig c;
    c.u0 = r.real("u0", c.u0);
    c.psi = r.real("psi", c.psi);
    c.cutoff = r.real("cutoff", fallback > 0.0 ? fallback : c.cutoff);
    c.switch_width = r.real("switch_width", c.switch_width);
    c.tail_correction = r.flag("tail_correction", c.tail_correction);
    return ownCut<LJPot>(c);
  }
  if (key == "morse") {
    MorseConfig c;
    c.De = r.real("de", c.De);
    c.a = r.real("a", c.a);
    c.re = r.real("re", c.re);
    c.cutoff = r.real("cutoff", fallback > 0.0 ? fallback : c.cutoff);
    c.switch_width = r.real("switch_width", c.switch_width);
    return ownCut<MorsePot>(c);
  }
  if (key == "zbl") {
    ZBLConfig c;
    c.cut_inner = r.real("cut_inner", c.cut_inner);
    c.cut_global =
        r.real("cut_global", fallback > 0.0 ? fallback : c.cut_global);
    Built out = own<ZBLPot>(c);
    out.cutoff = c.cut_global;
    return out;
  }
  if (key == "buckingham") {
    BuckinghamConfig c;
    c.cutoff = r.real("cutoff", fallback > 0.0 ? fallback : c.cutoff);
    c.A = r.real("a", c.A);
    c.rho = r.real("rho", c.rho);
    c.C = r.real("c", c.C);
    const int shift = r.integer("shift", 0);
    if (shift != 0 && shift != 1) {
      throw std::invalid_argument("Buckingham: shift is 0 or 1");
    }
    c.shift = shift == 1;
    const std::string table = r.text("table", "");
    if (!table.empty()) {
      c.pairs = buckinghamPairs(table);
    }
    return ownCut<BuckinghamPot>(c);
  }
  if (key == "born") {
    rgpot::BornConfig c;
    c.cutoff = r.real("cutoff", fallback > 0.0 ? fallback : c.cutoff);
    c.A = r.real("a", c.A);
    c.rho = r.real("rho", c.rho);
    c.sigma = r.real("sigma", c.sigma);
    c.C = r.real("c", c.C);
    c.D = r.real("d", c.D);
    const int shifted = r.integer("shift", c.shift ? 1 : 0);
    if (shifted != 0 && shifted != 1) {
      throw std::invalid_argument("Born: shift is 0 or 1");
    }
    c.shift = shifted == 1;
    c.pairs = bornPairs(r.text("table", ""));
    return ownCut<rgpot::BornPot>(c);
  }
  if (key == "mie") {
    MieConfig c;
    c.cutoff = r.real("cutoff", fallback > 0.0 ? fallback : c.cutoff);
    c.epsilon = r.real("epsilon", c.epsilon);
    c.sigma = r.real("sigma", c.sigma);
    c.n = r.real("n", c.n);
    c.m = r.real("m", c.m);
    const int shift = r.integer("shift", 0);
    if (shift != 0 && shift != 1) {
      throw std::invalid_argument("Mie: shift is 0 or 1");
    }
    c.shift = shift == 1;
    const std::string table = r.text("table", "");
    if (!table.empty()) {
      c.pairs = miePairs(table);
    }
    return ownCut<MiePot>(c);
  }
  if (key == "suttonchen") {
    const std::string preset = lower(r.text("preset", ""));
    SuttonChenConfig c;
    if (preset == "platinum" || preset == "pt") {
      c = sutton_chen_platinum();
    } else if (preset == "gold" || preset == "au") {
      c = sutton_chen_gold();
    } else if (!preset.empty()) {
      throw std::invalid_argument(
          "SuttonChen: preset is platinum or gold, not " + preset);
    }
    c.epsilon = r.real("epsilon", c.epsilon);
    c.c = r.real("c", c.c);
    c.a = r.real("a", c.a);
    c.n = r.integer("n", c.n);
    c.m = r.integer("m", c.m);
    c.cutoff = r.real("cutoff", fallback > 0.0 ? fallback : c.cutoff);
    c.periodic = true;
    // The host asks because caps().stress is set. This flag stays off
    // so a force-only call skips the virial.
    c.stress = false;
    return ownCut<SuttonChenPot>(c);
  }
  if (key == "qsc") {
    QSCConfig c;
    c.cutoff = r.real("cutoff", fallback > 0.0 ? fallback : c.cutoff);
    c.verlet_skin = r.real("verlet_skin", c.verlet_skin);
    c.periodic = true;
    c.stress = true;
    return ownCut<QSCPot>(c);
  }
  if (key == "meam") {
    MEAMConfig c;
    c.library = r.text("library", "");
    if (c.library.empty()) {
      throw std::invalid_argument("MEAM needs library <path>");
    }
    c.parameters = r.text("parameters", "");
    c.elements = split_elements(r.text("elements", ""));
    c.periodic = r.integer("periodic", 1) != 0;
    c.stress = r.integer("stress", 1) != 0;
    // Name an option this potential does not take before the library opens.
    r.finish();
    Built out = own<MEAMPot>(c);
    out.cutoff = static_cast<const MEAMPot *>(out.pot.get())->model().screening_radius();
    return out;
  }
#ifdef RGPOT_HAS_EAM_TABLE
  if (key == "eamtable") {
    EAMTableConfig c;
    c.path = r.text("file", "");
    if (c.path.empty()) {
      throw std::invalid_argument("EAMTable needs file <path>");
    }
    c.format = tableFormat(r.text("format", ""), c.path);
    c.skin = r.real("skin", c.skin);
    c.periodic = true;
    // The host asks because caps().stress is set. This flag stays off
    // so a force-only call skips the virial.
    c.stress = false;
    return own<EAMTablePot>(c);
  }
#endif
  if (key == "stillingerweber") {
    const std::string path = r.text("file", "");
    if (path.empty()) {
      throw std::invalid_argument("StillingerWeber needs file <path>");
    }
    const int three = r.integer("threebody", 1);
    if (three != 0 && three != 1) {
      throw std::invalid_argument("StillingerWeber: threebody is 0 or 1");
    }
    r.finish();
    const StillingerWeberConfig cfg = StillingerWeberConfig::fromFile(path, three == 1);
    Built out = own<StillingerWeberPot>(cfg);
    out.cutoff = out.locality.cutoff;
    return out;
  }
  if (key == "swsi1985") {
    return own<StillingerWeberSi>();
  }
  if (key == "tersoffsi") {
    return own<TersoffSiC>();
  }
  if (key == "emt") {
    EMTConfig c;
    const std::string params = lower(r.text("parameters", "asap"));
    if (params != "asap" && params != "rasmussen") {
      throw std::invalid_argument("EMT: parameters is asap or rasmussen");
    }
    c.rasmussen = params == "rasmussen";
    return own<EMTPot>(c);
  }
  if (key == "eamcell") {
    return own<EAMPot>();
  }
#ifdef RGPOT_HAS_FORTRAN_POTS
  if (key == "swsi") {
    return own<fortranpots::SWPot>();
  }
  if (key == "edip") {
    return own<fortranpots::EDIPPot>();
  }
  if (key == "lenoskysi") {
    return own<fortranpots::LenoskyPot>();
  }
  if (key == "eamal") {
    return own<fortranpots::EAMAlPot>();
  }
  if (key == "fehe") {
    return own<fortranpots::FeHePot>();
  }
  if (key == "cuh2") {
    return own<fortranpots::CuH2Pot>();
  }
#endif
  if (key == "potlibc") {
    return potlibc(r);
  }
  return {};
}

} // namespace

std::string names() {
  std::string out =
      "LJ Morse ZBL Buckingham Born Mie StillingerWeber SuttonChen QSC MEAM potlibc";
#ifdef RGPOT_POT_SPEC_HAS_CPMD
  out += " CPMD";
#endif
#ifdef RGPOT_HAS_EAM_TABLE
  out += " EAMTable";
#endif
  out += " SWSi1985 TersoffSi EMT EAMCell";
#ifdef RGPOT_HAS_FORTRAN_POTS
  out += " SWSi EDIP LenoskySi EAMAl FeHe CuH2";
#endif
  return out;
}

Built build(const std::string &name, const Options &options, double cutoff) {
  Built out;
  try {
    Reader reader(name, options);
    out = make(lower(name), reader, cutoff);
    if (out.pot == nullptr) {
      out.error =
          "unknown rgpot potential " + name + "; this build has " + names();
      return out;
    }
    reader.finish();
  } catch (const std::exception &e) {
    out = Built{};
    out.error = e.what();
  }
  return out;
}

int atomicNumber(const std::string &symbol) {
  return rgpot::elements::atomicNumber(symbol);
}

} // namespace rgpot::spec
