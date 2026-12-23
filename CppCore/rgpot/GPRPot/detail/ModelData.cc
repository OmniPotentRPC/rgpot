// MIT License
// Copyright 2023--present rgpot developers

#include "rgpot/GPRPot/detail/ModelData.hpp"

#include "rgpot/NpzReader.hpp"
#include "rgpot/elements.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <initializer_list>
#include <limits>
#include <locale>
#include <map>
#include <sstream>
#include <stdexcept>
#include <utility>

namespace rgpot {
namespace gpr_detail {

namespace {

bool allFinite(const std::vector<double> &values) {
  return std::all_of(values.begin(), values.end(),
                     [](double v) { return std::isfinite(v); });
}

/// The arrays of one file. Failures are std::runtime_error, as in the
/// reader; asModelFile() gives them their type.
class Archive {
public:
  using Shape = std::vector<std::size_t>;

  Archive(const std::string &path, const std::string &kind)
      : m_label("GPRPot: " + kind + " " + path),
        m_arrays(npz::load_npz(path, "GPRPot", kind)) {}

  [[noreturn]] void fail(const std::string &what) const {
    throw std::runtime_error(m_label + ": " + what);
  }

  /// Fails on an array that is not one of @p names.
  void only(std::initializer_list<const char *> names) const {
    for (const auto &[name, array] : m_arrays) {
      if (std::find(names.begin(), names.end(), name) != names.end()) {
        continue;
      }
      std::string known;
      for (const char *each : names) {
        known += std::string(known.empty() ? "" : ", ") + each;
      }
      fail("holds " + name + ", and the arrays read are " + known);
    }
  }

  [[nodiscard]] bool has(const std::string &name) const {
    return m_arrays.count(name) != 0;
  }

  [[nodiscard]] const npz::Array &need(const std::string &name) const {
    const auto found = m_arrays.find(name);
    if (found == m_arrays.end()) {
      fail("holds no array " + name);
    }
    return found->second;
  }

  /// The array @p name, in one of @p shapes.
  [[nodiscard]] const npz::Array &
  shaped(const std::string &name, std::initializer_list<Shape> shapes) const {
    const npz::Array &array = need(name);
    if (std::find(shapes.begin(), shapes.end(), array.shape) == shapes.end()) {
      std::string wanted;
      for (const Shape &shape : shapes) {
        npz::Array example;
        example.shape = shape;
        wanted += (wanted.empty() ? "" : " or ") + example.shapeText();
      }
      array.fail("has shape " + array.shapeText() + ", not " + wanted);
    }
    return array;
  }

  [[nodiscard]] std::vector<double>
  reals(const std::string &name, std::initializer_list<Shape> shapes) const {
    const npz::Array &array = shaped(name, shapes);
    std::vector<double> values = array.f64();
    if (!allFinite(values)) {
      array.fail("holds a value that is not finite");
    }
    return values;
  }

  [[nodiscard]] double real(const std::string &name) const {
    return reals(name, {{1}, {}}).front();
  }

  [[nodiscard]] std::vector<int>
  integers(const std::string &name, std::initializer_list<Shape> shapes) const {
    const npz::Array &array = shaped(name, shapes);
    std::vector<int> out;
    for (const std::int64_t value : array.integers()) {
      if (value < std::numeric_limits<int>::min() ||
          value > std::numeric_limits<int>::max()) {
        array.fail("holds " + std::to_string(value) + ", which is no int");
      }
      out.push_back(static_cast<int>(value));
    }
    return out;
  }

  [[nodiscard]] int integer(const std::string &name) const {
    return integers(name, {{1}, {}}).front();
  }

private:
  std::string m_label;
  std::map<std::string, npz::Array> m_arrays;
};

template <class Load> auto asModelFile(Load &&load) {
  try {
    return load();
  } catch (const std::runtime_error &error) {
    throw GPRError(GPRErrorCode::ModelFile, error.what());
  }
}

/// The identity text of a trained state: numbers between blanks, and every
/// matrix as its row count, its column count and its entries.
class IdentityText {
public:
  IdentityText(const Archive &file, const std::string &text)
      : m_file(file), m_text(text), m_entries(text.size()) {
    m_text.imbue(std::locale::classic());
  }

  [[noreturn]] void malformed() const {
    m_file.fail("has a malformed identity");
  }

  void require(bool holds) const {
    if (!holds) {
      malformed();
    }
  }

  template <class T> T next() {
    T value{};
    require(static_cast<bool>(m_text >> value));
    return value;
  }

  /// The entries of a matrix. @p rows receives its row count.
  template <class T> std::vector<T> matrix(std::size_t &rows) {
    const auto r = next<long long>();
    const auto c = next<long long>();
    const auto limit = static_cast<long long>(m_entries);
    require(r >= 0 && c >= 0 && r <= limit && c <= limit &&
            (c == 0 || r <= limit / c));
    rows = static_cast<std::size_t>(r);
    std::vector<T> out(static_cast<std::size_t>(r * c));
    for (T &value : out) {
      value = next<T>();
    }
    return out;
  }

  /// The entries of a matrix with one row, or with none.
  template <class T> std::vector<T> row() {
    std::size_t rows = 0;
    std::vector<T> out = matrix<T>(rows);
    require(rows == 1 || out.empty());
    return out;
  }

  void end() {
    std::string more;
    require(!(m_text >> more));
  }

private:
  const Archive &m_file;
  std::istringstream m_text;
  std::size_t m_entries;
};

GPRTrainingSet readTrainingArchive(const std::string &path) {
  const Archive file(path, "training archive");
  file.only({"R", "E", "G", "atomic_numbers", "is_frozen", "atom_types"});

  const std::size_t atoms = file.need("atomic_numbers").size();
  const std::size_t rows = file.need("E").size();
  GPRTrainingSet out;
  out.atomic_numbers = file.integers("atomic_numbers", {{atoms}});
  if (file.has("is_frozen")) {
    out.is_frozen = file.integers("is_frozen", {{atoms}});
  }
  if (file.has("atom_types")) {
    out.atom_types = file.integers("atom_types", {{atoms}});
  }
  out.energies = file.reals("E", {{rows}, {rows, 1}});
  out.positions = file.reals("R", {{rows, 3 * atoms}, {rows, atoms, 3}});
  out.gradients = file.reals("G", {{rows, 3 * atoms}, {rows, atoms, 3}});
  if (const std::string problem = trainingSetProblem(out); !problem.empty()) {
    file.fail(problem);
  }
  return out;
}

TrainedState readTrainedState(const std::string &path) {
  const Archive file(path, "trained state");
  if (const int version = file.integer("format_version"); version != 1) {
    file.fail("has format version " + std::to_string(version) +
              ", and version 1 is read");
  }
  if (file.integer("has_pair_kernel") == 0) {
    file.fail("holds rows without a fitted kernel");
  }
  // The C interface of gpridge builds one kernel, in one model profile and
  // without a cell. A state of another model would restore as a different
  // surface.
  const auto refuse = [&](bool present, const std::string &what) {
    if (present) {
      file.fail("has " + what +
                ", which the C interface of gpridge cannot rebuild");
    }
  };
  constexpr int kExtendedProfile = 2;
  const int profile = file.integer("model_profile");
  refuse(profile != kExtendedProfile,
         "model profile " + std::to_string(profile));
  refuse(file.integer("has_atomistic_length_scale") != 0,
         "an internal-coordinate kernel");
  refuse(file.real("pair_cutoff") != 0.0, "a pair cutoff");
  refuse(file.real("const_sigma2") != 0.0, "a constant covariance");

  TrainedState out;
  FittedKernel &kernel = out.kernel;
  kernel.output_mean = file.real("output_mean");
  kernel.output_scale = file.real("output_scale");
  kernel.signal_variance = file.real("magn_sigma2");
  kernel.noise_variance =
      file.real("sigma2") * kernel.output_scale * kernel.output_scale;
  const std::size_t scales = file.need("length_scale").size();
  kernel.length_scales = file.reals("length_scale", {{1, scales}, {scales, 1}});
  if (!(kernel.output_scale > 0.0) || !(kernel.signal_variance > 0.0) ||
      !(kernel.noise_variance > 0.0) || scales == 0 ||
      !std::all_of(kernel.length_scales.begin(), kernel.length_scales.end(),
                   [](double length) { return length > 0.0; })) {
    file.fail("has a scale, a variance or a length scale that is not "
              "positive");
  }

  ModelData &data = out.data;
  IdentityText identity(file, file.need("identity").text());
  const auto version = identity.next<std::string>();
  identity.require(version == "v1" || version == "v2");
  identity.require(identity.next<int>() == profile);
  const bool zbl = identity.next<int>() != 0;
  const bool morse = identity.next<int>() != 0;
  refuse(identity.next<int>() != 0, "an internal-coordinate kernel");
  refuse(version == "v2" && identity.next<int>() != 0,
         "a geodesic-heat kernel");
  refuse(zbl && morse, "two prior means");
  kernel.prior_mean = zbl     ? GPRPriorMean::ZBL
                      : morse ? GPRPriorMean::Morse
                              : GPRPriorMean::Constant;

  data.atomic_numbers = identity.row<int>();
  data.is_frozen = identity.row<int>();
  data.types = identity.row<int>();
  const auto moving_types = identity.row<int>();
  const auto site_types = identity.row<int>();
  const auto site_positions = identity.row<double>();
  std::size_t types = 0;
  kernel.pair_types = identity.matrix<int>(types);
  kernel.types = static_cast<int>(types);
  bool cell = false;
  for (int i = 0; i < 9; ++i) {
    cell = identity.next<double>() != 0.0 || cell;
  }
  identity.end();
  refuse(cell, "a periodic cell");

  const std::size_t atoms = data.atomic_numbers.size();
  identity.require(atoms > 0 && data.is_frozen.size() == atoms &&
                   data.types.size() == atoms &&
                   site_positions.size() == 3 * site_types.size() &&
                   types > 0 && kernel.pair_types.size() == types * types);
  // One element per type, as gpridge reads the file.
  std::map<int, int> element;
  std::vector<int> expected_moving;
  std::size_t frozen = 0;
  for (std::size_t i = 0; i < atoms; ++i) {
    const int z = data.atomic_numbers[i];
    const int type = data.types[i];
    identity.require(z >= 1 &&
                     z <= static_cast<int>(elements::symbols.size()) &&
                     type >= 0 && type < kernel.types &&
                     element.emplace(type, z).first->second == z);
    if (data.is_frozen[i] != 0) {
      ++frozen;
    } else {
      expected_moving.push_back(type);
    }
  }
  identity.require(!moving_types.empty() && moving_types == expected_moving &&
                   site_types.size() <= frozen);
  for (std::size_t s = 0; s < site_types.size(); ++s) {
    const auto known = element.find(site_types[s]);
    identity.require(known != element.end());
    data.sites.push_back({known->second,
                          site_types[s],
                          {site_positions[3 * s], site_positions[3 * s + 1],
                           site_positions[3 * s + 2]},
                          true});
  }
  if (kernel.prior_mean != GPRPriorMean::Constant &&
      site_types.size() < frozen) {
    file.fail("leaves frozen atoms out of the covariance, and its prior mean "
              "needs their positions, which the file does not record");
  }

  // Every pair the covariance forms has a length scale.
  const int slots = 1 + *std::max_element(kernel.pair_types.begin(),
                                          kernel.pair_types.end());
  identity.require(scales == 1 || static_cast<std::size_t>(slots) == scales);
  std::vector<int> partners = moving_types;
  partners.insert(partners.end(), site_types.begin(), site_types.end());
  for (std::size_t i = 0; i < moving_types.size(); ++i) {
    for (std::size_t j = i + 1; j < partners.size(); ++j) {
      const std::size_t a = static_cast<std::size_t>(partners[i]);
      const std::size_t b = static_cast<std::size_t>(partners[j]);
      const int slot = kernel.pair_types[a * types + b];
      identity.require(slot >= 0 && kernel.pair_types[b * types + a] == slot);
    }
  }

  const std::size_t rows = file.need("E").size();
  if (rows == 0) {
    file.fail("holds a kernel without rows");
  }
  const std::size_t width = 3 * moving_types.size();
  data.energies = file.reals("E", {{rows, 1}});
  data.positions = file.reals("R", {{rows, width}});
  data.gradients = file.reals("G", {{rows, width}});
  return out;
}

} // namespace

std::string trainingSetProblem(const GPRTrainingSet &training) {
  const std::size_t atoms = training.atomic_numbers.size();
  const std::size_t rows = training.energies.size();
  if (atoms == 0) {
    return "has no atoms";
  }
  if (rows == 0) {
    return "has no rows";
  }
  const std::size_t width = 3 * atoms;
  const auto fills = [&](const std::vector<double> &values) {
    return values.size() % width == 0 && values.size() / width == rows;
  };
  if (!fills(training.positions) || !fills(training.gradients)) {
    return "has " + std::to_string(training.positions.size()) +
           " coordinates and " + std::to_string(training.gradients.size()) +
           " gradient components for " + std::to_string(rows) + " rows of " +
           std::to_string(atoms) + " atoms";
  }
  for (const auto *flags : {&training.is_frozen, &training.atom_types}) {
    if (!flags->empty() && flags->size() != atoms) {
      return "has " + std::to_string(flags->size()) + " entries in " +
             (flags == &training.is_frozen ? "is_frozen" : "atom_types") +
             " for " + std::to_string(atoms) + " atoms";
    }
  }
  // gpridge counts the values of the joint covariance in an int.
  constexpr auto kMost =
      static_cast<std::size_t>(std::numeric_limits<int>::max());
  if (width >= kMost || rows > kMost / (1 + width)) {
    return "has more training values than an int counts";
  }
  if (!allFinite(training.positions) || !allFinite(training.energies) ||
      !allFinite(training.gradients)) {
    return "holds a value that is not finite";
  }
  for (std::size_t i = 0; i < atoms; ++i) {
    const int z = training.atomic_numbers[i];
    if (z < 1 || z > static_cast<int>(elements::symbols.size())) {
      return "gives atom " + std::to_string(i) + " the atomic number " +
             std::to_string(z);
    }
  }
  if (training.is_frozen.empty()) {
    return {};
  }
  if (std::none_of(training.is_frozen.begin(), training.is_frozen.end(),
                   [](int flag) { return flag == 0; })) {
    return "has no atom that moves";
  }
  for (std::size_t i = 0; i < atoms; ++i) {
    for (std::size_t r = 1; training.is_frozen[i] != 0 && r < rows; ++r) {
      if (!samePlace(training.positions.data() + 3 * i,
                     training.positions.data() + 3 * (r * atoms + i))) {
        return "moves frozen atom " + std::to_string(i) + " in row " +
               std::to_string(r);
      }
    }
  }
  return {};
}

ModelData modelData(const GPRTrainingSet &training, double activation_radius) {
  const std::size_t atoms = training.atomic_numbers.size();
  const std::size_t rows = training.energies.size();
  ModelData out;
  out.atomic_numbers = training.atomic_numbers;
  out.types = training.atom_types.empty() ? training.atomic_numbers
                                          : training.atom_types;
  out.is_frozen = training.is_frozen.empty() ? std::vector<int>(atoms, 0)
                                             : training.is_frozen;
  out.energies = training.energies;

  std::vector<std::size_t> moving;
  for (std::size_t i = 0; i < atoms; ++i) {
    if (out.is_frozen[i] == 0) {
      moving.push_back(i);
    }
  }
  const auto overMoving = [&](const std::vector<double> &all) {
    std::vector<double> kept;
    kept.reserve(3 * rows * moving.size());
    for (std::size_t r = 0; r < rows; ++r) {
      for (const std::size_t i : moving) {
        const double *at = all.data() + 3 * (r * atoms + i);
        kept.insert(kept.end(), at, at + 3);
      }
    }
    return kept;
  };
  out.positions = overMoving(training.positions);
  out.gradients = overMoving(training.gradients);

  for (std::size_t i = 0; i < atoms; ++i) {
    if (out.is_frozen[i] == 0) {
      continue;
    }
    const double *at = training.positions.data() + 3 * i;
    FrozenSite site{out.atomic_numbers[i],
                    out.types[i],
                    {at[0], at[1], at[2]},
                    activation_radius == 0.0};
    for (std::size_t k = 0; !site.active && k < out.positions.size(); k += 3) {
      site.active = distance(out.positions.data() + k, at) < activation_radius;
    }
    out.sites.push_back(site);
  }
  return out;
}

GPRTrainingSet loadTrainingArchive(const std::string &path) {
  return asModelFile([&] { return readTrainingArchive(path); });
}

TrainedState loadTrainedState(const std::string &path) {
  return asModelFile([&] { return readTrainedState(path); });
}

} // namespace gpr_detail
} // namespace rgpot
