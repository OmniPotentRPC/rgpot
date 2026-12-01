// MIT License
// Copyright 2023--present rgpot developers

/**
 * @file SWPot.cc
 * @brief Stillinger-Weber kernel with one parameter row per triplet.
 */

#include "rgpot/StillingerWeber/SWPot.hpp"

#include "rgpot/ParamHash.hpp"
#include "rgpot/Slices.hpp"
#include "rgpot/elements.hpp"
#include "rgpot/nlist/ThreeBodyCommon.hpp"
#include "rgpot/stress.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <exception>
#include <fstream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>

namespace rgpot {
namespace {

struct Power {
  double value;
  double d_du;
};

Power reducedPower(double u, double n) {
  if (n == 0.0) {
    return {1.0, 0.0};
  }
  const double inv = 1.0 / u;
  if (n == 4.0) {
    const double u2 = inv * inv;
    const double um4 = u2 * u2;
    return {um4, -4.0 * um4 * inv};
  }
  const double value = std::pow(u, -n);
  return {value, -n * value * inv};
}

struct Bond {
  int j = 0;
  int tj = 0;
  double x = 0.0;
  double y = 0.0;
  double z = 0.0;
  double r = 0.0;
  double f2 = 0.0;
  double dedr = 0.0;
  double gexp = 0.0;
  double dgdr = 0.0;
};

void addOuter(double *w, double scale, double dx, double dy, double dz, double gx, double gy,
              double gz) {
  w[0] += scale * dx * gx;
  w[1] += scale * dy * gy;
  w[2] += scale * dz * gz;
  w[3] += scale * dy * gz;
  w[4] += scale * dx * gz;
  w[5] += scale * dx * gy;
}

void tallyAngle(const PerAtomOut &atoms, std::size_t i, std::size_t j, std::size_t k,
                double energy, double bjx, double bjy, double bjz, double g1x, double g1y,
                double g1z, double bkx, double bky, double bkz, double g2x, double g2y,
                double g2z) {
  if (atoms.energy != nullptr) {
    const double share = energy / 3.0;
    atoms.energy[i] += share;
    atoms.energy[j] += share;
    atoms.energy[k] += share;
  }
  if (atoms.virial == nullptr) {
    return;
  }
  const double c = -1.0 / 3.0;
  for (std::size_t atom : {i, j, k}) {
    double *w = atoms.virial + 6 * atom;
    addOuter(w, c, bjx, bjy, bjz, g1x, g1y, g1z);
    addOuter(w, c, bkx, bky, bkz, g2x, g2y, g2z);
  }
}

int elementOf(const std::string &token) {
  if (token.empty()) {
    throw std::invalid_argument("StillingerWeber: missing element");
  }
  const bool digits = std::all_of(token.begin(), token.end(), [](unsigned char ch) {
    return std::isdigit(static_cast<unsigned char>(ch)) != 0;
  });
  if (digits) {
    long value = 0;
    try {
      std::size_t used = 0;
      value = std::stol(token, &used, 10);
      if (used != token.size()) {
        value = 0;
      }
    } catch (const std::exception &) {
      value = 0;
    }
    if (value <= 0 || value > static_cast<long>(std::numeric_limits<int>::max())) {
      throw std::invalid_argument("StillingerWeber: atomic numbers must be positive");
    }
    return static_cast<int>(value);
  }
  const int z = elements::atomicNumber(token);
  if (z == 0) {
    throw std::invalid_argument("StillingerWeber: unknown element " + token);
  }
  return z;
}

double coefficientOf(const std::string &token) {
  std::size_t used = 0;
  double value = 0.0;
  try {
    value = std::stod(token, &used);
  } catch (const std::exception &) {
    used = 0;
  }
  if (used == 0 || used != token.size()) {
    throw std::invalid_argument("StillingerWeber: coefficient is not a number");
  }
  return value;
}

bool same(double a, double b) { return a == b; }

bool pairSame(const StillingerWeberConfig::Triplet &a, const StillingerWeberConfig::Triplet &b) {
  return same(a.epsilon, b.epsilon) && same(a.sigma, b.sigma) && same(a.a, b.a) &&
         same(a.gamma, b.gamma) && same(a.A, b.A) && same(a.B, b.B) && same(a.p, b.p) &&
         same(a.q, b.q);
}

bool angleSame(const StillingerWeberConfig::Triplet &a, const StillingerWeberConfig::Triplet &b) {
  return same(a.lambda, b.lambda) && same(a.epsilon, b.epsilon) && same(a.cos_theta0, b.cos_theta0);
}

// One thread, and fewer atoms than this, keep the serial sum. A larger
// call splits the force loop. The neighbour search has its own team, so
// this split is the force and virial accumulation. A TeamThreshold on the
// calling thread replaces the count.
constexpr std::size_t kSwTeamMinAtoms = 64;
constexpr TeamFrom kSwTeamFrom{64, 64, 64};

int swSlices(std::size_t n) {
  return teamSize(n, teamThreshold(kSwTeamMinAtoms), kSwTeamFrom);
}

bool finiteSpan(const double *values, std::size_t count) {
  if (values == nullptr) {
    return true;
  }
  for (std::size_t i = 0; i < count; ++i) {
    if (!std::isfinite(values[i])) {
      return false;
    }
  }
  return true;
}

/// The six Cauchy components that publishCauchyStress would write.
bool stressFinite(const double strain[6], const double *box) {
  if (strain == nullptr) {
    return true;
  }
  const double volume = cellVolume(box);
  if (!(volume > 0.0)) {
    return true;
  }
  const double scale = 1.0 / volume;
  for (int c = 0; c < 6; ++c) {
    if (!std::isfinite(strain[c] * scale)) {
      return false;
    }
  }
  return true;
}

void readTable(std::istream &input, const std::string &where, StillingerWeberConfig &cfg) {
  std::string line;
  int number = 0;
  while (true) {
    if (!input.good()) {
      if (input.bad() || (input.fail() && !input.eof())) {
        throw std::invalid_argument("StillingerWeber: cannot read " + where);
      }
      break;
    }
    if (!std::getline(input, line)) {
      if (input.bad() || !input.eof()) {
        throw std::invalid_argument("StillingerWeber: cannot read " + where);
      }
      break;
    }
    ++number;
    if (!line.empty() && line.back() == '\r') {
      line.pop_back();
    }
    std::size_t start = 0;
    while (start < line.size() && (line[start] == ' ' || line[start] == '\t')) {
      ++start;
    }
    if (start == line.size() || line[start] == '#') {
      continue;
    }
    std::istringstream row(line.substr(start));
    std::string tok[14];
    for (std::string &word : tok) {
      if (!(row >> word)) {
        throw std::invalid_argument("StillingerWeber: line " + std::to_string(number) +
                                    " is not a triplet");
      }
    }
    std::string extra;
    if (row >> extra) {
      throw std::invalid_argument("StillingerWeber: line " + std::to_string(number) +
                                  " is not a triplet");
    }
    StillingerWeberConfig::Triplet tri;
    tri.center = elementOf(tok[0]);
    tri.j = elementOf(tok[1]);
    tri.k = elementOf(tok[2]);
    tri.epsilon = coefficientOf(tok[3]);
    tri.sigma = coefficientOf(tok[4]);
    tri.a = coefficientOf(tok[5]);
    tri.lambda = coefficientOf(tok[6]);
    tri.gamma = coefficientOf(tok[7]);
    tri.cos_theta0 = coefficientOf(tok[8]);
    tri.A = coefficientOf(tok[9]);
    tri.B = coefficientOf(tok[10]);
    tri.p = coefficientOf(tok[11]);
    tri.q = coefficientOf(tok[12]);
    tri.tol = coefficientOf(tok[13]);
    cfg.triplets.push_back(tri);
  }
  if (cfg.triplets.empty()) {
    throw std::invalid_argument("StillingerWeber: no triplets");
  }
}

} // namespace

StillingerWeberPot::Screen StillingerWeberPot::evalPair(const PairRow &row, double r) {
  const double u = r / row.sigma;
  const double gap = u - row.a;
  // The same reduced-gap guard as StillingerWeberSi::pairTerm.
  if (!(gap < 0.0) || gap > -1.0 / 700.0) {
    return {};
  }
  const double s = 1.0 / gap;
  const Power up = reducedPower(u, row.p);
  const Power uq = reducedPower(u, row.q);
  const double g = row.B * up.value - uq.value;
  const double es = std::exp(s);
  const double f2 = row.A * g * es;
  const double dgdu = row.B * up.d_du - uq.d_du;
  const double dfdu = row.A * es * (dgdu - g * s * s);
  const double dedr = row.epsilon * dfdu / row.sigma;
  const double gexp = std::exp(row.gamma * s);
  const double dgdr = gexp * (-row.gamma * s * s) / row.sigma;
  return {true, f2, dedr, gexp, dgdr};
}

StillingerWeberConfig StillingerWeberConfig::fromFile(const std::string &path, bool three_body) {
  std::ifstream input(path);
  if (!input) {
    throw std::invalid_argument("StillingerWeber: cannot read " + path);
  }
  StillingerWeberConfig cfg;
  cfg.three_body = three_body;
  readTable(input, path, cfg);
  return cfg;
}

StillingerWeberConfig StillingerWeberConfig::fromStream(std::istream &input, bool three_body) {
  if (!input) {
    throw std::invalid_argument("StillingerWeber: cannot read the table");
  }
  StillingerWeberConfig cfg;
  cfg.three_body = three_body;
  readTable(input, "the table", cfg);
  return cfg;
}

StillingerWeberPot::StillingerWeberPot(const StillingerWeberConfig &c)
    : Potential(PotType::StillingerWeber), m_config(c), m_three(c.three_body) {
  using Triplet = StillingerWeberConfig::Triplet;
  if (c.triplets.empty()) {
    throw std::invalid_argument("StillingerWeber: no triplets");
  }
  for (const Triplet &row : c.triplets) {
    if (row.center <= 0 || row.j <= 0 || row.k <= 0) {
      throw std::invalid_argument("StillingerWeber: atomic numbers must be positive");
    }
    const double values[] = {row.epsilon, row.sigma, row.a,     row.lambda, row.gamma,
                             row.cos_theta0, row.A,  row.B,     row.p,      row.q,
                             row.tol};
    for (double value : values) {
      if (!std::isfinite(value)) {
        throw std::invalid_argument("StillingerWeber: a coefficient is not finite");
      }
    }
    if (row.epsilon < 0.0 || row.lambda < 0.0 || row.gamma < 0.0 || row.A < 0.0 ||
        row.B < 0.0 || row.p < 0.0 || row.q < 0.0 || row.tol < 0.0 || row.sigma < 0.0 ||
        row.a < 0.0) {
      throw std::invalid_argument("StillingerWeber: a coefficient is negative");
    }
    if (!(row.cos_theta0 >= -1.0 && row.cos_theta0 <= 1.0)) {
      throw std::invalid_argument("StillingerWeber: cos(theta0) is outside [-1, 1]");
    }
    if (row.j == row.k && (!(row.sigma > 0.0) || !(row.a > 0.0))) {
      throw std::invalid_argument("StillingerWeber: a pair row needs a positive sigma and a");
    }
    if (std::find(m_z.begin(), m_z.end(), row.center) == m_z.end()) {
      m_z.push_back(row.center);
    }
    if (std::find(m_z.begin(), m_z.end(), row.j) == m_z.end()) {
      m_z.push_back(row.j);
    }
    if (std::find(m_z.begin(), m_z.end(), row.k) == m_z.end()) {
      m_z.push_back(row.k);
    }
  }
  std::sort(m_z.begin(), m_z.end());
  const int n = static_cast<int>(m_z.size());
  if (n > kMaxElements) {
    throw std::invalid_argument("StillingerWeber: too many elements");
  }
  const int n3 = n * n * n;
  std::vector<int> seen(static_cast<std::size_t>(n3), -1);
  auto index = [&](int z) {
    return static_cast<int>(std::lower_bound(m_z.begin(), m_z.end(), z) - m_z.begin());
  };
  for (std::size_t r = 0; r < c.triplets.size(); ++r) {
    const Triplet &row = c.triplets[r];
    const int id = (index(row.center) * n + index(row.j)) * n + index(row.k);
    if (seen[static_cast<std::size_t>(id)] >= 0) {
      throw std::invalid_argument("StillingerWeber: duplicate triplet");
    }
    seen[static_cast<std::size_t>(id)] = static_cast<int>(r);
  }
  auto rowAt = [&](int ti, int tj, int tk) -> const Triplet & {
    const int id = (ti * n + tj) * n + tk;
    const int slot = seen[static_cast<std::size_t>(id)];
    if (slot < 0) {
      throw std::invalid_argument("StillingerWeber: missing triplet for atomic numbers " +
                                  std::to_string(m_z[static_cast<std::size_t>(ti)]) + " " +
                                  std::to_string(m_z[static_cast<std::size_t>(tj)]) + " " +
                                  std::to_string(m_z[static_cast<std::size_t>(tk)]));
    }
    return c.triplets[static_cast<std::size_t>(slot)];
  };
  m_pair.assign(static_cast<std::size_t>(n * n), {});
  m_tri.assign(static_cast<std::size_t>(n3), {});
  m_cutoff = 0.0;
  for (int ti = 0; ti < n; ++ti) {
    for (int tj = 0; tj < n; ++tj) {
      const Triplet &pair = rowAt(ti, tj, tj);
      if (ti != tj && !pairSame(pair, rowAt(tj, ti, ti))) {
        throw std::invalid_argument("StillingerWeber: pair parameters of " +
                                    std::to_string(m_z[static_cast<std::size_t>(ti)]) + " " +
                                    std::to_string(m_z[static_cast<std::size_t>(tj)]) + " differ");
      }
      PairRow stored;
      stored.epsilon = pair.epsilon;
      stored.sigma = pair.sigma;
      stored.a = pair.a;
      stored.gamma = pair.gamma;
      stored.A = pair.A;
      stored.B = pair.B;
      stored.p = pair.p;
      stored.q = pair.q;
      stored.cut = pair.a * pair.sigma;
      if (!std::isfinite(stored.cut) || !(stored.cut > 0.0)) {
        throw std::invalid_argument("StillingerWeber: a pair row needs a positive sigma and a");
      }
      stored.cut2 = stored.cut * stored.cut;
      m_pair[static_cast<std::size_t>(ti * n + tj)] = stored;
      if (stored.cut > m_cutoff) {
        m_cutoff = stored.cut;
      }
      for (int tk = 0; tk < n; ++tk) {
        const Triplet &tri = rowAt(ti, tj, tk);
        if (tj < tk && !angleSame(tri, rowAt(ti, tk, tj))) {
          throw std::invalid_argument("StillingerWeber: triplet " +
                                      std::to_string(m_z[static_cast<std::size_t>(ti)]) + " " +
                                      std::to_string(m_z[static_cast<std::size_t>(tj)]) + " " +
                                      std::to_string(m_z[static_cast<std::size_t>(tk)]) +
                                      " and its neighbour swap differ");
        }
        TriRow angle;
        angle.lambda_epsilon = m_three ? tri.epsilon * tri.lambda : 0.0;
        angle.cos0 = tri.cos_theta0;
        m_tri[static_cast<std::size_t>((ti * n + tj) * n + tk)] = angle;
      }
    }
  }

  Fnv1a fp;
  fp.u64(kKernelVersion);
  fp.b8(m_three);
  fp.u64(static_cast<uint64_t>(n));
  for (int z : m_z) {
    fp.u64(static_cast<uint64_t>(z));
  }
  for (int ti = 0; ti < n; ++ti) {
    for (int tj = 0; tj < n; ++tj) {
      for (int tk = 0; tk < n; ++tk) {
        const Triplet &tri = rowAt(ti, tj, tk);
        fp.f64(tri.epsilon);
        fp.f64(tri.sigma);
        fp.f64(tri.a);
        fp.f64(tri.lambda);
        fp.f64(tri.gamma);
        fp.f64(tri.cos_theta0);
        fp.f64(tri.A);
        fp.f64(tri.B);
        fp.f64(tri.p);
        fp.f64(tri.q);
        fp.f64(tri.tol);
      }
    }
  }
  m_paramsKey = fp.h;
}

int StillingerWeberPot::typeOf(int z) const {
  const auto it = std::lower_bound(m_z.begin(), m_z.end(), z);
  if (it == m_z.end() || *it != z) {
    return -1;
  }
  return static_cast<int>(it - m_z.begin());
}

void StillingerWeberPot::forceImpl(const ForceInput &in, ForceOut *out) const {
  compute(in, out, nullptr);
}

void StillingerWeberPot::forcePerAtom(const ForceInput &in, ForceOut *out,
                                      const PerAtomOut &atoms) const {
  compute(in, out, &atoms);
}

void StillingerWeberPot::compute(const ForceInput &in, ForceOut *out,
                                 const PerAtomOut *atoms) const {
  if (out == nullptr) {
    throw std::invalid_argument("StillingerWeber: null ForceOut");
  }
  if (in.nAtoms > 0 && in.box == nullptr) {
    throw std::invalid_argument("StillingerWeber: null cell");
  }
  if (in.nAtoms > 0 && (in.pos == nullptr || out->F == nullptr)) {
    throw std::invalid_argument("StillingerWeber: null force buffer");
  }
  if (in.nAtoms > static_cast<std::size_t>(std::numeric_limits<int>::max())) {
    throw std::invalid_argument("StillingerWeber: too many atoms");
  }
  const int *species = in.atmnrs;
  std::vector<int> one;
  if (in.nAtoms > 0 && species == nullptr) {
    if (m_z.size() != 1) {
      throw std::invalid_argument("StillingerWeber: species are required");
    }
    one.assign(in.nAtoms, m_z[0]);
    species = one.data();
  }
  const int n = static_cast<int>(in.nAtoms);
  std::vector<int> type(static_cast<std::size_t>(n));
  for (int i = 0; i < n; ++i) {
    const int ti = typeOf(species[static_cast<std::size_t>(i)]);
    if (ti < 0) {
      throw std::invalid_argument("StillingerWeber: no parameters for atomic number " +
                                  std::to_string(species[static_cast<std::size_t>(i)]));
    }
    type[static_cast<std::size_t>(i)] = ti;
  }
  for (std::size_t k = 0; k < in.nAtoms * 3; ++k) {
    if (!std::isfinite(in.pos[k])) {
      throw std::invalid_argument("StillingerWeber: non-finite position");
    }
  }

  // Fewer than two atoms has no pair and no angle. The zeros below are the
  // result, and every check that can throw has already returned.
  if (n < 2) {
    out->variance = 0.0;
    StressAccumulator stress(in, out);
    out->energy = 0.0;
    for (std::size_t i = 0; i < in.nAtoms * 3; ++i) {
      out->F[i] = 0.0;
    }
    if (atoms != nullptr && atoms->energy != nullptr) {
      std::fill(atoms->energy, atoms->energy + in.nAtoms, 0.0);
    }
    if (atoms != nullptr && atoms->virial != nullptr) {
      std::fill(atoms->virial, atoms->virial + 6 * in.nAtoms, 0.0);
    }
    stress.publish(in.box);
    return;
  }

  nlist::updateThreeBodyCells(neighbours_, in.pos, in.nAtoms, in.box, m_cutoff, mode_, nullptr);

  const bool want_e = atoms != nullptr && atoms->energy != nullptr;
  const bool want_v = atoms != nullptr && atoms->virial != nullptr;
  const bool want_s = in.compute_stress;
  const std::size_t n3 = static_cast<std::size_t>(n) * 3;
  double energy = 0.0;
  std::vector<double> force(n3, 0.0);
  double strain[6] = {};
  std::vector<double> atom_e;
  std::vector<double> atom_v;
  if (want_e) {
    atom_e.assign(static_cast<std::size_t>(n), 0.0);
  }
  if (want_v) {
    atom_v.assign(static_cast<std::size_t>(n) * 6, 0.0);
  }

  const int slices = swSlices(static_cast<std::size_t>(n));
  if (slices == 1) {
    bool bad = false;
    accumulateRange(0, n, type.data(), force.data(), energy, want_s ? strain : nullptr,
                    want_e ? atom_e.data() : nullptr, want_v ? atom_v.data() : nullptr, bad);
    if (bad) {
      throw std::invalid_argument("StillingerWeber: non-finite position");
    }
  } else {
    struct Part {
      std::vector<double> force;
      std::vector<double> atom_e;
      std::vector<double> atom_v;
      double energy = 0.0;
      double strain[6] = {};
      bool bad = false;
      std::exception_ptr error;
    };
    std::vector<Part> parts(static_cast<std::size_t>(slices));
    for (Part &part : parts) {
      part.force.assign(n3, 0.0);
      if (want_e) {
        part.atom_e.assign(static_cast<std::size_t>(n), 0.0);
      }
      if (want_v) {
        part.atom_v.assign(static_cast<std::size_t>(n) * 6, 0.0);
      }
    }
    forEachSlice(slices, [&](int slice) {
      Part &part = parts[static_cast<std::size_t>(slice)];
      try {
        const Range range = partition(static_cast<std::int64_t>(n), slice, slices);
        accumulateRange(static_cast<int>(range.begin), static_cast<int>(range.end), type.data(),
                        part.force.data(), part.energy, want_s ? part.strain : nullptr,
                        want_e ? part.atom_e.data() : nullptr,
                        want_v ? part.atom_v.data() : nullptr, part.bad);
      } catch (...) {
        part.error = std::current_exception();
      }
    });
    for (const Part &part : parts) {
      if (part.error) {
        std::rethrow_exception(part.error);
      }
    }
    for (const Part &part : parts) {
      if (part.bad) {
        throw std::invalid_argument("StillingerWeber: non-finite position");
      }
    }
    energy = parts[0].energy;
    force.swap(parts[0].force);
    if (want_s) {
      for (int c = 0; c < 6; ++c) {
        strain[c] = parts[0].strain[c];
      }
    }
    if (want_e) {
      atom_e.swap(parts[0].atom_e);
    }
    if (want_v) {
      atom_v.swap(parts[0].atom_v);
    }
    for (int slice = 1; slice < slices; ++slice) {
      const Part &part = parts[static_cast<std::size_t>(slice)];
      energy += part.energy;
      for (std::size_t i = 0; i < n3; ++i) {
        force[i] += part.force[i];
      }
      if (want_s) {
        for (int c = 0; c < 6; ++c) {
          strain[c] += part.strain[c];
        }
      }
      if (want_e) {
        for (std::size_t i = 0; i < atom_e.size(); ++i) {
          atom_e[i] += part.atom_e[i];
        }
      }
      if (want_v) {
        for (std::size_t i = 0; i < atom_v.size(); ++i) {
          atom_v[i] += part.atom_v[i];
        }
      }
    }
  }

  if (!std::isfinite(energy) || !finiteSpan(force.data(), n3) ||
      !finiteSpan(want_e ? atom_e.data() : nullptr, atom_e.size()) ||
      !finiteSpan(want_v ? atom_v.data() : nullptr, atom_v.size()) ||
      !stressFinite(want_s ? strain : nullptr, in.box)) {
    throw std::domain_error("StillingerWeber: non-finite energy or force");
  }

  out->variance = 0.0;
  out->energy = energy;
  std::copy(force.begin(), force.end(), out->F);
  if (want_e) {
    std::copy(atom_e.begin(), atom_e.end(), atoms->energy);
  }
  if (want_v) {
    std::copy(atom_v.begin(), atom_v.end(), atoms->virial);
  }
  if (want_s) {
    publishCauchyStress(out, strain, cellVolume(in.box));
  } else {
    clearStress(out);
  }
}

void StillingerWeberPot::accumulateRange(int begin, int end, const int *type, double *force,
                                         double &energy, double *strain, double *atomEnergy,
                                         double *atomVirial, bool &badPosition) const {
  const int nsp = static_cast<int>(m_z.size());
  const bool per = atomEnergy != nullptr || atomVirial != nullptr;
  const PerAtomOut local{atomEnergy, atomVirial};
  std::vector<Bond> nb;
  for (int i = begin; i < end; ++i) {
    if (badPosition) {
      return;
    }
    const int ti = type[static_cast<std::size_t>(i)];
    auto take = [&](std::int32_t, std::int32_t j, double dx, double dy, double dz, double r2) {
      if (badPosition) {
        return;
      }
      if (!std::isfinite(dx) || !std::isfinite(dy) || !std::isfinite(dz)) {
        badPosition = true;
        return;
      }
      if (!(r2 > 0.0)) {
        return;
      }
      const int tj = type[static_cast<std::size_t>(j)];
      const PairRow &row = m_pair[static_cast<std::size_t>(ti * nsp + tj)];
      if (!(r2 < row.cut2)) {
        return;
      }
      const double r = std::sqrt(r2);
      const Screen s = evalPair(row, r);
      if (!s.live) {
        return;
      }
      nb.push_back(Bond{static_cast<int>(j), tj, -dx, -dy, -dz, r, s.f2, s.dedr, s.gexp, s.dgdr});
    };
    nlist::collectAtomBonds(neighbours_, i, nb, take);
    if (badPosition) {
      return;
    }

    const int m = static_cast<int>(nb.size());
    for (int a = 0; a < m; ++a) {
      const Bond &bj = nb[static_cast<std::size_t>(a)];
      if (bj.j < i) {
        continue;
      }
      const double pair = m_pair[static_cast<std::size_t>(ti * nsp + bj.tj)].epsilon * bj.f2;
      energy += pair;
      const double inv_r = 1.0 / bj.r;
      const double sx = bj.dedr * bj.x * inv_r;
      const double sy = bj.dedr * bj.y * inv_r;
      const double sz = bj.dedr * bj.z * inv_r;
      double *fi = force + 3 * static_cast<std::size_t>(i);
      double *fj = force + 3 * static_cast<std::size_t>(bj.j);
      fi[0] += sx;
      fi[1] += sy;
      fi[2] += sz;
      fj[0] -= sx;
      fj[1] -= sy;
      fj[2] -= sz;
      if (strain != nullptr) {
        accumulatePairStrain(strain, -bj.dedr * inv_r, bj.x, bj.y, bj.z);
      }
      if (per) {
        tallyPair(local, static_cast<std::size_t>(i), static_cast<std::size_t>(bj.j), pair,
                  -bj.dedr * inv_r, -bj.x, -bj.y, -bj.z);
      }
    }
    if (!m_three) {
      continue;
    }
    for (int a = 0; a < m; ++a) {
      const Bond &bj = nb[static_cast<std::size_t>(a)];
      for (int b = a + 1; b < m; ++b) {
        const Bond &bk = nb[static_cast<std::size_t>(b)];
        const TriRow &tri = m_tri[static_cast<std::size_t>((ti * nsp + bj.tj) * nsp + bk.tj)];
        if (tri.lambda_epsilon == 0.0) {
          continue;
        }
        const double inv_r1 = 1.0 / bj.r;
        const double inv_r2 = 1.0 / bk.r;
        const double inv = inv_r1 * inv_r2;
        const double cth = nlist::clampCosine((bj.x * bk.x + bj.y * bk.y + bj.z * bk.z) * inv);
        const double ang = cth - tri.cos0;
        const double ang2 = ang * ang;
        const double pref = tri.lambda_epsilon;
        const double angle = pref * bj.gexp * bk.gexp * ang2;
        energy += angle;
        const double d_edcth = pref * bj.gexp * bk.gexp * 2.0 * ang;
        const double d_edr1 = pref * bj.dgdr * bk.gexp * ang2;
        const double d_edr2 = pref * bj.gexp * bk.dgdr * ang2;
        const double g1x = d_edr1 * bj.x * inv_r1 + d_edcth * (bk.x * inv - cth * bj.x * inv_r1 * inv_r1);
        const double g1y = d_edr1 * bj.y * inv_r1 + d_edcth * (bk.y * inv - cth * bj.y * inv_r1 * inv_r1);
        const double g1z = d_edr1 * bj.z * inv_r1 + d_edcth * (bk.z * inv - cth * bj.z * inv_r1 * inv_r1);
        const double g2x = d_edr2 * bk.x * inv_r2 + d_edcth * (bj.x * inv - cth * bk.x * inv_r2 * inv_r2);
        const double g2y = d_edr2 * bk.y * inv_r2 + d_edcth * (bj.y * inv - cth * bk.y * inv_r2 * inv_r2);
        const double g2z = d_edr2 * bk.z * inv_r2 + d_edcth * (bj.z * inv - cth * bk.z * inv_r2 * inv_r2);
        double *fi = force + 3 * static_cast<std::size_t>(i);
        double *fj = force + 3 * static_cast<std::size_t>(bj.j);
        double *fk = force + 3 * static_cast<std::size_t>(bk.j);
        fj[0] -= g1x;
        fj[1] -= g1y;
        fj[2] -= g1z;
        fk[0] -= g2x;
        fk[1] -= g2y;
        fk[2] -= g2z;
        fi[0] += g1x + g2x;
        fi[1] += g1y + g2y;
        fi[2] += g1z + g2z;
        if (strain != nullptr) {
          accumulateBondStrain(strain, bj.x, bj.y, bj.z, g1x, g1y, g1z);
          accumulateBondStrain(strain, bk.x, bk.y, bk.z, g2x, g2y, g2z);
        }
        if (per) {
          tallyAngle(local, static_cast<std::size_t>(i), static_cast<std::size_t>(bj.j),
                     static_cast<std::size_t>(bk.j), angle, bj.x, bj.y, bj.z, g1x, g1y, g1z, bk.x,
                     bk.y, bk.z, g2x, g2y, g2z);
        }
      }
    }
  }
}

} // namespace rgpot
