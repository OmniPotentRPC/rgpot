// MIT License
// Copyright 2023--present rgpot developers
//
// Quantum Sutton-Chen (QSCPot) checks:
// - Published Q-SC parameters and cohesive energies from Qi, Cagin, Kimura
//   and Goddard, Phys. Rev. B 59, 3527 (1999), doi:10.1103/PhysRevB.59.3527,
//   and Ozdemir Kart et al., J. Non-Cryst. Solids 337, 101 (2004),
//   doi:10.1016/j.jnoncrysol.2004.03.121.
// - Combination rules of Eq. (2) of Qi et al. (after Rafii-Tabar and Sutton,
//   Philos. Mag. Lett. 63, 217 (1991), doi:10.1080/09500839108205994),
//   including half-integer exponents on Cu-Ag; the density uses the mixed
//   a_ij and m_ij of Eq. (1c).
// - Pure-element energies and forces from a pinned eOn QSC build in
//   CppCore/tests/data/qsc/eon_pure.dat, to 1e-12 relative.
// - Mixture energies, forces and stress from an independent 50-digit
//   evaluation of the published equations in
//   CppCore/tests/data/qsc/oracle_mixtures.dat. eOn is not a reference
//   for mixtures; see docs/orgmode/reference/qsc.org.
// - Doye and Wales 10-8 cluster minima (Pt38 Oh and Pt75 D5h) via
//   setElementParameter, and bit-parity with SuttonChenPot.
// - Analytic forces, Cauchy stress, per-atom split, staged evaluation and
//   analytic Hessian-vector products against finite-difference oracles.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include <catch2/catch_all.hpp>

#include "lsan_libomp.hpp"
#include "rgpot/HessianVector.hpp"
#include "rgpot/QSC/QSCPot.hpp"
#include "rgpot/SuttonChen/SuttonChenPot.hpp"
#include "rgpot/stress.hpp"
#include "rgpot/types/AtomMatrix.hpp"

using Catch::Matchers::WithinAbs;
using Catch::Matchers::WithinRel;
using rgpot::types::AtomMatrix;

namespace {

constexpr int kVoigt[6][2] = {{0, 0}, {1, 1}, {2, 2}, {1, 2}, {0, 2}, {0, 1}};
constexpr double kDimerTol = 1.0e-14;
constexpr double kZeroForceTol = 1.0e-15;
constexpr double kShellPad = 1.0e-9;
constexpr double kExactEcohTol = 1.0e-11;
constexpr double kPublishedEcohTol = 5.0e-3;
constexpr double kOracleTol = 1.0e-12;
constexpr double kReferenceRelTol = 1.0e-12;
constexpr double kPermutationRelTol = 1.0e-14;
constexpr double kDoyeClusterTol = 5.0e-5;
constexpr double kFdForceStep = 1.0e-4;
constexpr double kFdForceTol = 1.0e-8;
constexpr double kFdStrainStep = 1.0e-6;
constexpr double kFdStressTol = 1.0e-6;
constexpr double kHvpFloor = 1.0e-3;
constexpr double kHvpRelTol = 1.0e-9;

std::array<std::array<double, 3>, 3> cube(double length) {
  return {{{length, 0.0, 0.0}, {0.0, length, 0.0}, {0.0, 0.0, length}}};
}

struct QscRow {
  int z;
  const char *symbol;
  double n;
  double m;
  double epsilon;
  double c;
  double a;
  double published_ecoh;
  double exact_2a_ecoh;
};

// Ni and Cu rows: Table I of Qi, Cagin, Kimura and Goddard, Phys. Rev. B 59,
// 3527 (1999), doi:10.1103/PhysRevB.59.3527 (Cu a = 3.6030; eOn lists 3.5200).
// Other rows: the eight-metal Q-SC table of Ozdemir Kart et al., J. Non-Cryst.
// Solids 337, 101 (2004), Table 1, as in eOn
// client/potentials/QSC/Parameters.h. Table I prints a different Ag row (4.0072
// meV, c = 94.948) that is not used.
constexpr std::array<QscRow, 8> kQscTable = {{
    {28, "Ni", 10.0, 5.0, 0.0073767, 84.745, 3.5157, 4.48, -4.475613277589},
    {29, "Cu", 10.0, 5.0, 0.0057921, 84.843, 3.6030, 3.52, -3.519583146896},
    {45, "Rh", 13.0, 5.0, 0.0024612, 305.499, 3.7984, 5.78, -5.784242765216},
    {46, "Pd", 12.0, 6.0, 0.0032864, 148.205, 3.8813, 3.92, -3.916719132725},
    {47, "Ag", 11.0, 6.0, 0.0039450, 96.524, 4.0691, 2.97, -2.970491740121},
    {77, "Ir", 13.0, 6.0, 0.0037674, 224.815, 3.8344, 6.97, -6.968651001492},
    {78, "Pt", 11.0, 7.0, 0.0097894, 71.336, 3.9163, 5.86, -5.862273780458},
    {79, "Au", 11.0, 8.0, 0.0078052, 53.581, 4.0651, 3.83, -3.826503292017},
}};

const QscRow &find_row(int z) {
  for (const auto &row : kQscTable) {
    if (row.z == z) {
      return row;
    }
  }
  throw std::runtime_error("missing QSC row");
}

/// Heteronuclear dimer from Eqs. (1a)-(1c) and (2) of Qi et al. (1999): the
/// pair term and the density both use the mixed a_ab, with m_ab in the density.
void hetero_dimer_oracle(int za, int zb, double r, double *energy,
                         double *dEdr) {
  const QscRow &pa = find_row(za);
  const QscRow &pb = find_row(zb);
  const double eps_ab =
      za == zb ? pa.epsilon : std::sqrt(pa.epsilon * pb.epsilon);
  const double a_ab = 0.5 * (pa.a + pb.a);
  const double n_ab = 0.5 * (pa.n + pb.n);
  const double m_ab = 0.5 * (pa.m + pb.m);
  const double v_ab = eps_ab * std::pow(a_ab / r, n_ab);
  const double root_phi = std::sqrt(std::pow(a_ab / r, m_ab));
  const double emb_a = pa.c * pa.epsilon * root_phi;
  const double emb_b = pb.c * pb.epsilon * root_phi;
  *energy = v_ab - emb_a - emb_b;
  *dEdr = (-n_ab * v_ab + 0.5 * m_ab * (emb_a + emb_b)) / r;
}

double direct_periodic_energy(const QscRow &row, const AtomMatrix &pos,
                              double side, double cutoff) {
  const int reach = static_cast<int>(std::ceil(cutoff / side)) + 1;
  const double cutoff2 = cutoff * cutoff;
  std::vector<double> density(pos.rows(), 0.0);
  double pair_energy = 0.0;
  for (std::size_t atom_i = 0; atom_i < pos.rows(); ++atom_i) {
    for (std::size_t atom_j = 0; atom_j < pos.rows(); ++atom_j) {
      for (int i = -reach; i <= reach; ++i) {
        for (int j = -reach; j <= reach; ++j) {
          for (int k = -reach; k <= reach; ++k) {
            const double dx = pos(atom_i, 0) - pos(atom_j, 0) - i * side;
            const double dy = pos(atom_i, 1) - pos(atom_j, 1) - j * side;
            const double dz = pos(atom_i, 2) - pos(atom_j, 2) - k * side;
            const double r2 = dx * dx + dy * dy + dz * dz;
            if (r2 > 0.0 && r2 <= cutoff2) {
              const double ar = row.a / std::sqrt(r2);
              density[atom_i] += std::pow(ar, row.m);
              pair_energy += 0.5 * row.epsilon * std::pow(ar, row.n);
            }
          }
        }
      }
    }
  }
  double energy = pair_energy;
  for (double rho : density) {
    energy -= row.epsilon * row.c * std::sqrt(rho);
  }
  return energy;
}

std::vector<double> fcc_cell(int cells, double lattice, double *box) {
  const double basis[4][3] = {
      {0.0, 0.0, 0.0}, {0.5, 0.5, 0.0}, {0.5, 0.0, 0.5}, {0.0, 0.5, 0.5}};
  std::fill(box, box + 9, 0.0);
  box[0] = box[4] = box[8] = cells * lattice;
  std::vector<double> pos;
  for (int i = 0; i < cells * cells * cells; ++i) {
    for (const auto &b : basis) {
      pos.push_back((i % cells + b[0]) * lattice);
      pos.push_back((i / cells % cells + b[1]) * lattice);
      pos.push_back((i / (cells * cells) + b[2]) * lattice);
    }
  }
  return pos;
}

/// One record of a generated reference file (see scripts/qsc_reference).
struct RefCase {
  std::string name;
  bool periodic = false;
  double cutoff = 0.0;
  std::array<double, 9> box{};
  std::vector<int> z;
  std::vector<double> pos;
  std::vector<double> forces;
  double energy = 0.0;
  bool has_stress = false;
  std::array<double, 6> stress{};
};

struct RefFile {
  std::vector<QscRow> params;
  std::vector<RefCase> cases;
};

double parse_double(const std::string &token) {
  return std::strtod(token.c_str(), nullptr);
}

RefFile load_reference(const std::string &path) {
  std::ifstream in(path);
  if (!in) {
    throw std::runtime_error("cannot open " + path);
  }
  RefFile file;
  RefCase cur;
  std::string raw;
  while (std::getline(in, raw)) {
    const std::string line = raw.substr(0, raw.find('#'));
    std::istringstream is(line);
    std::string key;
    if (!(is >> key)) {
      continue;
    }
    std::vector<std::string> v;
    for (std::string t; is >> t;) {
      v.push_back(t);
    }
    if (key == "param") {
      QscRow row{};
      row.z = std::atoi(v[0].c_str());
      row.n = parse_double(v[1]);
      row.m = parse_double(v[2]);
      row.epsilon = parse_double(v[3]);
      row.c = parse_double(v[4]);
      row.a = parse_double(v[5]);
      file.params.push_back(row);
    } else if (key == "case") {
      cur = RefCase{};
      cur.name = v[0];
    } else if (key == "periodic") {
      cur.periodic = v[0] == "1";
    } else if (key == "cutoff") {
      cur.cutoff = parse_double(v[0]);
    } else if (key == "cell") {
      for (std::size_t k = 0; k < 9; ++k) {
        cur.box[k] = parse_double(v[k]);
      }
    } else if (key == "atom") {
      cur.z.push_back(std::atoi(v[0].c_str()));
      for (std::size_t k = 1; k <= 3; ++k) {
        cur.pos.push_back(parse_double(v[k]));
      }
      for (std::size_t k = 4; k <= 6; ++k) {
        cur.forces.push_back(parse_double(v[k]));
      }
    } else if (key == "energy") {
      cur.energy = parse_double(v[0]);
    } else if (key == "stress") {
      cur.has_stress = true;
      for (std::size_t k = 0; k < 6; ++k) {
        cur.stress[k] = parse_double(v[k]);
      }
    } else if (key == "end") {
      file.cases.push_back(cur);
    }
  }
  return file;
}

/// Evaluates @p ref with the default table and returns the largest relative
/// deviations: energy over |E|, force and stress over their largest entry.
struct RefDeviation {
  double energy = 0.0;
  double force = 0.0;
  double stress = 0.0;
};

RefDeviation compare_to_reference(const RefCase &ref) {
  const std::size_t n = ref.z.size();
  const rgpot::QSCPot pot({.cutoff = ref.cutoff,
                           .periodic = ref.periodic,
                           .stress = ref.has_stress});
  std::vector<double> forces(3 * n, 0.0);
  rgpot::ForceOut out{};
  out.F = forces.data();
  pot.forceImpl({n, ref.pos.data(), ref.z.data(), ref.box.data()}, &out);

  RefDeviation dev;
  dev.energy = std::abs(out.energy - ref.energy) / std::abs(ref.energy);
  double fmax = 0.0;
  for (double f : ref.forces) {
    fmax = std::max(fmax, std::abs(f));
  }
  for (std::size_t k = 0; k < 3 * n; ++k) {
    dev.force = std::max(dev.force, std::abs(forces[k] - ref.forces[k]) / fmax);
  }
  if (ref.has_stress) {
    REQUIRE(out.has_stress == 1);
    double smax = 0.0;
    for (double s : ref.stress) {
      smax = std::max(smax, std::abs(s));
    }
    for (int c = 0; c < 6; ++c) {
      const double got = out.stress[3 * kVoigt[c][0] + kVoigt[c][1]];
      dev.stress = std::max(dev.stress, std::abs(got - ref.stress[c]) / smax);
    }
  }
  return dev;
}

AtomMatrix load_sc_points(const std::string &path, double *epsilon, double *c,
                          double *a, double *nexp, double *mexp) {
  std::ifstream in(path);
  if (!in) {
    throw std::runtime_error("cannot open " + path);
  }
  in >> *epsilon >> *c >> *a >> *nexp >> *mexp;
  std::vector<double> xyz;
  double x = 0.0;
  double y = 0.0;
  double z = 0.0;
  while (in >> x >> y >> z) {
    xyz.push_back(x);
    xyz.push_back(y);
    xyz.push_back(z);
  }
  AtomMatrix pos(xyz.size() / 3, 3);
  for (std::size_t i = 0; i < xyz.size(); ++i) {
    pos(i / 3, i % 3) = xyz[i];
  }
  return pos;
}

} // namespace

TEST_CASE("QSC pure dimers at r = a0 match the closed-form identity", "[QSC]") {
  rgpot::QSCPot pot({.cutoff = 12.0, .periodic = false});
  for (const auto &row : kQscTable) {
    INFO(row.symbol);
    const AtomMatrix pos{{0.0, 0.0, 0.0}, {row.a, 0.0, 0.0}};
    const std::vector<int> types{row.z, row.z};
    auto [energy, forces, variance] = pot(pos, types, cube(40.0));
    (void)variance;
    const double want_e = row.epsilon * (1.0 - 2.0 * row.c);
    const double want_fx = row.epsilon * (row.m * row.c - row.n) / row.a;
    REQUIRE_THAT(energy, WithinAbs(want_e, kDimerTol));
    REQUIRE_THAT(forces(0, 0), WithinAbs(want_fx, kDimerTol));
    REQUIRE_THAT(forces(1, 0), WithinAbs(-want_fx, kDimerTol));
    REQUIRE_THAT(forces(0, 1), WithinAbs(0.0, kZeroForceTol));
    REQUIRE_THAT(forces(0, 2), WithinAbs(0.0, kZeroForceTol));
  }
}

TEST_CASE("QSC sums every periodic image beyond the minimum image", "[QSC]") {
  constexpr double side = 4.5;
  constexpr double cutoff = 8.0;
  const QscRow &cu = find_row(29);
  const AtomMatrix pos{{0.35, 1.1, 2.7}, {2.2, 3.7, 0.4}};
  const std::vector<int> types(pos.rows(), cu.z);
  const double expected = direct_periodic_energy(cu, pos, side, cutoff);

  for (const auto mode :
       {rgpot::nlist::Mode::Stored, rgpot::nlist::Mode::Stream}) {
    rgpot::QSCPot pot({.cutoff = cutoff, .periodic = true});
    pot.setNeighbourMode(mode);
    auto [energy, forces, variance] = pot(pos, types, cube(side));
    (void)variance;
    REQUIRE_THAT(energy, WithinRel(expected, 2.0e-14));
    REQUIRE(forces.rows() == pos.rows());
    REQUIRE_FALSE(pot.listReused());
  }
}

TEST_CASE("QSC image sums handle scaled cells and bound their work", "[QSC]") {
  constexpr double short_side = 4.5;
  constexpr double cutoff = 8.0;
  const QscRow &cu = find_row(29);
  const AtomMatrix pos{{0.0, 0.0, 0.0}};
  const std::vector<int> types{cu.z};
  auto box = cube(1.0e200);
  box[2][2] = short_side;

  rgpot::QSCPot pot({.cutoff = cutoff, .periodic = true});
  auto [energy, forces, variance] = pot(pos, types, box);
  (void)variance;
  const double ar = cu.a / short_side;
  const double expected =
      cu.epsilon * std::pow(ar, cu.n) -
      cu.epsilon * cu.c * std::sqrt(2.0 * std::pow(ar, cu.m));
  REQUIRE_THAT(energy, WithinRel(expected, 2.0e-14));
  REQUIRE_THAT(forces(0, 0), WithinAbs(0.0, 0.0));
  REQUIRE_THAT(forces(0, 1), WithinAbs(0.0, 0.0));
  REQUIRE_THAT(forces(0, 2), WithinAbs(0.0, 0.0));

  auto anisotropic = cube(9.0);
  anisotropic[0][0] = 1.0e200;
  auto [anisotropic_energy, anisotropic_forces, anisotropic_variance] =
      pot(pos, types, anisotropic);
  (void)anisotropic_forces;
  (void)anisotropic_variance;
  REQUIRE_THAT(anisotropic_energy, WithinAbs(0.0, 0.0));

  auto left_handed = cube(9.0);
  left_handed[0][0] = -9.0;
  auto [left_energy, left_forces, left_variance] =
      pot(pos, types, left_handed);
  (void)left_forces;
  (void)left_variance;
  REQUIRE_THAT(left_energy, WithinAbs(0.0, 0.0));

  REQUIRE_THROWS_WITH(
      pot(pos, types, cube(1.0e-6)),
      Catch::Matchers::ContainsSubstring("periodic image extent exceeds cap"));
  REQUIRE_THROWS_WITH(
      pot(pos, types, cube(0.21)),
      Catch::Matchers::ContainsSubstring("periodic image count exceeds cap"));
}

TEST_CASE("QSC fcc crystals at 2*a0 reproduce the published cohesive energies",
          "[QSC]") {
  // Qi, Cagin, Kimura and Goddard, Phys. Rev. B 59, 3527 (1999), Table I and
  // Table II, and Ozdemir Kart et al., J. Non-Cryst. Solids 337, 101 (2004),
  // Table 1: cutoff 2*a0 includes 8 fcc shells (140 neighbours). A 5x5x5 fcc
  // supercell (500 atoms, box side 5*a0 > 4*a0) satisfies the minimum-image
  // condition for cutoff 2*a0.
  for (const auto &row : kQscTable) {
    INFO(row.symbol);
    double box[9] = {};
    const std::vector<double> pos = fcc_cell(5, row.a, box);
    const std::size_t n = pos.size() / 3;
    const std::vector<int> types(n, row.z);
    // Add kShellPad Angstrom so the 8th shell at exactly 2*a0 is not split by
    // binary64 rounding of sqrt(dx^2 + dy^2 + dz^2).
    const rgpot::QSCPot pot(
        {.cutoff = 2.0 * row.a + kShellPad, .periodic = true, .stress = true});
    std::vector<double> forces(3 * n, 0.0);
    rgpot::ForceOut out{};
    out.F = forces.data();
    pot.forceImpl({n, pos.data(), types.data(), box}, &out);
    const double e_per_atom = out.energy / static_cast<double>(n);
    REQUIRE_THAT(e_per_atom, WithinAbs(row.exact_2a_ecoh, kExactEcohTol));
    REQUIRE_THAT(-e_per_atom, WithinAbs(row.published_ecoh, kPublishedEcohTol));
    for (double f : forces) {
      REQUIRE_THAT(f, WithinAbs(0.0, kOracleTol));
    }
  }
}

TEST_CASE("QSC heteronuclear Cu-Ag and Cu-Ni dimers match alloy mixing rules",
          "[QSC]") {
  // Cu-Ag has half-integer n_ab = (10 + 11)/2 = 10.5 and m_ab = (5 + 6)/2
  // = 5.5, and a_ab = (a_Cu + a_Ag)/2 in both the pair term and the density.
  rgpot::QSCPot pot({.cutoff = 10.0, .periodic = false});
  const std::pair<int, int> pairs[] = {
      {29, 47}, {29, 28}, {46, 78}, {47, 79}, {45, 77}};
  for (auto [za, zb] : pairs) {
    INFO("za=" << za << " zb=" << zb);
    const double r = 2.65;
    const AtomMatrix pos{{0.0, 0.0, 0.0}, {r, 0.0, 0.0}};
    const std::vector<int> types{za, zb};
    auto [energy, forces, variance] = pot(pos, types, cube(30.0));
    (void)variance;
    double want_e = 0.0;
    double dEdr = 0.0;
    hetero_dimer_oracle(za, zb, r, &want_e, &dEdr);
    REQUIRE_THAT(energy, WithinAbs(want_e, kOracleTol));
    REQUIRE_THAT(forces(0, 0), WithinAbs(dEdr, kOracleTol));
    REQUIRE_THAT(forces(1, 0), WithinAbs(-dEdr, kOracleTol));

    // Swapping atom order leaves the energy unchanged and negates the forces.
    const std::vector<int> swapped{zb, za};
    auto [e_swap, f_swap, v_swap] = pot(pos, swapped, cube(30.0));
    (void)v_swap;
    REQUIRE_THAT(e_swap, WithinAbs(energy, kDimerTol));
    REQUIRE_THAT(f_swap(0, 0), WithinAbs(forces(0, 0), kDimerTol));
  }
}

TEST_CASE("QSC pure elements match real eOn to 1e-12 relative",
          "[QSC][eon]") {
  // eon_pure.dat: the unmodified eOn QSC class from the pinned source snapshot;
  // generator, compile line and provenance are in its header and in
  // scripts/qsc_reference/gen_eon_pure.py. Pure species only: eOn reuses pair
  // parameters across species there, so mixtures use oracle_mixtures.dat.
  const RefFile ref =
      load_reference("CppCore/tests/data/qsc/eon_pure.dat");

  // The table the reference was evaluated with is the default table.
  REQUIRE(ref.params.size() == kQscTable.size());
  for (const QscRow &want : kQscTable) {
    const auto it =
        std::find_if(ref.params.begin(), ref.params.end(),
                     [&](const QscRow &p) { return p.z == want.z; });
    REQUIRE(it != ref.params.end());
    INFO(want.symbol);
    REQUIRE(it->n == want.n);
    REQUIRE(it->m == want.m);
    REQUIRE(it->epsilon == want.epsilon);
    REQUIRE(it->c == want.c);
    REQUIRE(it->a == want.a);
  }

  REQUIRE(ref.cases.size() == 20);
  std::size_t cells = 0;
  for (const RefCase &c : ref.cases) {
    INFO(c.name);
    REQUIRE(std::all_of(c.z.begin(), c.z.end(),
                        [&](int z) { return z == c.z.front(); }));
    cells += c.periodic ? 1 : 0;
    const RefDeviation dev = compare_to_reference(c);
    REQUIRE(dev.energy <= kReferenceRelTol);
    REQUIRE(dev.force <= kReferenceRelTol);
  }
  REQUIRE(cells == 4);
}

TEST_CASE("QSC mixtures match an independent evaluation of the published "
          "equations",
          "[QSC][oracle]") {
  // oracle_mixtures.dat: scripts/qsc_reference/qsc_oracle.py, 50-digit
  // arithmetic on Eqs. (1a)-(1c) and (2) of Qi et al., Phys. Rev. B 59, 3527,
  // summing every periodic image. LAMMPS pair_style eam/fs tables built from
  // the same equations agree with the file to 2e-13 in energy and 2e-8 in
  // force (scripts/qsc_reference/lammps_crosscheck.py).
  const RefFile ref =
      load_reference("CppCore/tests/data/qsc/oracle_mixtures.dat");
  REQUIRE(ref.cases.size() == 9);
  std::size_t with_stress = 0;
  for (const RefCase &c : ref.cases) {
    INFO(c.name);
    std::vector<int> species = c.z;
    std::sort(species.begin(), species.end());
    species.erase(std::unique(species.begin(), species.end()), species.end());
    REQUIRE(species.size() >= 2);
    with_stress += c.has_stress ? 1 : 0;
    const RefDeviation dev = compare_to_reference(c);
    REQUIRE(dev.energy <= kReferenceRelTol);
    REQUIRE(dev.force <= kReferenceRelTol);
    REQUIRE(dev.stress <= kReferenceRelTol);
  }
  REQUIRE(with_stress == 2);
}

TEST_CASE("QSC reproduces Doye 10-8 cluster minima and matches SuttonChenPot",
          "[QSC]") {
  const char *files[] = {"CppCore/tests/data/sc108/pt38",
                         "CppCore/tests/data/sc108/pt75"};
  const double published[] = {-10117.2454, -20431.3452};
  for (int which = 0; which < 2; ++which) {
    double epsilon = 0.0;
    double c = 0.0;
    double a = 0.0;
    double nexp = 0.0;
    double mexp = 0.0;
    const AtomMatrix pos =
        load_sc_points(files[which], &epsilon, &c, &a, &nexp, &mexp);
    const std::vector<int> types(pos.rows(), 78);

    rgpot::QSCPot qsc({.cutoff = 40.0, .periodic = false});
    qsc.setElementParameter(78, nexp, mexp, epsilon, c, a);
    auto [e_qsc, f_qsc, v_qsc] = qsc(pos, types, cube(80.0));
    (void)v_qsc;
    REQUIRE_THAT(e_qsc, WithinAbs(published[which], kDoyeClusterTol));

    rgpot::SuttonChenPot sc({.epsilon = epsilon,
                             .c = c,
                             .a = a,
                             .n = static_cast<int>(nexp),
                             .m = static_cast<int>(mexp),
                             .cutoff = 40.0,
                             .periodic = false});
    auto [e_sc, f_sc, v_sc] = sc(pos, types, cube(80.0));
    (void)v_sc;
    REQUIRE(std::memcmp(&e_qsc, &e_sc, sizeof(double)) == 0);
    REQUIRE(std::memcmp(f_qsc.data(), f_sc.data(),
                        static_cast<std::size_t>(f_qsc.size()) *
                            sizeof(double)) == 0);
  }
}

TEST_CASE("QSC forces and Cauchy stress match finite differences on sheared "
          "alloy cells",
          "[QSC][stress]") {
  const double box[9] = {11.0, 0.0, 0.0, 0.8, 11.2, 0.0, -0.5, 0.6, 10.8};
  std::vector<int> z;
  std::vector<double> pos;
  const int species[4] = {29, 47, 28, 79};
  const double basis[4][3] = {
      {0.0, 0.0, 0.0}, {0.5, 0.5, 0.0}, {0.5, 0.0, 0.5}, {0.0, 0.5, 0.5}};
  int idx = 0;
  for (int ix = 0; ix < 3; ++ix) {
    for (int iy = 0; iy < 3; ++iy) {
      for (int iz = 0; iz < 3; ++iz) {
        for (int b = 0; b < 4; ++b) {
          const double fx = (ix + basis[b][0]) / 3.0;
          const double fy = (iy + basis[b][1]) / 3.0;
          const double fz = (iz + basis[b][2]) / 3.0;
          for (int d = 0; d < 3; ++d) {
            const double r = fx * box[d] + fy * box[3 + d] + fz * box[6 + d];
            pos.push_back(r + 0.05 * std::sin(1.13 * idx + 0.7 * d));
          }
          z.push_back(species[idx % 4]);
          ++idx;
        }
      }
    }
  }
  const std::size_t n = z.size();
  const rgpot::QSCPot pot({.cutoff = 4.8, .periodic = true, .stress = true});
  std::vector<double> forces(3 * n, 0.0);
  rgpot::ForceOut out{};
  out.F = forces.data();
  pot.forceImpl({n, pos.data(), z.data(), box}, &out);
  REQUIRE(out.has_stress == 1);

  // Check forces on the first 8 atoms against 4th-order central differences.
  const double h = kFdForceStep;
  std::vector<double> scratch_f(3 * n, 0.0);
  auto energy_shifted = [&](std::size_t idx_c, double delta) {
    std::vector<double> shifted = pos;
    shifted[idx_c] += delta;
    rgpot::ForceOut so{};
    so.F = scratch_f.data();
    pot.forceImpl({n, shifted.data(), z.data(), box}, &so);
    return so.energy;
  };
  for (std::size_t a = 0; a < 8; ++a) {
    for (std::size_t d = 0; d < 3; ++d) {
      const std::size_t c_idx = 3 * a + d;
      const double d1 =
          -(energy_shifted(c_idx, h) - energy_shifted(c_idx, -h)) / (2.0 * h);
      const double d2 =
          -(energy_shifted(c_idx, 2.0 * h) - energy_shifted(c_idx, -2.0 * h)) /
          (4.0 * h);
      const double fd = (4.0 * d1 - d2) / 3.0;
      REQUIRE_THAT(forces[c_idx], WithinAbs(fd, kFdForceTol));
    }
  }

  // Check all 6 Voigt stress components against symmetric strain central
  // differences.
  const double volume = rgpot::cellVolume(box);
  const double eps = kFdStrainStep;
  for (int c = 0; c < 6; ++c) {
    const int p = kVoigt[c][0];
    const int q = kVoigt[c][1];
    auto eval_strain = [&](double s) {
      double e_mat[3][3] = {};
      if (p == q) {
        e_mat[p][p] = s;
      } else {
        e_mat[p][q] = 0.5 * s;
        e_mat[q][p] = 0.5 * s;
      }
      std::vector<double> spos(pos.size(), 0.0);
      for (std::size_t a = 0; a < n; ++a) {
        const double *r = &pos[3 * a];
        for (int i = 0; i < 3; ++i) {
          spos[3 * a + static_cast<std::size_t>(i)] =
              r[i] + r[0] * e_mat[0][i] + r[1] * e_mat[1][i] +
              r[2] * e_mat[2][i];
        }
      }
      double sbox[9] = {};
      for (int row = 0; row < 3; ++row) {
        const double *r = &box[3 * row];
        for (int i = 0; i < 3; ++i) {
          sbox[3 * row + i] = r[i] + r[0] * e_mat[0][i] + r[1] * e_mat[1][i] +
                              r[2] * e_mat[2][i];
        }
      }
      rgpot::ForceOut so{};
      so.F = scratch_f.data();
      pot.forceImpl({n, spos.data(), z.data(), sbox}, &so);
      return so.energy;
    };
    const double fd =
        (eval_strain(eps) - eval_strain(-eps)) / (2.0 * eps * volume);
    REQUIRE_THAT(out.stress[3 * p + q], WithinAbs(fd, kFdStressTol));
    REQUIRE_THAT(out.stress[3 * q + p],
                 WithinAbs(out.stress[3 * p + q], kZeroForceTol));
  }
}

TEST_CASE(
    "QSC analytic Hessian-vector product matches 4th-order force differences",
    "[QSC][hvp]") {
  const double box[9] = {12.0, 0.0, 0.0, 0.6, 12.0, 0.0, -0.4, 0.5, 12.0};
  const std::vector<int> z = {28, 29, 46, 47, 78, 79};
  const std::vector<double> pos = {0.0,  0.0,  0.0,  2.55, 0.15, -0.10,
                                   1.25, 2.30, 0.20, -1.2, 1.40, 2.10,
                                   0.60, -1.8, 1.50, 2.10, 1.90, -1.60};
  std::vector<double> v(pos.size(), 0.0);
  for (std::size_t k = 0; k < v.size(); ++k) {
    v[k] = 0.35 * std::cos(1.1 * static_cast<double>(k) + 0.4);
  }

  rgpot::QSCPot pot({.cutoff = 6.0, .periodic = true});
  REQUIRE(pot.caps().analyticHvp);
  std::vector<double> hv(pos.size(), 0.0);
  const rgpot::ForceInput in{z.size(), pos.data(), z.data(), box};
  pot.hessianVectorImpl(in, v.data(), hv.data());
  REQUIRE(std::abs(hv[0]) > kHvpFloor);

  auto forces_at = [&](double step) {
    std::vector<double> shifted(pos.size());
    for (std::size_t k = 0; k < pos.size(); ++k) {
      shifted[k] = pos[k] + step * v[k];
    }
    std::vector<double> f(pos.size(), 0.0);
    rgpot::ForceOut out{};
    out.F = f.data();
    pot.forceImpl({z.size(), shifted.data(), z.data(), box}, &out);
    return f;
  };
  const double h = kFdForceStep;
  const auto fp1 = forces_at(h);
  const auto fm1 = forces_at(-h);
  const auto fp2 = forces_at(2.0 * h);
  const auto fm2 = forces_at(-2.0 * h);
  for (std::size_t k = 0; k < pos.size(); ++k) {
    const double d1 = -(fp1[k] - fm1[k]) / (2.0 * h);
    const double d2 = -(fp2[k] - fm2[k]) / (4.0 * h);
    const double richardson = (4.0 * d1 - d2) / 3.0;
    REQUIRE_THAT(hv[k], WithinAbs(richardson,
                                  kHvpRelTol * (1.0 + std::abs(richardson))));
  }

  // HessianVectorCache dispatches HvpScheme::Auto to hessianVectorImpl with
  // zero force evaluations.
  rgpot::HessianVectorCache cache;
  std::vector<double> hv_cached(pos.size(), 0.0);
  cache.apply(pot, in, v.data(), hv_cached.data(), 0.0, rgpot::HvpScheme::Auto);
  REQUIRE(cache.counts().products == 1);
  REQUIRE(cache.counts().analytic == 1);
  REQUIRE(cache.counts().forceCalls == 0);
  for (std::size_t k = 0; k < pos.size(); ++k) {
    REQUIRE(hv_cached[k] == hv[k]);
  }
}

TEST_CASE("QSC energy, forces and stress do not depend on the atom order",
          "[QSC][permutation]") {
  // 3x3x3 fcc cells of a Cu-Ag alloy. The input lists the 54 Cu atoms and
  // then the 54 Ag atoms; the permuted system alternates Cu and Ag.
  double box[9];
  std::vector<double> lattice_pos = fcc_cell(3, 3.8, box);
  const std::size_t n = lattice_pos.size() / 3;
  REQUIRE(n == 108);
  for (std::size_t i = 0; i < lattice_pos.size(); ++i) {
    lattice_pos[i] += 0.12 * std::sin(1.31 * static_cast<double>(i) + 0.4);
  }
  std::vector<int> z(n);
  for (std::size_t i = 0; i < n; ++i) {
    z[i] = i < n / 2 ? 29 : 47;
  }

  std::vector<std::size_t> perm(n); // perm[k] is the original index at slot k
  for (std::size_t k = 0; k < n / 2; ++k) {
    perm[2 * k] = k;
    perm[2 * k + 1] = n / 2 + k;
  }
  std::vector<double> pos_perm(3 * n);
  std::vector<int> z_perm(n);
  for (std::size_t k = 0; k < n; ++k) {
    z_perm[k] = z[perm[k]];
    for (std::size_t d = 0; d < 3; ++d) {
      pos_perm[3 * k + d] = lattice_pos[3 * perm[k] + d];
    }
  }
  for (std::size_t k = 1; k < n; ++k) {
    REQUIRE(z_perm[k] != z_perm[k - 1]);
  }

  const rgpot::QSCPot pot({.cutoff = 5.2, .periodic = true, .stress = true});
  std::vector<double> f(3 * n, 0.0);
  std::vector<double> f_perm(3 * n, 0.0);
  rgpot::ForceOut out{};
  out.F = f.data();
  pot.forceImpl({n, lattice_pos.data(), z.data(), box}, &out);
  rgpot::ForceOut out_perm{};
  out_perm.F = f_perm.data();
  pot.forceImpl({n, pos_perm.data(), z_perm.data(), box}, &out_perm);
  REQUIRE(out.has_stress == 1);
  REQUIRE(out_perm.has_stress == 1);

  REQUIRE(out.energy < 0.0);
  CHECK_THAT(out_perm.energy, WithinRel(out.energy, kPermutationRelTol));

  double f_scale = 0.0;
  for (const double v : f) {
    f_scale = std::max(f_scale, std::abs(v));
  }
  REQUIRE(f_scale > 1.0e-3);
  double f_gap = 0.0;
  for (std::size_t k = 0; k < n; ++k) {
    for (std::size_t d = 0; d < 3; ++d) {
      f_gap = std::max(f_gap, std::abs(f_perm[3 * k + d] - f[3 * perm[k] + d]));
    }
  }
  CHECK(f_gap <= kPermutationRelTol * f_scale);

  double s_scale = 0.0;
  for (const double v : out.stress) {
    s_scale = std::max(s_scale, std::abs(v));
  }
  REQUIRE(s_scale > 0.0);
  double s_gap = 0.0;
  for (int i = 0; i < 9; ++i) {
    s_gap = std::max(s_gap, std::abs(out_perm.stress[i] - out.stress[i]));
  }
  CHECK(s_gap <= kPermutationRelTol * s_scale);
}

TEST_CASE("QSC copies keep their own parameter table and replicas share it",
          "[QSC]") {
  const double box[9] = {20.0, 0.0, 0.0, 0.0, 20.0, 0.0, 0.0, 0.0, 20.0};
  const double pos[6] = {0.0, 0.0, 0.0, 2.5, 0.0, 0.0};
  const int z[2] = {29, 29};
  const auto dimer_energy = [&](const rgpot::QSCPot &pot) {
    double forces[6] = {};
    rgpot::ForceOut out{};
    out.F = forces;
    pot.forceImpl({2, pos, z, box}, &out);
    return out.energy;
  };

  rgpot::QSCPot original({.cutoff = 8.0, .periodic = false});
  const uint64_t key0 = original.paramsKey();
  const double energy0 = dimer_energy(original);

  rgpot::QSCPot copied(original);
  rgpot::QSCPot assigned;
  assigned = original;
  rgpot::QSCPot replica = original.sharedReplica();
  REQUIRE(copied.config().periodic == false);
  REQUIRE(assigned.config().periodic == false);

  original.setElementParameter(29, 10.0, 5.0, 0.006, 84.843, 3.52);
  const double energy1 = dimer_energy(original);
  REQUIRE(energy1 != energy0);
  REQUIRE(original.paramsKey() != key0);

  REQUIRE(copied.paramsKey() == key0);
  REQUIRE(assigned.paramsKey() == key0);
  REQUIRE(dimer_energy(copied) == energy0);
  REQUIRE(dimer_energy(assigned) == energy0);

  REQUIRE(replica.paramsKey() == original.paramsKey());
  REQUIRE(dimer_energy(replica) == energy1);

  copied.setElementParameter(29, 10.0, 5.0, 0.007, 84.843, 3.60);
  REQUIRE(original.paramsKey() != copied.paramsKey());
  REQUIRE(dimer_energy(original) == energy1);
  REQUIRE(dimer_energy(replica) == energy1);

  replica.setElementParameter(29, 10.0, 5.0, 0.008, 84.843, 3.55);
  REQUIRE(original.paramsKey() == replica.paramsKey());
  REQUIRE(dimer_energy(original) == dimer_energy(replica));
  REQUIRE(dimer_energy(original) != energy1);
  REQUIRE(dimer_energy(assigned) == energy0);

  const uint64_t keep = copied.paramsKey();
  const double energy_copied = dimer_energy(copied);
  rgpot::QSCPot moved(std::move(copied));
  REQUIRE(moved.paramsKey() == keep);
  REQUIRE(dimer_energy(moved) == energy_copied);

  // Copying or copy-assigning a moved-from QSCPot does not dereference null.
  rgpot::QSCPot copy_of_moved(copied);
  rgpot::QSCPot assigned_from_moved({.cutoff = 8.0, .periodic = false});
  assigned_from_moved = copied;
  copy_of_moved = moved;
  assigned_from_moved = moved;
  REQUIRE(copy_of_moved.paramsKey() == keep);
  REQUIRE(assigned_from_moved.paramsKey() == keep);
  REQUIRE(dimer_energy(copy_of_moved) == energy_copied);
  REQUIRE(dimer_energy(assigned_from_moved) == energy_copied);
}

TEST_CASE("QSC validates configuration, element parameters and force inputs",
          "[QSC]") {
  REQUIRE_THROWS_AS(rgpot::QSCPot({.cutoff = 0.0, .periodic = true}),
                    std::invalid_argument);
  REQUIRE_THROWS_AS(rgpot::QSCPot({.verlet_skin = -0.1}),
                    std::invalid_argument);
  REQUIRE_THROWS_AS(
      rgpot::QSCPot({.cutoff = std::numeric_limits<double>::quiet_NaN()}),
      std::invalid_argument);

  rgpot::QSCPot pot;
  const uint64_t k0 = pot.paramsKey();
  REQUIRE(k0 != 0);
  pot.setElementParameter(29, 10.0, 5.0, 0.006, 84.843, 3.52);
  REQUIRE(pot.paramsKey() != k0);

  REQUIRE_THROWS_AS(pot.setElementParameter(0, 10.0, 5.0, 0.01, 50.0, 3.5),
                    std::invalid_argument);
  REQUIRE_THROWS_AS(pot.setElementParameter(29, 0.5, 5.0, 0.01, 50.0, 3.5),
                    std::invalid_argument);
  REQUIRE_THROWS_AS(pot.setElementParameter(29, 10.0, 0.5, 0.01, 50.0, 3.5),
                    std::invalid_argument);
  REQUIRE_THROWS_AS(pot.setElementParameter(29, 10.0, 5.0, 0.0, 50.0, 3.5),
                    std::invalid_argument);
  REQUIRE_THROWS_AS(pot.setElementParameter(29, 10.0, 5.0, 0.01, 0.0, 3.5),
                    std::invalid_argument);
  REQUIRE_THROWS_AS(pot.setElementParameter(29, 10.0, 5.0, 0.01, 50.0, 0.0),
                    std::invalid_argument);

  const double box[9] = {20.0, 0.0, 0.0, 0.0, 20.0, 0.0, 0.0, 0.0, 20.0};
  const double pos[6] = {0.0, 0.0, 0.0, 2.5, 0.0, 0.0};
  const int bad_z[2] = {29, 14}; // Si (14) is not in the default Q-SC table.
  double forces[6] = {};
  rgpot::ForceOut out{};
  out.F = forces;
  REQUIRE_THROWS_AS(pot.forceImpl({2, pos, bad_z, box}, &out),
                    std::invalid_argument);

  // Coincident atoms throw std::domain_error.
  const double coincident[6] = {1.0, 2.0, 3.0, 1.0, 2.0, 3.0};
  const int cu_z[2] = {29, 29};
  REQUIRE_THROWS_AS(pot.forceImpl({2, coincident, cu_z, box}, &out),
                    std::domain_error);
  double hv[6] = {};
  const double dir[6] = {1.0, 0.0, 0.0, 0.0, 1.0, 0.0};
  REQUIRE_THROWS_AS(pot.hessianVectorImpl({2, coincident, cu_z, box}, dir, hv),
                    std::domain_error);
  // The same in a cell that sums every image, straight and through a face.
  const double small[9] = {6.0, 0.0, 0.0, 0.0, 6.0, 0.0, 0.0, 0.0, 6.0};
  const double folded[6] = {1.0, 2.0, 3.0, 7.0, 2.0, 3.0};
  const auto both = Catch::Matchers::MessageMatches(
      Catch::Matchers::EndsWith("coincident atoms (0 and 1)"));
  for (const double *at : {coincident, folded}) {
    REQUIRE_THROWS_MATCHES(pot.forceImpl({2, at, cu_z, small}, &out),
                           std::domain_error, both);
    REQUIRE_THROWS_MATCHES(pot.hessianVectorImpl({2, at, cu_z, small}, dir, hv),
                           std::domain_error, both);
  }

  // The list of a host can hold such a pair as well.
  const int centre = 0;
  const int count = 1;
  const int neighbour = 1;
  const int *const neighbours = &neighbour;
  rgpot::HalfList list;
  list.nAtoms = 2;
  list.nOwned = 2;
  list.pos = coincident;
  list.atmnrs = cu_z;
  list.nRows = 1;
  list.rows = &centre;
  list.count = &count;
  list.neighbours = &neighbours;
  double densities[2] = {};
  REQUIRE_THROWS_MATCHES(pot.densityStage(list, densities), std::domain_error,
                         both);
}
