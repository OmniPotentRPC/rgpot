// MIT License
// Copyright 2023--present rgpot developers

#include "rgpot/XTBPot/XTBPot.hpp"
#include "rgpot/ParamHash.hpp"
#include "rgpot/nlist/Coincident.hpp"
#include "rgpot/stress.hpp"
#include "rgpot/units.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>
#include <mutex>
#include <stdexcept>
#include <string>

namespace rgpot {

using units::ANGSTROM_TO_BOHR;
using units::HARTREE_TO_EV;
using units::NEG_GRAD_TO_FORCE;

namespace detail {

// What an xtb before 6.8.0 keeps for the whole process. Loading GFN0
// overwrites the reference charges that GFN2 builds its D4 dispersion from,
// so a GFN2 loaded later has shifted energies and forces. A GFN2 loaded
// before keeps its own copy, and no other method reads them. Inline, so that
// GCC gives the library and libxtb_engine one copy on Linux.
struct XtbLoads {
  std::mutex mutex;
  bool gfn0 = false;
};
inline XtbLoads xtb_loads;

} // namespace detail

namespace {

// The C API version is 1.0.0 up to 6.7.1 and 2.0.0 from 6.8.0 on.
bool beforeXtb68() { return xtb_getAPIVersion() < 20000; }

bool numbersDiffer(const std::vector<int> &stored, const int *atmnrs,
                   size_t n) {
  if (stored.size() != n)
    return true;
  if (n == 0)
    return false;
  if (!atmnrs)
    return true;
  for (size_t i = 0; i < n; ++i) {
    if (stored[i] != atmnrs[i])
      return true;
  }
  return false;
}

// Euclidean displacement of the atom that moved furthest, in Angstrom.
// An empty history is not a previous geometry.
double maxAtomMove(const std::vector<double> &previous, const double *next,
                   size_t n3) {
  if (previous.size() != n3 || previous.empty() || !next)
    return std::numeric_limits<double>::infinity();
  double furthest2 = 0.0;
  for (size_t i = 0; i < n3; i += 3) {
    const double dx = previous[i] - next[i];
    const double dy = previous[i + 1] - next[i + 1];
    const double dz = previous[i + 2] - next[i + 2];
    const double d2 = dx * dx + dy * dy + dz * dz;
    if (d2 > furthest2)
      furthest2 = d2;
  }
  return std::sqrt(furthest2);
}

// Largest change in any lattice vector row, in Angstrom.
double maxBoxMove(bool has_previous, const double previous[9],
                  const double *next) {
  if (!has_previous || !next)
    return std::numeric_limits<double>::infinity();
  double furthest2 = 0.0;
  for (int row = 0; row < 3; ++row) {
    const double dx = previous[3 * row] - next[3 * row];
    const double dy = previous[3 * row + 1] - next[3 * row + 1];
    const double dz = previous[3 * row + 2] - next[3 * row + 2];
    const double d2 = dx * dx + dy * dy + dz * dz;
    if (d2 > furthest2)
      furthest2 = d2;
  }
  return std::sqrt(furthest2);
}

// An axis is periodic when its lattice vector (a row of the row-major box)
// has nonzero length. GFN2-xTB needs multipoles, which libxtb does not
// provide under periodic boundary conditions, so it always sees an isolated
// system. A null or all-zero box gives an isolated molecule for every method.
void periodicityFromBox(const double *box, GFNMethod method, bool periodic[3]) {
  periodic[0] = periodic[1] = periodic[2] = false;
  if (!box || method == GFNMethod::GFN2xTB)
    return;
  for (int i = 0; i < 9; ++i) {
    if (!std::isfinite(box[i]))
      throw std::invalid_argument("XTBPot: the cell must be finite");
  }
  int count = 0;
  int active[3] = {0, 0, 0};
  for (int axis = 0; axis < 3; ++axis) {
    const double *v = box + 3 * axis;
    periodic[axis] = v[0] * v[0] + v[1] * v[1] + v[2] * v[2] > 0.0;
    if (periodic[axis])
      active[count++] = axis;
  }
  if (count == 3 && !(cellVolume(box) > 0.0)) {
    throw std::invalid_argument(
        "XTBPot: the cell is singular; pass an all-zero box for a molecule");
  }
  if (count == 2) {
    const double *a = box + 3 * active[0];
    const double *b = box + 3 * active[1];
    const double cx = a[1] * b[2] - a[2] * b[1];
    const double cy = a[2] * b[0] - a[0] * b[2];
    const double cz = a[0] * b[1] - a[1] * b[0];
    if (!(cx * cx + cy * cy + cz * cz > 0.0)) {
      throw std::invalid_argument(
          "XTBPot: the periodic cell vectors are collinear");
    }
  }
}

// Translates the atoms so their centroid sits at the cell center, then folds
// them into [0, 1)^3 of a fully periodic box (row-major lattice vectors,
// same length unit as positions). Both moves are lattice or uniform
// translations, so energy and forces are invariant. libxtb's periodic SCF
// fails to converge for a molecule straddling a cell face, and centering
// keeps a molecule in a vacuum box whole.
void centerAndWrapIntoCell(const double *box, size_t nAtoms, double *pos) {
  if (nAtoms == 0)
    return;
  const double det = box[0] * (box[4] * box[8] - box[5] * box[7]) -
                     box[1] * (box[3] * box[8] - box[5] * box[6]) +
                     box[2] * (box[3] * box[7] - box[4] * box[6]);
  if (det == 0.0)
    return;
  const double inv[9] = {
      (box[4] * box[8] - box[5] * box[7]) / det,
      (box[2] * box[7] - box[1] * box[8]) / det,
      (box[1] * box[5] - box[2] * box[4]) / det,
      (box[5] * box[6] - box[3] * box[8]) / det,
      (box[0] * box[8] - box[2] * box[6]) / det,
      (box[2] * box[3] - box[0] * box[5]) / det,
      (box[3] * box[7] - box[4] * box[6]) / det,
      (box[1] * box[6] - box[0] * box[7]) / det,
      (box[0] * box[4] - box[1] * box[3]) / det};
  double shift[3] = {0.0, 0.0, 0.0};
  for (size_t a = 0; a < nAtoms; ++a) {
    for (int d = 0; d < 3; ++d) {
      shift[d] -= pos[3 * a + d] / static_cast<double>(nAtoms);
    }
  }
  for (int d = 0; d < 3; ++d) {
    shift[d] += 0.5 * (box[d] + box[3 + d] + box[6 + d]);
  }
  for (size_t a = 0; a < nAtoms; ++a) {
    double *r = pos + 3 * a;
    for (int d = 0; d < 3; ++d) {
      r[d] += shift[d];
    }
    double f[3];
    for (int k = 0; k < 3; ++k) {
      f[k] = r[0] * inv[k] + r[1] * inv[3 + k] + r[2] * inv[6 + k];
      f[k] -= std::floor(f[k]);
    }
    for (int d = 0; d < 3; ++d) {
      r[d] = f[0] * box[d] + f[1] * box[3 + d] + f[2] * box[6 + d];
    }
  }
}

bool sccUnconverged(const std::string &message) {
  return message.find("did not converge") != std::string::npos ||
         message.find("Self consistent") != std::string::npos;
}

std::string kelvin(double t) {
  char text[32];
  std::snprintf(text, sizeof text, "%g K", t);
  return text;
}

// The GFN1 and GFN2 charge iterator has stationary points that are no state
// of the molecule: one atom takes up more than two electrons, and the
// energy lies 40 to 60 eV below the physical one. Clusters with next to no
// gap reach them, from xtb's own guess as well as from a hot density. On
// hot Si13 these states have a charge of -2.6 to -2.8 e and a gap below
// 0.6 eV; the physical states stay below 0.9 e. A compound such as SF6 has
// atoms above the charge limit, and its gap keeps it out of the check.
constexpr double kDoubtfulCharge = 1.5; // e
constexpr double kDoubtfulGap = 1.0;    // eV
// The most negative atom in the true states of about 75 molecules, ionic ones
// included, is the phosphorus of K3P with -1.7 e. A false state can go far
// beyond, also with a wide gap (-6.3 e and 2.7 eV on Mg9), so this limit
// holds at any gap and no number of starts confirms such a state.
constexpr double kMostExtraElectrons = 2.0;
// Atoms that sit too close cause it, so the wavefunction of the molecule
// stretched by these factors is the first guess tried against it.
constexpr double kStretches[] = {1.1, 1.2};
constexpr double kStretchedTemperature = 2000.0; // K
// Any other doubtful state stands when this many starts reach it and none
// reaches another energy.
constexpr int kAgreeingStarts = 3;
constexpr double kSameEnergy = 1e-3; // eV

// xtb before 6.8.0 leaves a pair of orbitals out of the GFN1 and GFN2
// gradient when their overlap is zero, although its derivative is not. A
// bond along x, y or z has such pairs by symmetry, and the force is then
// wrong by up to several eV/Angstrom, with the right energy.
bool losesAxisForces(GFNMethod method) {
  return beforeXtb68() &&
         (method == GFNMethod::GFN1xTB || method == GFNMethod::GFN2xTB);
}

// The rotation such an xtb sees the molecule in: the quaternion
// (10, 3, 5, 7), which takes no axis near another one. A small angle does
// not do: overlaps with d orbitals grow with its square, and 1e-5 rad
// still leaves errors of 3e-4 eV/Angstrom.
constexpr double kTurn[3][3] = {{35.0 / 183.0, -110.0 / 183.0, 142.0 / 183.0},
                                {170.0 / 183.0, 67.0 / 183.0, 10.0 / 183.0},
                                {-58.0 / 183.0, 130.0 / 183.0, 115.0 / 183.0}};

void turn(double *xyz, size_t n3) {
  for (size_t i = 0; i < n3; i += 3) {
    const double x = xyz[i], y = xyz[i + 1], z = xyz[i + 2];
    for (size_t k = 0; k < 3; ++k)
      xyz[i + k] = kTurn[k][0] * x + kTurn[k][1] * y + kTurn[k][2] * z;
  }
}

void turnBack(double *xyz, size_t n3) {
  for (size_t i = 0; i < n3; i += 3) {
    const double x = xyz[i], y = xyz[i + 1], z = xyz[i + 2];
    for (size_t k = 0; k < 3; ++k)
      xyz[i + k] = kTurn[0][k] * x + kTurn[1][k] * y + kTurn[2][k] * z;
  }
}

// Reading the log is what clears an xtb environment.
std::string takeError(xtb_TEnvironment env) {
  char text[512] = {};
  int length = static_cast<int>(sizeof(text));
  xtb_getError(env, text, &length);
  return std::string("xTB Error: ") + text;
}

void clearError(xtb_TEnvironment env) {
  char ignored[512];
  int ignored_len = static_cast<int>(sizeof(ignored));
  xtb_getError(env, ignored, &ignored_len);
}

} // namespace

XTBPot::XTBPot() : XTBPot(XTBConfig{}) {}

XTBPot::XTBPot(const XTBConfig &config)
    : Potential(PotType::XTB), m_config(config), m_warm_move(config.warm_move),
      m_warm_min_gap(config.warm_min_gap) {
  initHandles();
}

void XTBPot::reset() {
  freshResults();
  m_previous.clear();
  m_has_previous_box = false;
  std::fill_n(m_previous_box, 9, 0.0);
  m_has_wavefunction = false;
  m_last_reused = false;
  m_last_flags = 0;
}

void XTBPot::setSccRescue(bool enabled) { m_config.scc_rescue = enabled; }

bool XTBPot::sccRescue() const noexcept { return m_config.scc_rescue; }

std::uint64_t XTBPot::lastEvalFlags() const noexcept { return m_last_flags; }

void XTBPot::setWarmMove(double angstrom) { m_warm_move = angstrom; }

double XTBPot::warmMove() const noexcept { return m_warm_move; }

void XTBPot::setWarmMinGap(double ev) { m_warm_min_gap = ev; }

double XTBPot::warmMinGap() const noexcept { return m_warm_min_gap; }

bool XTBPot::reusedWavefunction() const noexcept { return m_last_reused; }

void XTBPot::initHandles() const {
  m_env = xtb_newEnvironment();
  if (!m_env) {
    throw std::runtime_error("Failed to create xtb environment");
  }
  xtb_setVerbosity(m_env, XTB_VERBOSITY_MUTED);
  xtb_releaseOutput(m_env);

  m_calc = xtb_newCalculator();
  if (!m_calc) {
    xtb_delEnvironment(&m_env);
    throw std::runtime_error("Failed to create xtb calculator");
  }

  m_res = xtb_newResults();
  if (!m_res) {
    xtb_delCalculator(&m_calc);
    xtb_delEnvironment(&m_env);
    throw std::runtime_error("Failed to create xtb results");
  }
}

XTBPot::~XTBPot() {
  if (m_res)
    xtb_delResults(&m_res);
  if (m_calc)
    xtb_delCalculator(&m_calc);
  if (m_mol)
    xtb_delMolecule(&m_mol);
  if (m_env) {
    xtb_releaseOutput(m_env);
    xtb_delEnvironment(&m_env);
  }
}

std::string XTBPot::loadParametrisation() const {
  switch (m_config.method) {
  case GFNMethod::GFNFF:
    xtb_loadGFNFF(m_env, m_mol, m_calc, nullptr);
    break;
  case GFNMethod::GFN0xTB:
    xtb_loadGFN0xTB(m_env, m_mol, m_calc, nullptr);
    break;
  case GFNMethod::GFN1xTB:
    xtb_loadGFN1xTB(m_env, m_mol, m_calc, nullptr);
    break;
  case GFNMethod::GFN2xTB:
    xtb_loadGFN2xTB(m_env, m_mol, m_calc, nullptr);
    break;
  }
  // The setters would log errors of their own and hide this one.
  if (xtb_checkEnvironment(m_env) != 0)
    return takeError(m_env);
  xtb_setAccuracy(m_env, m_calc, m_config.accuracy);
  xtb_setElectronicTemp(m_env, m_calc, m_config.electronic_temperature);
  xtb_setMaxIter(m_env, m_calc, m_config.max_iterations);
  return {};
}

void XTBPot::freshResults() const {
  if (m_res) {
    xtb_delResults(&m_res);
    m_res = nullptr;
  }
  m_res = xtb_newResults();
  if (!m_res)
    throw std::runtime_error("Failed to create xtb results");
  m_has_wavefunction = false;
}

double XTBPot::frontierGap() const {
  // GFN-FF has no orbitals, and asking for them logs an xtb error.
  if (m_config.method == GFNMethod::GFNFF)
    return std::numeric_limits<double>::infinity();
  int nao = 0;
  xtb_getNao(m_env, m_res, &nao);
  if (xtb_checkEnvironment(m_env) != 0 || nao <= 0) {
    clearError(m_env);
    return std::numeric_limits<double>::infinity();
  }
  m_orbital_buffer.resize(2 * static_cast<size_t>(nao));
  double *emo = m_orbital_buffer.data();
  double *occ = emo + nao;
  xtb_getOrbitalEigenvalues(m_env, m_res, emo);
  xtb_getOrbitalOccupations(m_env, m_res, occ);
  if (xtb_checkEnvironment(m_env) != 0) {
    clearError(m_env);
    return std::numeric_limits<double>::infinity();
  }
  double electrons = 0.0;
  for (int i = 0; i < nao; ++i)
    electrons += occ[i];
  // Occupations are summed over spin. The highest occupied level holds
  // the last electron, smeared or not.
  const long nel = std::lround(electrons);
  const long homo = (nel + 1) / 2 - 1;
  if (homo < 0 || homo + 1 >= nao)
    return std::numeric_limits<double>::infinity();
  return (emo[homo + 1] - emo[homo]) * HARTREE_TO_EV;
}

bool XTBPot::singlepoint(std::string *error) const {
  xtb_singlepoint(m_env, m_mol, m_calc, m_res);
  if (xtb_checkEnvironment(m_env) == 0)
    return true;
  const std::string message = takeError(m_env);
  if (error)
    *error = message;
  return false;
}

bool XTBPot::doubtfulState(double *charge) const {
  const bool iterates_charges = m_config.method == GFNMethod::GFN1xTB ||
                                m_config.method == GFNMethod::GFN2xTB;
  const size_t n = m_pos_bohr.size() / 3;
  if (!iterates_charges || n < 2)
    return false;
  std::vector<double> charges(n);
  xtb_getCharges(m_env, m_res, charges.data());
  if (xtb_checkEnvironment(m_env) != 0) {
    clearError(m_env);
    return false;
  }
  const auto [low, high] = std::minmax_element(charges.begin(), charges.end());
  const double largest = impossibleCharge(*low) || -*low > *high ? *low : *high;
  if (charge)
    *charge = largest;
  return impossibleCharge(largest) ||
         (std::abs(largest) > kDoubtfulCharge && frontierGap() < kDoubtfulGap);
}

bool XTBPot::impossibleCharge(double charge) const {
  // An anion may carry its own charge on one atom as well.
  return charge < std::min(m_config.charge, 0.0) - kMostExtraElectrons;
}

bool XTBPot::rescueScc(bool converged, std::string *error) const {
  // A dissociated or rearranged cluster can have a gap of a few tenths
  // of an eV. The charge iterator then runs out its budget at the
  // configured temperature, or stops at a doubtful state. Smearing the
  // levels converges the density in a few iterations, and the cooled
  // single point uses it as the guess. The energy handed back is the
  // configured-temperature one.
  //
  // A failed SCC leaves its last iterate in the results object, and on a
  // near-zero-gap cluster that iterate has diverged. Each hot rung
  // therefore starts from xtb's own guess.
  //
  // 1000 K is the last rung: of all of them it reached doubtful or
  // excited states of hot Si13 most often.
  const double configured = m_config.electronic_temperature;
  const double ladder[] = {2000.0, 3000.0, 5000.0, 7000.0, 10000.0, 1000.0};

  double charge = 0.0;
  double lowest = std::numeric_limits<double>::infinity();
  double highest = -lowest;
  int doubtful = 0;
  bool impossible = false;
  const auto note_doubtful = [&] {
    impossible = impossible || impossibleCharge(charge);
    double hartree = 0.0;
    xtb_getEnergy(m_env, m_res, &hartree);
    lowest = std::min(lowest, hartree * HARTREE_TO_EV);
    highest = std::max(highest, hartree * HARTREE_TO_EV);
    ++doubtful;
  };
  const auto cooled_from = [&](double hot) {
    freshResults();
    xtb_setElectronicTemp(m_env, m_calc, hot);
    const bool smeared = singlepoint(nullptr);
    xtb_setElectronicTemp(m_env, m_calc, configured);
    return smeared && singlepoint(nullptr);
  };

  const auto cooled_from_stretched = [&](double factor) {
    std::vector<double> stretched(m_pos_bohr);
    for (double &x : stretched)
      x *= factor;
    double stretched_box[9];
    for (int i = 0; i < 9; ++i)
      stretched_box[i] = m_box_bohr[i] * factor;
    const bool periodic = m_periodic[0] || m_periodic[1] || m_periodic[2];
    freshResults();
    xtb_updateMolecule(m_env, m_mol, stretched.data(),
                       periodic ? stretched_box : nullptr);
    xtb_setElectronicTemp(m_env, m_calc,
                          std::max(configured, kStretchedTemperature));
    const bool smeared = singlepoint(nullptr);
    xtb_setElectronicTemp(m_env, m_calc, configured);
    xtb_updateMolecule(m_env, m_mol, m_pos_bohr.data(),
                       periodic ? m_box_bohr : nullptr);
    return smeared && singlepoint(nullptr);
  };
  bool stretching = false;
  const auto stretched_helps = [&] {
    if (!impossible || stretching)
      return false;
    stretching = true;
    for (double factor : kStretches) {
      if (!cooled_from_stretched(factor))
        continue;
      if (!doubtfulState(&charge))
        return true;
      note_doubtful();
    }
    return false;
  };

  if (converged && doubtfulState(&charge)) {
    note_doubtful();
    if (stretched_helps())
      return true;
  }
  double confirmed_from = 0.0;
  for (double hot : ladder) {
    if (!(hot > configured) || !cooled_from(hot))
      continue;
    if (!doubtfulState(&charge))
      return true;
    note_doubtful();
    confirmed_from = hot;
    if (stretched_helps())
      return true;
  }
  if (doubtful == 0)
    return false;
  if (!impossible && doubtful >= kAgreeingStarts &&
      highest - lowest < kSameEnergy && cooled_from(confirmed_from))
    return true;
  if (error) {
    char text[256];
    std::snprintf(text, sizeof(text),
                  "xTB Error: the SCC reached only states with a charge of "
                  "%.2f e on one atom, at %.3f eV and above, and the other "
                  "starts lead to no trustworthy one",
                  charge, lowest);
    *error = text;
  }
  return false;
}

void XTBPot::discardAfterFailure() const {
  // A failed SCC leaves the environment in an error state and the
  // wavefunction is not a guess. Replace the handle set.
  if (m_res) {
    xtb_delResults(&m_res);
    m_res = nullptr;
  }
  if (m_mol) {
    xtb_delMolecule(&m_mol);
    m_mol = nullptr;
  }
  if (m_calc) {
    xtb_delCalculator(&m_calc);
    m_calc = nullptr;
  }
  if (m_env) {
    xtb_releaseOutput(m_env);
    xtb_delEnvironment(&m_env);
    m_env = nullptr;
  }
  m_initialized = false;
  m_periodic[0] = m_periodic[1] = m_periodic[2] = false;
  m_has_wavefunction = false;
  m_last_reused = false;
  m_has_previous_box = false;
  std::fill_n(m_box_bohr, 9, 0.0);
  std::fill_n(m_previous_box, 9, 0.0);
  m_last_flags = 0;
  m_previous.clear();
  m_numbers.clear();
  m_pos_bohr.clear();
  try {
    initHandles();
  } catch (...) {
    // The original xtb error is the one the caller sees.
  }
}

void XTBPot::setAccuracy(double accuracy) { m_config.accuracy = accuracy; }

void XTBPot::setElectronicTemperature(double kelvin) {
  m_config.electronic_temperature = kelvin;
}

void XTBPot::setMaxIterations(int iterations) {
  m_config.max_iterations = iterations;
}

uint64_t XTBPot::paramsKey() const noexcept {
  Fnv1a fp;
  fp.str("rgpot::XTBPot");
  fp.i64(xtb_getAPIVersion());
  fp.i64(static_cast<int64_t>(m_config.method));
  fp.f64(m_config.accuracy);
  fp.f64(m_config.electronic_temperature);
  fp.i64(m_config.max_iterations);
  fp.f64(m_config.charge);
  fp.i64(m_config.uhf);
  fp.f64(m_warm_move);
  fp.f64(m_warm_min_gap);
  fp.b8(m_config.scc_rescue);
  return fp.h;
}

FusedSettingsSpec XTBPot::fusedSettings() const {
  FusedSettingsSpec spec;
  spec.periodic = m_config.method != GFNMethod::GFN2xTB ? 7u : 0u;
  spec.spin = m_config.uhf;
  spec.sccMaxIterations = static_cast<unsigned>(m_config.max_iterations);
  spec.charge = m_config.charge;
  spec.accuracy = m_config.accuracy;
  spec.electronicTemperature = m_config.electronic_temperature;
  spec.warmMove = m_warm_move;
  spec.warmMinGap = m_warm_min_gap;
  spec.sccMixer = "xtb";
  spec.engineBuild = "libxtb-api-" + std::to_string(xtb_getAPIVersion()) +
                     "-method-" + std::to_string(static_cast<int>(m_config.method)) +
                     (losesAxisForces(m_config.method) ? "-turned" : "") +
                     (m_config.scc_rescue ? "" : "-scc-rescue-off");
  return spec;
}

void XTBPot::forceImpl(const ForceInput &in, ForceOut *out) const {
  // Before any refusal or a later failure, so a reused tensor cannot survive.
  clearStress(out);
  if (in.compute_stress) {
    throw std::invalid_argument(
        "XTBPot does not compute stress: libxtb returns no virial for "
        "isolated molecules or periodic GFN methods");
  }
  if (!m_env || !m_calc || !m_res)
    throw std::runtime_error("xTB Error: calculator is not initialized");

  bool periodicity[3];
  periodicityFromBox(in.box, m_config.method, periodicity);
  const bool any_periodic = periodicity[0] || periodicity[1] || periodicity[2];

  nlist::requireSeparateAtoms(
      in.pos, in.nAtoms, any_periodic ? in.box : nullptr,
      "XTBPot: the force is undefined for coincident atoms");

  int intN = static_cast<int>(in.nAtoms);
  const size_t n3 = 3 * in.nAtoms;

  // Reuse preallocated buffer, resize only when atom count changes
  m_pos_bohr.resize(n3);
  for (size_t i = 0; i < n3; ++i) {
    m_pos_bohr[i] = in.pos[i] * ANGSTROM_TO_BOHR;
  }

  double box_bohr[9] = {};
  if (in.box) {
    for (int i = 0; i < 9; ++i) {
      box_bohr[i] = in.box[i] * ANGSTROM_TO_BOHR;
    }
  }
  if (periodicity[0] && periodicity[1] && periodicity[2]) {
    centerAndWrapIntoCell(box_bohr, in.nAtoms, m_pos_bohr.data());
  }

  const bool turned = losesAxisForces(m_config.method);
  if (turned) {
    turn(m_pos_bohr.data(), n3);
    if (any_periodic) {
      turn(box_bohr, 9);
    }
  }
  std::copy_n(box_bohr, 9, m_box_bohr);

  // xtb fixes the boundary conditions when the molecule is created, so a
  // change of periodic axes rebuilds the molecule and calculator.
  const bool periodicity_changed =
      m_initialized && !std::equal(periodicity, periodicity + 3, m_periodic);
  const bool composition_changed =
      !m_initialized || numbersDiffer(m_numbers, in.atmnrs, in.nAtoms) ||
      periodicity_changed;
  const double moved = maxAtomMove(m_previous, in.pos, n3);
  const double box_moved =
      any_periodic ? maxBoxMove(m_has_previous_box, m_previous_box, in.box)
                   : 0.0;
  // The results object holds the previous SCC wavefunction. xtb reads it
  // as the guess. Past warm_move that guess is slower than xtb's own, so
  // the results object is replaced before the single point.
  //
  // With near-degenerate frontier orbitals the SCC can have more than one
  // self-consistent solution, and a guess carried over from another
  // geometry can settle on a different one than xtb's own guess does.
  // Below warm_min_gap the energy therefore comes from xtb's guess.
  bool reuse = !composition_changed && m_has_wavefunction &&
               m_warm_move > 0.0 && moved <= m_warm_move &&
               box_moved <= m_warm_move && !(m_gap < m_warm_min_gap);

  if (composition_changed) {
    // Before anything is replaced, so a GFN2 loaded ahead of GFN0 can still
    // answer for its own composition after the refusal.
    std::unique_lock<std::mutex> loading;
    if (beforeXtb68()) {
      loading = std::unique_lock<std::mutex>(detail::xtb_loads.mutex);
      if (m_config.method == GFNMethod::GFN2xTB && detail::xtb_loads.gfn0)
        throw Gfn2AfterGfn0();
    }
    // Until the new molecule exists the next call must build one, not
    // update a molecule that is gone.
    m_initialized = false;
    m_numbers.clear();
    m_previous.clear();
    m_has_previous_box = false;
    if (m_mol) {
      xtb_delMolecule(&m_mol);
      m_mol = nullptr;
    }
    if (periodicity_changed) {
      if (m_calc) {
        xtb_delCalculator(&m_calc);
        m_calc = nullptr;
      }
      m_calc = xtb_newCalculator();
      if (!m_calc) {
        discardAfterFailure();
        throw std::runtime_error("Failed to create xtb calculator");
      }
    }
    if (m_has_wavefunction)
      freshResults();
    std::copy_n(periodicity, 3, m_periodic);
    double charge = m_config.charge;
    int uhf = m_config.uhf;
    m_mol = xtb_newMolecule(m_env, &intN, in.atmnrs, m_pos_bohr.data(), &charge,
                            &uhf, box_bohr, periodicity);
    if (!m_mol) {
      // The refusal leaves the environment in an error state that shifts
      // the forces of the next single point.
      discardAfterFailure();
      throw std::runtime_error("xTB Error: xtb_newMolecule failed");
    }
    const std::string failure = loadParametrisation();
    // Without its parameter file GFN0 stops before it changes anything. Any
    // other failure can come after the change.
    if (loading && m_config.method == GFNMethod::GFN0xTB &&
        failure.find("param_gfn0-xtb.txt not found!") == std::string::npos)
      detail::xtb_loads.gfn0 = true;
    if (!failure.empty()) {
      discardAfterFailure();
      throw std::runtime_error(failure);
    }
    m_initialized = true;
  } else {
    xtb_updateMolecule(m_env, m_mol, m_pos_bohr.data(), box_bohr);
    if (!reuse && m_has_wavefunction)
      freshResults();
  }

  // xtb's own guess gets the whole budget, so the result is that of the
  // xtb program wherever its SCC converges to a state of the molecule.
  xtb_setMaxIter(m_env, m_calc, m_config.max_iterations);
  xtb_setAccuracy(m_env, m_calc, m_config.accuracy);
  xtb_setElectronicTemp(m_env, m_calc, m_config.electronic_temperature);
  std::uint64_t flags = 0;
  std::string message;
  bool converged = singlepoint(&message);
  if (reuse && (!converged || frontierGap() < m_warm_min_gap ||
                doubtfulState(nullptr))) {
    // What follows is a fresh call.
    reuse = false;
    freshResults();
    const bool first_failed = !converged;
    converged = singlepoint(&message);
    if (first_failed && converged)
      flags |= eval_flags::SccRetried;
  }
  if (!converged || doubtfulState(nullptr)) {
    const bool scc = converged || sccUnconverged(message);
    if (!(scc && m_config.scc_rescue && rescueScc(converged, &message))) {
      discardAfterFailure();
      if (scc && !m_config.scc_rescue)
        throw SccNotConverged(message + " (SCC rescue disabled; " +
                              std::to_string(m_config.max_iterations) +
                              " iterations at " +
                              kelvin(m_config.electronic_temperature) + ")");
      if (scc)
        throw SccNotConverged(message);
      throw std::runtime_error(message);
    }
    flags |= eval_flags::SccRescued;
  }
  m_gap = frontierGap();

  double energy_hartree;
  xtb_getEnergy(m_env, m_res, &energy_hartree);
  out->energy = energy_hartree * HARTREE_TO_EV;

  // Write gradient directly into output buffer, then convert in-place
  xtb_getGradient(m_env, m_res, out->F);
  bool finite = std::isfinite(energy_hartree);
  for (size_t i = 0; i < n3 && finite; ++i)
    finite = std::isfinite(out->F[i]);
  if (!finite) {
    discardAfterFailure();
    throw std::runtime_error("xTB Error: non-finite energy or gradient");
  }
  for (size_t i = 0; i < n3; ++i) {
    out->F[i] *= NEG_GRAD_TO_FORCE;
  }
  if (turned)
    turnBack(out->F, n3);

  out->variance = 0.0;
  clearStress(out);

  m_previous.assign(in.pos, in.pos + n3);
  if (in.box) {
    std::copy_n(in.box, 9, m_previous_box);
    m_has_previous_box = true;
  } else {
    std::fill_n(m_previous_box, 9, 0.0);
    m_has_previous_box = false;
  }
  if (in.nAtoms == 0 || !in.atmnrs)
    m_numbers.clear();
  else
    m_numbers.assign(in.atmnrs, in.atmnrs + in.nAtoms);
  m_has_wavefunction = true;
  m_last_reused = reuse;
  m_last_flags = flags;
}

} // namespace rgpot
