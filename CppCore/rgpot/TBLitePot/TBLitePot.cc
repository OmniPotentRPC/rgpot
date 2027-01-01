// MIT License
// Copyright 2023--present rgpot developers

#include "rgpot/TBLitePot/TBLitePot.hpp"
#include "rgpot/ParamHash.hpp"
#include "rgpot/nlist/Coincident.hpp"
#include "rgpot/stress.hpp"
#include "rgpot/units.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdlib>
#include <stdexcept>
#include <string>
#include <vector>

namespace rgpot {

using units::ANGSTROM_TO_BOHR;
using units::HARTREE_TO_EV;
using units::KB_HARTREE;
using units::NEG_GRAD_TO_FORCE;

TBLitePot::TBLitePot() : TBLitePot(TBLiteConfig{}) {}

TBLitePot::TBLitePot(const TBLiteConfig &config)
    : Potential(PotType::TBLite), m_config(config) {
  initHandles();
}

uint64_t TBLitePot::paramsKey() const noexcept {
  Fnv1a fp;
  fp.str("rgpot::TBLitePot");
  fp.i64(tblite_get_version());
  fp.i64(static_cast<int64_t>(m_config.method));
  fp.f64(m_config.accuracy);
  fp.f64(m_config.electronic_temperature);
  fp.i64(m_config.max_iterations);
  fp.f64(m_config.charge);
  fp.i64(m_config.uhf);
  return fp.h;
}

void TBLitePot::initHandles() {
  m_ctx = tblite_new_context();
  if (!m_ctx) {
    throw std::runtime_error("Failed to create tblite context");
  }
  tblite_set_context_verbosity(m_ctx, 0);

  m_res = tblite_new_result();
  if (!m_res) {
    tblite_delete_context(&m_ctx);
    throw std::runtime_error("Failed to create tblite result");
  }
}

TBLitePot::~TBLitePot() {
  if (m_res)
    tblite_delete_result(&m_res);
  if (m_calc)
    tblite_delete_calculator(&m_calc);
  if (m_mol)
    tblite_delete_structure(&m_mol);
  if (m_ctx)
    tblite_delete_context(&m_ctx);
}

namespace {

// tblite 0.6 adds an optional xtb config. Null keeps the 0.5 defaults.
tblite_calculator newGfnCalculator(tblite_context ctx, tblite_structure mol,
                                   TBLiteMethod method) {
#ifdef RGPOT_TBLITE_XTB_CONFIG
  auto call = [](auto make, tblite_context c, tblite_structure m) {
    return make(c, m, nullptr);
  };
#else
  auto call = [](auto make, tblite_context c, tblite_structure m) {
    return make(c, m);
  };
#endif
  switch (method) {
  case TBLiteMethod::GFN1:
    return call(tblite_new_gfn1_calculator, ctx, mol);
  case TBLiteMethod::GFN2:
    return call(tblite_new_gfn2_calculator, ctx, mol);
  case TBLiteMethod::IPEA1:
    return call(tblite_new_ipea1_calculator, ctx, mol);
  }
  throw std::logic_error("unknown tblite method");
}

} // namespace

void TBLitePot::dropCalculator() const {
  if (m_calc)
    tblite_delete_calculator(&m_calc);
  if (m_mol)
    tblite_delete_structure(&m_mol);
  m_initialized = false;
}

void TBLitePot::createCalculator() const {
  m_calc = newGfnCalculator(m_ctx, m_mol, m_config.method);

  if (tblite_check_context(m_ctx) != 0) {
    char err_msg[512];
    tblite_get_context_error(m_ctx, err_msg, nullptr);
    throw std::runtime_error(std::string("tblite calculator error: ") +
                             err_msg);
  }
#ifdef RGPOT_TBLITE_TEST_HOOKS
  // The hook only forces the throw. The caller clears ForceOut, so the
  // test fails if that clear is removed.
  if (const char *fail = std::getenv("RGPOT_TBLITE_FAIL_CALCULATOR")) {
    if (fail[0] != '\0') {
      throw std::runtime_error("tblite calculator error: forced");
    }
  }
#endif

  tblite_set_calculator_accuracy(m_ctx, m_calc, m_config.accuracy);
  tblite_set_calculator_max_iter(m_ctx, m_calc, m_config.max_iterations);
  double etemp_hartree = m_config.electronic_temperature * KB_HARTREE;
  tblite_set_calculator_temperature(m_ctx, m_calc, etemp_hartree);
}

// Only GFN1 reports stress. The GFN2 energy of tblite 0.4 is not smooth
// under strain: a hard dispersion cutoff makes the central difference
// depend on the step. GFN2 and IPEA1 refuse the request instead of
// publishing a number that is only roughly the derivative of the energy.

// dE/d(strain) from central differences of the energy, in eV, in the Voigt
// order xx, yy, zz, yz, xz, xy.
//
// tblite 0.4 returns a virial, but for a periodic cell it disagrees with the
// derivative of its own energy: the H0 self-image pairs carry the sigma
// factor of an ordinary pair and the multipole Ewald sum has a wrong
// reciprocal-space term, both fixed upstream in later releases. The
// derivative of the energy is the quantity the stress is defined from, so
// it is taken from the energy, and only when stress is requested.
void TBLitePot::strainDerivative(const std::vector<double> &pos_bohr,
                                 const double box_bohr[9], const int *numbers,
                                 double strain[6]) const {
  constexpr double step = 5e-4;
  constexpr int rows[6] = {0, 1, 2, 1, 0, 0};
  constexpr int cols[6] = {0, 1, 2, 2, 2, 1};
  const std::size_t n = pos_bohr.size() / 3;
  std::vector<double> moved(pos_bohr.size());
  double cell[9];

  auto energyAt = [&](const double transform[9]) {
    for (std::size_t i = 0; i < n; ++i) {
      for (int c = 0; c < 3; ++c) {
        moved[3 * i + c] = pos_bohr[3 * i] * transform[c] +
                           pos_bohr[3 * i + 1] * transform[3 + c] +
                           pos_bohr[3 * i + 2] * transform[6 + c];
      }
    }
    for (int r = 0; r < 3; ++r) {
      for (int c = 0; c < 3; ++c) {
        cell[3 * r + c] = box_bohr[3 * r] * transform[c] +
                          box_bohr[3 * r + 1] * transform[3 + c] +
                          box_bohr[3 * r + 2] * transform[6 + c];
      }
    }
    // A calculator is set up for one lattice, so each strained cell gets
    // its own structure and calculator, as a new potential would.
    // The guards free those handles on the failure paths as well.
    struct ErrorGuard {
      tblite_error err;
      ErrorGuard() : err(tblite_new_error()) {}
      ~ErrorGuard() {
        if (err)
          tblite_delete_error(&err);
      }
      ErrorGuard(const ErrorGuard &) = delete;
      ErrorGuard &operator=(const ErrorGuard &) = delete;
    } error;
    struct MolGuard {
      tblite_structure mol = nullptr;
      MolGuard() = default;
      ~MolGuard() {
        if (mol)
          tblite_delete_structure(&mol);
      }
      MolGuard(const MolGuard &) = delete;
      MolGuard &operator=(const MolGuard &) = delete;
    } molecule;
    struct CalcGuard {
      tblite_calculator calc = nullptr;
      CalcGuard() = default;
      ~CalcGuard() {
        if (calc)
          tblite_delete_calculator(&calc);
      }
      CalcGuard(const CalcGuard &) = delete;
      CalcGuard &operator=(const CalcGuard &) = delete;
    } calculator;
    struct ResultGuard {
      tblite_result result = nullptr;
      ResultGuard() = default;
      ~ResultGuard() {
        if (result)
          tblite_delete_result(&result);
      }
      ResultGuard(const ResultGuard &) = delete;
      ResultGuard &operator=(const ResultGuard &) = delete;
    } held;
    double charge = m_config.charge;
    int uhf = m_config.uhf;
    molecule.mol =
        tblite_new_structure(error.err, static_cast<int>(n), numbers,
                             moved.data(), &charge, &uhf, cell, nullptr);
    const bool built =
        molecule.mol != nullptr && tblite_check_error(error.err) == 0;
    if (!built) {
      throw std::runtime_error("tblite strained structure failed");
    }
#ifdef RGPOT_TBLITE_TEST_HOOKS
    // A test sets this so the next strained structure fails after it
    // has been allocated. The guard above frees that structure.
    // The hooks are absent unless the tests are compiled in.
    if (const char *fail = std::getenv("RGPOT_TBLITE_FAIL_STRAINED")) {
      if (fail[0] != '\0') {
        throw std::runtime_error("tblite strained structure failed");
      }
    }
#endif
    calculator.calc = newGfnCalculator(m_ctx, molecule.mol, m_config.method);
    tblite_set_calculator_accuracy(m_ctx, calculator.calc, m_config.accuracy);
    tblite_set_calculator_max_iter(m_ctx, calculator.calc,
                                   m_config.max_iterations);
    tblite_set_calculator_temperature(
        m_ctx, calculator.calc, m_config.electronic_temperature * KB_HARTREE);
    held.result = tblite_new_result();
    tblite_get_singlepoint(m_ctx, molecule.mol, calculator.calc, held.result);
    const bool failed = tblite_check_context(m_ctx) != 0;
    std::string message;
    if (failed) {
      char text[512];
      tblite_get_context_error(m_ctx, text, nullptr);
      message = text;
      throw std::runtime_error("tblite stress SCF error: " + message);
    }
    double energy = 0.0;
    tblite_error read = tblite_new_error();
    tblite_get_result_energy(read, held.result, &energy);
    tblite_delete_error(&read);
    return energy;
  };

  for (int k = 0; k < 6; ++k) {
    double energies[2] = {0.0, 0.0};
    for (int side = 0; side < 2; ++side) {
      const double delta = side == 0 ? -step : step;
      double transform[9] = {1, 0, 0, 0, 1, 0, 0, 0, 1};
      const int a = rows[k];
      const int b = cols[k];
      if (a == b) {
        transform[3 * a + b] += delta;
      } else {
        transform[3 * a + b] += 0.5 * delta;
        transform[3 * b + a] += 0.5 * delta;
      }
      energies[side] = energyAt(transform);
    }
    strain[k] = (energies[1] - energies[0]) / (2.0 * step) * HARTREE_TO_EV;
  }
}

void TBLitePot::forceImpl(const ForceInput &in, ForceOut *out) const {
  if (in.compute_stress && !caps().stress) {
    // Before the refusal, so a reused tensor cannot survive it.
    clearStress(out);
    throw std::invalid_argument(
        "TBLitePot computes stress for GFN1 only: the GFN2 and IPEA1 "
        "energies of tblite are not smooth under strain");
  }
  // tblite divides by the volume of any lattice it gets and ends the process
  // for a flat one. A null or all-zero box evaluates an isolated molecule.
  bool periodic = false;
  if (in.box != nullptr) {
    for (int i = 0; i < 9; ++i) {
      if (!std::isfinite(in.box[i])) {
        clearStress(out);
        throw std::invalid_argument("TBLitePot: the cell must be finite");
      }
      periodic = periodic || in.box[i] != 0.0;
    }
  }
  if (periodic && !(cellVolume(in.box) > 0.0)) {
    clearStress(out);
    throw std::invalid_argument(
        "TBLitePot: the cell is singular; pass an all-zero box for a molecule");
  }
  nlist::requireSeparateAtoms(
      in.pos, in.nAtoms, periodic ? in.box : nullptr,
      "TBLitePot: the force is undefined for coincident atoms");
  int intN = static_cast<int>(in.nAtoms);
  const size_t n3 = 3 * in.nAtoms;

  // Reuse preallocated buffer
  m_pos_bohr.resize(n3);
  for (size_t i = 0; i < n3; ++i) {
    m_pos_bohr[i] = in.pos[i] * ANGSTROM_TO_BOHR;
  }

  double box_bohr[9] = {};
  if (periodic) {
    for (int i = 0; i < 9; ++i) {
      box_bohr[i] = in.box[i] * ANGSTROM_TO_BOHR;
    }
  }
  const double *lattice = periodic ? box_bohr : nullptr;

  // tblite_update_structure_geometry keeps the elements and reads as many
  // positions as the structure has atoms, whatever the caller passes. It also
  // keeps whether the structure is periodic.
  if (m_initialized &&
      (periodic != m_periodic ||
       !std::equal(in.atmnrs, in.atmnrs + in.nAtoms, m_numbers.begin(),
                   m_numbers.end()))) {
    dropCalculator();
    // The result holds the wavefunction of the other system.
    tblite_delete_result(&m_res);
    m_res = tblite_new_result();
  }

  if (!m_initialized) {
    tblite_error err = tblite_new_error();
    double charge = m_config.charge;
    int uhf = m_config.uhf;
    m_mol = tblite_new_structure(err, intN, in.atmnrs, m_pos_bohr.data(),
                                 &charge, &uhf, lattice, nullptr);
    if (m_mol == nullptr || tblite_check_error(err) != 0) {
      char err_msg[512];
      tblite_get_error(err, err_msg, nullptr);
      tblite_delete_error(&err);
      if (m_mol)
        tblite_delete_structure(&m_mol);
      // The structure-failure test stamps a sentinel and requires the
      // caller's ForceOut, including that stress, to stay untouched.
      throw std::runtime_error(std::string("tblite structure error: ") +
                               err_msg);
    }
    tblite_delete_error(&err);
    try {
      createCalculator();
    } catch (...) {
      dropCalculator();
      // createCalculator throws before it can see ForceOut.
      clearStress(out);
      throw;
    }
    m_numbers.assign(in.atmnrs, in.atmnrs + in.nAtoms);
    m_periodic = periodic;
    m_initialized = true;
  } else {
    tblite_error err = tblite_new_error();
    tblite_update_structure_geometry(err, m_mol, m_pos_bohr.data(), lattice);
    const bool reported = tblite_check_error(err) != 0;
    bool failed = reported;
#ifdef RGPOT_TBLITE_TEST_HOOKS
    // Join the real failure. The hook does not clear the tensor itself.
    if (const char *fail = std::getenv("RGPOT_TBLITE_FAIL_UPDATE")) {
      if (fail[0] != '\0') {
        failed = true;
      }
    }
#endif
    if (failed) {
      std::string detail = "forced";
      if (reported) {
        char err_msg[512];
        tblite_get_error(err, err_msg, nullptr);
        detail = err_msg;
      }
      tblite_delete_error(&err);
      clearStress(out);
      throw std::runtime_error("tblite update error: " + detail);
    }
    tblite_delete_error(&err);
  }

  tblite_get_singlepoint(m_ctx, m_mol, m_calc, m_res);

  const bool reported = tblite_check_context(m_ctx) != 0;
  bool failed = reported;
#ifdef RGPOT_TBLITE_TEST_HOOKS
  // Join the real failure. The hook does not clear the tensor itself.
  if (const char *fail = std::getenv("RGPOT_TBLITE_FAIL_SCF")) {
    if (fail[0] != '\0') {
      failed = true;
    }
  }
#endif
  if (failed) {
    std::string detail = "forced";
    if (reported) {
      char err_msg[512];
      tblite_get_context_error(m_ctx, err_msg, nullptr);
      detail = err_msg;
    }
    // The result keeps the wavefunction of the failed SCF, and tblite
    // would start the next one from it.
    tblite_delete_result(&m_res);
    m_res = tblite_new_result();
    clearStress(out);
    throw std::runtime_error("tblite SCF error: " + detail);
  }

  struct TbliteErrorGuard {
    tblite_error err;
    TbliteErrorGuard() : err(tblite_new_error()) {}
    ~TbliteErrorGuard() { tblite_delete_error(&err); }
    TbliteErrorGuard(const TbliteErrorGuard &) = delete;
    TbliteErrorGuard &operator=(const TbliteErrorGuard &) = delete;
  } guard;

  double energy_hartree = 0.0;
  tblite_get_result_energy(guard.err, m_res, &energy_hartree);
  std::vector<double> gradient(n3);
  tblite_get_result_gradient(guard.err, m_res, gradient.data());

  // Strain samples can throw. Publish only after they return, so a
  // failure leaves the caller's ForceOut as it was.
  double strain[6] = {};
  if (in.compute_stress && periodic) {
    strainDerivative(m_pos_bohr, box_bohr, in.atmnrs, strain);
  }

  out->energy = energy_hartree * HARTREE_TO_EV;
  for (size_t i = 0; i < n3; ++i) {
    out->F[i] = gradient[i] * NEG_GRAD_TO_FORCE;
  }
  out->variance = 0.0;
  if (in.compute_stress) {
    StressAccumulator stress(in, out);
    for (int k = 0; k < 6; ++k) {
      stress.data()[k] = strain[k];
    }
    stress.publish(in.box);
  } else {
    clearStress(out);
  }
}

} // namespace rgpot
