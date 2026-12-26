#include "rgpot/EMT/EMTPot.hpp"

#include "Atoms.h"
#include "EMT.h"
#include "EMTRasmussenParameterProvider.h"
#include "Exception.h"
#include "SuperCell.h"
#include "Vec.h"
#include "rgpot/nlist/ClosedInput.hpp"
#include "rgpot/nlist/Coincident.hpp"
#include "rgpot/nlist/ReducedCell.hpp"
#include "rgpot/stress.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstring>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

namespace rgpot {

namespace {

// The object EMTPot caches. No extra fields, so its address is the EMT
// subobject. copyUnnormalizedStress undoes the atomic-volume scaling in
// EMT::GetStresses and returns the summands of unnormalizedstress.
class EmtAtoms final : public EMT {
public:
  using EMT::EMT;

  void copyUnnormalizedStress(double *dest) const {
    // EMT::stress holds the unnormalized per-atom virial summands;
    // EMT::GetStresses writes volume-normalized stress into EMT::fullstress.
    for (int i = 0; i < nAtoms; ++i) {
      const double *src = stress.data() + static_cast<std::size_t>(6 * i);
      double *out = dest + static_cast<std::size_t>(6 * i);
      for (int component = 0; component < 6; ++component) {
        out[component] = src[component];
      }
    }
  }
};

// Released in reverse order of these members: the calculator first, the
// provider it may borrow last. Addressed by EMTPot::m_cell so the class
// keeps its installed members.
struct Kernel {
  std::array<double, 9> box{};
  std::unique_ptr<EMTRasmussenParameterProvider> provider;
  std::unique_ptr<Atoms> atoms;
  std::unique_ptr<SuperCell> cell;
  std::unique_ptr<EmtAtoms> emt;
};

// No less than the reach of Asap's neighbour list, in Angstrom. That list
// goes 1.1 times past a cutoff set by the largest atom present, and the
// largest of the two parameter tables gives 6.9.
constexpr double kLongestRange = 7.0;

[[noreturn]] void refuse(const std::string &what) {
  throw std::invalid_argument("EMTPot: " + what);
}

// Asap divides by the cell determinant and bins atoms by scaled
// coordinates, so a cell it cannot invert aborts inside CellList.
void checkBox(const double *box) {
  for (int k = 0; k < 9; ++k) {
    if (!std::isfinite(box[k])) {
      refuse("the cell must be finite");
    }
  }
  const Vec a(box[0], box[1], box[2]);
  const Vec b(box[3], box[4], box[5]);
  const Vec c(box[6], box[7], box[8]);
  const double volume = std::fabs(Cross(a, b) * c);
  const double scale = std::sqrt(Length2(a) * Length2(b) * Length2(c));
  if (!(volume > 1e-12 * scale)) {
    refuse("the cell must be nonsingular");
  }
}

void checkPositions(const double *pos, long n) {
  for (long k = 0; k < 3 * n; ++k) {
    if (!std::isfinite(pos[k])) {
      refuse("the positions must be finite");
    }
  }
}

} // namespace

EMTPot::EMTPot(const EMTConfig &config)
    : Potential(PotType::EMT), m_config(config) {
  Fnv1a fp;
  fp.u64(1);
  fp.u64(config.rasmussen ? 1 : 0);
  m_paramsKey = fp.h;
}

void EMTPot::reset() const {
  delete static_cast<Kernel *>(m_cell);
  m_cell = nullptr;
  m_atoms = nullptr;
  m_provider = nullptr;
  m_emt = nullptr;
  m_nAtoms = 0;
  m_numbers.clear();
}

EMTPot::~EMTPot() { reset(); }

void EMTPot::forceImpl(const ForceInput &in, ForceOut *out) const {
  evaluate(in, out, nullptr);
}

void EMTPot::forcePerAtom(const ForceInput &in, ForceOut *out,
                          const PerAtomOut &atoms) const {
  guardForceCall(in, out, kernelNeedsCell(*this));
  evaluate(in, out, &atoms);
}

void EMTPot::evaluate(const ForceInput &given, ForceOut *out,
                      const PerAtomOut *atoms) const {
  const nlist::ClosedInput closed(given, kLongestRange);
  const ForceInput &in = closed.get();
  StressAccumulator stress(in, out);
  const long n = static_cast<long>(in.nAtoms);
  out->variance = 0.0;
  if (n == 0) {
    throw std::invalid_argument("invalid parameter: nAtoms must be positive");
  }
  checkBox(in.box);
  checkPositions(in.pos, n);
  nlist::requireSeparateAtoms(in.pos, in.nAtoms, in.box,
                              "EMTPot: the force is undefined for coincident atoms");
  std::vector<double> pos(in.pos, in.pos + 3 * n);
  // Asap needs every face spacing to be twice its range. It gets the vectors
  // that make the spacings widest, so only the lattice decides that and not
  // the slant it is written with. What is read back is Cartesian.
  const nlist::ReducedCell reduced =
      nlist::reduceCell(in.box, {true, true, true});
  if (reduced.refused) {
    refuse(nlist::kRefusedCell);
  }
  const std::array<double, 9> &cell = reduced.box;
  Vec basis[3] = {
      Vec(cell[0], cell[1], cell[2]),
      Vec(cell[3], cell[4], cell[5]),
      Vec(cell[6], cell[7], cell[8]),
  };
  try {
    // Asap's neighbour list does not notice a new cell, so the cached
    // objects serve one cell and one species list only.
    auto *kernel = static_cast<Kernel *>(m_cell);
    if (kernel == nullptr ||
        !std::equal(in.box, in.box + 9, kernel->box.begin()) || m_nAtoms != n ||
        !std::equal(in.atmnrs, in.atmnrs + n, m_numbers.begin(),
                    m_numbers.end())) {
      bool periodic[3] = {true, true, true};
      auto next = std::make_unique<Kernel>();
      std::vector<int> numbers(in.atmnrs, in.atmnrs + n);
      std::copy(in.box, in.box + 9, next->box.begin());
      next->cell = std::make_unique<SuperCell>(basis, periodic);
      next->atoms =
          std::make_unique<Atoms>(reinterpret_cast<Vec *>(pos.data()),
                                  static_cast<int>(n), next->cell.get());
      next->atoms->SetAtomicNumbers(numbers.data());
      if (m_config.rasmussen) {
        next->provider = std::make_unique<EMTRasmussenParameterProvider>();
        next->emt = std::make_unique<EmtAtoms>(next->provider.get());
      } else {
        next->emt = std::make_unique<EmtAtoms>(nullptr);
      }
      next->atoms->SetCalculator(next->emt.get());
      Kernel *raw = next.release();
      reset();
      m_cell = raw;
      m_atoms = raw->atoms.get();
      m_provider = raw->provider.get();
      m_emt = raw->emt.get();
      m_nAtoms = n;
      m_numbers = std::move(numbers);
    }
    auto *frame = static_cast<Atoms *>(m_atoms);
    auto *emt = static_cast<EmtAtoms *>(m_emt);
    frame->SetCartesianPositions(reinterpret_cast<Vec *>(pos.data()));
    frame->SetUnitCell(basis, true);
    const double energy = emt->GetPotentialEnergy();
    const Vec *forces = emt->GetCartesianForces();
    if (!std::isfinite(energy)) {
      throw std::domain_error("EMTPot: the energy is not finite");
    }
    for (long k = 0; k < n; ++k) {
      for (int d = 0; d < 3; ++d) {
        if (!std::isfinite(forces[k][d])) {
          throw std::domain_error("EMTPot: a force is not finite");
        }
      }
    }
    double native[6]{};
    if (stress.enabled()) {
      // The cached calculator, not a fresh one, so the strain matches the
      // cell and species its neighbour list was built for.
      emt->GetStress(native);
      for (const double component : native) {
        if (!std::isfinite(component)) {
          throw std::domain_error("EMTPot: the stress is not finite");
        }
      }
    }
    std::vector<double> atomEnergy;
    std::vector<double> atomVirial;
    if (atoms != nullptr && atoms->energy != nullptr) {
      const double *src = emt->GetPotentialEnergies();
      atomEnergy.assign(src, src + n);
      for (const double value : atomEnergy) {
        if (!std::isfinite(value)) {
          throw std::domain_error("EMTPot: an atom energy is not finite");
        }
      }
    }
    if (atoms != nullptr && atoms->virial != nullptr) {
      if (!stress.enabled()) {
        emt->GetStresses(nullptr);
      }
      atomVirial.resize(static_cast<std::size_t>(6 * n));
      emt->copyUnnormalizedStress(atomVirial.data());
      for (double &value : atomVirial) {
        value = -value;
        if (!std::isfinite(value)) {
          throw std::domain_error("EMTPot: an atom virial is not finite");
        }
      }
    }
    out->energy = energy;
    std::memcpy(out->F, forces, static_cast<size_t>(n) * sizeof(Vec));
    if (!atomEnergy.empty()) {
      std::copy(atomEnergy.begin(), atomEnergy.end(), atoms->energy);
    }
    if (!atomVirial.empty()) {
      std::copy(atomVirial.begin(), atomVirial.end(), atoms->virial);
    }
    if (stress.enabled()) {
      double *strain = stress.data();
      const double volume = cellVolume(in.box);
      for (int k = 0; k < 6; ++k) {
        // ASAP has already divided dE/d epsilon by the cell volume. Convert
        // it back to the common accumulator before publishing.
        strain[k] = native[k] * volume;
      }
      stress.publish(in.box);
    }
  } catch (const Exception &error) {
    reset();
    refuse(error.GetMessage());
  } catch (const std::domain_error &) {
    throw;
  } catch (...) {
    reset();
    throw;
  }
}

} // namespace rgpot
