#include "rgpot/Water/WaterPots.hpp"
#include "rgpot/elements.hpp"
#include "rgpot/nlist/Coincident.hpp"
#include "rgpot/stress.hpp"

#include "rgpot/Water/spce_ccl.hpp"
#include "rgpot/Water/tip4p_ccl.hpp"
#include "rgpot/Water/zhu_philpott.hpp"

#include <algorithm>
#include <mutex>
#include <stdexcept>
#include <string>

namespace rgpot {
namespace {

constexpr uint64_t kKernelVersion = 3;

uint64_t hashWater(uint64_t kind, const WaterConfig &config) {
  Fnv1a fp;
  fp.u64(kKernelVersion);
  fp.u64(kind);
  fp.f64(config.cutoff);
  fp.f64(config.switching_width);
  return fp.h;
}

void prepare(const ForceInput &in, ForceOut *out) {
  const auto n = static_cast<long>(in.nAtoms);
  for (long k = 0; k < 3 * n; ++k) {
    out->F[k] = 0.0;
  }
  out->energy = 0.0;
  out->variance = 0.0;
  clearStress(out);
}

/// The order of the molecular kernels: both hydrogens of each molecule in
/// turn, then the oxygens.
void requireWater(const char *pot, const ForceInput &in,
                  std::size_t molecules) {
  constexpr const char *order =
      "the order is the hydrogens in pairs, then the oxygens";
  elements::require(pot, in.atmnrs, 0, 2 * molecules, 1, order);
  elements::require(pot, in.atmnrs, 2 * molecules, 3 * molecules, 8, order);
}

void requireSeparate(const char *pot, const ForceInput &in) {
  const std::string what =
      std::string(pot) + ": the force is undefined for coincident atoms";
  nlist::requireSeparateAtoms(in.pos, in.nAtoms, in.box, what.c_str());
}

forcefields::Cell cellOf(const ForceInput &in) {
  forcefields::Cell cell;
  std::copy_n(in.box, cell.size(), cell.begin());
  return cell;
}

} // namespace

struct TIP4PPot::Impl {
  mutable std::mutex mtx;
  explicit Impl(const WaterConfig &config)
      : kernel(config.cutoff, config.switching_width) {}
  forcefields::Tip4p kernel;
};

struct SPCEPot::Impl {
  mutable std::mutex mtx;
  explicit Impl(const WaterConfig &config)
      : kernel(config.cutoff, config.switching_width) {}
  forcefields::SpceCcl kernel;
};

struct TIP4PPtPot::Impl {
  mutable std::mutex mtx;
  explicit Impl(const WaterConfig &config)
      : kernel(config.cutoff, config.switching_width) {}
  forcefields::ZhuPhilpott<> kernel;
};

TIP4PPot::TIP4PPot() : TIP4PPot(WaterConfig{}) {}

TIP4PPot::TIP4PPot(const WaterConfig &config)
    : Potential(PotType::TIP4P), m_config(config),
      m_paramsKey(hashWater(1, config)), m_impl(new Impl(config)) {}

TIP4PPot::~TIP4PPot() = default;

void TIP4PPot::forceImpl(const ForceInput &in, ForceOut *out) const {
  const int n = static_cast<int>(in.nAtoms);
  prepare(in, out);
  if (n == 0) {
    return;
  }
  if (n % 3 != 0) {
    throw std::invalid_argument(
        "TIP4PPot expects atoms ordered as hydrogen pairs then oxygens");
  }
  requireWater("TIP4PPot", in, in.nAtoms / 3);
  requireSeparate("TIP4PPot", in);
  double energy = 0.0;
  {
    std::lock_guard<std::mutex> lock(m_impl->mtx);
    m_impl->kernel.computeHH_O_(n, in.pos, out->F, energy, cellOf(in));
  }
  out->energy = energy;
}

SPCEPot::SPCEPot() : SPCEPot(WaterConfig{}) {}

SPCEPot::SPCEPot(const WaterConfig &config)
    : Potential(PotType::SPCE), m_config(config),
      m_paramsKey(hashWater(2, config)), m_impl(new Impl(config)) {}

SPCEPot::~SPCEPot() = default;

void SPCEPot::forceImpl(const ForceInput &in, ForceOut *out) const {
  const int n = static_cast<int>(in.nAtoms);
  prepare(in, out);
  if (n == 0) {
    return;
  }
  if (n % 3 != 0) {
    throw std::invalid_argument(
        "SPCEPot expects atoms ordered as hydrogen pairs then oxygens");
  }
  requireWater("SPCEPot", in, in.nAtoms / 3);
  requireSeparate("SPCEPot", in);
  double energy = 0.0;
  {
    std::lock_guard<std::mutex> lock(m_impl->mtx);
    m_impl->kernel.computeHH_O_(n, in.pos, out->F, energy, cellOf(in));
  }
  out->energy = energy;
}

TIP4PPtPot::TIP4PPtPot() : TIP4PPtPot(WaterConfig{}) {}

TIP4PPtPot::TIP4PPtPot(const WaterConfig &config)
    : Potential(PotType::TIP4PPt), m_config(config),
      m_paramsKey(hashWater(3, config)), m_impl(new Impl(config)) {}

TIP4PPtPot::~TIP4PPtPot() = default;

void TIP4PPtPot::forceImpl(const ForceInput &in, ForceOut *out) const {
  const int n = static_cast<int>(in.nAtoms);
  prepare(in, out);
  if (n == 0) {
    return;
  }
  if (in.atmnrs == nullptr) {
    throw std::invalid_argument("TIP4PPtPot requires atomic numbers");
  }
  int hydrogens = 0;
  while (hydrogens < n && in.atmnrs[hydrogens] == 1) {
    ++hydrogens;
  }
  if (hydrogens % 2 != 0) {
    throw std::invalid_argument(
        "TIP4PPtPot expects hydrogens in pairs at the front");
  }
  const int nWater = hydrogens / 2;
  const int nPt = n - (hydrogens * 3) / 2;
  if (nPt < 0) {
    throw std::invalid_argument(
        "TIP4PPtPot atom count does not match the water and platinum split");
  }
  requireWater("TIP4PPtPot", in, static_cast<std::size_t>(nWater));
  elements::require(
      "TIP4PPtPot", in.atmnrs, in.nAtoms - static_cast<std::size_t>(nPt),
      in.nAtoms, 78,
      "platinum follows the water, and the metal has no other parameters");
  requireSeparate("TIP4PPtPot", in);
  double energy = 0.0;
  {
    std::lock_guard<std::mutex> lock(m_impl->mtx);
    m_impl->kernel.computeHH_O_Pt_(nWater, nPt, in.pos, out->F, energy,
                                   cellOf(in));
  }
  out->energy = energy;
}

} // namespace rgpot
