#include "rgpot/EAM/EAMPot.hpp"

#include "EAM.h"
#include "rgpot/nlist/ClosedInput.hpp"
#include "rgpot/stress.hpp"

namespace rgpot {

static_assert(EAMPot::kTeamMinAtoms == EAM::kTeamMinAtoms);
static_assert(EAMPot::kTeamFrom.two == EAM::kTeamFrom.two &&
              EAMPot::kTeamFrom.three == EAM::kTeamFrom.three &&
              EAMPot::kTeamFrom.more == EAM::kTeamFrom.more);

struct EAMPot::Impl {
  EAM kernel;
};

EAMPot::EAMPot() : EAMPot(EAMCellConfig{}) {}

EAMPot::EAMPot(const EAMCellConfig &)
    : Potential(PotType::EAMCell), m_impl(new Impl) {
  Fnv1a fp;
  fp.u64(2);
  m_paramsKey = fp.h;
}

EAMPot::~EAMPot() { delete m_impl; }

std::uint64_t EAMPot::listBuilds() const noexcept {
  return m_impl->kernel.listBuilds();
}

std::size_t EAMPot::neighborSlots() const noexcept {
  return m_impl->kernel.neighborSlots();
}

bool EAMPot::listReused() const noexcept { return m_impl->kernel.listReused(); }

std::size_t EAMPot::streamPartners() const noexcept {
  return m_impl->kernel.streamPartners();
}

int EAMPot::threadsUsed() const noexcept {
  return m_impl->kernel.threadsUsed();
}

void EAMPot::setNeighbourMode(nlist::Mode mode) noexcept {
  m_impl->kernel.setNeighbourMode(mode);
}

void EAMPot::forceImpl(const ForceInput &given, ForceOut *out) const {
  const nlist::ClosedInput closed(given, EAM::widestCutoff());
  const ForceInput &in = closed.get();
  StressAccumulator stress(in, out);
  double energy = 0.0;
  double variance = 0.0;
  m_impl->kernel.force(static_cast<long>(in.nAtoms), in.pos, in.atmnrs, out->F,
                       &energy, &variance, in.box, stress.data());
  out->energy = energy;
  out->variance = variance;
  stress.publish(in.box);
}

} // namespace rgpot
