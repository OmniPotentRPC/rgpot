// MIT License
// Copyright 2023--present rgpot developers

/**
 * @brief Implementation of the standalone Cap'n Proto potential server.
 *
 * This file implements a basic RPC server which exposes toy potentials over a
 * network interface. A potential that may have several instances in one
 * process computes several calls at once (CallsAtOnce.hpp). Every other one is
 * served on the thread of @c main, one call at a time.
 */

#include <algorithm>
#include <charconv>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <functional>
#include <optional>
#include <sstream>
#include <thread>
#include <vector>

#include <capnp/message.h>
#include <capnp/rpc-twoparty.h>
#include <kj/async-io.h>
#include <kj/debug.h>

#ifdef RGPOT_POTSERV_MPI
#include "tools/MpiPefSession.hpp"
#endif

namespace rgpot::tools {
class MpiPefSession;
}

#ifdef RGPOT_HAS_FORTRAN_POTS
#include "rgpot/fortran/FortranPots.hpp"
#endif // RGPOT_HAS_FORTRAN_POTS

#ifdef RGPOT_HAS_XTB
#include "rgpot/XTBPot/XTBPot.hpp"
#endif // RGPOT_HAS_XTB

#ifdef RGPOT_HAS_TBLITE
#include "rgpot/TBLitePot/TBLitePot.hpp"
#endif // RGPOT_HAS_TBLITE

#ifdef RGPOT_HAS_DFTD3
#include "rgpot/D3Pot/D3Pot.hpp"
#endif // RGPOT_HAS_DFTD3

#ifdef RGPOT_HAS_DFTD4
#include "rgpot/D4Pot/D4Pot.hpp"
#include "rgpot/rpc/D4Configure.hpp"
#endif // RGPOT_HAS_DFTD4

#ifdef RGPOT_HAS_METATOMIC
#include "rgpot/MetatomicPot/MetatomicPot.hpp"
#endif // RGPOT_HAS_METATOMIC

#ifdef RGPOT_HAS_UMA
#include "rgpot/UmaPot/UmaPot.hpp"
#endif
#ifdef RGPOT_HAS_SKALA
#include "rgpot/SkalaPot/SkalaPot.hpp"
#endif // RGPOT_HAS_UMA

#ifdef RGPOT_HAS_CP2K
#include "rgpot/CP2KPot/CP2KPot.hpp"
#endif
#include "rgpot/CPMDPot/CPMDPot.hpp"
#include "rgpot/GPRPot/GPRPot.hpp"
#include "rgpot/LennardJones/LJClusterPot.hpp"
#include "rgpot/LennardJones/LJPot.hpp"
#include "rgpot/Models/ModelPots.hpp"
#include "rgpot/Morse/MorsePot.hpp"
#include "rgpot/NWChemPot/NWChemPot.hpp"
#include "rgpot/Potential.hpp"
#ifdef RGPOT_HAS_QMC
#include "rgpot/QMCPot/QMCPot.hpp"
#include "rgpot/rpc/QmcpackConfigure.hpp"
#endif
#include "rgpot/Buckingham/BuckinghamPot.hpp"
#include "rgpot/QSC/QSCPot.hpp"
#include "rgpot/StillingerWeber/SWSi.hpp"
#include "rgpot/ZBL/ZBLPot.hpp"
#ifdef RGPOT_HAS_CBE
#include "rgpot/CBEPot/CBEPot.hpp"
#endif
#include "rgpot/abi/Handshake.hpp"
#include "rgpot/detail/EngineNote.hpp"
#ifdef RGPOT_HAS_IPI
#include "rgpot/IPIPot/IPIPot.hpp"
#endif
#include "rgpot/rpc/CallsAtOnce.hpp"
#include "rgpot/rpc/CompositeConfigure.hpp"
#include "rgpot/rpc/GprConfigure.hpp"
#include "rgpot/rpc/LJConfigure.hpp"
#include "rgpot/rpc/MorseConfigure.hpp"
#include "rgpot/rpc/MullerBrownConfigure.hpp"
#include "rgpot/rpc/OpenAxisPolicy.hpp"
#include "rgpot/rpc/PotentialConfigArm.hpp"
#include "rgpot/types/AtomMatrix.hpp"
#include "rgpot/types/adapters/capnp/capnp_adapter.hpp"
#include "rgpot/units.hpp"

#ifdef RGPOT_HAS_CP2K
#define RGPOT_OWN_ARM_CP2K "CP2K, "
#else
#define RGPOT_OWN_ARM_CP2K ""
#endif
#ifdef RGPOT_HAS_QMC
#define RGPOT_OWN_ARM_QMC "QMCPACK, "
#else
#define RGPOT_OWN_ARM_QMC ""
#endif
#ifdef RGPOT_HAS_DFTD4
#define RGPOT_OWN_ARM_TAIL "D2, D2Cpmd and D4"
#else
#define RGPOT_OWN_ARM_TAIL "D2 and D2Cpmd"
#endif
constexpr const char *kOwnArmBackends =
    "NWChem, CPMD, " RGPOT_OWN_ARM_CP2K "LJ, LJCluster, Morse, Composite, "
    "MullerBrown, " RGPOT_OWN_ARM_QMC "GPR, " RGPOT_OWN_ARM_TAIL;
#undef RGPOT_OWN_ARM_CP2K
#undef RGPOT_OWN_ARM_QMC
#undef RGPOT_OWN_ARM_TAIL
#ifdef RGPOT_POTSERV_MPI
#ifdef RGPOT_HAS_CP2K
constexpr const char *kCollectiveBackends = "NWChem, CPMD or CP2K";
#else
constexpr const char *kCollectiveBackends = "NWChem or CPMD";
#endif
#endif

/**
 * @class GenericPotImpl
 * @brief Server implementation for the Potential RPC interface.
 *
 * This class wraps a polymorphic @c PotentialBase instance and dispatches
 * RPC calculate requests to the underlying physics engine.
 */
class GenericPotImpl final : public Potential::Server {
private:
  std::unique_ptr<rgpot::PotentialBase>
      m_potential; //!< The polymorphic potential engine.
  /// Optional typed handle when backend is NWChem (for configure()).
  rgpot::NWChemPot *m_nwchem = nullptr;
  /// Optional typed handle when backend is CPMD (for configure()).
  rgpot::CPMDPot *m_cpmd = nullptr;
  /// Set when the backend is LJPot; configure() replaces the pot it names.
  rgpot::LJPot *m_lj = nullptr;
  /// Set when the backend is LJClusterPot; configure() replaces the pot it
  /// names.
  rgpot::LJClusterPot *m_ljcluster = nullptr;
  /// Set when the backend is Morse; configure() replaces the pot it names.
  rgpot::MorsePot *m_morse = nullptr;
  /// Set when the backend is Composite; configure() replaces the sum.
  rgpot::SumPot *m_sum = nullptr;
  /// Set when the backend is D2; configure() replaces the pot.
  rgpot::D2Pot *m_d2 = nullptr;
  /// Set when the backend is D2Cpmd; configure() replaces the pot.
  rgpot::D2CpmdPot *m_d2cpmd = nullptr;
  /// Set when the backend is Muller-Brown; configure() replaces the surface.
  rgpot::MullerBrownPot *m_muller_brown = nullptr;
  /// Set when the backend is GPR; configure() replaces the model, and
  /// calculate reports the standard deviation of the energy.
  rgpot::GPRPot *m_gpr = nullptr;
#ifdef RGPOT_HAS_DFTD4
  /// Set when the backend is D4; configure() replaces the pot.
  rgpot::D4Pot *m_d4 = nullptr;
#endif
#ifdef RGPOT_HAS_IPI
  /// Set when the backend is the i-PI socket server. calculate copies the
  /// Cauchy stress stashed by the last force call.
  rgpot::IPIPot *m_ipi = nullptr;
#endif
#ifdef RGPOT_HAS_CP2K
  /// Optional typed handle when backend is CP2K (for configure()).
  rgpot::CP2KPot *m_cp2k = nullptr;
#endif
#ifdef RGPOT_HAS_QMC
  /// Set when the backend is QMCPACK; configure() replaces the pot, and
  /// calculate reports the standard error and returns no forces.
  rgpot::QMCPot *m_qmc = nullptr;
#endif
  rgpot::tools::MpiPefSession *m_pef = nullptr;

public:
  /**
   * @brief Constructor for GenericPotImpl.
   * @param pot Ownership of a PotentialBase derived object.
   */
  GenericPotImpl(std::unique_ptr<rgpot::PotentialBase> pot)
      : m_potential(std::move(pot)),
        m_lj(dynamic_cast<rgpot::LJPot *>(m_potential.get())),
        m_ljcluster(dynamic_cast<rgpot::LJClusterPot *>(m_potential.get())),
        m_morse(dynamic_cast<rgpot::MorsePot *>(m_potential.get())),
        m_sum(dynamic_cast<rgpot::SumPot *>(m_potential.get())),
        m_d2(dynamic_cast<rgpot::D2Pot *>(m_potential.get())),
        m_d2cpmd(dynamic_cast<rgpot::D2CpmdPot *>(m_potential.get())),
        m_muller_brown(
            dynamic_cast<rgpot::MullerBrownPot *>(m_potential.get())),
        m_gpr(dynamic_cast<rgpot::GPRPot *>(m_potential.get()))
#ifdef RGPOT_HAS_DFTD4
        ,
        m_d4(dynamic_cast<rgpot::D4Pot *>(m_potential.get()))
#endif
#ifdef RGPOT_HAS_IPI
        ,
        m_ipi(dynamic_cast<rgpot::IPIPot *>(m_potential.get()))
#endif
#ifdef RGPOT_HAS_QMC
        ,
        m_qmc(dynamic_cast<rgpot::QMCPot *>(m_potential.get()))
#endif
  {
  }

  /**
   * @brief Constructor retaining an NWChemPot pointer for configure().
   * Members initialize in declaration order (m_potential then m_nwchem).
   */
  GenericPotImpl(std::unique_ptr<rgpot::NWChemPot> pot,
                 rgpot::tools::MpiPefSession *pef = nullptr)
      : m_potential(std::move(pot)),
        m_nwchem(static_cast<rgpot::NWChemPot *>(m_potential.get())), m_pef(pef) {}

  GenericPotImpl(std::unique_ptr<rgpot::CPMDPot> pot,
                 rgpot::tools::MpiPefSession *pef = nullptr)
      : m_potential(std::move(pot)),
        m_cpmd(static_cast<rgpot::CPMDPot *>(m_potential.get())), m_pef(pef) {}

#ifdef RGPOT_HAS_CP2K
  GenericPotImpl(std::unique_ptr<rgpot::CP2KPot> pot,
                 rgpot::tools::MpiPefSession *pef = nullptr)
      : m_potential(std::move(pot)),
        m_cp2k(static_cast<rgpot::CP2KPot *>(m_potential.get())), m_pef(pef) {}
#endif

private:
  /// A potential whose caps() advertise stress computes it on request, and
  /// the i-PI driver returns the virial with every force reply. Any other
  /// backend answers force-only and refuses a stress request.
  bool servesStress() const {
#ifdef RGPOT_HAS_IPI
    if (m_ipi != nullptr) {
      return true;
    }
#endif
    return m_potential->caps().stress;
  }

  /// The arm of a PotentialConfig that configure() applies to this backend.
  std::optional<::PotentialConfig::Which> ownArm() const {
    if (m_nwchem)
      return ::PotentialConfig::NWCHEM;
    if (m_cpmd)
      return ::PotentialConfig::CPMD;
#ifdef RGPOT_HAS_CP2K
    if (m_cp2k)
      return ::PotentialConfig::CP2K;
#endif
    if (m_lj || m_ljcluster)
      return ::PotentialConfig::LJ;
    if (m_morse)
      return ::PotentialConfig::MORSE;
    if (m_sum)
      return ::PotentialConfig::COMPOSITE;
    if (m_d2)
      return ::PotentialConfig::D2;
    if (m_d2cpmd)
      return ::PotentialConfig::D2CPMD;
#ifdef RGPOT_HAS_DFTD4
    if (m_d4)
      return ::PotentialConfig::D4;
#endif
    if (m_muller_brown)
      return ::PotentialConfig::MULLER_BROWN;
    if (m_gpr)
      return ::PotentialConfig::GPR;
#ifdef RGPOT_HAS_QMC
    if (m_qmc)
      return ::PotentialConfig::QMCPACK;
#endif
    return std::nullopt;
  }

  /// A stochastic backend returns an energy with a standard error and no
  /// forces.
  bool energyOnly() const {
#ifdef RGPOT_HAS_QMC
    return m_qmc != nullptr;
#else
    return false;
#endif
  }

  /// The lists of a request, each fetched once.
  ///
  /// Every call of a list getter counts the whole list against the traversal
  /// limit of the message, which is also the largest message this server
  /// accepts. Reading each list from one getter call keeps the count at the
  /// size of the message, so a request that gets in can be read to the end.
  struct SentSystem {
    std::size_t atoms;
    capnp::List<double>::Reader positions;
    capnp::List<int32_t>::Reader numbers;
    capnp::List<double>::Reader box;
  };

  /// The lists of a request, which have the lengths that it needs. The Rust
  /// server refuses the others in the same words.
  static SentSystem checkedSystem(const ::ForceInput::Reader &fip) {
    const auto positions = fip.getPos();
    const auto numbers = fip.getAtmnrs();
    const auto box = fip.getBox();
    const std::size_t atoms = numbers.size();
    KJ_REQUIRE(positions.size() == 3 * atoms,
               kj::str("positions: expected ", 3 * atoms, " values for ", atoms,
                       " atoms, got ", positions.size()));
    KJ_REQUIRE(box.size() == 9,
               kj::str("box: expected 9 values, got ", box.size()));
    return {atoms, positions, numbers, box};
  }

  /// Tells the client what the engines said. The standard error of this
  /// process shows each message once, and a client on another host never sees
  /// it.
  static void writeMessages(const rgpot::detail::EngineMessages &said,
                            ::PotentialResult::Builder &result) {
    if (!said.lines().empty()) {
      result.setEngineMessage(said.lines().c_str());
    }
  }

  /// `requireStress` is set by calculateStress. A plain calculate call asks
  /// for stress through ForceInput.wantStress instead. Either way the
  /// stress is computed only on request and a request that cannot be served
  /// fails.
  template <typename Context>
  kj::Promise<void> calculateImpl(Context context, bool requireStress) {
    auto fip = context.getParams().getFip();
    refuseUnreadFields(fip);
    const bool wantStress = requireStress || fip.getWantStress();
    KJ_REQUIRE(!wantStress || servesStress(),
               "the selected potential does not provide stress");

    const SentSystem sent = checkedSystem(fip);
    const size_t numAtoms = sent.atoms;

    // Unit conversion factors (caller units -> internal angstrom/eV)
    std::string lengthUnit = fip.getLengthUnit();
    std::string energyUnit = fip.getEnergyUnit();
    double len_to_angstrom =
        rgpot::units::unit_conversion_factor(lengthUnit, "angstrom");
    double ev_to_caller =
        rgpot::units::unit_conversion_factor("eV", energyUnit);
    // F_caller = dE_caller/dx_caller
    //          = (d(E*E_eV)/d(x_A/len_to_angstrom))
    //          = ev_to_caller * len_to_angstrom * F_A.
    double force_to_caller = ev_to_caller * len_to_angstrom;

    rgpot::types::AtomMatrix nativePositions =
        rgpot::types::adapt::capnp::convertPositionsFromCapnp(sent.positions,
                                                              numAtoms);
    if (len_to_angstrom != 1.0) {
      for (size_t i = 0; i < numAtoms * 3; ++i) {
        nativePositions.data()[i] *= len_to_angstrom;
      }
    }

    std::vector<int> nativeAtomTypes =
        rgpot::types::adapt::capnp::convertAtomNumbersFromCapnp(sent.numbers);
    std::array<std::array<double, 3>, 3> nativeBoxMatrix =
        rgpot::types::adapt::capnp::convertBoxMatrixFromCapnp(sent.box);
    if (len_to_angstrom != 1.0) {
      for (auto &row : nativeBoxMatrix)
        for (auto &val : row)
          val *= len_to_angstrom;
    }
    const bool openedCell = rgpot::rpc::applyPeriodicFlags(
        fip, *m_potential, numAtoms, nativePositions.data(),
        nativeBoxMatrix[0].data());
    KJ_REQUIRE(!wantStress || !openedCell,
               "stress needs a system that repeats along all three box rows");

    const std::optional<std::int64_t> orbitalKey =
        fip.getHasOrbitalKey()
            ? std::optional<std::int64_t>(fip.getOrbitalKey())
            : std::nullopt;

    // Potential always computes in eV/angstrom.
    std::vector<double> nativeForces(numAtoms * 3, 0.0);
    rgpot::ForceInput in_native{numAtoms, nativePositions.data(),
                                nativeAtomTypes.data(), nativeBoxMatrix[0].data()};
    in_native.compute_stress = wantStress;
    rgpot::ForceOut out_native{};
    out_native.F = nativeForces.data();
    auto evaluate = [&]() -> rgpot::ForceOut {
#ifdef RGPOT_POTSERV_MPI
      if (m_pef) {
        try {
          auto [energy, forces, variance] =
              m_pef->calculate(nativePositions, nativeAtomTypes, nativeBoxMatrix,
                               orbitalKey);
          rgpot::ForceOut out{};
          out.F = nativeForces.data();
          out.energy = energy;
          out.variance = variance;
          std::copy(forces.data(), forces.data() + (3 * numAtoms), out.F);
          return out;
        } catch (const std::exception &error) {
          throw KJ_EXCEPTION(FAILED, error.what());
        }
      }
#endif
#ifdef RGPOT_HAS_QMC
      if (m_qmc) {
        // The key of this request only: a call without one must not reuse
        // the orbital file of the call before it.
        m_qmc->selectOrbitals(orbitalKey);
      } else
#endif
      if (orbitalKey) {
        if (m_cpmd) {
          m_cpmd->selectOrbitals(*orbitalKey);
#ifdef RGPOT_HAS_CP2K
        } else if (m_cp2k) {
          m_cp2k->selectOrbitals(*orbitalKey);
#endif
        } else {
          throw KJ_EXCEPTION(
              FAILED,
              "orbitalKey is supported only by CPMD and CP2K backends");
        }
      }
      m_potential->forceBatch(
          rgpot::ForceBatch{.nSystems = 1, .in = &in_native, .out = &out_native});
      return out_native;
    };
    const rgpot::detail::EngineMessages said;
    out_native = evaluate();

    auto pres = context.getResults().initResult();
    pres.setEnergy(out_native.energy * ev_to_caller);
    writeMessages(said, pres);

    if (energyOnly()) {
#ifdef RGPOT_HAS_QMC
      pres.setEnergyUncertainty(m_qmc->lastUncertainty() * ev_to_caller);
      pres.setEnergySamples(m_qmc->lastSamples());
#endif
      // forces stays empty.
      pres.setForcesValid(false);
    } else {
      auto forcesList = pres.initForces(numAtoms * 3);
      if (force_to_caller != 1.0) {
        for (size_t i = 0; i < numAtoms * 3; ++i) {
          nativeForces[i] *= force_to_caller;
        }
      }
      for (size_t i = 0; i < numAtoms * 3; ++i) {
        forcesList.set(i, nativeForces[i]);
      }
      if (m_gpr) {
        // Not for every backend: a Metatomic model may leave the scatter of
        // its forces in the same field.
        pres.setEnergyUncertainty(std::sqrt(out_native.variance) *
                                  ev_to_caller);
      }
    }

    bool hasStress = wantStress && out_native.has_stress != 0;
    double stress[9] = {};
    if (hasStress) {
      std::copy(out_native.stress, out_native.stress + 9, stress);
    }
#ifdef RGPOT_HAS_IPI
    if (wantStress && !hasStress && m_ipi != nullptr) {
      hasStress = m_ipi->copyStress(stress);
    }
#endif
    KJ_REQUIRE(!wantStress || hasStress,
               "the selected potential returned no stress");
    if (hasStress) {
      // sigma_caller = sigma_eV/A^3 * (eV -> caller) *
      //                (A -> caller length)^3
      const double stress_to_caller =
          ev_to_caller * len_to_angstrom * len_to_angstrom * len_to_angstrom;
      auto stressList = pres.initStress(9);
      for (unsigned int i = 0; i < 9; ++i) {
        stressList.set(i, stress[i] * stress_to_caller);
      }
    }

    return kj::READY_NOW;
  }

  /// No backend reads the charge or the multiplicity of a single request, so
  /// an answer would be that of the configured one. A potential without a
  /// charge setting is neutral, so it does answer charge 0 and multiplicity 1.
  void refuseUnreadFields(const ::ForceInput::Reader &fip) const {
    const bool neutral = rgpot::hasNoChargeSetting(m_potential->getType());
    KJ_REQUIRE(!fip.getHasCharge() || (neutral && fip.getCharge() == 0),
               "a charge per request is not supported: set the charge in the "
               "configuration");
    KJ_REQUIRE(!fip.getHasMultiplicity() ||
                   (neutral && fip.getMultiplicity() == 1),
               "a multiplicity per request is not supported: set the "
               "multiplicity in the configuration");
  }

public:
  /**
   * @brief Reports what this server speaks, so a client can refuse an
   * incompatible peer before the first calculate call.
   */
  kj::Promise<void> getCapabilities(GetCapabilitiesContext context) override {
    auto caps = context.getResults().initCapabilities();
    caps.setBackendName("rgpot");
    caps.setBackendVersion(RGPOT_BUILD_VERSION);
    caps.setAvailable(true);
    const bool hasHvp = m_potential->caps().analyticHvp;
    const bool hasHessian = servesHessian();
    const bool hasStress = servesStress();
    const bool hasForces = !energyOnly();
    auto ops = caps.initOperations(1 + (hasForces ? 1u : 0u) +
                                   (hasHessian ? 1u : 0u) +
                                   (hasHvp ? 1u : 0u) + (hasStress ? 1u : 0u));
    unsigned int opIdx = 0;
    ops.set(opIdx++, ::Capabilities::Operation::ENERGY);
    if (hasForces) {
      ops.set(opIdx++, ::Capabilities::Operation::FORCES);
    }
    if (hasHessian) {
      ops.set(opIdx++, ::Capabilities::Operation::HESSIAN);
    }
    if (hasHvp) {
      ops.set(opIdx++, ::Capabilities::Operation::HESSIAN_VECTOR);
    }
    if (hasStress) {
      ops.set(opIdx++, ::Capabilities::Operation::STRESS);
    }
    if (const auto arm = ownArm()) {
      caps.initConfigKinds(1).set(0, rgpot::rpc::potentialConfigArm(*arm));
    }
    caps.setEnergyStochastic(energyOnly());
    // The schema default is unknown, which is what an older server leaves
    // unset. This server classifies the potential it is serving.
    caps.setPeriodic(m_potential->caps().periodic
                         ? ::Capabilities::PeriodicSupport::SUPPORTED
                         : ::Capabilities::PeriodicSupport::UNSUPPORTED);
    caps.setOpenAxes(rgpot::rpc::openAxisPolicy(*m_potential).support());
    rgpot::abi::fill_compatibility(caps);
    return kj::READY_NOW;
  }

  /**
   * @details
   * This method performs the following translation steps:
   * 1. Extracts the @c ForceInput (fip) from the RPC context.
   * 2. Validates the size of the atomic number list.
   * 3. Converts Cap'n Proto lists into native @c AtomMatrix and @c std::vector
   * types.
   * 4. Executes the calculation via the @c PotentialBase virtual operator.
   * 5. Populates the @c PotentialResult with energy and force data.
   *
   * @param context The Cap'n Proto RPC call context.
   * @return An asynchronous promise for completion.
   */
  kj::Promise<void> calculate(CalculateContext context) override {
    return calculateImpl(kj::mv(context), false);
  }

  kj::Promise<void> calculateStress(CalculateStressContext context) override {
    return calculateImpl(kj::mv(context), true);
  }

  /// A geometry of a second-derivative request in Angstrom, with the factor
  /// that takes an energy in eV to the caller's unit.
  struct NativeGeometry {
    std::vector<double> positions;
    std::vector<int> numbers;
    std::array<double, 9> box{};
    double lengthToAngstrom = 1.0;
    double evToCaller = 1.0;

    explicit NativeGeometry(::ForceInput::Reader fip) {
      const SentSystem sent = checkedSystem(fip);
      const std::size_t n = sent.atoms;
      lengthToAngstrom = rgpot::units::unit_conversion_factor(
          std::string(fip.getLengthUnit()), "angstrom");
      evToCaller = rgpot::units::unit_conversion_factor(
          "eV", std::string(fip.getEnergyUnit()));
      positions.reserve(3 * n);
      for (const double value : sent.positions)
        positions.push_back(value * lengthToAngstrom);
      numbers.reserve(n);
      for (const int number : sent.numbers)
        numbers.push_back(number);
      for (std::size_t i = 0; i < box.size(); ++i)
        box[i] = sent.box[i] * lengthToAngstrom;
    }

    [[nodiscard]] rgpot::ForceInput input() const {
      return {numbers.size(), positions.data(), numbers.data(), box.data()};
    }
  };

  /// The dense Hessian in eV/Angstrom^2, from the potential's own dense hook
  /// or, without one, from one analytic product for each column.
  std::vector<double> denseHessian(const NativeGeometry &geometry) {
    const std::size_t dim = geometry.positions.size();
    std::vector<double> matrix(dim * dim);
#ifdef RGPOT_POTSERV_MPI
    if (m_pef) {
      try {
        m_pef->hessian(geometry.positions, geometry.numbers, geometry.box,
                       matrix);
      } catch (const std::exception &error) {
        throw KJ_EXCEPTION(FAILED, error.what());
      }
      return matrix;
    }
#endif
    const rgpot::ForceInput input = geometry.input();
    if (m_potential->caps().analyticHessian) {
      m_potential->hessianImpl(input, matrix.data());
      return matrix;
    }
    std::vector<double> direction(dim, 0.0), column(dim);
    for (std::size_t col = 0; col < dim; ++col) {
      direction[col] = 1.0;
      m_potential->hessianVectorImpl(input, direction.data(), column.data());
      direction[col] = 0.0;
      for (std::size_t row = 0; row < dim; ++row)
        matrix[row * dim + col] = column[row];
    }
    return matrix;
  }

  kj::Promise<void> calculateHvp(CalculateHvpContext context) override {
    auto params = context.getParams();
    auto direction = params.getDirection();
    auto fip = params.getFip();
    refuseUnreadFields(fip);
    KJ_REQUIRE(!fip.getHasOrbitalKey(),
               "orbitalKey is not supported for a Hessian-vector product");
    NativeGeometry geometry(fip);
    rgpot::rpc::applyPeriodicFlags(fip, *m_potential, geometry.numbers.size(),
                                   geometry.positions.data(), geometry.box.data());
    const std::size_t dim = geometry.positions.size();
    KJ_REQUIRE(direction.size() == dim, "direction size mismatch");
    KJ_REQUIRE(m_potential->caps().analyticHvp,
               "potential has no analytic Hessian-vector product");
    std::vector<double> vector(dim), product(dim);
    for (std::size_t i = 0; i < dim; ++i)
      vector[i] = direction[i] * geometry.lengthToAngstrom;
#ifdef RGPOT_POTSERV_MPI
    if (m_pef) {
      // Every rank must enter the engine, and the session carries only whole
      // Hessians. The engine keeps the last one, so this costs one
      // calculation for each geometry.
      const std::vector<double> matrix = denseHessian(geometry);
      for (std::size_t row = 0; row < dim; ++row)
        for (std::size_t col = 0; col < dim; ++col)
          product[row] += matrix[row * dim + col] * vector[col];
    } else
#endif
    {
      m_potential->hessianVectorImpl(geometry.input(), vector.data(),
                                     product.data());
    }
    auto output = context.getResults().initProduct(dim);
    // HVP follows the same chain rule as force once direction has been
    // converted: (H v)_caller = evToCaller * lengthToAngstrom * (H v)_A.
    const double productToCaller =
        geometry.evToCaller * geometry.lengthToAngstrom;
    for (std::size_t i = 0; i < dim; ++i)
      output.set(i, product[i] * productToCaller);
    return kj::READY_NOW;
  }

  kj::Promise<void>
  calculateHessian(CalculateHessianContext context) override {
    auto fip = context.getParams().getFip();
    refuseUnreadFields(fip);
    KJ_REQUIRE(!fip.getHasOrbitalKey(),
               "orbitalKey is not supported for a Hessian");
    NativeGeometry geometry(fip);
    rgpot::rpc::applyPeriodicFlags(fip, *m_potential, geometry.numbers.size(),
                                   geometry.positions.data(), geometry.box.data());
    KJ_REQUIRE(servesHessian(), "potential has no analytic Hessian");
    const rgpot::detail::EngineMessages said;
    const std::vector<double> matrix = denseHessian(geometry);
    auto result = context.getResults().initResult();
    writeMessages(said, result);
    auto output = result.initHessian(matrix.size());
    const double toCaller = geometry.evToCaller * geometry.lengthToAngstrom *
                            geometry.lengthToAngstrom;
    for (std::size_t i = 0; i < matrix.size(); ++i)
      output.set(i, matrix[i] * toCaller);
    return kj::READY_NOW;
  }

  /// calculateHessian answers from the dense hook or from the products.
  [[nodiscard]] bool servesHessian() const {
    const auto caps = m_potential->caps();
    return caps.analyticHessian || caps.analyticHvp;
  }

  /// NWChem, CPMD and CP2K take every arm through setPotentialConfig.
  [[nodiscard]] bool appliesOwnArm() const {
#ifdef RGPOT_HAS_CP2K
    if (m_cp2k)
      return true;
#endif
    return m_nwchem || m_cpmd;
  }

  bool applyOwnArm(const ::PotentialConfig::Reader &cfg, std::string *msg) {
#ifdef RGPOT_HAS_CP2K
    if (m_cp2k)
      return m_cp2k->setPotentialConfig(cfg, msg);
#endif
    return m_nwchem ? m_nwchem->setPotentialConfig(cfg, msg)
                    : m_cpmd->setPotentialConfig(cfg, msg);
  }

  /// Reports what a configure helper made of an arm, and serves the
  /// potential it built, if any, in place of @p served.
  template <class Applied, class Pot>
  void adopt(Applied applied, Pot *&served,
             ConfigureResults::Builder results) {
    if (applied.replacement) {
      served = applied.replacement.get();
      m_potential = std::move(applied.replacement);
    }
    results.setOk(applied.ok);
    results.setMessage(applied.message);
  }

  kj::Promise<void> configure(ConfigureContext context) override {
    applyConfig(context.getParams().getConfig(), context.getResults());
    return kj::READY_NOW;
  }

  /// Whether this process may compute only one call of the potential at a
  /// time, whichever instance serves it. A composite is once a term is.
  [[nodiscard]] bool processSerial() const {
    return m_potential->caps().reentrancy == rgpot::Reentrancy::ProcessSerial;
  }

  /// The configure() of the interface, for a message of any origin.
  void applyConfig(::PotentialConfig::Reader cfg,
                   ConfigureResults::Builder results) {
    if (m_lj)
      return adopt(rgpot::rpc::configureLJ(cfg, *m_lj), m_lj, results);
    if (m_ljcluster)
      return adopt(rgpot::rpc::configureLJCluster(cfg, *m_ljcluster),
                   m_ljcluster, results);
    if (m_morse)
      return adopt(rgpot::rpc::configureMorse(cfg, *m_morse), m_morse, results);
    if (m_d2)
      return adopt(rgpot::rpc::configureD2(cfg), m_d2, results);
    if (m_d2cpmd)
      return adopt(rgpot::rpc::configureD2Cpmd(cfg), m_d2cpmd, results);
#ifdef RGPOT_HAS_DFTD4
    if (m_d4)
      return adopt(rgpot::rpc::configureD4(cfg), m_d4, results);
#endif
    if (m_sum)
      return adopt(rgpot::rpc::configureComposite(cfg), m_sum, results);
    if (m_muller_brown)
      return adopt(rgpot::rpc::configureMullerBrown(cfg), m_muller_brown,
                   results);
    if (m_gpr)
      return adopt(rgpot::rpc::configureGpr(cfg), m_gpr, results);
#ifdef RGPOT_HAS_QMC
    if (m_qmc)
      return adopt(rgpot::rpc::configureQmcpack(cfg), m_qmc, results);
#endif
    if (!appliesOwnArm()) {
      if (cfg.which() == ::PotentialConfig::NONE) {
        results.setOk(true);
        results.setMessage("no-op (rgpot params: none)");
        return;
      }
      results.setOk(false);
      results.setMessage("configure() with the " +
                         rgpot::rpc::potentialConfigArm(cfg) +
                         " arm is not supported by this backend; only " +
                         kOwnArmBackends + " apply their own arm");
      return;
    }
    std::string msg;
    bool ok = false;
#ifdef RGPOT_POTSERV_MPI
    if (m_pef) {
      try {
        msg = m_pef->configure(cfg);
        ok = true;
      } catch (const std::exception &error) {
        msg = error.what();
      }
    } else
#endif
    {
      ok = applyOwnArm(cfg, &msg);
    }
    results.setOk(ok);
    results.setMessage(msg);
  }

  /// Writes the switch that the served pot now has into @p stored, so a
  /// later instance that replays it keeps a switch the wire left at 0.
  void replayConfig(::PotentialConfig::Builder stored) const {
    if (m_lj && stored.which() == ::PotentialConfig::LJ)
      stored.getLj().setSwitchWidth(m_lj->config().switch_width);
    if (m_ljcluster && stored.which() == ::PotentialConfig::LJ)
      stored.getLj().setSwitchWidth(m_ljcluster->config().switch_width);
    if (m_morse && stored.which() == ::PotentialConfig::MORSE)
      stored.getMorse().setSwitchWidth(m_morse->config().switch_width);
  }
};

/// Builds a potential, as often as calls that run together need one.
using MakePotential = std::function<std::unique_ptr<rgpot::PotentialBase>()>;

void reportListening(unsigned port, const std::string &type) {
  std::cout << "Server running on port " << port << " with " << type
            << " potential." << std::endl;
}

#ifndef _WIN32
/// One client's view of the instances that serve the calls of every client.
class PooledPotImpl final : public Potential::Server {
public:
  using Pool = rgpot::rpc::InstancePool<GenericPotImpl>;

  explicit PooledPotImpl(Pool &pool) : m_pool(pool) {}
  ~PooledPotImpl() noexcept(false) { m_pool.forget(this); }

  kj::Promise<void> calculate(CalculateContext context) override {
    return lent([&](GenericPotImpl &pot) { return pot.calculate(context); });
  }
  kj::Promise<void> calculateStress(CalculateStressContext context) override {
    return lent(
        [&](GenericPotImpl &pot) { return pot.calculateStress(context); });
  }
  kj::Promise<void> calculateHvp(CalculateHvpContext context) override {
    return lent([&](GenericPotImpl &pot) { return pot.calculateHvp(context); });
  }
  kj::Promise<void>
  calculateHessian(CalculateHessianContext context) override {
    return lent(
        [&](GenericPotImpl &pot) { return pot.calculateHessian(context); });
  }
  kj::Promise<void> getCapabilities(GetCapabilitiesContext context) override {
    return lent(
        [&](GenericPotImpl &pot) { return pot.getCapabilities(context); });
  }
  kj::Promise<void> configure(ConfigureContext context) override {
    m_pool.configure(context.getParams().getConfig(), context.getResults());
    return kj::READY_NOW;
  }

private:
  template <class Call> kj::Promise<void> lent(Call call) {
    kj::Promise<void> done = kj::READY_NOW;
    m_pool.run(this, [&](GenericPotImpl &pot) { done = call(pot); });
    return done;
  }

  Pool &m_pool;
};

/// Serves @p first and further instances of @p make, at most @p atOnce calls
/// at a time. Returns only by an exception, when the port cannot be bound.
[[noreturn]] void serveAtOnce(std::unique_ptr<rgpot::PotentialBase> first,
                              MakePotential make, std::size_t atOnce, int port,
                              const std::string &pot_type) {
  rgpot::rpc::HomeThread home;
  PooledPotImpl::Pool pool(
      std::make_unique<GenericPotImpl>(std::move(first)),
      [make = std::move(make)] {
        return std::make_unique<GenericPotImpl>(make());
      },
      atOnce, home);
  rgpot::rpc::ConnectionThreads threads(
      [&pool]() -> capnp::Capability::Client {
        return kj::heap<PooledPotImpl>(pool);
      });
  std::thread acceptor([&] {
    KJ_IF_MAYBE(error, kj::runCatchingExceptions([&] {
      rgpot::rpc::acceptFor(
          threads, "localhost", static_cast<unsigned>(port), [&](unsigned bound) {
            std::cout << "Computing at most " << atOnce << " calls at once.\n";
            reportListening(bound, pot_type);
          });
    })) {
      home.fail(kj::mv(*error));
    }
  });
  try {
    home.serve();
  } catch (...) {
    acceptor.join();
    throw;
  }
}
#endif // !_WIN32

/// Serves @p pot on this thread, one call at a time. Returns only by an
/// exception, when the port cannot be bound. An @c EzRpcServer binds inside
/// its event loop, where that failure ends the process.
[[noreturn]] void serveInTurn(Potential::Client pot, int port,
                              const std::string &pot_type) {
  auto io = kj::setupAsyncIo();
  capnp::TwoPartyServer server(kj::mv(pot));
  auto listener = io.provider->getNetwork()
                      .parseAddress("localhost", static_cast<unsigned>(port))
                      .wait(io.waitScope)
                      ->listen();
  reportListening(listener->getPort(), pot_type);
  server.listen(*listener).wait(io.waitScope);
  KJ_UNREACHABLE;
}

[[nodiscard]] int hardwareThreads() {
  return std::max(1, static_cast<int>(std::thread::hardware_concurrency()));
}

/// The threads of one call in a library that follows OpenMP, which takes every
/// hardware thread where OMP_NUM_THREADS is not set.
[[nodiscard]] int openMpThreads() {
  return std::getenv("OMP_NUM_THREADS") ? rgpot::threadsRequested()
                                        : hardwareThreads();
}

/**
 * @details
 * The main entry point handles command-line arguments to specify the
 * network port and the potential type. It instantiates the requested
 * physics engine and blocks until the server is terminated.
 *
 * # Usage
 * @code
 * ./potserv <port> <PotentialType> [--jobs <N>]
 * @endcode
 *
 * With --jobs 1 the server computes one call at a time. Without the option it
 * computes as many as the hardware threads allow, when the potential may have
 * several instances in one process.
 *
 * PotentialType is one of LJ, LJCluster, Morse, ZBL, QSC, Buckingham,
 * Eckart, MullerBrown, ModifiedMullerBrown, LEPS-HH2, LEPS-HCl2,
 * LEPS-FH2, DoubleWell, CoupledProtonWell, Composite, D2, D2Cpmd, NWChem,
 * CPMD and GPR, plus the backends this build compiled in. The printed usage
 * line is the same list.
 *
 * @param argc Argument count.
 * @param argv Argument vector.
 * @return 0 on success, 1 on initialization failure.
 */
int runServer(int argc, char *argv[]
#ifdef RGPOT_POTSERV_MPI
              , const rgpot::tools::MpiHost &host
#endif
) {
  if (argc < 3) {
    std::cerr << "Usage: " << argv[0]
              << " <port> <PotentialType> [--jobs <N>]" << std::endl;
    std::cerr
        << "  Available PotentialTypes: LJ, LJCluster, Morse, "
           "SWSi, ZBL, QSC, Buckingham, Eckart, MullerBrown, "
           "ModifiedMullerBrown, LEPS-HH2, LEPS-HCl2, "
           "LEPS-FH2, Composite, D2, D2Cpmd"
#ifdef RGPOT_HAS_FORTRAN_POTS
              << ", CuH2, EAMAl"
#endif
#ifdef RGPOT_HAS_IPI
              << ", IPI:unix:<path>, IPI:tcp:<host>:<port>"
#endif
#ifdef RGPOT_HAS_XTB
              << ", XTB, GFNFF, GFN0xTB, GFN1xTB"
#endif
#ifdef RGPOT_HAS_TBLITE
              << ", TBLite, TBLiteGFN2, TBLiteGFN1, TBLiteIPEA1"
#endif
#ifdef RGPOT_HAS_DFTD3
              << ", D3"
#endif
#ifdef RGPOT_HAS_DFTD4
              << ", D4"
#endif
#ifdef RGPOT_HAS_METATOMIC
              << ", Metatomic:<model_path>[:<device>]"
#endif
#ifdef RGPOT_HAS_UMA
              << ", Uma:<model_path>, Uma:<model_path>:<task>"
#endif
#ifdef RGPOT_HAS_SKALA
              << ", Skala, Skala:<basis>"
#endif
              << ", NWChem[:basis[:theory[:xc]]]"
              << ", CPMD"
              << ", GPR[:<model_path>]"
#ifdef RGPOT_HAS_QMC
              << ", QMCPACK"
#endif
#ifdef RGPOT_HAS_CP2K
              << ", CP2K"
#endif
              << ", DoubleWell, CoupledProtonWell" << std::endl;
    return 1;
  }

  int port = 12345;
  try {
    port = std::stoi(argv[1]);
  } catch (const std::exception &e) {
    std::cerr << "Invalid port argument '" << argv[1]
              << "'. Using default 12345." << std::endl;
  }

  std::string pot_type = argv[2];
  std::optional<std::size_t> jobs;
  if (argc > 3) {
    const std::string value = argc == 5 ? argv[4] : "";
    const auto [end, error] = std::from_chars(
        value.data(), value.data() + value.size(), jobs.emplace());
    if (std::string(argv[3]) != "--jobs" || error != std::errc{} ||
        end != value.data() + value.size() || *jobs == 0) {
      std::cerr << "Error: after the potential type comes nothing or --jobs "
                   "and a positive number"
                << std::endl;
      return 1;
    }
  }
#ifdef RGPOT_POTSERV_MPI
  host.collective([&] {
    bool collective_backend = pot_type == "NWChem" ||
        pot_type.rfind("NWChem:", 0) == 0 || pot_type == "CPMD";
#ifdef RGPOT_HAS_CP2K
    collective_backend = collective_backend || pot_type == "CP2K";
#endif
    if (host.size() > 1 && !collective_backend)
      throw std::runtime_error(std::string("multi-rank RPC requires ") +
                               kCollectiveBackends);
  });
#endif
  std::unique_ptr<rgpot::PotentialBase> potential_to_use;
  // A backend that goes through perCall() may have several instances in this
  // process, and an instance answers a geometry the same way whatever it was
  // asked before. Any other backend sets potential_to_use alone and is served
  // one call at a time: an engine with state of the whole process (NWChem,
  // CPMD, CP2K, Skala), an SCF that starts from the last one (XTB, TBLite), a
  // model that a second instance would fit or load again (GPR, Metatomic,
  // Uma), a run with files or a socket of its own (QMCPACK, IPI).
  [[maybe_unused]] MakePotential make_another;
  // Calls at once share the hardware threads, so --jobs is by default what is
  // left of them for a call that takes this many.
  [[maybe_unused]] int threads_per_call = rgpot::threadsRequested();
  const auto perCall = [&](MakePotential make) {
    potential_to_use = make();
    make_another = std::move(make);
  };

#ifdef RGPOT_HAS_FORTRAN_POTS
  if (pot_type == "CuH2") {
    std::cout << "Loading CuH2 potential..." << std::endl;
    perCall([] { return std::make_unique<rgpot::fortranpots::CuH2Pot>(); });
  } else if (pot_type == "EAMAl") {
    std::cout << "Loading EAMAl potential..." << std::endl;
    perCall([] { return std::make_unique<rgpot::fortranpots::EAMAlPot>(); });
  } else
#endif // RGPOT_HAS_FORTRAN_POTS
      if (pot_type == "LJ") {
    std::cout << "Loading LJ potential..." << std::endl;
    perCall([] { return std::make_unique<rgpot::LJPot>(); });
  } else if (pot_type == "LJCluster") {
    std::cout << "Loading LJ cluster potential (free boundaries)..."
              << std::endl;
    perCall([] { return std::make_unique<rgpot::LJClusterPot>(); });
  } else if (pot_type == "Morse") {
    std::cout << "Loading Morse potential (Pt parameters)..." << std::endl;
    perCall([] { return std::make_unique<rgpot::MorsePot>(); });
  } else if (pot_type == "SWSi") {
    std::cout << "Loading Stillinger-Weber silicon potential..." << std::endl;
    perCall([] { return std::make_unique<rgpot::StillingerWeberSi>(); });
  } else if (pot_type == "ZBL") {
    std::cout << "Loading ZBL potential..." << std::endl;
    perCall([] { return std::make_unique<rgpot::ZBLPot>(); });
  } else if (pot_type == "QSC") {
    std::cout << "Loading QSC potential..." << std::endl;
    perCall([] { return std::make_unique<rgpot::QSCPot>(); });
  } else if (pot_type == "Buckingham") {
    std::cout << "Loading Buckingham potential..." << std::endl;
    perCall([] { return std::make_unique<rgpot::BuckinghamPot>(); });
  } else if (pot_type == "Eckart") {
    perCall([] { return std::make_unique<rgpot::EckartPot>(); });
  } else if (pot_type == "MullerBrown") {
    perCall([] { return std::make_unique<rgpot::MullerBrownPot>(); });
  } else if (pot_type == "ModifiedMullerBrown") {
    perCall([] { return std::make_unique<rgpot::ModifiedMullerBrownPot>(); });
  } else if (pot_type == "LEPS-HH2") {
    perCall([] {
      return std::make_unique<rgpot::LepsPot>(rgpot::LepsSystem::HH2);
    });
  } else if (pot_type == "LEPS-HCl2") {
    perCall([] {
      return std::make_unique<rgpot::LepsPot>(rgpot::LepsSystem::HCl2);
    });
  } else if (pot_type == "LEPS-FH2") {
    perCall([] {
      return std::make_unique<rgpot::LepsPot>(rgpot::LepsSystem::FH2);
    });
  } else if (pot_type == "DoubleWell") {
    perCall([] {
      return std::make_unique<rgpot::DoubleWellPot>(2, 1.0, 2.0, 1.0, 0.25);
    });
  } else if (pot_type == "CoupledProtonWell") {
    perCall([] {
      return std::make_unique<rgpot::CoupledProtonWellPot>(1.0, 5.0,
                                                           8.0 / 25.0);
    });
#ifdef RGPOT_HAS_CBE
  } else if (pot_type == "CBE") {
    perCall([] { return std::make_unique<rgpot::CBEPot>(); });
#endif
  } else if (pot_type == "Composite") {
    std::cout << "Loading an empty composite (configure() with the composite arm sets its terms)..."
              << std::endl;
    perCall([] { return std::make_unique<rgpot::SumPot>(); });
  } else if (pot_type == "D2") {
    std::cout << "Loading DFT-D2 (BLYP parameters)..." << std::endl;
    perCall([] { return std::make_unique<rgpot::D2Pot>(); });
  } else if (pot_type == "D2Cpmd") {
    std::cout << "Loading CPMD's empirical D2 (BLYP s6)..." << std::endl;
    perCall([] { return std::make_unique<rgpot::D2CpmdPot>(); });
  } else if (pot_type == "GPR") {
    std::cout << "Loading GPR potential (configure the gpr arm before "
                 "calculate)..."
              << std::endl;
    potential_to_use = std::make_unique<rgpot::GPRPot>();
  } else if (pot_type.rfind("GPR:", 0) == 0) {
    rgpot::GPRConfig cfg;
    cfg.model_path = pot_type.substr(4);
    std::cout << "Loading GPR potential from '" << cfg.model_path << "'..."
              << std::endl;
    potential_to_use = std::make_unique<rgpot::GPRPot>(cfg);
#ifdef RGPOT_HAS_QMC
  } else if (pot_type == "QMCPACK") {
    std::cout << "Loading QMCPACK potential (configure the qmcpack arm "
                 "before calculate)..."
              << std::endl;
    potential_to_use = std::make_unique<rgpot::QMCPot>();
#endif
#ifdef RGPOT_HAS_IPI
  } else if (pot_type == "IPI" || pot_type.rfind("IPI:", 0) == 0) {
    if (pot_type.size() < 5) {
      std::cerr << "Error: IPI requires an address, for example "
                   "IPI:unix:/tmp/ipi_rgpot or IPI:tcp:127.0.0.1:31415"
                << std::endl;
      return 1;
    }
    rgpot::IPIConfig cfg;
    cfg.address = pot_type.substr(4);
    std::cout << "Loading IPI socket server at " << cfg.address << "..."
              << std::endl;
    potential_to_use = std::make_unique<rgpot::IPIPot>(cfg);
#endif
#ifdef RGPOT_HAS_XTB
  } else if (pot_type == "XTB") {
    std::cout << "Loading XTB potential (GFN2-xTB)..." << std::endl;
    potential_to_use = std::make_unique<rgpot::XTBPot>();
  } else if (pot_type == "GFNFF") {
    rgpot::XTBConfig cfg;
    cfg.method = rgpot::GFNMethod::GFNFF;
    std::cout << "Loading XTB potential (GFNFF)..." << std::endl;
    potential_to_use = std::make_unique<rgpot::XTBPot>(cfg);
  } else if (pot_type == "GFN1xTB") {
    rgpot::XTBConfig cfg;
    cfg.method = rgpot::GFNMethod::GFN1xTB;
    std::cout << "Loading XTB potential (GFN1-xTB)..." << std::endl;
    potential_to_use = std::make_unique<rgpot::XTBPot>(cfg);
  } else if (pot_type == "GFN0xTB") {
    rgpot::XTBConfig cfg;
    cfg.method = rgpot::GFNMethod::GFN0xTB;
    std::cout << "Loading XTB potential (GFN0-xTB)..." << std::endl;
    potential_to_use = std::make_unique<rgpot::XTBPot>(cfg);
#endif // RGPOT_HAS_XTB
#ifdef RGPOT_HAS_TBLITE
  } else if (pot_type == "TBLite" || pot_type == "TBLiteGFN2") {
    std::cout << "Loading TBLite potential (GFN2)..." << std::endl;
    potential_to_use = std::make_unique<rgpot::TBLitePot>();
  } else if (pot_type == "TBLiteGFN1") {
    rgpot::TBLiteConfig cfg;
    cfg.method = rgpot::TBLiteMethod::GFN1;
    std::cout << "Loading TBLite potential (GFN1)..." << std::endl;
    potential_to_use = std::make_unique<rgpot::TBLitePot>(cfg);
  } else if (pot_type == "TBLiteIPEA1") {
    rgpot::TBLiteConfig cfg;
    cfg.method = rgpot::TBLiteMethod::IPEA1;
    std::cout << "Loading TBLite potential (IPEA1)..." << std::endl;
    potential_to_use = std::make_unique<rgpot::TBLitePot>(cfg);
#endif // RGPOT_HAS_TBLITE
#ifdef RGPOT_HAS_DFTD3
  } else if (pot_type == "D3") {
    std::cout << "Loading D3 potential (BJ PBE ATM)..." << std::endl;
    perCall([] { return std::make_unique<rgpot::D3Pot>(); });
    threads_per_call = openMpThreads();
#endif // RGPOT_HAS_DFTD3
#ifdef RGPOT_HAS_DFTD4
  } else if (pot_type == "D4") {
    std::cout << "Loading D4 potential (PBE ATM charge 0, molecular; configure() takes "
                 "the d4 arm)..."
              << std::endl;
    perCall([] { return std::make_unique<rgpot::D4Pot>(); });
    threads_per_call = openMpThreads();
#endif // RGPOT_HAS_DFTD4
#ifdef RGPOT_HAS_METATOMIC
  } else if (pot_type.rfind("Metatomic:", 0) == 0) {
    auto spec = pot_type.substr(10);
    rgpot::MetatomicConfig cfg;
    // Metatomic:<model.pt>[:<device>] -- the device is part of the request,
    // cuda on an accelerated node, cpu elsewhere.
    auto colon = spec.rfind(':');
    if (colon != std::string::npos &&
        spec.substr(colon + 1).find('/') == std::string::npos) {
      cfg.device = spec.substr(colon + 1);
      spec = spec.substr(0, colon);
    }
    cfg.model_path = spec;
    auto model_path = spec;
    std::cout << "Loading Metatomic potential from '" << model_path << "'..."
              << std::endl;
    potential_to_use = std::make_unique<rgpot::MetatomicPot>(cfg);
#endif // RGPOT_HAS_METATOMIC
#ifdef RGPOT_HAS_UMA
  } else if (pot_type.rfind("Uma:", 0) == 0) {
    rgpot::UmaConfig cfg;
    auto rest = pot_type.substr(4);
    const auto colon = rest.rfind(':');
    if (colon != std::string::npos) {
      const auto tail = rest.substr(colon + 1);
      if (tail == "omol" || tail == "omat" || tail == "oc20" ||
          tail == "oc22" || tail == "oc25" || tail == "odac" ||
          tail == "omc") {
        cfg.task_name = tail;
        rest = rest.substr(0, colon);
      }
    }
    cfg.model_path = rest;
    std::cout << "Loading UMA AOTI package '" << cfg.model_path
              << "' task='" << cfg.task_name << "'..." << std::endl;
    potential_to_use = std::make_unique<rgpot::UmaPot>(cfg);
#endif // RGPOT_HAS_UMA
#ifdef RGPOT_HAS_SKALA
  } else if (pot_type == "Skala" || pot_type.rfind("Skala:", 0) == 0) {
    rgpot::SkalaConfig cfg;
    if (pot_type.rfind("Skala:", 0) == 0)
      cfg.basis = pot_type.substr(6);
    std::cout << "Loading Skala XC via NWChem DFT (xc=" << cfg.xc
              << " basis=" << cfg.basis << ")..." << std::endl;
    potential_to_use = std::make_unique<rgpot::SkalaPot>(cfg);
#endif // RGPOT_HAS_SKALA
  } else if (pot_type.rfind("NWChem", 0) == 0) {
    std::cout << "Loading NWChem potential (dlopen libnwchemc)..."
              << std::endl;
    // NWChem[:<basis>[:<theory>[:<xc>]]] -- unset fields keep the schema
    // defaults; commas in the xc field stand in for spaces so a request
    // like NWChem:6-31g*:dft:xpbe96,cpbe96 stays one shell token.
    std::string nw_basis, nw_theory, nw_xc;
    {
      std::vector<std::string> parts;
      std::stringstream ss(pot_type);
      std::string tok;
      while (std::getline(ss, tok, ':'))
        parts.push_back(tok);
      if (parts.size() > 1)
        nw_basis = parts[1];
      if (parts.size() > 2)
        nw_theory = parts[2];
      if (parts.size() > 3)
        nw_xc = parts[3];
      std::replace(nw_xc.begin(), nw_xc.end(), ',', ' ');
    }
    std::unique_ptr<rgpot::NWChemPot> nw;
    auto construct = [&] {
    if (nw_basis.empty() && nw_theory.empty() && nw_xc.empty()) {
      nw = std::make_unique<rgpot::NWChemPot>();
    } else {
      capnp::MallocMessageBuilder nw_msg;
      auto nw_params = nw_msg.initRoot<NWChemParams>();
      if (!nw_basis.empty())
        nw_params.setBasis(nw_basis);
      if (!nw_theory.empty())
        nw_params.setTheory(nw_theory);
      if (!nw_xc.empty()) {
        // The xc directive rides the raw input-block escape hatch; the
        // scfType field is the HF reference choice, not the functional.
        // The iteration cap bounds a pathological geometry's SCF: the
        // engine returns a convergence failure the driver refuses and
        // moves past, instead of one stuck call eating the RPC budget.
        auto nw_blocks = nw_params.initInputBlocks(1);
        nw_blocks.set(0, std::string("dft\n  xc " + nw_xc +
                                     "\n  iterations 60\nend"));
      }
      std::cout << "  basis='" << nw_basis << "' theory='" << nw_theory
                << "' xc='" << nw_xc << "'" << std::endl;
      nw = std::make_unique<rgpot::NWChemPot>(nw_params.asReader());
    }
    };
#ifdef RGPOT_POTSERV_MPI
    host.collective([&] {
      if (!rgpot::NWChemPot::probeAvailable())
        throw std::runtime_error("NWChem engine is not available on every rank");
    });
    host.collective(construct);
#else
    construct();
#endif
    if (!nw->available()) {
      std::cerr << "Warning: libnwchemc not loaded; calculate() will fail "
                   "until engine is available (configure() still accepted)."
                << std::endl;
    }
    potential_to_use = nullptr; // use dedicated path below
    rgpot::tools::MpiPefSession *channel = nullptr;
#ifdef RGPOT_POTSERV_MPI
    rgpot::tools::MpiPefSession session(host, *nw);
    if (host.rank() != 0) {
      session.work();
      return 0;
    }
    channel = &session;
#endif
    serveInTurn(kj::heap<GenericPotImpl>(std::move(nw), channel), port,
                pot_type);
  } else if (pot_type == "CP2K") {
#ifdef RGPOT_HAS_CP2K
    std::cout << "Loading CP2K potential (dlopen libcp2kc_rgpot)..."
              << std::endl;
    std::unique_ptr<rgpot::CP2KPot> cp;
#ifdef RGPOT_POTSERV_MPI
    host.collective([&] {
      if (!rgpot::CP2KPot::probeAvailable())
        throw std::runtime_error("CP2K shim is not available on every rank");
    });
    host.collective([&] { cp = std::make_unique<rgpot::CP2KPot>(); });
#else
    cp = std::make_unique<rgpot::CP2KPot>();
#endif
    if (!cp->available()) {
      std::cerr << "Warning: libcp2kc_rgpot not loaded; calculate() will fail "
                   "until the shim is available (configure() still accepted)."
                << std::endl;
    }
    rgpot::tools::MpiPefSession *channel = nullptr;
#ifdef RGPOT_POTSERV_MPI
    rgpot::tools::MpiPefSession session(host, *cp);
    if (host.rank() != 0) {
      session.work();
      return 0;
    }
    channel = &session;
#endif
    serveInTurn(kj::heap<GenericPotImpl>(std::move(cp), channel), port,
                pot_type);
#else
    std::cerr << "Error: this potserv was built without CP2K; rebuild with "
                 "-Dwith_cp2k=enabled (CMake: -DRGPOT_WITH_CP2K=ON) against "
                 "libcp2k."
              << std::endl;
    return 1;
#endif
  } else if (pot_type == "CPMD") {
    std::cout << "Loading CPMD potential (dlopen libcpmdc)..." << std::endl;
    std::unique_ptr<rgpot::CPMDPot> cp;
#ifdef RGPOT_POTSERV_MPI
    host.collective([&] {
      if (!rgpot::CPMDPot::probeAvailable())
        throw std::runtime_error("CPMD engine is not available on every rank");
    });
    host.collective([&] { cp = std::make_unique<rgpot::CPMDPot>(); });
#else
    cp = std::make_unique<rgpot::CPMDPot>();
#endif
    if (!cp->available()) {
      std::cerr << "Warning: libcpmdc not loaded; calculate() will fail "
                   "until engine is available (configure() still accepted)."
                << std::endl;
    }
    potential_to_use = nullptr;
    rgpot::tools::MpiPefSession *channel = nullptr;
#ifdef RGPOT_POTSERV_MPI
    rgpot::tools::MpiPefSession session(host, *cp);
    if (host.rank() != 0) {
      session.work();
      return 0;
    }
    channel = &session;
#endif
    serveInTurn(kj::heap<GenericPotImpl>(std::move(cp), channel), port,
                pot_type);
  } else {
    std::cerr << "Error: Unknown potential type '" << pot_type << "'"
              << std::endl;
    return 1;
  }

  if (!potential_to_use) {
    std::cerr << "Error: potential not initialized" << std::endl;
    return 1;
  }

#if !defined(_WIN32) && !defined(RGPOT_POTSERV_MPI)
  const std::size_t at_once = jobs.value_or(static_cast<std::size_t>(
      std::max(1, hardwareThreads() / std::max(1, threads_per_call))));
  if (make_another && at_once > 1 &&
      potential_to_use->caps().reentrancy !=
          rgpot::Reentrancy::ProcessSerial) {
    serveAtOnce(std::move(potential_to_use), std::move(make_another), at_once,
                port, pot_type);
  }
#endif

  serveInTurn(kj::heap<GenericPotImpl>(std::move(potential_to_use)), port,
              pot_type);
}

int main(int argc, char **argv) {
  try {
#ifdef RGPOT_POTSERV_MPI
    rgpot::tools::MpiHost host(argc, argv);
    return runServer(argc, argv, host);
#else
    return runServer(argc, argv);
#endif
  } catch (const kj::Exception &error) {
    std::cerr << error.getDescription().cStr() << std::endl;
  } catch (const std::exception &error) {
    std::cerr << error.what() << std::endl;
  }
  return 1;
}
