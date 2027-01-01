// MIT License
// Copyright 2023--present rgpot developers

#include "rgpot/KIMPot/KIMPot.hpp"

#include <KIM_Log.hpp>
#include <KIM_SimulatorHeaders.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <mutex>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "rgpot/ParamHash.hpp"
#include "rgpot/PotHelpers.hpp"
#include "rgpot/elements.hpp"
#include "rgpot/nlist/ClosedInput.hpp"
#include "rgpot/nlist/Coincident.hpp"
#include "rgpot/nlist/MultiImage.hpp"
#include "rgpot/nlist/ReducedCell.hpp"
#include "rgpot/stress.hpp"
#include "rgpot/units.hpp"

namespace rgpot {

namespace {

constexpr uint64_t kKernelVersion = 1;
constexpr double kCutoffTol = 1.0 + 1.0e-12;
constexpr double kGhostMarginPad = 1.0e-9;
constexpr std::size_t kBruteForceThreshold = 128;
constexpr std::size_t kMaxTotalParticles = 10'000'000;
constexpr double kMaxHashCoord = 1.0e14;
constexpr int kEmptyNeighbor = 0;

std::mutex &kimLogMutex() {
  static std::mutex m;
  return m;
}

struct ScopedKimLogSilence {
  std::unique_lock<std::mutex> lock;
  ScopedKimLogSilence() : lock(kimLogMutex()) {
    KIM::Log::PushDefaultVerbosity(KIM::LOG_VERBOSITY::silent);
  }
  ~ScopedKimLogSilence() { KIM::Log::PopDefaultVerbosity(); }
  ScopedKimLogSilence(const ScopedKimLogSilence &) = delete;
  ScopedKimLogSilence &operator=(const ScopedKimLogSilence &) = delete;
};

double lengthUnitToAngstrom(const KIM::LengthUnit &unit,
                            const std::string &modelName) {
  if (unit == KIM::LENGTH_UNIT::A) {
    return 1.0;
  }
  if (unit == KIM::LENGTH_UNIT::Bohr) {
    return units::BOHR_TO_ANGSTROM;
  }
  if (unit == KIM::LENGTH_UNIT::nm) {
    return 10.0;
  }
  if (unit == KIM::LENGTH_UNIT::cm) {
    return 1.0e8;
  }
  if (unit == KIM::LENGTH_UNIT::m) {
    return 1.0e10;
  }
  throw std::runtime_error("KIMPot: model '" + modelName +
                           "' uses unsupported length unit '" +
                           unit.ToString() + "'");
}

double energyUnitToEv(const KIM::EnergyUnit &unit,
                      const std::string &modelName) {
  if (unit == KIM::ENERGY_UNIT::eV) {
    return 1.0;
  }
  if (unit == KIM::ENERGY_UNIT::Hartree) {
    return units::HARTREE_TO_EV;
  }
  if (unit == KIM::ENERGY_UNIT::kcal_mol) {
    return units::unit_conversion_factor("kcal/mol", "eV");
  }
  if (unit == KIM::ENERGY_UNIT::J) {
    return units::unit_conversion_factor("J", "eV");
  }
  if (unit == KIM::ENERGY_UNIT::erg) {
    return 1.0e-7 * units::unit_conversion_factor("J", "eV");
  }
  if (unit == KIM::ENERGY_UNIT::amu_A2_per_ps2) {
    return units::unit_conversion_factor("u*A^2/ps^2", "eV");
  }
  throw std::runtime_error("KIMPot: model '" + modelName +
                           "' uses unsupported energy unit '" +
                           unit.ToString() + "'");
}

std::uint64_t hashCellKey(std::int64_t bx, std::int64_t by,
                          std::int64_t bz) noexcept {
  std::uint64_t h = static_cast<std::uint64_t>(bx) * 0x9e3779b97f4a7c15ULL;
  h = (h ^ (h >> 32) ^ static_cast<std::uint64_t>(by)) * 0xbf58476d1ce4e5b9ULL;
  h = (h ^ (h >> 32) ^ static_cast<std::uint64_t>(bz)) * 0x94d049bb133111ebULL;
  return h ^ (h >> 32);
}

const KIMConfig &emptyConfig() noexcept {
  static const KIMConfig kEmpty{};
  return kEmpty;
}

const std::vector<double> &emptyCutoffs() noexcept {
  static const std::vector<double> kEmpty{};
  return kEmpty;
}

} // namespace

struct KIMPot::Impl {
  KIMConfig config;
  KIM::Model *model = nullptr;
  KIM::ComputeArguments *computeArgs = nullptr;

  std::string lengthUnitName;
  std::string energyUnitName;
  double modelLengthToAngstrom = 1.0;
  double angstromToModelLength = 1.0;
  double modelEnergyToEv = 1.0;
  double modelForceToEvPerAngstrom = 1.0;

  double rawInfluenceDistance = 0.0;
  double influenceDistanceAngstrom = 0.0;
  int numNeighborLists = 0;
  std::vector<double> rawCutoffs;
  std::vector<double> cutoffsAngstrom;
  std::vector<double> cutoff2Model;
  std::vector<int> willNotReq;
  bool allWillNotReq = true;
  double maxCutoffModel = 0.0;
  double keepRadiusModel = 0.0;
  double keepRadiusAngstrom = 0.0;

  bool hasGetNeighborListCallback = false;
  bool needParticleEnergy = false;
  bool needVirial = false;
  bool needParticleVirial = false;
  uint64_t cachedParamsKey = 0;

  // Cached species support/code indexed by atomic number Z (1..118).
  mutable std::array<bool, 119> speciesChecked{};
  mutable std::array<bool, 119> speciesSupported{};
  mutable std::array<int, 119> speciesCode{};

  // Reusable per-call scratch buffers (PerInstance reentrancy).
  mutable int numberOfParticlesInt = 0;
  mutable std::size_t nTotalParticles = 0;
  mutable std::vector<int> realSpeciesCodes;
  mutable std::vector<double> realFrac;
  mutable std::vector<double> wrappedPosAngstrom;
  mutable std::vector<double> coordsModel;
  mutable std::vector<int> particleSpeciesCodes;
  mutable std::vector<int> particleContributing;
  mutable std::vector<std::size_t> parentIndex;
  mutable double energyModel = 0.0;
  mutable std::vector<double> forcesModel;
  mutable std::vector<double> particleEnergyScratch;
  mutable std::array<double, 6> virialScratch{};
  mutable std::vector<double> particleVirialScratch;

  // CSR neighbour lists per list index k in [0, numNeighborLists).
  mutable std::vector<std::vector<std::size_t>> nlOffsets;
  mutable std::vector<std::vector<int>> nlNeighbors;

  // Spatial hash table scratch.
  mutable std::vector<int> hashHead;
  mutable std::vector<int> hashNext;
  mutable std::vector<std::int64_t> particleCell;

  explicit Impl(KIMConfig cfg) : config(std::move(cfg)) {
    if (config.model_name.empty()) {
      throw std::invalid_argument("KIMPot: model_name must not be empty");
    }

    int unitsAccepted = 0;
    {
      ScopedKimLogSilence silence;
      const int rc = KIM::Model::Create(
          KIM::NUMBERING::zeroBased, KIM::LENGTH_UNIT::A, KIM::ENERGY_UNIT::eV,
          KIM::CHARGE_UNIT::unused, KIM::TEMPERATURE_UNIT::unused,
          KIM::TIME_UNIT::unused, config.model_name, &unitsAccepted, &model);
      if (rc != 0 || model == nullptr) {
        if (model != nullptr) {
          KIM::Model::Destroy(&model);
        }
        throw std::runtime_error("KIMPot: failed to load OpenKIM model '" +
                                 config.model_name + "' (status " +
                                 std::to_string(rc) + ")");
      }
      model->PushLogVerbosity(KIM::LOG_VERBOSITY::silent);
    }

    KIM::LengthUnit lengthUnit;
    KIM::EnergyUnit energyUnit;
    KIM::ChargeUnit chargeUnit;
    KIM::TemperatureUnit tempUnit;
    KIM::TimeUnit timeUnit;
    model->GetUnits(&lengthUnit, &energyUnit, &chargeUnit, &tempUnit,
                    &timeUnit);
    lengthUnitName = lengthUnit.ToString();
    energyUnitName = energyUnit.ToString();
    modelLengthToAngstrom = lengthUnitToAngstrom(lengthUnit, config.model_name);
    angstromToModelLength = 1.0 / modelLengthToAngstrom;
    modelEnergyToEv = energyUnitToEv(energyUnit, config.model_name);
    modelForceToEvPerAngstrom = modelEnergyToEv * angstromToModelLength;

    model->GetInfluenceDistance(&rawInfluenceDistance);
    if (!std::isfinite(rawInfluenceDistance) || rawInfluenceDistance < 0.0) {
      throw std::runtime_error("KIMPot: model '" + config.model_name +
                               "' reported invalid influence distance");
    }
    influenceDistanceAngstrom = rawInfluenceDistance * modelLengthToAngstrom;

    const double *rawCutoffPtr = nullptr;
    const int *willNotReqPtr = nullptr;
    model->GetNeighborListPointers(&numNeighborLists, &rawCutoffPtr,
                                   &willNotReqPtr);
    if (numNeighborLists < 0) {
      throw std::runtime_error("KIMPot: model '" + config.model_name +
                               "' reported negative neighbour-list count");
    }
    const auto nLists = static_cast<std::size_t>(numNeighborLists);
    rawCutoffs.resize(nLists);
    cutoffsAngstrom.resize(nLists);
    cutoff2Model.resize(nLists);
    willNotReq.resize(nLists);
    nlOffsets.resize(nLists);
    nlNeighbors.resize(nLists);

    double maxNoncontribCutoffModel = 0.0;
    allWillNotReq = true;
    for (std::size_t k = 0; k < nLists; ++k) {
      const double c = rawCutoffPtr[k];
      if (!std::isfinite(c) || c < 0.0) {
        throw std::runtime_error("KIMPot: model '" + config.model_name +
                                 "' reported invalid cutoff at list " +
                                 std::to_string(k));
      }
      rawCutoffs[k] = c;
      cutoffsAngstrom[k] = c * modelLengthToAngstrom;
      const double cTol = c * kCutoffTol;
      cutoff2Model[k] = cTol * cTol;
      willNotReq[k] = (willNotReqPtr != nullptr) ? willNotReqPtr[k] : 0;
      if (willNotReq[k] == 0) {
        allWillNotReq = false;
        maxNoncontribCutoffModel = std::max(maxNoncontribCutoffModel, c);
      }
      maxCutoffModel = std::max(maxCutoffModel, c);
    }

    keepRadiusModel = std::max(rawInfluenceDistance,
                               maxCutoffModel + maxNoncontribCutoffModel);
    keepRadiusAngstrom = keepRadiusModel * modelLengthToAngstrom;

    {
      ScopedKimLogSilence silence;
      const int rc = model->ComputeArgumentsCreate(&computeArgs);
      if (rc != 0 || computeArgs == nullptr) {
        throw std::runtime_error(
            "KIMPot: ComputeArgumentsCreate failed for model '" +
            config.model_name + "' (status " + std::to_string(rc) + ")");
      }
      computeArgs->PushLogVerbosity(KIM::LOG_VERBOSITY::silent);
    }

    auto requireArgumentStatus = [&](const KIM::ComputeArgumentName &arg,
                                     const char *name) -> KIM::SupportStatus {
      KIM::SupportStatus status;
      const int rc = computeArgs->GetArgumentSupportStatus(arg, &status);
      if (rc != 0) {
        throw std::runtime_error("KIMPot: failed to query support status for " +
                                 std::string(name) + " on model '" +
                                 config.model_name + "'");
      }
      return status;
    };

    const KIM::SupportStatus energyStatus = requireArgumentStatus(
        KIM::COMPUTE_ARGUMENT_NAME::partialEnergy, "partialEnergy");
    if (energyStatus == KIM::SUPPORT_STATUS::notSupported) {
      throw std::runtime_error("KIMPot: model '" + config.model_name +
                               "' does not support partialEnergy");
    }
    const KIM::SupportStatus forcesStatus = requireArgumentStatus(
        KIM::COMPUTE_ARGUMENT_NAME::partialForces, "partialForces");
    if (forcesStatus == KIM::SUPPORT_STATUS::notSupported) {
      throw std::runtime_error("KIMPot: model '" + config.model_name +
                               "' does not support partialForces");
    }

    needParticleEnergy =
        requireArgumentStatus(KIM::COMPUTE_ARGUMENT_NAME::partialParticleEnergy,
                              "partialParticleEnergy") ==
        KIM::SUPPORT_STATUS::required;
    needVirial =
        requireArgumentStatus(KIM::COMPUTE_ARGUMENT_NAME::partialVirial,
                              "partialVirial") == KIM::SUPPORT_STATUS::required;
    needParticleVirial =
        requireArgumentStatus(KIM::COMPUTE_ARGUMENT_NAME::partialParticleVirial,
                              "partialParticleVirial") ==
        KIM::SUPPORT_STATUS::required;

    auto queryCallbackStatus = [&](const KIM::ComputeCallbackName &cb,
                                   const char *name) -> KIM::SupportStatus {
      KIM::SupportStatus status;
      const int rc = computeArgs->GetCallbackSupportStatus(cb, &status);
      if (rc != 0) {
        throw std::runtime_error(
            "KIMPot: failed to query callback status for " + std::string(name) +
            " on model '" + config.model_name + "'");
      }
      return status;
    };

    const KIM::SupportStatus dedrStatus = queryCallbackStatus(
        KIM::COMPUTE_CALLBACK_NAME::ProcessDEDrTerm, "ProcessDEDrTerm");
    if (dedrStatus == KIM::SUPPORT_STATUS::required) {
      throw std::runtime_error("KIMPot: model '" + config.model_name +
                               "' requires ProcessDEDrTerm, which is not "
                               "supported");
    }
    const KIM::SupportStatus d2edr2Status = queryCallbackStatus(
        KIM::COMPUTE_CALLBACK_NAME::ProcessD2EDr2Term, "ProcessD2EDr2Term");
    if (d2edr2Status == KIM::SUPPORT_STATUS::required) {
      throw std::runtime_error("KIMPot: model '" + config.model_name +
                               "' requires ProcessD2EDr2Term, which is not "
                               "supported");
    }

    const KIM::SupportStatus nlStatus = queryCallbackStatus(
        KIM::COMPUTE_CALLBACK_NAME::GetNeighborList, "GetNeighborList");
    hasGetNeighborListCallback =
        (nlStatus != KIM::SUPPORT_STATUS::notSupported);
    if (hasGetNeighborListCallback) {
      const int rc = computeArgs->SetCallbackPointer(
          KIM::COMPUTE_CALLBACK_NAME::GetNeighborList, KIM::LANGUAGE_NAME::cpp,
          reinterpret_cast<KIM::Function *>(&Impl::getNeighborListCallback),
          this);
      if (rc != 0) {
        throw std::runtime_error(
            "KIMPot: failed to register GetNeighborList callback for model '" +
            config.model_name + "' (status " + std::to_string(rc) + ")");
      }
    } else if (numNeighborLists > 0) {
      throw std::runtime_error("KIMPot: model '" + config.model_name +
                               "' declares neighbour lists but does not "
                               "support GetNeighborList");
    }

    Fnv1a hasher;
    hasher.str("KIMPot");
    hasher.u64(kKernelVersion);
    hasher.str(config.model_name);
    hasher.str(lengthUnitName);
    hasher.str(energyUnitName);
    hasher.f64(influenceDistanceAngstrom);
    hasher.u64(cutoffsAngstrom.size());
    for (const double c : cutoffsAngstrom) {
      hasher.f64(c);
    }
    cachedParamsKey = hasher.h;
  }

  ~Impl() {
    if (model != nullptr) {
      if (computeArgs != nullptr) {
        (void)model->ComputeArgumentsDestroy(&computeArgs);
      }
      KIM::Model::Destroy(&model);
    }
  }

  Impl(const Impl &) = delete;
  Impl &operator=(const Impl &) = delete;

  int resolveSpeciesCode(int z, std::size_t atomIndex) const {
    if (z < 1 || z > static_cast<int>(elements::symbols.size())) {
      throw std::invalid_argument("KIMPot: model '" + config.model_name +
                                  "' does not support species " +
                                  elements::label(z) + " (atom " +
                                  std::to_string(atomIndex) + ")");
    }
    const auto uz = static_cast<std::size_t>(z);
    if (!speciesChecked[uz]) {
      int supported = 0;
      int code = 0;
      const std::string sym(elements::symbols[uz - 1]);
      const int rc = model->GetSpeciesSupportAndCode(KIM::SpeciesName(sym),
                                                     &supported, &code);
      speciesChecked[uz] = true;
      speciesSupported[uz] = (rc == 0 && supported != 0);
      speciesCode[uz] = code;
    }
    if (!speciesSupported[uz]) {
      throw std::invalid_argument("KIMPot: model '" + config.model_name +
                                  "' does not support species " +
                                  elements::label(z) + " (atom " +
                                  std::to_string(atomIndex) + ")");
    }
    return speciesCode[uz];
  }

  void buildNeighborLists(std::size_t nReal, std::size_t nTotal) const {
    const auto nLists = static_cast<std::size_t>(numNeighborLists);
    for (std::size_t k = 0; k < nLists; ++k) {
      nlOffsets[k].assign(nTotal + 1, 0);
      nlNeighbors[k].clear();
    }
    if (nLists == 0 || !(maxCutoffModel > 0.0) || nTotal < 2) {
      return;
    }

    const std::size_t queryEnd = allWillNotReq ? nReal : nTotal;
    const double cellSize = maxCutoffModel * kCutoffTol;
    const double invCellSize = 1.0 / cellSize;

    bool useHash =
        (nTotal > kBruteForceThreshold) && std::isfinite(invCellSize);
    if (useHash) {
      particleCell.resize(3 * nTotal);
      for (std::size_t p = 0; p < nTotal; ++p) {
        for (std::size_t c = 0; c < 3; ++c) {
          const double scaled = coordsModel[3 * p + c] * invCellSize;
          if (!std::isfinite(scaled) || std::abs(scaled) > kMaxHashCoord) {
            useHash = false;
            break;
          }
          particleCell[3 * p + c] =
              static_cast<std::int64_t>(std::floor(scaled));
        }
        if (!useHash) {
          break;
        }
      }
    }

    if (!useHash) {
      for (std::size_t i = 0; i < queryEnd; ++i) {
        const double ix = coordsModel[3 * i];
        const double iy = coordsModel[3 * i + 1];
        const double iz = coordsModel[3 * i + 2];
        const bool isReal = (i < nReal);
        for (std::size_t j = 0; j < nTotal; ++j) {
          if (j == i) {
            continue;
          }
          const double dx = coordsModel[3 * j] - ix;
          const double dy = coordsModel[3 * j + 1] - iy;
          const double dz = coordsModel[3 * j + 2] - iz;
          const double r2 = dx * dx + dy * dy + dz * dz;
          for (std::size_t k = 0; k < nLists; ++k) {
            if ((isReal || willNotReq[k] == 0) && r2 <= cutoff2Model[k]) {
              nlNeighbors[k].push_back(static_cast<int>(j));
            }
          }
        }
        for (std::size_t k = 0; k < nLists; ++k) {
          nlOffsets[k][i + 1] = nlNeighbors[k].size();
        }
      }
    } else {
      std::size_t bucketCount = 16;
      while (bucketCount < 2 * nTotal) {
        bucketCount *= 2;
      }
      const std::size_t mask = bucketCount - 1;
      hashHead.assign(bucketCount, -1);
      hashNext.resize(nTotal);

      for (std::size_t p = 0; p < nTotal; ++p) {
        const std::size_t b = static_cast<std::size_t>(hashCellKey(
                                  particleCell[3 * p], particleCell[3 * p + 1],
                                  particleCell[3 * p + 2])) &
                              mask;
        hashNext[p] = hashHead[b];
        hashHead[b] = static_cast<int>(p);
      }

      for (std::size_t i = 0; i < queryEnd; ++i) {
        const double ix = coordsModel[3 * i];
        const double iy = coordsModel[3 * i + 1];
        const double iz = coordsModel[3 * i + 2];
        const std::int64_t cx = particleCell[3 * i];
        const std::int64_t cy = particleCell[3 * i + 1];
        const std::int64_t cz = particleCell[3 * i + 2];
        const bool isReal = (i < nReal);

        for (std::int64_t ox = -1; ox <= 1; ++ox) {
          const std::int64_t nx = cx + ox;
          for (std::int64_t oy = -1; oy <= 1; ++oy) {
            const std::int64_t ny = cy + oy;
            for (std::int64_t oz = -1; oz <= 1; ++oz) {
              const std::int64_t nz = cz + oz;
              const std::size_t b =
                  static_cast<std::size_t>(hashCellKey(nx, ny, nz)) & mask;
              for (int jInt = hashHead[b]; jInt >= 0;
                   jInt = hashNext[static_cast<std::size_t>(jInt)]) {
                const auto j = static_cast<std::size_t>(jInt);
                if (j == i || particleCell[3 * j] != nx ||
                    particleCell[3 * j + 1] != ny ||
                    particleCell[3 * j + 2] != nz) {
                  continue;
                }
                const double dx = coordsModel[3 * j] - ix;
                const double dy = coordsModel[3 * j + 1] - iy;
                const double dz = coordsModel[3 * j + 2] - iz;
                const double r2 = dx * dx + dy * dy + dz * dz;
                for (std::size_t k = 0; k < nLists; ++k) {
                  if ((isReal || willNotReq[k] == 0) && r2 <= cutoff2Model[k]) {
                    nlNeighbors[k].push_back(jInt);
                  }
                }
              }
            }
          }
        }
        for (std::size_t k = 0; k < nLists; ++k) {
          nlOffsets[k][i + 1] = nlNeighbors[k].size();
        }
      }
    }

    for (std::size_t k = 0; k < nLists; ++k) {
      const std::size_t endOff = nlNeighbors[k].size();
      for (std::size_t i = queryEnd; i < nTotal; ++i) {
        nlOffsets[k][i + 1] = endOff;
      }
    }
  }

  static int getNeighborListCallback(void *const dataObject,
                                     int const numberOfNeighborLists,
                                     double const *const /*cutoffs*/,
                                     int const neighborListIndex,
                                     int const particleNumber,
                                     int *const numberOfNeighbors,
                                     int const **const neighborsOfParticle) {
    const auto *const self = static_cast<const Impl *>(dataObject);
    if (self == nullptr || numberOfNeighbors == nullptr ||
        neighborsOfParticle == nullptr) {
      return 1;
    }
    if (numberOfNeighborLists != self->numNeighborLists ||
        neighborListIndex < 0 || neighborListIndex >= self->numNeighborLists) {
      return 1;
    }
    if (particleNumber < 0 ||
        static_cast<std::size_t>(particleNumber) >= self->nTotalParticles) {
      return 1;
    }
    const auto k = static_cast<std::size_t>(neighborListIndex);
    const auto p = static_cast<std::size_t>(particleNumber);
    const std::size_t begin = self->nlOffsets[k][p];
    const std::size_t end = self->nlOffsets[k][p + 1];
    *numberOfNeighbors = static_cast<int>(end - begin);
    *neighborsOfParticle =
        (end > begin) ? (self->nlNeighbors[k].data() + begin) : &kEmptyNeighbor;
    return 0;
  }
};

KIMPot::KIMPot(KIMConfig config)
    : Potential(PotType::KIM),
      impl_(std::make_unique<Impl>(std::move(config))) {}

KIMPot::KIMPot(std::string model_name)
    : KIMPot(KIMConfig{std::move(model_name)}) {}

KIMPot::~KIMPot() = default;

KIMPot::KIMPot(KIMPot &&other) noexcept = default;

KIMPot &KIMPot::operator=(KIMPot &&other) noexcept = default;

PotCaps KIMPot::caps() const noexcept {
  return {
      .reentrancy = Reentrancy::PerInstance, .periodic = true, .stress = true};
}

uint64_t KIMPot::paramsKey() const noexcept {
  return impl_ ? impl_->cachedParamsKey : 0;
}

const KIMConfig &KIMPot::config() const noexcept {
  return impl_ ? impl_->config : emptyConfig();
}

const std::string &KIMPot::modelName() const noexcept {
  return config().model_name;
}

double KIMPot::influenceDistance() const noexcept {
  return impl_ ? impl_->influenceDistanceAngstrom : 0.0;
}

const std::vector<double> &KIMPot::cutoffs() const noexcept {
  return impl_ ? impl_->cutoffsAngstrom : emptyCutoffs();
}

void KIMPot::forceImpl(const ForceInput &in, ForceOut *out) const {
  if (!impl_) {
    throw std::runtime_error("KIMPot: cannot evaluate a moved-from instance");
  }
  guardForceCall(in, out, /*needsCell=*/false);
  clearStress(out);
  requireFinitePositions(in, "KIMPot");

  const std::size_t nReal = in.nAtoms;
  if (nReal > static_cast<std::size_t>(std::numeric_limits<int>::max()) ||
      nReal > kMaxTotalParticles) {
    throw std::length_error("KIMPot: atom count exceeds supported limit");
  }

  if (in.box != nullptr) {
    for (std::size_t k = 0; k < 9; ++k) {
      if (!std::isfinite(in.box[k])) {
        throw std::invalid_argument(
            "KIMPot: periodic cell contains a non-finite entry");
      }
    }
  }

  impl_->realSpeciesCodes.resize(nReal);
  for (std::size_t i = 0; i < nReal; ++i) {
    impl_->realSpeciesCodes[i] = impl_->resolveSpeciesCode(in.atmnrs[i], i);
  }

  const std::array<bool, 3> origPeriodic =
      (in.box != nullptr) ? nlist::periodicRows(in.box)
                          : std::array<bool, 3>{false, false, false};
  const bool anyPeriodic =
      origPeriodic[0] || origPeriodic[1] || origPeriodic[2];
  const bool allPeriodic =
      origPeriodic[0] && origPeriodic[1] && origPeriodic[2];

  impl_->coordsModel.clear();
  impl_->particleSpeciesCodes.clear();
  impl_->particleContributing.clear();
  impl_->parentIndex.clear();

  if (!anyPeriodic) {
    nlist::requireSeparateAtoms(
        in.pos, nReal, nullptr,
        "KIMPot: the force is undefined for coincident atoms");

    impl_->coordsModel.resize(3 * nReal);
    impl_->particleSpeciesCodes = impl_->realSpeciesCodes;
    impl_->particleContributing.assign(nReal, 1);
    impl_->parentIndex.resize(nReal);
    for (std::size_t i = 0; i < nReal; ++i) {
      impl_->coordsModel[3 * i] = in.pos[3 * i] * impl_->angstromToModelLength;
      impl_->coordsModel[3 * i + 1] =
          in.pos[3 * i + 1] * impl_->angstromToModelLength;
      impl_->coordsModel[3 * i + 2] =
          in.pos[3 * i + 2] * impl_->angstromToModelLength;
      impl_->parentIndex[i] = i;
    }
  } else {
    const double closeRange = std::max(impl_->keepRadiusAngstrom, 1.0);
    const nlist::ClosedInput closed(in, closeRange);
    const ForceInput &eff = closed.get();
    const nlist::ReducedCell reduced = nlist::reduceCell(eff.box, origPeriodic);
    if (reduced.refused) {
      throw std::invalid_argument(std::string("KIMPot: ") +
                                  nlist::kRefusedCell);
    }

    nlist::requireSeparateAtoms(
        eff.pos, nReal, reduced.box.data(),
        "KIMPot: the force is undefined for coincident atoms");

    std::array<double, 3> margin{0.0, 0.0, 0.0};
    std::array<int, 3> extent{0, 0, 0};
    std::int64_t imageCount = 1;
    for (std::size_t a = 0; a < 3; ++a) {
      if (!origPeriodic[a]) {
        continue;
      }
      const double h = reduced.height[a];
      if (!(h > 0.0) || !std::isfinite(h)) {
        throw std::invalid_argument(
            "KIMPot: non-positive periodic face spacing");
      }
      margin[a] = (impl_->keepRadiusAngstrom / h) + kGhostMarginPad;
      const double shells = std::ceil(margin[a]);
      if (!std::isfinite(shells) ||
          shells > static_cast<double>(nlist::detail::kMaxImageExtent)) {
        throw std::invalid_argument(
            "KIMPot: image extent on axis " + std::to_string(a) +
            " exceeds cap " + std::to_string(nlist::detail::kMaxImageExtent));
      }
      extent[a] = static_cast<int>(shells);
      const std::int64_t span = 2 * static_cast<std::int64_t>(extent[a]) + 1;
      if (span < 1 || imageCount > nlist::detail::kMaxImageCount / span) {
        throw std::invalid_argument(
            "KIMPot: image count exceeds cap " +
            std::to_string(nlist::detail::kMaxImageCount));
      }
      imageCount *= span;
    }

    const auto &H = reduced.box;
    const auto &inv = reduced.inverse;

    impl_->realFrac.resize(3 * nReal);
    impl_->wrappedPosAngstrom.resize(3 * nReal);
    impl_->coordsModel.reserve(3 * nReal);
    impl_->particleSpeciesCodes.reserve(nReal);
    impl_->particleContributing.reserve(nReal);
    impl_->parentIndex.reserve(nReal);

    for (std::size_t i = 0; i < nReal; ++i) {
      const double rx = eff.pos[3 * i];
      const double ry = eff.pos[3 * i + 1];
      const double rz = eff.pos[3 * i + 2];
      double f[3];
      for (std::size_t a = 0; a < 3; ++a) {
        f[a] = rx * inv[a] + ry * inv[3 + a] + rz * inv[6 + a];
        if (!std::isfinite(f[a])) {
          throw std::invalid_argument(
              "KIMPot: non-finite fractional coordinate for atom " +
              std::to_string(i));
        }
        if (origPeriodic[a]) {
          f[a] -= std::floor(f[a]);
          if (f[a] >= 1.0) {
            f[a] = 0.0;
          }
        }
        impl_->realFrac[3 * i + a] = f[a];
      }
      const double wx = f[0] * H[0] + f[1] * H[3] + f[2] * H[6];
      const double wy = f[0] * H[1] + f[1] * H[4] + f[2] * H[7];
      const double wz = f[0] * H[2] + f[1] * H[5] + f[2] * H[8];
      impl_->wrappedPosAngstrom[3 * i] = wx;
      impl_->wrappedPosAngstrom[3 * i + 1] = wy;
      impl_->wrappedPosAngstrom[3 * i + 2] = wz;
      impl_->coordsModel.push_back(wx * impl_->angstromToModelLength);
      impl_->coordsModel.push_back(wy * impl_->angstromToModelLength);
      impl_->coordsModel.push_back(wz * impl_->angstromToModelLength);
      impl_->particleSpeciesCodes.push_back(impl_->realSpeciesCodes[i]);
      impl_->particleContributing.push_back(1);
      impl_->parentIndex.push_back(i);
    }

    if (impl_->keepRadiusAngstrom > 0.0) {
      for (int s0 = -extent[0]; s0 <= extent[0]; ++s0) {
        for (int s1 = -extent[1]; s1 <= extent[1]; ++s1) {
          for (int s2 = -extent[2]; s2 <= extent[2]; ++s2) {
            if (s0 == 0 && s1 == 0 && s2 == 0) {
              continue;
            }
            const double ds0 = static_cast<double>(s0);
            const double ds1 = static_cast<double>(s1);
            const double ds2 = static_cast<double>(s2);
            const double sx = ds0 * H[0] + ds1 * H[3] + ds2 * H[6];
            const double sy = ds0 * H[1] + ds1 * H[4] + ds2 * H[7];
            const double sz = ds0 * H[2] + ds1 * H[5] + ds2 * H[8];
            for (std::size_t i = 0; i < nReal; ++i) {
              if (origPeriodic[0]) {
                const double fp = impl_->realFrac[3 * i] + ds0;
                if (fp < -margin[0] || fp > 1.0 + margin[0]) {
                  continue;
                }
              }
              if (origPeriodic[1]) {
                const double fp = impl_->realFrac[3 * i + 1] + ds1;
                if (fp < -margin[1] || fp > 1.0 + margin[1]) {
                  continue;
                }
              }
              if (origPeriodic[2]) {
                const double fp = impl_->realFrac[3 * i + 2] + ds2;
                if (fp < -margin[2] || fp > 1.0 + margin[2]) {
                  continue;
                }
              }
              if (impl_->parentIndex.size() >= kMaxTotalParticles) {
                throw std::invalid_argument("KIMPot: total real and padding "
                                            "particle count exceeds cap");
              }
              const double gx = impl_->wrappedPosAngstrom[3 * i] + sx;
              const double gy = impl_->wrappedPosAngstrom[3 * i + 1] + sy;
              const double gz = impl_->wrappedPosAngstrom[3 * i + 2] + sz;
              impl_->coordsModel.push_back(gx * impl_->angstromToModelLength);
              impl_->coordsModel.push_back(gy * impl_->angstromToModelLength);
              impl_->coordsModel.push_back(gz * impl_->angstromToModelLength);
              impl_->particleSpeciesCodes.push_back(impl_->realSpeciesCodes[i]);
              impl_->particleContributing.push_back(0);
              impl_->parentIndex.push_back(i);
            }
          }
        }
      }
    }
  }

  const std::size_t nTotal = impl_->parentIndex.size();
  impl_->nTotalParticles = nTotal;
  impl_->numberOfParticlesInt = static_cast<int>(nTotal);
  impl_->buildNeighborLists(nReal, nTotal);

  impl_->energyModel = 0.0;
  impl_->forcesModel.assign(3 * nTotal, 0.0);

  auto setArg = [&](const KIM::ComputeArgumentName &arg, auto *ptr,
                    const char *name) {
    const int rc = impl_->computeArgs->SetArgumentPointer(arg, ptr);
    if (rc != 0) {
      throw std::runtime_error("KIMPot: SetArgumentPointer failed for " +
                               std::string(name) + " on model '" +
                               impl_->config.model_name + "' (status " +
                               std::to_string(rc) + ")");
    }
  };

  setArg(KIM::COMPUTE_ARGUMENT_NAME::numberOfParticles,
         &impl_->numberOfParticlesInt, "numberOfParticles");
  setArg(KIM::COMPUTE_ARGUMENT_NAME::particleSpeciesCodes,
         impl_->particleSpeciesCodes.data(), "particleSpeciesCodes");
  setArg(KIM::COMPUTE_ARGUMENT_NAME::particleContributing,
         impl_->particleContributing.data(), "particleContributing");
  setArg(KIM::COMPUTE_ARGUMENT_NAME::coordinates, impl_->coordsModel.data(),
         "coordinates");
  setArg(KIM::COMPUTE_ARGUMENT_NAME::partialEnergy, &impl_->energyModel,
         "partialEnergy");
  setArg(KIM::COMPUTE_ARGUMENT_NAME::partialForces, impl_->forcesModel.data(),
         "partialForces");

  if (impl_->needParticleEnergy) {
    impl_->particleEnergyScratch.assign(nTotal, 0.0);
    setArg(KIM::COMPUTE_ARGUMENT_NAME::partialParticleEnergy,
           impl_->particleEnergyScratch.data(), "partialParticleEnergy");
  }
  if (impl_->needVirial) {
    impl_->virialScratch.fill(0.0);
    setArg(KIM::COMPUTE_ARGUMENT_NAME::partialVirial,
           impl_->virialScratch.data(), "partialVirial");
  }
  if (impl_->needParticleVirial) {
    impl_->particleVirialScratch.assign(6 * nTotal, 0.0);
    setArg(KIM::COMPUTE_ARGUMENT_NAME::partialParticleVirial,
           impl_->particleVirialScratch.data(), "partialParticleVirial");
  }

  int allPresent = 0;
  impl_->computeArgs->AreAllRequiredArgumentsAndCallbacksPresent(&allPresent);
  if (allPresent == 0) {
    throw std::runtime_error(
        "KIMPot: missing required KIM compute arguments or callbacks for "
        "model '" +
        impl_->config.model_name + "'");
  }

  const int rc = impl_->model->Compute(impl_->computeArgs);
  if (rc != 0) {
    throw std::runtime_error("KIMPot: KIM::Model::Compute failed for model '" +
                             impl_->config.model_name + "' (status " +
                             std::to_string(rc) + ")");
  }

  out->energy = impl_->energyModel * impl_->modelEnergyToEv;
  out->variance = 0.0;
  std::fill(out->F, out->F + 3 * nReal, 0.0);
  const double fScale = impl_->modelForceToEvPerAngstrom;
  for (std::size_t p = 0; p < nTotal; ++p) {
    const std::size_t parent = impl_->parentIndex[p];
    out->F[3 * parent] += impl_->forcesModel[3 * p] * fScale;
    out->F[3 * parent + 1] += impl_->forcesModel[3 * p + 1] * fScale;
    out->F[3 * parent + 2] += impl_->forcesModel[3 * p + 2] * fScale;
  }

  if (allPeriodic && in.compute_stress) {
    const double vol = cellVolume(in.box);
    if (vol > 0.0) {
      double w[3][3] = {};
      for (std::size_t p = 0; p < nTotal; ++p) {
        const double rx = impl_->coordsModel[3 * p];
        const double ry = impl_->coordsModel[3 * p + 1];
        const double rz = impl_->coordsModel[3 * p + 2];
        const double fx = impl_->forcesModel[3 * p];
        const double fy = impl_->forcesModel[3 * p + 1];
        const double fz = impl_->forcesModel[3 * p + 2];
        w[0][0] -= rx * fx;
        w[0][1] -= rx * fy;
        w[0][2] -= rx * fz;
        w[1][0] -= ry * fx;
        w[1][1] -= ry * fy;
        w[1][2] -= ry * fz;
        w[2][0] -= rz * fx;
        w[2][1] -= rz * fy;
        w[2][2] -= rz * fz;
      }
      const double eScale = impl_->modelEnergyToEv;
      const double acc[6] = {
          w[0][0] * eScale,
          w[1][1] * eScale,
          w[2][2] * eScale,
          0.5 * (w[1][2] + w[2][1]) * eScale,
          0.5 * (w[0][2] + w[2][0]) * eScale,
          0.5 * (w[0][1] + w[1][0]) * eScale,
      };
      publishCauchyStress(out, acc, vol);
    }
  }
}

} // namespace rgpot
