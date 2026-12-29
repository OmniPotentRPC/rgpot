#pragma once
// MIT License
// Copyright 2023--present rgpot developers

/**
 * @brief C++ faces for the Fortran 2018 potential kernels.
 *
 * Each kernel exposes one `bind(c)` entry taking flat buffers and
 * returning a status. Those entries stay inside librgpot: `forceImpl` is
 * defined out of line, and the archive holding the Fortran objects is
 * linked with `--exclude-libs`, so no Fortran symbol reaches the dynamic
 * table and consumers reach the kernels only through these classes.
 *
 * Each instance owns a Fortran workspace (rgpot_workspace.f90): its own
 * neighbour table. The builder keeps that list between calls and rebuilds
 * it only when an atom leaves the Verlet skin. The kernels also keep an
 * error message. The kernels
 * carry no other state, so instances evaluate on separate threads at once
 * (`Reentrancy::PerInstance`), and multi-image callers keep one instance
 * per image (`perImageInstances`) so each table follows one geometry
 * instead of every image rebuilding a shared one.
 *
 * A kernel answers for its own elements only. An atomic number that a
 * one-element kernel has no parameters for throws std::invalid_argument
 * before the kernel runs, in a single call and in a batch. forceImpl and
 * energyAndGradient also take a null species pointer: it names no element,
 * and the atoms count as the kernel's own. operator() and forceBatch refuse
 * it.
 */

#include <cstdint>

#include "rgpot/ForceStructs.hpp"
#include "rgpot/Potential.hpp"
#include "rgpot/Tersoff/TersoffSiC.hpp"
#include "rgpot/pot_caps.hpp"
#include "rgpot/pot_types.hpp"

namespace rgpot {
namespace fortranpots {

/// Owner of one Fortran workspace handle. Copies get a workspace of their
/// own, so a cloned potential never shares a neighbour table.
class FortranWorkspace {
public:
  FortranWorkspace();
  ~FortranWorkspace();
  FortranWorkspace(const FortranWorkspace &);
  FortranWorkspace &operator=(const FortranWorkspace &);
  FortranWorkspace(FortranWorkspace &&) = delete;
  FortranWorkspace &operator=(FortranWorkspace &&) = delete;
  [[nodiscard]] void *get() const noexcept { return m_handle; }

private:
  void *m_handle;
};

/// @p Range is @c kRange, the distance beyond which two atoms do not
/// interact, in Angstrom.
#define RGPOT_FORTRAN_POT_CLASS(ClassName, PotTypeValue, Range)                \
  class ClassName : public Potential<ClassName> {                              \
  public:                                                                      \
    static constexpr double kRange = Range;                                    \
    ClassName() : Potential(PotType::PotTypeValue) {}                          \
    void forceImpl(const ForceInput &in, ForceOut *out) const override;        \
    [[nodiscard]] PotCaps caps() const noexcept override {                     \
      return {.reentrancy = Reentrancy::PerInstance,                           \
              .perImageInstances = true};                                      \
    }                                                                          \
    /* Version of the numerics. The result cache keys on it. */                \
    [[nodiscard]] uint64_t paramsKey() const noexcept override { return 4; }   \
                                                                               \
  private:                                                                     \
    FortranWorkspace m_ws;                                                     \
  }

/// Environment-dependent interatomic potential for silicon (PotType::EDIP).
/// When ForceInput::compute_stress is set, the call publishes the Cauchy
/// stress sigma = (1/V) dE/dε in eV/Angstrom^3, the convention of
/// stress.hpp. A force-only call leaves has_stress at 0.
class EDIPPot : public Potential<EDIPPot> {
public:
  /// Distance beyond which two atoms do not interact, in Angstrom.
  static constexpr double kRange = 3.1213820;
  EDIPPot() : Potential(PotType::EDIP) {}
  void forceImpl(const ForceInput &in, ForceOut *out) const override;
  /// Batched forces, energy and optional stress, with the same opt-in flag.
  void forceBatchImpl(const ForceBatch &batch) const override;
  [[nodiscard]] PotCaps caps() const noexcept override {
    return {.reentrancy = Reentrancy::PerInstance,
            .perImageInstances = true,
            .stress = true};
  }
  /// Version of the numerics. The result cache keys on it.
  [[nodiscard]] uint64_t paramsKey() const noexcept override { return 4; }

private:
  FortranWorkspace m_ws;
};

/// Embedded-atom aluminium (PotType::EAMAl), atomic number 13.
/// When ForceInput::compute_stress is set, the call publishes the Cauchy
/// stress sigma = (1/V) dE/dε in eV/Angstrom^3, the convention of
/// stress.hpp. A force-only call skips the virial and leaves has_stress
/// at 0.
class EAMAlPot : public Potential<EAMAlPot> {
public:
  /// Distance beyond which two atoms do not interact, in Angstrom.
  static constexpr double kRange = 7.1;
  EAMAlPot() : Potential(PotType::EAMAl) {}
  void forceImpl(const ForceInput &in, ForceOut *out) const override;
  [[nodiscard]] PotCaps caps() const noexcept override {
    return {.reentrancy = Reentrancy::PerInstance,
            .perImageInstances = true,
            .stress = true};
  }
  /// Version of the numerics. The result cache keys on it.
  [[nodiscard]] uint64_t paramsKey() const noexcept override { return 3; }

private:
  FortranWorkspace m_ws;
};

/// Fe-He embedded atom (PotType::FeHe).
/// When ForceInput::compute_stress is set, the call publishes the Cauchy
/// stress sigma = (1/V) dE/dε in eV/Angstrom^3, the convention of
/// stress.hpp. A force-only call skips the virial and leaves has_stress
/// at 0.
class FeHePot : public Potential<FeHePot> {
public:
  /// Distance beyond which two atoms do not interact, in Angstrom.
  static constexpr double kRange = 5.4;
  FeHePot() : Potential(PotType::FeHe) {}
  void forceImpl(const ForceInput &in, ForceOut *out) const override;
  [[nodiscard]] PotCaps caps() const noexcept override {
    return {.reentrancy = Reentrancy::PerInstance,
            .perImageInstances = true,
            .stress = true};
  }
  /// Version of the numerics. The result cache keys on it.
  [[nodiscard]] uint64_t paramsKey() const noexcept override { return 2; }

private:
  FortranWorkspace m_ws;
};

/// Without a cutoff: each leg takes its nearest image.
RGPOT_FORTRAN_POT_CLASS(WaterHPot, WaterH, 0.0);

#undef RGPOT_FORTRAN_POT_CLASS

/// Lenosky silicon (PotType::LenoskySi), atomic number 14.
/// When ForceInput::compute_stress is set, the call publishes the Cauchy
/// stress sigma = (1/V) dE/dε in eV/Angstrom^3, the convention of
/// stress.hpp. forceBatch uses the same flag for each system.
/// A force-only call skips the virial and leaves has_stress at 0.
class LenoskyPot : public Potential<LenoskyPot> {
public:
  /// Distance beyond which two atoms do not interact, in Angstrom.
  static constexpr double kRange = 4.5;
  LenoskyPot() : Potential(PotType::LenoskySi) {}
  void forceImpl(const ForceInput &in, ForceOut *out) const override;
  /// Batched forces, energy and optional stress, with the same opt-in flag.
  void forceBatchImpl(const ForceBatch &batch) const override;
  [[nodiscard]] PotCaps caps() const noexcept override {
    return {.reentrancy = Reentrancy::PerInstance,
            .perImageInstances = true,
            .stress = true};
  }
  /// Version of the numerics. The result cache keys on it.
  [[nodiscard]] uint64_t paramsKey() const noexcept override { return 3; }

private:
  FortranWorkspace m_ws;
};

/// Copper-hydrogen EAM (PotType::CuH2), with the analytic Hessian-vector
/// product of rgpot_cuh2.f90.
/// When ForceInput::compute_stress is set, the call publishes the
/// Cauchy stress sigma = (1/V) dE/dε in eV/Angstrom^3, the convention
/// of stress.hpp. A force-only call skips the virial and leaves
/// has_stress at 0.
class CuH2Pot : public Potential<CuH2Pot> {
public:
  /// Distance beyond which two atoms do not interact, in Angstrom.
  static constexpr double kRange = 6.1;
  CuH2Pot() : Potential(PotType::CuH2) {}
  void forceImpl(const ForceInput &in, ForceOut *out) const override;
  /// @f$H v@f$ from the pair, density and embedding second derivatives.
  /// @a v and @a hv hold @c 3*in.nAtoms doubles.
  void hessianVectorImpl(const ForceInput &in, const double *v,
                         double *hv) const override;
  [[nodiscard]] PotCaps caps() const noexcept override {
    return {.reentrancy = Reentrancy::PerInstance,
            .perImageInstances = true,
            .stress = true,
            .analyticHvp = true};
  }
  /// Version of the numerics. The result cache keys on it.
  [[nodiscard]] uint64_t paramsKey() const noexcept override { return 2; }

private:
  FortranWorkspace m_ws;
};

/// Stillinger-Weber silicon (PotType::SWSi), atomic number 14. Epsilon is eOn's
/// 2.16826 * 1.06767385 = 2.3149945 eV, not the published 2.16723920 eV
/// of PotType::SWSi1985. Their ratio is 1.068176741337. The factor
/// 1.06767385 is untraced; see rgpot_sw.f90.
class SWPot : public Potential<SWPot> {
public:
  /// Distance beyond which two atoms do not interact, in Angstrom.
  static constexpr double kRange = 1.8 * 2.0951;
  SWPot() : Potential(PotType::SWSi) {}
  /// Forces and energy. When ForceInput::compute_stress is set, the
  /// call also publishes the Cauchy stress sigma = (1/V) dE/dε in
  /// eV/Angstrom^3, the convention of stress.hpp.
  /// A force-only call leaves has_stress at 0.
  void forceImpl(const ForceInput &in, ForceOut *out) const override;
  /// Batched forces, energy and optional stress, with the same opt-in flag.
  void forceBatchImpl(const ForceBatch &batch) const override;
  [[nodiscard]] PotCaps caps() const noexcept override {
    return {.reentrancy = Reentrancy::PerInstance,
            .perImageInstances = true,
            .stress = true};
  }
  /// Version of the numerics. The result cache keys on it.
  [[nodiscard]] uint64_t paramsKey() const noexcept override { return 3; }

private:
  FortranWorkspace m_ws;
};

/// Tersoff silicon (PotType::TersoffSi). All-silicon calls, and a null
/// species pointer, use the Fortran gather. Any other atomic number
/// uses the 1989 silicon-carbon kernel. There is no second PotType.
/// When ForceInput::compute_stress is set, periodic all-silicon calls
/// compute the Cauchy stress sigma = (1/V) dE/dε in eV/Angstrom^3 on the
/// gather path, and mixed-species calls compute it in TersoffSiC.
/// Force-only calls skip the virial and leave has_stress at 0.
/// A null species pointer is the all-silicon gather, including when stress
/// is requested. It does not throw. PotentialHandle rejects a null species
/// tensor before the kernel, with status RGPOT_INVALID_PARAMETER.
class TersoffPot : public Potential<TersoffPot> {
public:
  /// Distance beyond which two atoms do not interact, in Angstrom.
  static constexpr double kRange = 3.0;
  TersoffPot() : Potential(PotType::TersoffSi) {}
  void forceImpl(const ForceInput &in, ForceOut *out) const override;
  [[nodiscard]] PotCaps caps() const noexcept override {
    return {.reentrancy = Reentrancy::PerInstance,
            .perImageInstances = true,
            .stress = true};
  }
  /// Version of the numerics. The result cache keys on it.
  [[nodiscard]] uint64_t paramsKey() const noexcept override { return 3; }

  /// Held list for the calls that reach the 1989 kernel, as
  /// TersoffSiC::setHeldSkin. The gather keeps its own neighbour table.
  void setHeldSkin(double skin) { m_sic.setHeldSkin(skin); }

private:
  FortranWorkspace m_ws;
  TersoffSiC m_sic;
};

} // namespace fortranpots
} // namespace rgpot
