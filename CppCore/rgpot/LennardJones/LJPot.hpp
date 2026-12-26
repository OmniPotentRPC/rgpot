#pragma once
// MIT License
// Copyright 2023--present rgpot developers

/**
 * @brief Header file for the Lennard-Jones potential class.
 *
 * This file defines the @c LJPot class, which implements a standard  12-6
 * Lennard-Jones potential with a shifted cutoff for use in  atomic simulations.
 */

// clang-format off
#include <cmath>
#include <cstdint>
#include <utility>
#include <vector>
#include <stdexcept>
// clang-format on
#include "rgpot/Locality.hpp"
#include "rgpot/PairSwitch.hpp"
#include "rgpot/ParamHash.hpp"
#include "rgpot/PerAtom.hpp"
#include "rgpot/Potential.hpp"
#include "rgpot/Staged.hpp"
#include "rgpot/stress.hpp"
#include "rgpot/nlist/Neighbours.hpp"
#include "rgpot/types/AtomMatrix.hpp"

namespace rgpot {

/**
 * @brief Parameters for the shifted 12-6 Lennard-Jones potential.
 *
 * Plain aggregate with inline defaults: the parameter convention for
 * every classical potential (construct with designated initializers).
 */
struct LJConfig {
  double u0 = 1.0;      //!< Well depth (eV).
  double cutoff = 15.0; //!< Truncation distance (Angstrom).
  double psi = 1.0;     //!< Zero-crossing distance (Angstrom).
  /// Width (Angstrom) of the C^2 quintic switch (PairSwitch.hpp) that
  /// takes each pair term to zero over [cutoff - switch_width, cutoff].
  /// 0 keeps the shifted truncation, whose force jumps at the cutoff.
  double switch_width = 0.0;
  /// Add the analytic continuum long-range tail correction to the energy,
  /// the Cauchy stress and the per-atom outputs of @c forceImpl and
  /// @c forcePerAtom on a fully periodic cell. It assumes a uniform fluid
  /// (g(r) = 1) from @c cutoff - @c switch_width outward, and turns the
  /// shift off (Allen and Tildesley; LAMMPS `pair_modify tail yes`; OpenMM
  /// `setUseDispersionCorrection`). With a switch, the correction also adds
  /// back the part of the bare 12-6 term that the switch removes inside
  /// [cutoff - switch_width, cutoff], so the corrected result approximates
  /// the untruncated, unswitched fluid. The constructor then throws
  /// @c std::invalid_argument unless @c switch_width < @c cutoff. Because
  /// the tail correction depends on the global cell volume and total atom
  /// count, @c locality() reports no finite range and @c densityStage /
  /// @c forceStage throw @c std::invalid_argument when @c tail_correction
  /// is enabled.
  bool tail_correction = false;
};

/**
 * @class LJPot
 * @brief Implementation of a shifted 12-6 Lennard-Jones potential.
 * @ingroup rgpot_potentials
 */
class LJPot : public Potential<LJPot> {
public:
  LJPot() : LJPot(LJConfig{}) {}

  explicit LJPot(const LJConfig &c);

  ~LJPot() override;
  LJPot(const LJPot &) = default;
  LJPot &operator=(const LJPot &) = default;
  LJPot(LJPot &&) noexcept = default;
  LJPot &operator=(LJPot &&) noexcept = default;

  [[nodiscard]] const LJConfig &config() const noexcept { return m_config; }

  [[nodiscard]] PotCaps caps() const noexcept override {
    return {.reentrancy = Reentrancy::SharedInstance,
            .stress = true,
            .analyticHvp = true,
            .analyticHessian = true,
            .adHessian = true,
            .adHvp = true};
  }

  [[nodiscard]] uint64_t paramsKey() const noexcept override {
    return m_paramsKey;
  }

  /// Pairs count out to the cutoff unless tail_correction adds a whole-cell
  /// continuum term; a cutoff <= 0 has no pairs.
  [[nodiscard]] Locality locality() const noexcept {
    if (m_config.tail_correction || !(cuttOffR > 0.0)) {
      return {};
    }
    return {.cutoff = cuttOffR, .pairwise = true};
  }

  /**
   * @brief Computes the forces and energy for a given configuration.
   * @param in Structure containing coordinates and cell info.
   * @param out Pointer to the results structure.
   * @return Void.
   */
  void forceImpl(const ForceInput &in, ForceOut *out) const override;

  /**
   * @brief Analytic Hessian-vector product @f$H v@f$.
   *
   * The pairs, images, shift or switch of @c forceImpl, each pair image
   * adding @f$K (v_i - v_j)@f$ to atom @c i and its negative to @c j, with
   * @f$K = \phi'' \hat d \hat d^T + (\phi' / r)(I - \hat d \hat d^T)@f$.
   * Two atoms on one point throw @c std::domain_error, as the energy does.
   * @a v and @a hv hold @c 3*in.nAtoms doubles. A cell at least twice the
   * cutoff wide takes its pairs from the calling thread's kept neighbour
   * list, as in @c forceImpl. A narrower face walks every image inside the
   * cutoff. One instance may serve any number of threads.
   */
  void hessianVectorImpl(const ForceInput &in, const double *v,
                         double *hv) const override;

  /**
   * @brief Dense analytic Hessian.
   *
   * The pairs and pair derivatives of @c hessianVectorImpl, each pair
   * adding its block @f$K@f$ (PairHessian.hpp) to the diagonal blocks of
   * its atoms and @f$-K@f$ to the two off-diagonal ones. @a h holds
   * @f$(3N)^2@f$ doubles, row-major, and is written symmetric to the last
   * bit. Coincident atoms throw @c std::domain_error.
   */
  void hessianImpl(const ForceInput &in, double *h) const override;

  /**
   * @brief Dense Hessian from dual numbers.
   *
   * The pairs of @c hessianImpl, with each block built from @f$g_s@f$ and
   * @f$g_{ss}@f$ of @c lj::pairEnergy evaluated on @c ad::Dual2 at
   * @f$s = r^2@f$, so the energy kernel is differentiated instead of its
   * hand-written derivatives.
   */
  void hessianAdImpl(const ForceInput &in, double *h) const override;

  /// @f$H v@f$ from the dual-number blocks of @c hessianAdImpl.
  void hessianVectorAdImpl(const ForceInput &in, const double *v,
                           double *hv) const override;

  /// forceImpl plus each pair energy and virial split half to each atom.
  void forcePerAtom(const ForceInput &in, ForceOut *out,
                    const PerAtomOut &atoms) const;

  /// Staged.hpp: a pair potential has no densities. Throws
  /// std::invalid_argument when tail_correction is enabled.
  void densityStage(const HalfList &list, double *densities) const;

  /// Staged.hpp: the pair terms of forceImpl on a host's list. Throws
  /// std::invalid_argument when tail_correction is enabled.
  void forceStage(const HalfList &list, const double *densities, double *forces,
                  StageTally *tally) const;

  void setNeighbourMode(nlist::Mode mode) noexcept { mode_ = mode; }

  /// Atoms from which a call adds its terms atom by atom in index order,
  /// on any thread count: the least in kTeamFrom.
  static constexpr std::size_t kTeamMinAtoms = 40;
  /// Atoms from which a team of two threads opens, of three, and of four
  /// or more: the smallest clusters from which each took at most nine
  /// tenths of the one-thread time in thread_count_bench. A team evaluates
  /// each pair twice, and no team of two did.
  static constexpr TeamFrom kTeamFrom{kNoTeam, 768, kTeamMinAtoms};

  /// True when the last force call on this thread kept the Verlet list.
  /// The test is half the skin, the same predicate as `nlist::Builder::update`.
  [[nodiscard]] bool listReused() const noexcept;

  /// Pair indices this potential kept on this thread. Zero in a streaming
  /// call: the pair term runs inside the cell walk and no half-list is
  /// copied out.
  [[nodiscard]] std::size_t retainedPairs() const noexcept;

private:
  /// Bump when the kernel numerics change, so stale cache entries die.
  static constexpr uint64_t kKernelVersion = 4;

  void compute(const ForceInput &in, ForceOut *out,
               const PerAtomOut *atoms) const;

  /// True when a periodic face is narrower than twice the cutoff.
  /// Equality stays on the stored-list kernel.
  [[nodiscard]] bool cutoffPastHalfFace(const double *box) const noexcept;

  /// The stored list callers observe. Released when there is no distinct
  /// pair, otherwise updated as the wide-cell force path updates it.
  void noteNeighbours(const ForceInput &in) const;

  void computeAllImages(const ForceInput &in, ForceOut *out,
                        const PerAtomOut *atoms) const;
  void hessianVectorAllImages(const ForceInput &in, const double *v,
                              double *hv) const;
  void hessianAllImages(const ForceInput &in, double *h) const;
  void hessianAdAllImages(const ForceInput &in, double *h) const;
  void hessianVectorAdAllImages(const ForceInput &in, const double *v,
                                double *hv) const;

  /// Adds the continuum tail correction to @p energy and, when stress is
  /// requested, to @p stress.
  void addTail(const ForceInput &in, double &energy, StressAccumulator &stress,
               const PerAtomOut *atoms) const;

  double u0;       //!< Well depth parameter.
  double cuttOffR; //!< Distance beyond which potential is truncated.
  double psi;      //!< Distance at which the inter-particle potential is zero.
  double cuttOffU; //!< Potential energy value at the cutoff distance.
  LJConfig m_config;
  QuinticSwitch m_switch{}; //!< In use when m_config.switch_width != 0.
  uint64_t m_paramsKey{0};
  nlist::Mode mode_ = nlist::Mode::Auto;
  /// Never updated. Its generation() names this object in the per-thread
  /// lists the force calls keep, and is new on every copy and move.
  mutable nlist::Neighbours neighbours_;
};

} // namespace rgpot
