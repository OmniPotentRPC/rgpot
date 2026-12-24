#pragma once
// MIT License
// Copyright 2023--present rgpot developers

/**
 * @file TersoffSiC.hpp
 * @author rgpot Developers
 * @date 2026-10-26
 * @brief Tersoff Si-C potential, 1989 parameters and the 1990 erratum.
 *
 * J. Tersoff, Phys. Rev. B 39, 5566 (1989),
 * doi:10.1103/PhysRevB.39.5566, and the erratum Phys. Rev. B 41, 3248
 * (1990), doi:10.1103/PhysRevB.41.3248.2. The erratum sets carbon B to
 * 3.4674e2 eV (346.74 eV) and d to 4.3484. Carbon beta is dimensionless
 * and is the Table I value, not an erratum correction.
 * This class is the 1989 kernel behind PotType::TersoffSi. TersoffPot
 * calls it when any atomic number is not 14. An all-silicon call on
 * this class still evaluates the silicon column, which matches the
 * Fortran gather. There is no PotType::TersoffSiC.
 */

#include <cstddef>
#include <cstdint>

#include "rgpot/Potential.hpp"
#include "rgpot/Staged.hpp"
#include "rgpot/nlist/HalfShell.hpp"
#include "rgpot/nlist/Neighbours.hpp"

namespace rgpot {

/**
 * @brief Tersoff potential for silicon, carbon, and silicon-carbide.
 * @ingroup rgpot_potentials
 *
 * Atomic numbers are 14 and 6. One call evaluates a whole configuration.
 * @c energyAndGradientBatch evaluates many configurations that share a
 * cell and a species list.
 */
class TersoffSiC : public Potential<TersoffSiC> {
public:
  static constexpr double kChiSiC = 0.9776;

  /// Angular parameters of one element. Index 0 is carbon, 1 is silicon.
  struct Species {
    double c, d, h, n, beta, gamma;
    double c2, d2, beta_n;
  };
  /// Mixed pair. big_a and big_b are the repulsive and attractive amplitudes.
  struct Pair {
    double lambda1, lambda2, big_a, big_b, rin, rout;
  };

  TersoffSiC();

  [[nodiscard]] PotCaps caps() const noexcept override {
    // neighbours_ is kept between calls. A positive held skin adds a
    // second list that also cannot be shared.
    return {.reentrancy = Reentrancy::PerInstance,
            .perImageInstances = m_held.skin > 0.0,
            .stress = true};
  }

  [[nodiscard]] uint64_t paramsKey() const noexcept override {
    return m_paramsKey;
  }

  /// The bond order of a neighbour needs that neighbour's full list, so
  /// the copies reach twice the widest taper. Silicon's outer cutoff is
  /// the widest.
  [[nodiscard]] Locality locality() const noexcept;

  /// Staged.hpp: a three body kernel has no densities to exchange.
  void densityStage(const HalfList &list, double *densities) const {
    (void)list;
    (void)densities;
  }

  /// Staged.hpp: owned centres on a full list. Each directed bond keeps
  /// the one half already in the 1989 sum. With newton on, forces written
  /// on copies are for the host to reverse sum.
  void forceStage(const HalfList &list, const double *densities, double *forces,
                  StageTally *tally) const;

  /// Forces, energy and the Cauchy stress sigma = (1/V) dE/dε in
  /// eV/Angstrom^3, the convention of stress.hpp. The virial sums each
  /// bond vector times the energy gradient with respect to it. A cell with
  /// a face spacing of at most twice the cutoff is summed over every image
  /// in range, an atom's own images included.
  void forceImpl(const ForceInput &in, ForceOut *out) const override;

  /**
   * @brief Keep one Verlet list across forceImpl calls.
   * @param skin Extra search distance, Angstrom. Zero, the default,
   *        uses the internal list, with a skin of one fifth of the
   *        cutoff (none in Stream mode). A positive skin reuses the pairs
   *        until an atom has moved by more than skin/2 since the last
   *        build, or the cell or the atom count changes. The instance then
   *        reports perImageInstances. A cell summed over its images keeps
   *        no list.
   */
  void setHeldSkin(double skin);

  /// Auto, Stored and Stream all use the shared neighbour layer. The
  /// bonds of an atom are summed in the order of its partners in each.
  void setNeighbourMode(nlist::Mode mode) noexcept { mode_ = mode; }

  /// Atoms from which a call adds its terms atom by atom in index order,
  /// on any thread count: the least in kTeamFrom.
  static constexpr std::size_t kTeamMinAtoms = 28;
  /// Atoms from which a team of two threads opens, of three, and of four
  /// or more: the smallest clusters from which each took at most nine
  /// tenths of the one-thread time in thread_count_bench.
  static constexpr TeamFrom kTeamFrom{80, kTeamMinAtoms, kTeamMinAtoms};

  /// True when the last energy or force call kept the Verlet list. A cell
  /// with a face spacing of at most twice the cutoff is summed over its
  /// images without a list.
  [[nodiscard]] bool listReused() const noexcept {
    return neighbours_.reused();
  }

  /// The list forceImpl keeps. Not built until a call with a positive skin,
  /// and not after a call that sums over images.
  [[nodiscard]] const nlist::NeighborList &heldList() const noexcept {
    return m_held;
  }

  /**
   * @brief Energy and dE/dx for one configuration.
   * @param positions Row-major coordinates, Angstrom.
   * @param atomic_numbers Length n_atoms. 14 is silicon, 6 is carbon.
   * @param box Row-major cell, Angstrom. Periodic in every direction.
   * @param n_atoms Atom count.
   * @param energy Receives the energy, eV.
   * @param gradient Receives dE/dx, eV/Angstrom. The force is its negation.
   * @param neighbors Optional Verlet list. Null uses the internal list,
   *        with a skin of one fifth of the cutoff (none in Stream mode). A list
   *        is reused while each atom has moved by at most half its skin and
   *        the cell is unchanged.
   */
  void energyAndGradient(const double *positions, const int *atomic_numbers,
                         const double *box, std::size_t n_atoms, double *energy,
                         double *gradient,
                         nlist::NeighborList *neighbors = nullptr) const;

  /**
   * @brief Energy and dE/dx for configurations that share a cell.
   * @param n_config Number of configurations.
   * @param positions n_config blocks of n_atoms * 3 coordinates.
   * @param atomic_numbers Species shared by every configuration.
   * @param box Cell shared by every configuration.
   * @param n_atoms Atom count of each configuration.
   * @param energies Length n_config.
   * @param gradients Length n_config * n_atoms * 3.
   *
   * A configuration is spread across the thread team when this potential
   * would not open a team for it. @c teamSize decides, from
   * @c kTeamMinAtoms and @c kTeamFrom. Each configuration is evaluated
   * on one thread and on its own neighbour list. A configuration that
   * would open a team stays on the calling thread, so that team is not
   * nested and a spread worker does not open one. The bits match that
   * serial loop.
   */
  void energyAndGradientBatch(std::size_t n_config, const double *positions,
                              const int *atomic_numbers, const double *box,
                              std::size_t n_atoms, double *energies,
                              double *gradients) const;

private:
  /// scale +1 writes forces, scale -1 writes dE/dx. A non-null strain
  /// gains dE/dε in eV, in the Voigt order of stress.hpp.
  /// @c cells is the neighbour scratch for this call. The caller owns it
  /// and does not share it with another thread.
  void evaluate(const double *positions, const int *atomic_numbers,
                const double *box, std::size_t n_atoms, double *energy,
                double *acc, double scale, nlist::NeighborList *neighbors,
                double *strain, nlist::Neighbours &cells) const;

  Species m_species[2]{};
  Pair m_pair[2][2]{};
  uint64_t m_paramsKey{0};
  nlist::Mode mode_ = nlist::Mode::Auto;
  mutable nlist::NeighborList m_held;
  mutable nlist::Neighbours neighbours_;
};

} // namespace rgpot
