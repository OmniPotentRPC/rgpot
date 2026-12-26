#pragma once
// MIT License
// Copyright 2023--present rgpot developers

/**
 * @brief Buckingham exp-6 pair potential.
 *
 * The pair energy is A exp(-r/rho) - C/r^6 inside a cutoff, the form of
 * LAMMPS pair_style buck. Energies are eV and lengths are Angstrom.
 * A non-empty pair list selects coefficients by atomic number. An empty
 * list uses one coefficient for every pair and does not read atomic
 * numbers.
 *
 * The cutoff must be positive and finite. As r goes to 0 the r^-6
 * attraction and the r^-8 force are undefined. A non-finite energy or
 * force, including two atoms on one point, throws std::domain_error.
 */

// clang-format off
#include <cstdint>
#include <vector>
// clang-format on

#include "rgpot/Locality.hpp"
#include "rgpot/ParamHash.hpp"
#include "rgpot/PerAtom.hpp"
#include "rgpot/Potential.hpp"
#include "rgpot/nlist/Neighbours.hpp"

namespace rgpot {

/**
 * @brief Parameters of the Buckingham pair potential.
 *
 * Plain aggregate. An empty @c pairs list applies @c A, @c rho and @c C
 * to every pair. A non-empty list replaces those three fields: each
 * @c Pair names one unordered species pair.
 */
struct BuckinghamConfig {
  /// One species pair. @c z1 and @c z2 are atomic numbers, order does not
  /// matter, and a second entry for the same unordered pair is an error.
  struct Pair {
    int z1 = 0;
    int z2 = 0;
    double A = 0.0;   //!< Prefactor of the exponential (eV).
    double rho = 1.0; //!< Range of the exponential (Angstrom).
    double C = 0.0;   //!< Prefactor of the attraction (eV Angstrom^6).
  };

  double cutoff = 10.0; //!< Truncation distance (Angstrom).
  double A = 0.0;       //!< Uniform exponential prefactor (eV).
  double rho = 1.0;     //!< Uniform exponential range (Angstrom).
  double C = 0.0;       //!< Uniform attraction prefactor (eV Angstrom^6).
  /// When true, subtract the pair energy at @c cutoff. The force is the
  /// derivative of the unshifted pair energy.
  bool shift = false;
  std::vector<Pair>
      pairs; //!< Species coefficients. Empty selects the uniform fields.
};

/**
 * @class BuckinghamPot
 * @brief Pairwise Buckingham potential with a hard cutoff.
 * @ingroup rgpot_potentials
 */
class BuckinghamPot : public Potential<BuckinghamPot> {
public:
  /// Uniform zero pair, cutoff 10 Angstrom, no shift.
  BuckinghamPot();

  /**
   * @brief Constructs the potential from @p c.
   * @param c Cutoff, uniform coefficients or a species list, and the shift
   * flag.
   * @throws std::invalid_argument when the cutoff is not positive and
   * finite, a range is not positive, a coefficient is not finite, an
   * atomic number is not positive, or one unordered species pair is
   * listed twice.
   */
  explicit BuckinghamPot(const BuckinghamConfig &c);

  [[nodiscard]] const BuckinghamConfig &config() const noexcept {
    return m_config;
  }

  [[nodiscard]] uint64_t paramsKey() const noexcept override {
    return m_paramsKey;
  }

  [[nodiscard]] PotCaps caps() const noexcept override {
    return {.reentrancy = Reentrancy::PerInstance, .stress = true};
  }

  /// Pairs count out to the cutoff. The cutoff is always positive.
  [[nodiscard]] Locality locality() const noexcept {
    return {.cutoff = m_cutoff, .pairwise = true};
  }

  void forceImpl(const ForceInput &in, ForceOut *out) const override;

  /// forceImpl plus each pair energy and virial split half to each atom.
  void forcePerAtom(const ForceInput &in, ForceOut *out,
                    const PerAtomOut &atoms) const;

private:
  /// Bump when the kernel numerics change, so stale cache entries die.
  static constexpr uint64_t kKernelVersion = 4;

  /// True when a periodic face is narrower than twice the cutoff.
  /// Equality stays on the stored-list kernel.
  [[nodiscard]] bool cutoffPastHalfFace(const double *box) const noexcept;

  void computeAllImages(const ForceInput &in, ForceOut *out,
                        const PerAtomOut *atoms) const;

  struct Coeff {
    double A = 0.0;
    double rho = 1.0;
    double C = 0.0;
    double shift = 0.0;
    bool present = false;
  };

  void compute(const ForceInput &in, ForceOut *out,
               const PerAtomOut *atoms) const;

  /// Index of @p z in m_z, or -1.
  [[nodiscard]] int typeOf(int z) const;

  [[nodiscard]] static double bareEnergy(const Coeff &c, double r);
  [[nodiscard]] static Coeff coefficient(double A, double rho, double C,
                                         bool shift, double cutoff);

  BuckinghamConfig m_config;
  double m_cutoff = 0.0;
  double m_cutoff2 = 0.0;
  uint64_t m_paramsKey = 0;
  bool m_uniform = true;
  std::vector<int> m_z;
  std::vector<Coeff> m_coeff;
  nlist::Mode mode_ = nlist::Mode::Auto;
  mutable nlist::Neighbours neighbours_;
};

} // namespace rgpot
