#pragma once
// MIT License
// Copyright 2023--present rgpot developers

/**
 * @brief Born-Mayer-Huggins pair potential.
 *
 * The pair energy is A exp((sigma - r) / rho) - C / r^6 + D / r^8 inside
 * a cutoff, the form of LAMMPS pair_style born. Energies are eV and
 * lengths are Angstrom. Coulomb is not part of this pair. A non-empty
 * pair list selects coefficients by atomic number. An empty list uses
 * one coefficient for every pair and does not read atomic numbers.
 *
 * A zero C or D omits that inverse power, so it cannot turn a finite
 * exponential into a non-finite value. The constructor rejects a cutoff
 * at which the pair energy or the pair force is not finite, whether or
 * not shift is set. A non-finite energy, force or stress throws
 * std::domain_error.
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
 * @brief Parameters of the Born-Mayer-Huggins pair.
 *
 * Plain aggregate. An empty @c pairs list applies @c A, @c rho, @c sigma,
 * @c C and @c D to every pair. A non-empty list replaces those five
 * fields: each @c Pair names one unordered species pair.
 */
struct BornConfig {
  /// One species pair. @c z1 and @c z2 are atomic numbers, order does not
  /// matter, and a second entry for the same unordered pair is an error.
  struct Pair {
    int z1 = 0;
    int z2 = 0;
    double A = 0.0;     //!< Prefactor of the exponential (eV).
    double rho = 1.0;   //!< Softness of the exponential (Angstrom).
    double sigma = 0.0; //!< Length in the exponential (Angstrom).
    double C = 0.0;     //!< Coefficient of r to the minus 6 (eV Angstrom^6).
    double D = 0.0;     //!< Coefficient of r to the minus 8 (eV Angstrom^8).
  };

  double cutoff = 10.0; //!< Truncation distance (Angstrom).
  double A = 6.08;      //!< Uniform exponential prefactor (eV).
  double rho = 0.317;   //!< Uniform exponential softness (Angstrom).
  double sigma = 2.340; //!< Uniform exponential length (Angstrom).
  double C = 24.18;     //!< Uniform r^-6 coefficient (eV Angstrom^6).
  double D = 11.51;     //!< Uniform r^-8 coefficient (eV Angstrom^8).
  /// When true, subtract the pair energy at @c cutoff. The force is the
  /// derivative of the unshifted pair energy.
  bool shift = false;
  std::vector<Pair>
      pairs; //!< Species coefficients. Empty selects the uniform fields.
};

/**
 * @class BornPot
 * @brief Pairwise Born-Mayer-Huggins potential with a hard cutoff.
 * @ingroup rgpot_potentials
 */
class BornPot : public Potential<BornPot> {
public:
  /// LAMMPS pair_style born example coefficients, cutoff 10 Angstrom, no shift.
  BornPot();

  /**
   * @brief Constructs the potential from @p c.
   * @param c Cutoff, uniform coefficients or a species list, and the shift
   * flag.
   * @throws std::invalid_argument when the cutoff is not positive, a used
   * rho is not positive or has no finite reciprocal, a coefficient is not
   * finite, the energy or the force at the cutoff is not finite, an atomic
   * number is not positive, or one unordered species pair is listed twice.
   */
  explicit BornPot(const BornConfig &c);

  [[nodiscard]] const BornConfig &config() const noexcept { return m_config; }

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
    double sigma = 0.0;
    double C = 0.0;
    double D = 0.0;
    double rhoinv = 1.0;
    double shift = 0.0;
    bool present = false;
  };

  void compute(const ForceInput &in, ForceOut *out,
               const PerAtomOut *atoms) const;

  /// Index of @p z in m_z, or -1.
  [[nodiscard]] int typeOf(int z) const;

  [[nodiscard]] static Coeff coefficient(double A, double rho, double sigma,
                                         double C, double D, bool shift,
                                         double cutoff);

  BornConfig m_config;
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
