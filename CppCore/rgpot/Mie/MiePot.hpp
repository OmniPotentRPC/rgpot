#pragma once
// MIT License
// Copyright 2023--present rgpot developers

/**
 * @brief Mie pair potential.
 *
 * The pair energy is C epsilon ((sigma/r)^n - (sigma/r)^m) inside a
 * cutoff, the form of LAMMPS pair_style mie/cut. Energies are eV and
 * lengths are Angstrom. A non-empty pair list selects coefficients by
 * atomic number. An empty list uses one coefficient for every pair and
 * does not read atomic numbers.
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
 * @brief Parameters of the Mie pair potential.
 *
 * Plain aggregate. An empty @c pairs list applies @c epsilon, @c sigma,
 * @c n and @c m to every pair. A non-empty list replaces those four
 * fields: each @c Pair names one unordered species pair.
 */
struct MieConfig {
  /// One species pair. @c z1 and @c z2 are atomic numbers, order does not
  /// matter, and a second entry for the same unordered pair is an error.
  struct Pair {
    int z1 = 0;
    int z2 = 0;
    double epsilon = 0.0; //!< Well depth (eV).
    double sigma = 1.0;   //!< Finite diameter (Angstrom).
    double n = 12.0;      //!< Repulsive exponent.
    double m = 6.0;       //!< Attractive exponent.
  };

  double cutoff = 10.0; //!< Truncation distance (Angstrom).
  double epsilon = 0.0; //!< Uniform well depth (eV).
  double sigma = 1.0;   //!< Uniform finite diameter (Angstrom).
  double n = 12.0;      //!< Uniform repulsive exponent.
  double m = 6.0;       //!< Uniform attractive exponent.
  /// When true, subtract the pair energy at @c cutoff. The force is the
  /// derivative of the unshifted pair energy.
  bool shift = false;
  std::vector<Pair>
      pairs; //!< Species coefficients. Empty selects the uniform fields.
};

/**
 * @class MiePot
 * @brief Pairwise Mie potential with a hard cutoff.
 * @ingroup rgpot_potentials
 */
class MiePot : public Potential<MiePot> {
public:
  /// Uniform zero well, 12-6 exponents, cutoff 10 Angstrom, no shift.
  MiePot();

  /**
   * @brief Constructs the potential from @p c.
   * @param c Cutoff, uniform coefficients or a species list, and the shift
   * flag.
   * @throws std::invalid_argument when the cutoff is not positive or not
   * finite, when a diameter is not positive, when m is not positive, when
   * an exponent pair is not ordered, when a coefficient is not finite,
   * when the pair prefactor is not finite, when the energy at the cutoff
   * is not finite and the shift is on, when an atomic number is not
   * positive, or when one unordered species pair is listed twice. Uniform
   * coefficients are checked even when a species list is set.
   */
  explicit MiePot(const MieConfig &c);

  [[nodiscard]] const MieConfig &config() const noexcept { return m_config; }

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
  static constexpr uint64_t kKernelVersion = 2;

  /// True when a periodic face is narrower than twice the cutoff.
  /// Equality stays on the stored-list kernel.
  [[nodiscard]] bool cutoffPastHalfFace(const double *box) const noexcept;

  void computeAllImages(const ForceInput &in, ForceOut *out,
                        const PerAtomOut *atoms) const;

  struct Coeff {
    double epsilon = 0.0;
    double sigma = 1.0;
    double n = 12.0;
    double m = 6.0;
    double prefactor = 0.0;
    double shift = 0.0;
    bool present = false;
  };

  void compute(const ForceInput &in, ForceOut *out,
               const PerAtomOut *atoms) const;

  /// Index of @p z in m_z, or -1.
  [[nodiscard]] int typeOf(int z) const;

  [[nodiscard]] static double bareEnergy(const Coeff &c, double r);
  [[nodiscard]] static Coeff coefficient(double epsilon, double sigma, double n,
                                         double m, bool shift, double cutoff);

  MieConfig m_config;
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
