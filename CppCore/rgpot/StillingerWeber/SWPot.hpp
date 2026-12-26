#pragma once
// MIT License
// Copyright 2023--present rgpot developers

/**
 * @brief Stillinger-Weber potential with a parameter table.
 *
 * The energy is the two-body and three-body form of F. H. Stillinger and
 * T. A. Weber, Phys. Rev. B 31, 5262 (1985), doi:10.1103/PhysRevB.31.5262,
 * with one row per ordered triplet of atomic numbers. The columns are the
 * ones LAMMPS reads for pair_style sw. Energies are eV and lengths are
 * Angstrom. StillingerWeberSi stays the fixed 1985 silicon kernel.
 *
 * A pair is added while visiting the atom with the lower index. The
 * angle term is counted once at its centre. The neighbour cutoff is the
 * largest pair cutoff a*sigma. A cell with a face spacing of at most twice
 * that length is summed over every image in range, an atom's own images
 * included, so the result is the full periodic sum in every cell. An edge
 * of length zero in a cell at right angles is an open direction. A
 * positive tol is accepted and is not applied, so the interaction runs out
 * to a*sigma.
 *
 * One thread, and fewer than 64 atoms, keep the sum serial. A
 * TeamThreshold on the calling thread can replace that 64-atom count.
 * More threads from 64 atoms keep a separate force, energy and virial
 * buffer per slice and add those slices in slice order. With one
 * thread the values match that serial sum bit for bit. A result that
 * is not finite is refused before the caller buffers are written.
 */

#include <cstdint>
#include <iosfwd>
#include <string>
#include <vector>

#include "rgpot/Locality.hpp"
#include "rgpot/PerAtom.hpp"
#include "rgpot/Potential.hpp"
#include "rgpot/nlist/Neighbours.hpp"

namespace rgpot {

namespace nlist {
class ThreeBodyNeighbours;
} // namespace nlist

/**
 * @brief Parameters of the Stillinger-Weber potential.
 *
 * Plain aggregate. @c triplets holds every ordered triplet of the atomic
 * numbers that appear. @c three_body is true unless the angle term is
 * switched off.
 */
struct StillingerWeberConfig {
  /// One ordered triplet. @c center, @c j and @c k are atomic numbers.
  /// A row with @c j == @c k carries the pair parameters of that pair.
  struct Triplet {
    int center = 0;
    int j = 0;
    int k = 0;
    double epsilon = 0.0;    //!< Energy scale (eV).
    double sigma = 0.0;      //!< Length scale (Angstrom).
    double a = 0.0;          //!< Reduced cutoff. The pair ends at a*sigma.
    double lambda = 0.0;     //!< Three-body strength, dimensionless.
    double gamma = 0.0;      //!< Three-body screening, dimensionless.
    double cos_theta0 = 0.0; //!< Cosine of the ideal angle.
    double A = 0.0;          //!< Pair prefactor, dimensionless.
    double B = 0.0;          //!< Weight of the repulsive (sigma/r)^p term.
    double p = 0.0;          //!< Repulsive exponent.
    double q = 0.0;          //!< Attractive exponent.
    double tol = 0.0;        //!< Accepted and not applied.
  };

  std::vector<Triplet> triplets;
  /// When false, every angle coefficient is treated as zero and the
  /// locality is pairwise. The stored rows are not rewritten.
  bool three_body = true;

  /// Reads a LAMMPS sw file. Blank lines and lines whose first non-space
  /// character is '#' are dropped. Each remaining line is
  /// elem1 elem2 elem3 epsilon sigma a lambda gamma cos(theta0) A B p q tol.
  /// An element is a symbol in the printed case, or a positive integer.
  /// The end of the file is not a read failure. A failure before that
  /// end throws, so a short read does not return a partial table.
  /// @throws std::invalid_argument when the file cannot be read, a line is
  /// not that row, or the file has no rows.
  [[nodiscard]] static StillingerWeberConfig fromFile(const std::string &path,
                                                      bool three_body = true);

  /// Reads the same columns from @p input. The end of the stream is not
  /// a read failure. A failure before that end throws.
  /// @throws std::invalid_argument when the stream cannot be read, a line
  /// is not that row, or the stream has no rows.
  [[nodiscard]] static StillingerWeberConfig fromStream(std::istream &input,
                                                        bool three_body = true);
};

/**
 * @class StillingerWeberPot
 * @brief Stillinger-Weber potential with pair and angle terms.
 * @ingroup rgpot_potentials
 */
class StillingerWeberPot : public Potential<StillingerWeberPot> {
public:
  /**
   * @brief Constructs the potential from @p c.
   * @param c The triplet table and the three-body flag.
   * @throws std::invalid_argument when the table is empty, a coefficient
   * is not finite, a coefficient that must be non-negative is negative,
   * a cosine is outside [-1, 1], a pair row has a sigma or an a that is
   * not positive, an atomic number is not positive, a triplet is repeated,
   * an ordered triplet of the atomic numbers that appear is missing, the
   * two pair rows of one species pair differ, the two angle rows of one
   * ordered neighbour pair differ, or more than 32 atomic numbers appear.
   */
  explicit StillingerWeberPot(const StillingerWeberConfig &c);

  [[nodiscard]] const StillingerWeberConfig &config() const noexcept { return m_config; }

  [[nodiscard]] uint64_t paramsKey() const noexcept override { return m_paramsKey; }

  [[nodiscard]] PotCaps caps() const noexcept override {
    return {.reentrancy = Reentrancy::PerInstance, .stress = true};
  }

  /// The largest pair cutoff. With the angle term, a full list of reach 2.
  /// Without it, a pairwise list.
  [[nodiscard]] Locality locality() const noexcept {
    if (m_three) {
      return {.cutoff = m_cutoff, .full = true, .reach = 2};
    }
    return {.cutoff = m_cutoff, .pairwise = true};
  }

  void setNeighbourMode(nlist::Mode mode) noexcept { mode_ = mode; }

  void forceImpl(const ForceInput &in, ForceOut *out) const override;

  /// forceImpl plus pair energies split in half and angle energies split
  /// in thirds. The per-atom virial sums to -V times the Cauchy stress.
  void forcePerAtom(const ForceInput &in, ForceOut *out, const PerAtomOut &atoms) const;

private:
  /// Bump when the kernel numerics change, so stale cache entries die.
  static constexpr uint64_t kKernelVersion = 2;
  /// Distinct atomic numbers the table may name.
  static constexpr int kMaxElements = 32;

  struct PairRow {
    double epsilon = 0.0;
    double sigma = 0.0;
    double a = 0.0;
    double gamma = 0.0;
    double A = 0.0;
    double B = 0.0;
    double p = 0.0;
    double q = 0.0;
    double cut = 0.0;
    double cut2 = 0.0;
  };

  struct TriRow {
    double lambda_epsilon = 0.0;
    double cos0 = 0.0;
  };

  struct Screen {
    bool live = false;
    double f2 = 0.0;
    double dedr = 0.0;
    double gexp = 0.0;
    double dgdr = 0.0;
  };

  static Screen evalPair(const PairRow &row, double r);

  void compute(const ForceInput &in, ForceOut *out, const PerAtomOut *atoms) const;

  /// Atoms in `[begin, end)` into the scratch buffers. `strain` is six
  /// Voigt components, or null. A non-finite image displacement sets
  /// `badPosition` and adds no further term.
  void accumulateRange(const nlist::ThreeBodyNeighbours &partners, int begin,
                       int end, const int *type, double *force, double &energy,
                       double *strain, double *atomEnergy, double *atomVirial,
                       bool &badPosition) const;

  [[nodiscard]] int typeOf(int z) const;

  StillingerWeberConfig m_config;
  std::vector<int> m_z;
  std::vector<PairRow> m_pair;
  std::vector<TriRow> m_tri;
  double m_cutoff = 0.0;
  bool m_three = true;
  uint64_t m_paramsKey = 0;
  nlist::Mode mode_ = nlist::Mode::Auto;
  mutable nlist::Neighbours neighbours_;
};

} // namespace rgpot
