#pragma once
// MIT License
// Copyright 2023--present rgpot developers

#include <cstdint>
#include <limits>
#include <string>
#include <vector>

#include <xtb.h>

#include "rgpot/EvalFlags.hpp"
#include "rgpot/FusedSettings.hpp"
#include "rgpot/Potential.hpp"
#include "rgpot/XTBPot/XTBConfig.hpp"

namespace rgpot {

/**
 * Linked GFN-xTB pot (NEEDED libxtb).
 *
 * libxtb exposes a stable **ISO_C_BINDING** C API (``xtb.h``): opaque
 * ``xtb_TEnvironment`` / ``xtb_TCalculator`` / ``xtb_TMolecule`` /
 * ``xtb_TResults`` handles with explicit create/update/destroy. We test and
 * use that C contract—not free-form Fortran ABI. Each ``XTBPot`` owns its
 * handles. The first force builds the molecule. Later forces call
 * ``xtb_updateMolecule`` and keep the SCC wavefunction in the results
 * object while no atom moves by more than ``XTBConfig::warm_move``
 * (1 Angstrom unless changed) and the HOMO-LUMO gap stays at or above
 * ``XTBConfig::warm_min_gap`` (1 eV unless changed). A larger move, a
 * smaller gap, a new composition, or ``reset()`` drops that object so the
 * next single point uses xtb's own guess. An SCC that does not converge
 * never seeds another one. ``xtb_releaseOutput`` is called on create (library
 * recommendation for multi-env processes). Do not share one instance across
 * threads; distinct instances may be used from different threads if the loaded
 * libxtb build is reentrant for independent handle sets.
 *
 * For hosts that must not NEEDED libxtb, use ``XTBDlopen`` +
 * ``libxtb_engine.so`` instead (always built; no ``-Dwith_xtb`` required).
 */
class XTBPot : public Potential<XTBPot> {
public:
  /// Periodic methods accept a null or all-zero box as an isolated molecule.
  static constexpr bool kCellOptional = true;

  XTBPot();
  explicit XTBPot(const XTBConfig &config);
  ~XTBPot();

  XTBPot(const XTBPot &) = delete;
  XTBPot &operator=(const XTBPot &) = delete;

  /// Drop the stored SCC wavefunction. The calculator stays. The next
  /// force starts from xtb's own guess, even when the geometry is unchanged.
  void reset();

  /// Replace the displacement guard. Zero or a negative value disables reuse.
  void setWarmMove(double angstrom);

  [[nodiscard]] double warmMove() const noexcept;

  /// Replace the frontier gap guard, in eV. Zero or a negative value
  /// reuses the wavefunction at any gap.
  void setWarmMinGap(double ev);

  [[nodiscard]] double warmMinGap() const noexcept;

  /// True when the last successful force reused the previous wavefunction.
  [[nodiscard]] bool reusedWavefunction() const noexcept;

  /// Turn the smeared-occupation rescue of a nonconverged SCC on or off.
  /// Applied by the next force.
  void setSccRescue(bool enabled);

  [[nodiscard]] bool sccRescue() const noexcept;

  /// @c eval_flags bits of the last successful force. Zero before the
  /// first one and after @c reset(). A call that an attached result cache
  /// answers runs no force and leaves the bits alone.
  [[nodiscard]] std::uint64_t lastEvalFlags() const noexcept;

  /// Replace the numerical accuracy level. Applied by the next force.
  void setAccuracy(double accuracy);

  /// Replace the electronic temperature, in kelvin. Applied by the next
  /// force.
  void setElectronicTemperature(double kelvin);

  /// Replace the SCC iteration budget. Applied by the next force.
  void setMaxIterations(int iterations);

  [[nodiscard]] const XTBConfig &config() const noexcept { return m_config; }

  /**
   * Settings that change the answer at a fixed geometry: charge, spin,
   * accuracy, electronic temperature, SCC iteration budget, and the method
   * and libxtb API version as the engine build. @c PotentialHandle installs
   * them as the key of its fused cache. After a setter above, call
   * @c PotentialHandle::sync_fused_settings so a failure stored at the
   * current positions is evaluated again.
   */
  [[nodiscard]] FusedSettingsSpec fusedSettings() const;

  /// Every setting that changes the answer at a fixed geometry, the SCC
  /// rescue switch included, read when asked, so a setter above moves the
  /// result cache to another key.
  [[nodiscard]] uint64_t paramsKey() const noexcept override;

  /**
   * @throws SccNotConverged when the SCC does not converge, the rescue
   *         included when it is enabled, or reaches only states with a charge of several
   *         electrons on one atom that no second start confirms.
   * @throws Gfn2AfterGfn0 when an xtb before 6.8.0 has loaded GFN0 in this
   *         process and GFN2 is to be loaded.
   * @throws std::invalid_argument when @c in.compute_stress is set (libxtb
   *         returns no usable virial for isolated molecules or periodic GFN
   *         methods, so the potential reports the missing capability instead
   *         of publishing a zero stress), or when a periodic cell has
   *         non-finite entries or zero volume.
   * @throws std::runtime_error for every other failure.
   */
  void forceImpl(const ForceInput &in, ForceOut *out) const override;

  /// Native handles are per-instance; concurrent use needs one instance
  /// per thread. GFN0-xTB and GFN-FF run 3D periodic with a positive-volume
  /// box, and GFN1-xTB does as well on libxtb before 6.8.0 (API < 20000).
  /// xtb 6.8.0 removed native periodic GFN1-xTB, and GFN2-xTB always runs
  /// isolated because libxtb lacks multipoles under periodic boundaries.
  [[nodiscard]] PotCaps caps() const noexcept override {
    const bool periodic =
        m_config.method == GFNMethod::GFNFF ||
        m_config.method == GFNMethod::GFN0xTB ||
        (m_config.method == GFNMethod::GFN1xTB && xtb_getAPIVersion() < 20000);
    return {.reentrancy = Reentrancy::PerInstance, .periodic = periodic};
  }

private:
  XTBConfig m_config;

  mutable xtb_TEnvironment m_env = nullptr;
  mutable xtb_TCalculator m_calc = nullptr;
  mutable xtb_TMolecule m_mol = nullptr;
  mutable xtb_TResults m_res = nullptr;
  mutable bool m_initialized = false;
  mutable bool m_periodic[3] = {false, false, false}; //!< Axes of m_mol.
  mutable bool m_has_wavefunction = false;
  mutable bool m_last_reused = false;
  mutable bool m_has_previous_box = false;
  mutable std::uint64_t m_last_flags = 0;
  mutable double m_warm_move = 1.0;
  mutable double m_warm_min_gap = 1.0;
  //! HOMO-LUMO gap of the stored wavefunction, eV.
  mutable double m_gap = std::numeric_limits<double>::infinity();
  mutable double m_box_bohr[9] = {};     //!< Lattice passed to m_mol, bohr.
  mutable double m_previous_box[9] = {}; //!< Last host cell, Angstrom.
  mutable std::vector<double> m_pos_bohr; //!< Preallocated position buffer.
  mutable std::vector<double> m_previous; //!< Last host coordinates, Angstrom.
  mutable std::vector<int> m_numbers;
  mutable std::vector<double> m_orbital_buffer;

  void initHandles() const;
  //! Returns what xtb reports when the load fails, and nothing otherwise.
  std::string loadParametrisation() const;
  void freshResults() const;
  void discardAfterFailure() const;
  /// HOMO-LUMO gap of the results object in eV. Infinite when the method
  /// has no orbitals.
  double frontierGap() const;
  /// One xtb single point. On failure the environment log is read, which
  /// clears it, and the message is stored in ``error`` when given.
  bool singlepoint(std::string *error) const;
  /// True when the results object holds a GFN1 or GFN2 state with an
  /// impossible charge on one atom, or with next to no gap and a charge of
  /// more than 1.5 e on one atom. ``charge`` gets that charge when given.
  bool doubtfulState(double *charge) const;
  /// True when ``charge`` means more than two extra electrons on one atom.
  bool impossibleCharge(double charge) const;
  /// An SCC that failed, or that ``converged`` to a doubtful state, is
  /// retried with smeared occupation from xtb's own guess, then evaluated
  /// again at the configured temperature. The hot single point is only a
  /// guess. Against an impossible charge the wavefunction of the stretched
  /// molecule is tried as the guess first. A doubtful state is kept only
  /// when every start that converges reaches it and its charges are
  /// possible. False leaves the caller to discard the handles, and ``error``
  /// then says which state was refused.
  bool rescueScc(bool converged, std::string *error) const;
};

} // namespace rgpot
