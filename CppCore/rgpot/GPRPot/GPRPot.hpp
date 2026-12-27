#pragma once
// MIT License
// Copyright 2023--present rgpot developers

/**
 * @file GPRPot.hpp
 * @brief A Gaussian-process model of a potential energy surface behind the
 * Potential interface, through gpridge.
 *
 * libgpridge owns the covariance functions, the hyperparameter fit and the
 * linear algebra. This frontend opens the library at run time, hands it the
 * rows of a training archive or of a trained-state file, and returns the
 * posterior mean as energy and forces, with the posterior variance of the
 * energy in ForceOut::variance. Nothing here links gpridge.
 *
 * The covariance of the energies at x and y is squared exponential in the
 * inverse interatomic distances,
 *
 *   k(x, y) = s^2 exp(-sum_p (1/r_p(x) - 1/r_p(y))^2 / l_p^2),
 *
 * over the pairs p of atoms of which at least one moves, with one length
 * scale l_p for each pair of atom types. Its derivatives are the covariances
 * of the Cartesian gradients: O.-P. Koistinen, V. Ásgeirsson, A. Vehtari and
 * H. Jónsson, J. Chem. Theory Comput. 15, 6738 (2019),
 * doi:10.1021/acs.jctc.9b00692. That paper divides by 2 l_p^2, so a length
 * scale here is sqrt(2) times the one it reports.
 *
 * The process describes what the prior mean leaves of the training data,
 * standardized with the mean and the standard deviation of its energies. The
 * diagonal of the covariance takes the noise and the jitter.
 *
 * A model belongs to one list of atoms. A call passes the atoms of the
 * training data, in that order, and moves the atoms that moved there.
 */

#include "rgpot/Potential.hpp"

#include <cstddef>
#include <cstdint>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

namespace rgpot {

/// Process of the fit.
enum class GPRProcess : std::uint8_t {
  Gaussian,
  StudentT, ///< Signal variance marginalized over an inverse-gamma prior.
};

/// Objective of the hyperparameter fit.
enum class GPRFitObjective : std::uint8_t {
  MaximumAPosteriori, ///< Marginal likelihood times the length-scale priors.
  MarginalLikelihood, ///< Marginal likelihood alone; also fits the noise.
};

/// Mean the process corrects.
enum class GPRPriorMean : std::uint8_t {
  Constant, ///< Mean of the training energies.
  ZBL,      ///< Ziegler-Biersack-Littmark screened nuclear repulsion.
  Morse,    ///< Morse pair terms.
};

/// Factorization behind the predictions.
enum class GPRPosteriorSolver : std::uint8_t {
  LibraryDefault,
  HsSvd, ///< Stable basis of the Gaussian kernel.
  Cholesky,
};

/// What a GPRError reports.
enum class GPRErrorCode : std::uint8_t {
  NotConfigured,    ///< The instance has no model.
  LibraryNotFound,  ///< libgpridge could not be opened.
  AbiMismatch,      ///< The library is not gpridge, or its C ABI does not fit.
  ModelFile,        ///< The training archive or trained state is unusable.
  UnknownElement,   ///< An element of the call is not in the training set.
  AtomMismatch,     ///< Other atoms, another order, or a frozen atom moved.
  OutsideSupport,   ///< No training row is close to the geometry.
  FitFailed,        ///< gpridge could not condition the model.
  EvaluationFailed, ///< gpridge could not evaluate the model.
};

/// A failure at run time. A configuration that contradicts itself throws
/// std::invalid_argument instead.
class GPRError : public std::runtime_error {
public:
  GPRError(GPRErrorCode code, const std::string &what, int status = 0)
      : std::runtime_error(what), m_code(code), m_status(status) {}

  [[nodiscard]] GPRErrorCode code() const noexcept { return m_code; }
  /// The gpridge status behind the failure; zero when no call failed.
  [[nodiscard]] int status() const noexcept { return m_status; }

private:
  GPRErrorCode m_code;
  int m_status;
};

/**
 * @brief Parameters for GPRPot: where the model comes from and how it is
 * fitted.
 *
 * The fields from process to use_rigid_null_deflation describe a fit. A
 * trained-state file fixes the fit, so with model_path set they keep their
 * defaults.
 */
struct GPRConfig {
  /// Trained state written by gpridge (gp-state.npz, format version 1).
  std::string model_path;
  /// NumPy .npz archive with the arrays of GPRTrainingSet: R, E, G = dE/dR
  /// and atomic_numbers; optional is_frozen and atom_types.
  std::string training_path;
  /// The library to open. Empty takes GPRIDGE_LIBRARY, then the default
  /// names of libgpridge.
  std::string library_path;

  GPRProcess process = GPRProcess::Gaussian;
  GPRFitObjective fit_objective = GPRFitObjective::MaximumAPosteriori;
  GPRPriorMean prior_mean = GPRPriorMean::Constant;
  /// Noise variance of an energy (eV^2) and of a gradient component
  /// ((eV/Angstrom)^2). Positive.
  double likelihood_noise_variance = 1e-4;
  /// Iteration limit of the hyperparameter fit, at least 1. A fit that
  /// reaches it is used, and GPRModelReport says so.
  std::uint32_t max_iterations = 400;
  /// Tolerance of the fit on the objective. Positive.
  double function_tolerance = 1e-3;
  /// Tolerance of the fit on the log hyperparameters. Positive.
  double solution_tolerance = 1e-3;
  /// Shape and scale of the inverse-gamma prior of the signal variance.
  /// Positive; process StudentT only.
  double student_t_shape = 1e-20;
  double student_t_scale = 1e-20;
  /// Frozen atoms closer than this (Angstrom) to a moving atom in any
  /// training row enter the model. Zero takes every frozen atom.
  double frozen_activation_radius = 0.0;
  /// Random-feature approximation of the posterior: zero keeps the exact
  /// one, a count needs two training values per feature, and -1 selects the
  /// count on held-out rows. Process Gaussian only.
  std::int32_t rff_features = 0;
  /// Held-out force error the selection accepts, as a fraction in [0, 1).
  /// Zero derives it from the noise. With rff_features -1 only.
  double rff_force_tolerance_fraction = 0.0;
  /// Deflate rigid motions from the training factorization. Process
  /// Gaussian without frozen atoms only.
  bool use_rigid_null_deflation = false;

  GPRPosteriorSolver posterior_solver = GPRPosteriorSolver::LibraryDefault;
  /// Added to the covariance diagonal, as a fraction of the variance of the
  /// training energies. Zero or positive. A trained state does not record
  /// it.
  double jitter_variance = 1e-4;
  /// Answer a geometry whose correlation with every training row is below
  /// exp(-1/2), instead of throwing GPRErrorCode::OutsideSupport.
  bool answer_outside_support = false;
  /// Fill ForceOut::variance.
  bool predict_variance = true;
};

/**
 * @brief Rows a model is conditioned on, over n geometries of N atoms.
 *
 * The arrays are those of a training archive: gradients holds dE/dR, the
 * negative of the forces.
 */
struct GPRTrainingSet {
  std::vector<int> atomic_numbers; ///< N.
  /// N, or empty for one type per element. Atoms of one type share their
  /// length scales.
  std::vector<int> atom_types;
  /// N, nonzero for a frozen atom; empty when every atom moves.
  std::vector<int> is_frozen;
  std::vector<double> positions; ///< n x 3N, Angstrom.
  std::vector<double> energies;  ///< n, eV.
  std::vector<double> gradients; ///< n x 3N, eV/Angstrom.
};

/// What the model of a GPRPot is conditioned on.
struct GPRModelReport {
  std::size_t observations = 0; ///< Training geometries.
  int fit_iterations = 0;       ///< Zero for a restored model.
  /// gpridge's word for the end of the fit: "library" for its own test,
  /// "budget" at max_iterations. "restored" for a trained state.
  std::string fit_stop_reason;
  /// Signal variance of the energies standardized to unit variance.
  double signal_variance = 0.0;
  double noise_variance = 0.0; ///< eV^2 and (eV/Angstrom)^2.
  /// l_p in 1/Angstrom for each pair of atom types, along the upper triangle
  /// of the types by ascending label. The value of a pair that no two atoms
  /// form has no effect.
  std::vector<double> length_scales;
  /// Random features behind the posterior; zero for the exact one.
  int rff_features = 0;
};

/**
 * @class GPRPot
 * @brief Gaussian-process energy, forces and energy variance through
 * libgpridge.
 * @ingroup rgpot_potentials
 */
class GPRPot : public Potential<GPRPot> {
public:
  /// An instance without a model. Every force call throws
  /// GPRErrorCode::NotConfigured until a configured instance replaces it.
  GPRPot();

  /// Loads libgpridge and restores the model of config.model_path or fits
  /// one to config.training_path. Exactly one of the two is set.
  explicit GPRPot(GPRConfig config);
  /// Fits a model to rows in memory. Both paths of @p config are empty.
  GPRPot(GPRConfig config, const GPRTrainingSet &training);
  ~GPRPot() override;

  GPRPot(const GPRPot &) = delete;
  GPRPot &operator=(const GPRPot &) = delete;

  /// Positions in Angstrom, energy in eV, forces in eV/Angstrom.
  /// ForceOut::variance is the predictive variance of the energy in eV^2,
  /// noise included. The force on a frozen atom is zero. The cell is not
  /// used.
  void forceImpl(const ForceInput &in, ForceOut *out) const override;
  /// One gpridge call over every geometry of the batch.
  void forceBatchImpl(const ForceBatch &batch) const override;
  /// Product of the posterior-mean Hessian with @p direction. The model
  /// holds no derivative along a frozen atom, so a direction that moves one
  /// throws std::invalid_argument.
  void hessianVectorImpl(const ForceInput &in, const double *direction,
                         double *out) const override;
  /// Posterior-mean Hessian. The rows and columns of frozen atoms are zero.
  void hessianImpl(const ForceInput &in, double *out) const override;

  /// A gpridge handle serves one thread at a time.
  [[nodiscard]] PotCaps caps() const noexcept override {
    return {.reentrancy = Reentrancy::PerInstance,
            .batched = true,
            .periodic = false,
            .stress = false,
            .analyticHvp = true,
            .analyticHessian = true};
  }

  /// The rows, the hyperparameters, the options and the library version.
  [[nodiscard]] uint64_t paramsKey() const noexcept override;

  [[nodiscard]] bool configured() const noexcept { return m_impl != nullptr; }
  [[nodiscard]] const GPRConfig &config() const noexcept { return m_config; }
  [[nodiscard]] const GPRModelReport &report() const noexcept;
  /// Atomic numbers of the atoms every call passes, in order.
  [[nodiscard]] const std::vector<int> &atomicNumbers() const noexcept;

  /// The file libgpridge was opened from, with links resolved; empty when
  /// none is open.
  [[nodiscard]] const std::string &libraryPath() const noexcept;
  /// gpr_version() of the loaded library; empty when none is loaded.
  [[nodiscard]] const std::string &libraryVersion() const noexcept;

  static constexpr uint64_t kKernelVersion = 1;

private:
  struct Impl;
  /// The model, or GPRErrorCode::NotConfigured.
  [[nodiscard]] Impl &ready() const;

  GPRConfig m_config;
  std::unique_ptr<Impl> m_impl;
};

} // namespace rgpot
