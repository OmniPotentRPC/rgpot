/* SPDX-License-Identifier: MIT
 * Copyright (c) gpridge developers
 */

/**
 * @file gpridge_c.h
 * @brief C API of libgpridge: Gaussian process accelerated saddle point
 *        searches and minimisation on potential energy surfaces.
 *
 * Three tiers:
 *   Tier 1 (high-level): gpr_dimer_search, gpr_neb_search, gpr_minimize,
 *                        gpr_neb_search_gp, gpr_ocineb_search (ABI 1.2),
 *                        gpr_neb_search_local (ABI 1.6),
 *                        gpr_neb_search_periodic (ABI 1.7)
 *   Tier 2 (low-level):  gpr_model_* for direct GP/TP access
 *   Tier 3:              analytical test potentials (Section 11)
 *
 * All functions use flat arrays (double*) and opaque handles.
 * Memory ownership: caller allocates output arrays, library manages
 * internal state via create/destroy pairs.
 *
 * Fortran: all types are iso_c_binding compatible. See fortran/gpridge.f90
 * for a module with derived types.
 *
 * The header is C99 and C++ compatible. Every entry point catches C++
 * exceptions at the boundary: a failure returns a status code (or NULL for
 * constructors) and leaves a message in gpr_last_error_message(); no call
 * aborts the host process.
 *
 * Thread safety: a handle is used by one thread at a time; distinct handles
 * may be used from different threads at once. gpr_last_error() and
 * gpr_last_status() are thread-local. The runtime configuration calls of
 * Section 12 are process-wide and are made before a search starts, never
 * while one runs.
 *
 * Callbacks report a failed evaluation by writing a non-finite energy (or
 * any non-finite force or gradient component). The dimer and NEB searches
 * treat such a call as a rejected trial and continue; a run of more than
 * eight consecutive failures, or a failure the search cannot continue
 * from, returns GPR_ERR_ORACLE. gpr_minimize stops at the first failure
 * with GPR_ERR_ORACLE.
 *
 * ABI: GPR_C_ABI_MAJOR changes only when an existing declaration changes
 * in a way that breaks a compiled caller (a struct layout, a signature, a
 * removed symbol); GPR_C_ABI_MINOR counts additions. A caller built
 * against this header checks the loaded library with GPR_ABI_CHECK().
 * abi/gpridge_c.symbols lists every exported function, and
 * scripts/check_c_abi.py compares that list, the version numbers and the
 * library.
 */

/**
 * @defgroup gpr_capi C API
 * @brief Every declaration of gpridge_c.h, grouped by section.
 */

#ifndef GPRIDGE_C_H
#define GPRIDGE_C_H

#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ======================================================================
 * Section 0: Version and Error Handling
 * ====================================================================== */

/**
 * @defgroup gpr_capi_errors Version and error handling
 * @ingroup gpr_capi
 * @{
 */

/** @brief ABI version of this header. See the ABI paragraph above. */
#define GPR_C_ABI_MAJOR 1
#define GPR_C_ABI_MINOR 28

/** @brief Library version string ("major.minor.patch"). Never NULL. */
const char* gpr_version(void);

/** @brief Version components. Any pointer may be NULL. */
void gpr_version_components(int* major, int* minor, int* patch);

/** @brief ABI version of the loaded library. Any pointer may be NULL. */
void gpr_abi_version(int* major, int* minor);

/**
 * @brief GPR_SUCCESS when the loaded library implements the ABI a caller was
 * compiled against (same major, library minor at least header_minor);
 * GPR_ERR_ABI with both versions in gpr_last_error() otherwise.
 */
int gpr_abi_check(int header_major, int header_minor);

/** @brief Check the loaded library against the header in use. Call once at
 *  start. */
#define GPR_ABI_CHECK() gpr_abi_check(GPR_C_ABI_MAJOR, GPR_C_ABI_MINOR)

/** @brief Thread-local error message from last failing call. Never NULL. */
const char* gpr_last_error(void);

/**
 * @brief The same string as gpr_last_error (ABI 1.6). Never NULL. Fortran and
 * the other bindings call this name.
 */
const char* gpr_last_error_message(void);

/**
 * @brief Copy the thread-local error message into buf (capacity bytes, always
 * terminated when capacity > 0). Returns the message length without the
 * terminator, so a return value >= capacity means the copy was truncated.
 * buf may be NULL when capacity is 0.
 */
size_t gpr_last_error_copy(char* buf, size_t capacity);

/**
 * @brief Status codes returned by the functions whose int result is a status.
 *
 * Functions that return a count, a flag or a rank (gpr_backend_requires_mpi,
 * gpr_mpi_world_rank, gpr_omp_max_threads, gpr_atoms_n_moving,
 * gpr_model_n_observations, gpr_neb_result_converged, gpr_neb_result_n_images
 * and similar) do not return these codes; their comments say what they
 * return. GPR_ERR_NOT_CONVERGED comes back only from
 * gpr_fes_rate_path_checked, when the saddle search fails.
 * GPR_ERR_CHOLESKY comes back from gpr_model_predict_energy_variance_interval,
 * gpr_model_predict_energy_variance_interval_checked and
 * gpr_model_get_noise_floor_report when the factor or Schur certificate
 * cannot be built. gpr_model_train_marginal_likelihood_checked returns
 * GPR_ERR_OPTIMIZER when the fit throws std::runtime_error (or a class
 * derived from it), or returns a non-finite objective or a wrong number of
 * length scales.
 *
 * The gpr_bq_* functions that build a posterior (gpr_bq_train_checked,
 * gpr_bq_train_bounded_checked, gpr_bq_append_checked and
 * gpr_bq_fit_hyperparameters_checked, and on a trained model
 * gpr_bq_set_lengthscales_checked, gpr_bq_set_magn_sigma2,
 * gpr_bq_set_extra_sigma2 and gpr_bq_set_basis) return GPR_ERR_CHOLESKY when
 * the covariance does not factor (gpr::bo::BayesianQuadratureCholeskyError)
 * and GPR_ERR_OPTIMIZER for any other
 * gpr::bo::BayesianQuadratureInferenceError, including a numerical
 * eigensolver failure or failed hyperparameter inference. The common handler
 * below maps both, and the model keeps its previous state.
 *
 * gpr_fes_train_checked returns GPR_ERR_CHOLESKY when the training
 * covariance does not factor at the fitted hyperparameters
 * (gpr::bo::FreeEnergyCholeskyError) and GPR_ERR_OPTIMIZER when the fit
 * diverges (gpr::bo::FreeEnergyInferenceError). gpr_fes_rate_path_checked
 * returns GPR_ERR_NOT_CONVERGED when it finds no index-one saddle of the
 * posterior mean on the path (gpr::bo::FreeEnergySaddleNotFoundError) and
 * GPR_ERR_UNSUPPORTED when the barrier at that saddle is not positive or
 * too few posterior draws are accepted
 * (gpr::bo::FreeEnergyRateUnsupportedError). The common handler maps all
 * four, and the surrogate keeps its previous state.
 *
 * Nine functions catch before the common handler below.
 * gpr_model_predict_energy_variance_interval maps std::domain_error to
 * GPR_ERR_CHOLESKY and any other std::exception to GPR_ERR_INTERNAL.
 * gpr_model_get_noise_floor_report maps std::runtime_error to
 * GPR_ERR_CHOLESKY. gpr_model_train_marginal_likelihood_checked maps
 * std::runtime_error to GPR_ERR_OPTIMIZER. gpr_bq_create, gpr_bq_reset,
 * gpr_bq_integrate_measure_checked and gpr_bq_integrate_uncertainty_checked
 * map std::domain_error to GPR_ERR_UNSUPPORTED. gpr_set_training_product maps
 * any std::exception to GPR_ERR_UNSUPPORTED except std::invalid_argument,
 * std::length_error and std::bad_alloc, which it passes to the handler.
 * gpr_check_model_package does the same except that it passes only
 * std::bad_alloc. No exception other than these and
 * gpr::bo::FreeEnergyRateUnsupportedError maps to GPR_ERR_UNSUPPORTED, and none
 * maps to GPR_ERR_NULL_HANDLE, GPR_ERR_NOT_TRAINED or GPR_ERR_ABI.
 *
 * GPR_ERR_NULL_HANDLE is not "a pointer argument was NULL". guard_model
 * returns it for a NULL model and for a model that is not live. The two
 * exceptions are gpr_model_predict_energy_variance_interval and
 * gpr_model_get_noise_floor_report, which return it for a NULL model and
 * do not test liveness. guard_neb returns it for a NULL NEB result and
 * for one that is not live (gpr_neb_result_report and the three image
 * readers). Those readers also return it when the live result has no
 * path. gpr_potential_force and gpr_potential_force_with_uncertainty
 * return it for a NULL potential and for one that is not live.
 * reject_dead_atoms and reject_dead_potential return it only for a
 * non-null handle that is not live; a NULL atoms or potential argument
 * of a search is then GPR_ERR_INVALID_ARG, except where a local or
 * periodic band allows a NULL atoms handle. gpr_model_init returns it
 * for an atoms handle that is not live, and GPR_ERR_INVALID_ARG for a
 * NULL atoms handle. usable_or_null clears the thread-local status and
 * error to GPR_SUCCESS for NULL, preserves any prior error state for a
 * live handle, and sets GPR_ERR_NULL_HANDLE for a handle that is not live;
 * the accessor then returns its sentinel. Destroying NULL or a live handle
 * clears non-oracle status and error to GPR_SUCCESS, while preserving a
 * pending GPR_ERR_ORACLE during cleanup. Destroying a handle that is not
 * live sets GPR_ERR_INVALID_ARG.
 *
 * Any other C++ exception that reaches the boundary of a status function
 * becomes: std::bad_alloc -> GPR_ERR_ALLOC; std::length_error ->
 * GPR_ERR_SIZE_LIMIT; std::invalid_argument and std::domain_error ->
 * GPR_ERR_INVALID_ARG; gpr::bo::BayesianQuadratureCholeskyError ->
 * GPR_ERR_CHOLESKY; any other gpr::bo::BayesianQuadratureInferenceError ->
 * GPR_ERR_OPTIMIZER; gpr::bo::FreeEnergyCholeskyError -> GPR_ERR_CHOLESKY;
 * gpr::bo::FreeEnergyInferenceError -> GPR_ERR_OPTIMIZER;
 * gpr::bo::FreeEnergyRateUnsupportedError -> GPR_ERR_UNSUPPORTED;
 * gpr::bo::FreeEnergySaddleNotFoundError -> GPR_ERR_NOT_CONVERGED; any other
 * std::exception -> GPR_ERR_ORACLE after an
 * oracle callback failed in the call, else GPR_ERR_INTERNAL; anything else ->
 * GPR_ERR_INTERNAL.
 */
enum {
    GPR_SUCCESS = 0,
    GPR_ERR_NULL_HANDLE = -1,
    GPR_ERR_INVALID_ARG = -2,
    GPR_ERR_NOT_TRAINED = -3,
    GPR_ERR_ALLOC = -4, /**< Memory allocation failed */
    GPR_ERR_CHOLESKY = -5,
    GPR_ERR_OPTIMIZER = -6,
    GPR_ERR_NOT_CONVERGED = -7,
    GPR_ERR_SIZE_LIMIT = -8,      /**< ABI 1.1: problem exceeds an index limit
                                       (LP64 ScaLAPACK, MKL) */
    GPR_ERR_ORACLE = -9,          /**< ABI 1.1: the oracle failed past the bound
                                       the search tolerates */
    GPR_ERR_UNSUPPORTED = -10,    /**< ABI 1.1: feature absent from this build,
                                       or a library or host it needs is missing */
    GPR_ERR_ABI = -11,            /**< ABI 1.1: header and library disagree */
    GPR_ERR_OUT_OF_SUPPORT = -12, /**< ABI 1.20: a query's posterior energy
                                       std exceeds the caller's threshold */
    GPR_ERR_UNIT_MISMATCH = -13,  /**< ABI 1.20: inputs that must share a
                                       unit were computed in different ones */
    GPR_ERR_INTERNAL = -99
};

/** @brief Short static name of a status code ("GPR_ERR_ORACLE"). Never NULL. */
const char* gpr_status_name(int status);

/**
 * @brief Status of the last call on this thread that failed (ABI 1.1), like
 * errno: a constructor that returns NULL leaves its reason here.
 * Status-returning calls, constructors, NULL-handle accessors, and
 * non-oracle destroy calls reset it to GPR_SUCCESS; successful live-handle
 * and parameterless accessors preserve it, and all destroy calls preserve a
 * pending GPR_ERR_ORACLE during cleanup.
 */
int gpr_last_status(void);

/** @} */

/* ======================================================================
 * Section 1: Enumerations
 * ====================================================================== */

/**
 * @defgroup gpr_capi_enums Enumerations
 * @ingroup gpr_capi
 * @{
 */

/** @brief Hyperparameter optimization algorithm. */
typedef enum {
    GPR_OPT_SCG = 0,       /**< Scaled conjugate gradient, run by rgmin */
    GPR_OPT_FACTORIZED = 2 /**< Not implemented; gpr_model_init rejects it
                                with GPR_ERR_INVALID_ARG. */
} gpridge_alg_t;

/**
 * @brief Posterior solver selected by gpr_model_config_t::use_hssvd_backend
 * (ABI 1.19).
 *
 * Zero is unset, not Cholesky. A zero-initialized config keeps the library
 * default, which is the HS-SVD stable basis. Cholesky is an explicit choice.
 */
typedef enum {
    GPR_HSSVD_BACKEND_DEFAULT =
        0, /**< Unset. Keeps the library HS-SVD default. */
    GPR_HSSVD_BACKEND_HSSVD = 1,   /**< HS-SVD stable-basis posterior. */
    GPR_HSSVD_BACKEND_CHOLESKY = 2 /**< Cholesky posterior. */
} gpr_hssvd_backend_t;

/** @brief NEB evaluation mode. */
typedef enum {
    GPR_NEB_STANDARD = 0, /**< All images, no GP acceleration */
    GPR_NEB_AIE = 1,      /**< Legacy AIE (oracle every image, every iter) */
    GPR_NEB_OIE = 2,      /**< One Image Evaluated per outer iteration */
    GPR_NEB_GP_AIE = 3,   /**< GP-relaxed band, oracle at every interior
                               image. Needs a GP: gpr_neb_search_gp */
    GPR_NEB_GP_OIE = 4,   /**< GP-relaxed band, oracle at the selected
                               image. Needs a GP: gpr_neb_search_gp */
    GPR_NEB_GP_LOCAL = 5  /**< Local band: pair-additive baseline of the
                               whole system plus a Cartesian GP residual
                               on the atoms that move. gpr_neb_search_local */
} gpr_neb_mode_t;

/** @brief OIE acquisition strategy for image selection. */
typedef enum {
    GPR_ACQ_MAX_VARIANCE = 0,
    GPR_ACQ_MAX_FORCE = 1,
    GPR_ACQ_UCB = 2,
    GPR_ACQ_THOMPSON = 3,
    GPR_ACQ_IMSPE = 4,            /* --acquisition imspe */
    GPR_ACQ_EI = 5,               /* --acquisition ei */
    GPR_ACQ_PRIORITY_CASCADE = 6, /* --acquisition priorityCascade */
    GPR_ACQ_TPE = 7,              /* --acquisition tpe */
    GPR_ACQ_PSBAX = 8             /* --acquisition psbax */
} gpr_acquisition_t;

/** @brief Convergence force norm type. */
typedef enum {
    GPR_NORM_L2 = 0,      /**< L2 norm of force vector */
    GPR_NORM_LINF = 1,    /**< Max absolute force component */
    GPR_NORM_MAX_ATOM = 2 /**< Max per-atom force magnitude */
} gpr_conv_norm_t;

/** @brief Atomic trust distance metric. Values mirror DistanceMetricType. */
typedef enum {
    GPR_DIST_MAX_1D_LOG = 0,
    GPR_DIST_RMSD = 1,
    GPR_DIST_EMD = 2
} gpr_distance_metric_t;

/** @brief Model type tag. */
typedef enum {
    GPR_MODEL_GP = 0, /**< Gaussian Process */
    GPR_MODEL_TP = 1  /**< Student-t Process */
} gpr_model_type_t;

/** @brief Kernel family for scalar GP Bayesian quadrature (ABI 1.17). */
typedef enum {
    GPR_BQ_KERNEL_SE = 0,
    GPR_BQ_KERNEL_MATERN32_PRODUCT = 1,
    GPR_BQ_KERNEL_MATERN52_PRODUCT = 2,
    GPR_BQ_KERNEL_MATERN32_ISOTROPIC = 3,
    GPR_BQ_KERNEL_MATERN52_ISOTROPIC = 4
} gpr_bq_kernel_t;

/** @brief Hyperparameter treatment for Bayesian quadrature (ABI 1.17). */
typedef enum {
    GPR_BQ_HYPER_FIXED = 0,
    GPR_BQ_HYPER_ML = 1,
    GPR_BQ_HYPER_MAP = 2,
    GPR_BQ_HYPER_TP_MARGINAL = 3,
    GPR_BQ_HYPER_MARGINALIZED = 4
} gpr_bq_hyper_mode_t;

/** @brief Integration measure. A uniform box is the Lebesgue integral divided
 * by the volume. */
typedef enum {
    GPR_BQ_MEASURE_LEBESGUE_BOX = 0,
    GPR_BQ_MEASURE_UNIFORM_BOX = 1,
    GPR_BQ_MEASURE_GAUSSIAN = 2
} gpr_bq_measure_kind_t;

/**
 * @brief Bayes-Sard basis. GPR_BQ_BASIS_FOLLOW_CONFIG, the state of a new
 * handle and of gpr_bq_set_basis(bq, -1), keeps the historical switch
 * `use_prior_mean`: the constant basis when it is set, no basis otherwise.
 */
typedef enum {
    GPR_BQ_BASIS_FOLLOW_CONFIG = -1,
    GPR_BQ_BASIS_NONE = 0,
    GPR_BQ_BASIS_CONSTANT = 1,
    GPR_BQ_BASIS_AFFINE = 2
} gpr_bq_basis_t;

/** @brief Kind of a continuous parameter-search axis (ABI 1.26). */
typedef enum {
    GPR_PSEARCH_AXIS_LINEAR = 0, /**< Uniform between the bounds */
    GPR_PSEARCH_AXIS_LOG = 1,    /**< Uniform in the logarithm */
    GPR_PSEARCH_AXIS_INTEGER = 2 /**< Whole numbers between the bounds */
} gpr_psearch_axis_t;

/** @} */

/* ======================================================================
 * Section 2: Opaque Handle Types
 * ====================================================================== */

/**
 * @defgroup gpr_capi_handles Opaque handle types
 * @ingroup gpr_capi
 * @{
 */

/**
 * @brief Type-safe opaque handles. In Fortran, declare as type(c_ptr).
 * The compiler catches type mismatches (unlike void*).
 */
typedef struct gpr_model_s* gpr_model_t;
typedef struct gpr_bq_s* gpr_bq_t;
typedef struct gpr_fes_s* gpr_fes_t;         /**< ABI 1.23 */
typedef struct gpr_sgp_s* gpr_sgp_t;         /**< ABI 1.26 */
typedef struct gpr_psearch_s* gpr_psearch_t; /**< ABI 1.26 */
typedef struct gpr_atoms_s* gpr_atoms_t;
typedef struct gpr_neb_s* gpr_neb_t;
typedef struct gpr_potential_s* gpr_potential_t;

/** @} */

/* ======================================================================
 * Section 3: Callback Types
 * ====================================================================== */

/**
 * @defgroup gpr_capi_callbacks Callback types
 * @ingroup gpr_capi
 * @{
 */

/**
 * @brief Full atomistic force callback (used by dimer search).
 *
 * @param n_atoms    Number of atoms
 * @param R          Positions, flat [x1,y1,z1,x2,...], length 3*n_atoms
 * @param atomic_nrs Atomic numbers, length n_atoms
 * @param F          Output forces, length 3*n_atoms (caller-allocated)
 * @param energy     Output energy scalar (caller-allocated)
 * @param energy_noise_rms Output energy-noise RMS, a standard deviation in
 *                         eV and not a variance (caller-allocated, may be
 *                         NULL). The same channel as the energy_noise_rms
 *                         slot of gpr_force_with_uncertainty_fn; there is no
 *                         force-noise slot in this signature.
 * @param box        Cell vectors, 3x3 row-major (9 doubles, may be NULL).
 *                   The gpr_dimer_config_t.cell convention
 *                   (cellPeriodicAxes in MinImage.h).
 * @param user_data  Opaque pointer passed through from caller
 */
typedef void (*gpr_force_fn)(long n_atoms, const double* R,
                             const int* atomic_nrs, double* F, double* energy,
                             double* energy_noise_rms, const double* box,
                             void* user_data);

/**
 * @brief Force callback with separate energy and force uncertainty channels.
 *
 * This is the C ABI for `pot::PotentialWrapper::from_force_with_uncertainty`.
 * rgpot C++ types cannot be named from C; a caller that already has an
 * rgpot object in C++ should wrap it with `PotentialWrapper::from_rgpot`
 * and then expose this callback (or use the C++ API directly). A C caller
 * implements the same contract rgpot uses after layout conversion:
 * energy, forces, energy-noise RMS, and force-noise RMS.
 *
 * @param n_atoms           Number of atoms
 * @param R                 Positions, flat [x1,y1,z1,x2,...], length 3*n_atoms
 * @param atomic_nrs        Atomic numbers, length n_atoms
 * @param F                 Output forces, length 3*n_atoms (caller-allocated)
 * @param energy            Output energy scalar (caller-allocated)
 * @param energy_noise_rms  Output energy-noise RMS (may be NULL)
 * @param force_noise_rms   Output force-noise RMS (may be NULL)
 * @param box               Cell vectors, 3x3 row-major (9 doubles,
 *                          may be NULL). The gpr_dimer_config_t.cell
 *                          convention (cellPeriodicAxes in MinImage.h).
 * @param user_data         Opaque pointer passed through from caller
 */
typedef void (*gpr_force_with_uncertainty_fn)(
    long n_atoms, const double* R, const int* atomic_nrs, double* F,
    double* energy, double* energy_noise_rms, double* force_noise_rms,
    const double* box, void* user_data);

/**
 * @brief Simple oracle callback (used by NEB and minimizer).
 *
 * @param n_coords   Total coordinate dimension (e.g. 3*n_atoms)
 * @param positions  Input positions, length n_coords
 * @param energy     Output energy scalar (caller-allocated)
 * @param gradient   Output gradient, length n_coords (caller-allocated)
 * @param user_data  Opaque pointer passed through from caller
 */
typedef void (*gpr_oracle_fn)(int n_coords, const double* positions,
                              double* energy, double* gradient,
                              void* user_data);

/** @} */

/* ======================================================================
 * Section 4: Configuration Structs
 * ====================================================================== */

/**
 * @defgroup gpr_capi_configs Configuration structs
 * @ingroup gpr_capi
 * @{
 */

/**
 * @brief Atoms configuration descriptor.
 * Describes the atomic system for the GP kernel (pair types, frozen atoms).
 */
typedef struct {
    int n_atoms_total; /**< Total atoms in the system */
    const int*
        is_frozen; /**< Per-atom: 0=moving, 1=frozen. NULL => all moving */
    const int*
        atom_types; /**< Per-atom type index (0,1,...). NULL => all type 0 */
    const int* atomic_nrs; /**< Per-atom atomic number. NULL => all 1 */
    const double*
        positions;      /**< Reference positions, 3*n_atoms_total. NULL OK */
    double actdist_fro; /**< Radius within which frozen atoms enter the GP
                             kernel of gpr_neb_search_gp and
                             gpr_ocineb_search. 0 selects 30.3 Angstrom */
} gpr_atoms_config_t;

/** @brief Default atoms configuration (everything zeroed/NULL). */
gpr_atoms_config_t gpr_atoms_config_defaults(void);

/** @brief Convenience: N identical moving atoms, one pair type. */
gpr_atoms_config_t gpr_atoms_simple(int n_atoms);

/** @brief Convenience: create an atoms handle for N identical moving atoms.
 *  Equivalent to gpr_atoms_create(&gpr_atoms_simple(n_atoms)). */
gpr_atoms_t gpr_atoms_create_simple(int n_atoms);

/**
 * @brief GP/TP model configuration.
 * All fields have sensible defaults via gpr_model_config_defaults().
 */
typedef struct {
    double sigma2;           /**< Physical noise variance. Default: 1e-4 */
    double jitter_sigma2;    /**< Diagonal jitter. Default: 1e-4 */
    double magn_sigma2;      /**< Signal variance (0=auto). Default: 0 */
    double const_sigma2;     /**< Constant covariance term. Default: 0 */
    double prior_mu;         /**< Prior mean. Default: 0 */
    double prior_nu;         /**< Prior degrees of freedom. Default: 20 */
    double prior_s2;         /**< Prior scale. Default: 1 */
    gpridge_alg_t optim_alg; /**< Optimization algorithm. Default: SCG */
    int max_iter;            /**< Max optimizer iterations. Default: 400 */
    double tol_func;         /**< Function tolerance. Default: 1e-3 */
    double tol_sol;          /**< Solution tolerance. Default: 1e-3 */
    int report_level;        /**< 0=silent, 1=summary, 2=verbose. Default: 0 */
    double tp_hyperprior_a;  /**< TP inverse-gamma shape. Default: 1e-20 */
    double tp_hyperprior_b;  /**< TP inverse-gamma scale. Default: 1e-20 */
    int use_zbl_prior_mean;  /**< Residual ZBL GP prior mean. Default: 0 */
    int use_ff_prior_mean;   /**< Teng Morse FF prior mean. Default: 0 */
    /**
     * Posterior solver, a gpr_hssvd_backend_t value.
     * GPR_HSSVD_BACKEND_DEFAULT (0) leaves the library default, HS-SVD,
     * so a zero-initialized config ({0}) does not select Cholesky.
     * GPR_HSSVD_BACKEND_HSSVD (1) selects the stable basis
     * K = Psi diag(S^2) Psi^T. GPR_HSSVD_BACKEND_CHOLESKY (2) selects
     * Cholesky. gpr_model_config_defaults() stores HSSVD. The setter
     * takes these same three values and rejects any other.
     *
     * This trailing field grows this non-size-versioned struct. Callers
     * compiled with an older header must recompile before passing it to
     * gpr_model_init; appending preserves every preceding field offset.
     */
    int use_hssvd_backend;
} gpr_model_config_t;

/** @brief Library defaults of every gpr_model_config_t field. */
gpr_model_config_t gpr_model_config_defaults(void);

/** @brief Prior-free marginal-likelihood fit result (ABI 1.13).
 *
 * `objective` is the selected Gaussian negative log marginal likelihood,
 * including its normalization constant and no hyperparameter-prior term.
 * `log_determinant` and `quadratic` are the log determinant of the fitted
 * training covariance and the fitted whitened-target squared norm in physical
 * output coordinates, so objective =
 * (n*log(2*pi) + log_determinant + quadratic)/2. Signal and noise variances
 * are also in physical output units. Length scales are written separately by
 * gpr_model_train_marginal_likelihood_checked.
 */
typedef struct {
    double objective;
    double log_determinant;
    double quadratic;
    double signal_variance;
    double noise_variance;
    int n_lengthscales;
    /** Optimizer iterations of the fit: rgmin's SCG steps plus the
     * L-BFGS fallback steps that finish a stalled rgmin SCG fit. After
     * a restarted marginal-likelihood fit the count covers both passes.
     */
    int optimizer_iterations;
} gpr_marginal_likelihood_report_t;

/** @brief Gaussian residual-calibration report shared by ABI 1.13 workflows.
 *
 * `calibration_scale = sqrt(mean(z*z))`; it is neither clipped nor fitted
 * with a prior. Coverage uses the central Gaussian interval for
 * `nominal_probability`, before and after multiplying standard deviations by
 * that scale. `mean_log_predictive_density` is in physical output units.
 * `posterior_variance_scale` records a multiplier removed by held-out force
 * calibration and is 1 for closed-form LOO calibration.
 */
typedef struct {
    size_t components;
    double nominal_probability;
    double empirical_coverage;
    double calibrated_coverage;
    double posterior_variance_scale;
    double calibration_scale;
    double mean_standardized_residual;
    double rms_standardized_residual;
    double mean_log_predictive_density;
} gpr_calibration_report_t;

/** @brief Scalar GP and Bayesian quadrature configuration (ABI 1.17). */
typedef struct {
    int dimension;
    gpr_bq_kernel_t kernel;
    int ard;
    gpr_bq_hyper_mode_t hyper_mode;
    double magn_sigma2;
    double lengthscale;
    double extra_sigma2;
    int optimize_extra_sigma2;
    double jitter_sigma2;
    double kappa_max;
    int use_prior_mean;
    double ls_prior_mu;
    double ls_prior_s2;
    double ls_prior_nu;
    double tp_hyperprior_a;
    double tp_hyperprior_b;
    int quad_nodes;
    int gl_max_panels;
    int max_iter;
    double tol_func;
    double tol_sol;
    int report_level;
    int interpolate_candidate_noise;
} gpr_bq_config_t;

/**
 * @brief Defaults: one dimension, squared-exponential kernel, marginalized
 * hyperparameters, constant mean profile, jitter 1e-12.
 * @return The configuration by value; nothing is allocated.
 */
gpr_bq_config_t gpr_bq_config_defaults(void);

/** @brief Posterior decomposition for a Bayesian quadrature integral. */
typedef struct {
    double mean;
    double variance;
    double std_dev;
    double prior_integral_variance;
    double explained_variance;
    double mean_shift_variance;
    double aleatoric_variance;
    double epistemic_variance;
    double hyperparameter_variance;
    double loo_calibration_scale;
    double tp_variance_scale;
    double condition_number;
    double effective_nugget;
    int quadrature_models;
} gpr_bq_integral_report_t;

/**
 * @brief Integral uncertainty split by source. `variance` is the historical
 * report, including the leave-one-out factor. The other fields are not
 * coverage corrections: `loo_predictive_scale` may be below one, and
 * `numerical_abs_tolerance` is a moment bound that is not added into
 * `variance`.
 */
typedef struct {
    double mean;
    double variance;
    double gp_variance;
    double observation_noise_variance;
    double hyperparameter_variance;
    double numerical_abs_tolerance;
    double loo_predictive_scale;
    double variance_model;
    double measure_mass;
    int quadrature_models;
} gpr_bq_uncertainty_t;

/** @brief LOO summary plus the number of z-scores written separately. */
typedef struct {
    gpr_calibration_report_t summary;
    size_t z_score_count;
} gpr_bq_loo_report_t;

/**
 * @brief Result of a Bayesian quadrature hyperparameter fit (ABI 1.17).
 *
 * The first seven fields are those of gpr_marginal_likelihood_report_t, in the
 * same order and meaning: `objective` is prior-free,
 * (n*log(2*pi) + log_determinant + quadratic)/2, and `optimizer_iterations`
 * counts objective evaluations. `failed_trials` counts the trial points of the
 * optimization whose posterior could not be built (a covariance that did not
 * factor, or a non-positive leave-one-out precision). Each scored as an
 * infinite objective so the optimizer backed away. A fit in which every trial
 * failed is an error (GPR_ERR_OPTIMIZER), never a report. The value is 0 for
 * a treatment without an optimizer (Fixed, or a marginalization that only
 * evaluates a grid).
 */
typedef struct {
    double objective;
    double log_determinant;
    double quadratic;
    double signal_variance;
    double noise_variance;
    int n_lengthscales;
    int optimizer_iterations;
    int failed_trials;
} gpr_bq_fit_report_t;

/**
 * @brief Dimer search configuration.
 */
typedef struct {
    double dimer_sep;          /**< Dimer half-length. Default: 0.01 */
    double T_dimer;            /**< Force convergence threshold. Default: 0.1,
                                    the unflagged gprd value */
    gpr_conv_norm_t conv_norm; /**< Force norm type. Default: L2 */

    /* Rotation */
    double T_anglerot_init; /**< Initial rotation angle threshold, radians in
                                 (0, pi). Default: 0.0873 (5 degrees) */
    int num_iter_initrot;   /**< Max initial rotations (0=skip). Default: 6 */
    double T_anglerot_gp; /**< GP rotation angle threshold, radians in (0, pi).
                               Default: 0.01 */
    int num_iter_rot_gp;  /**< Max rotations per translation. 0 selects the
                               gprd rotation path. Default: 0 */
    int initrot_nogp;     /**< 1: initial rotations without GP. Default: 0 */

    /* Translation */
    double step_length;     /**< Translation step size. Default: 0.1 */
    double max_step_length; /**< Max translation step. Default: 0.05 */
    double disp_max; /**< Max displacement from nearest obs. Default: 0.5 */
    double
        ratio_at_limit; /**< Inter-atomic distance ratio limit. Default: 2/3 */

    /* Iterations */
    int num_bigiter; /**< Max outer iterations. Default: 300 */
    int num_iter;    /**< Max inner iterations per outer. Default: 200 */
    int num_bigiter_initloc; /**< Outer iters from initial location. Default: 0
                              */
    int num_bigiter_initparam; /**< Outer iters with data-init params. Default:
                                  0 */
    int islarge_num_iter;      /**< Positive when num_iter exceeds what the
                                    accurate surface needs. Default: 2 */
    int eval_image1; /**< Evaluate image 1 after relaxation. Default: 0 */
    int divisor_T_dimer_gp; /**< Adaptive GP threshold divisor (0=off). Default:
                               10 */

    /* Pruning */
    int use_prune;          /**< Deprecated: the observation-pruning
                                 policy was removed (it discarded the
                                 newest oracle corrections on high-force
                                 landscapes); the field is accepted and
                                 ignored. */
    int start_prune_at;     /**< Deprecated: accepted for file compat, ignored.
                               Default: 10 */
    int nprune_vals;        /**< Deprecated: accepted for file compat, ignored.
                               Default: 4 */
    double prune_threshold; /**< Deprecated: accepted for file compat, ignored.
                               Default: 0.5 */

    /* Cell (3x3 row-major). All zeros is non-periodic; a zero row is an
     * open axis, so a slab periodic in x and y passes a zero third row. */
    double cell[9];

    /* GP model settings (if 0/default, uses library defaults) */
    double gp_sigma2; /**< gp_sigma2 channel. Default: 1e-4. The separate
                           sigma2 nugget also defaults to 1e-4. */
    double gp_jitter; /**< GP jitter. Default: 1e-4 */
    int gp_max_iter;  /**< GP SCG iterations. Default: 400 */

    /* Uncertainty quantification mode for the dimer GP predict path.
     * Default: GPR_UQ_MAP (matches main, no LAPLACE overhead).
     * - GPR_UQ_MAP     : MAP point estimate.
     * - GPR_UQ_EB      : Empirical Bayes (MAP mean + LAPLACE mixture
     *                    variance). Safe small-data fallback.
     * - GPR_UQ_LAPLACE : LAPLACE-INLA mixture mean + variance with
     *                    analytical 2nd-order TCOV correction. Wins
     *                    on multi-pair-type systems with sufficient
     *                    training data. Wanders on small-data systems.
     * - GPR_UQ_SVGD    : Stein Variational Gradient Descent particle
     *                    posterior (Liu & Wang 2016). Particles adapt
     *                    to actual posterior shape; safe everywhere.
     */
    int uncertainty_mode; /**< Default: 0 (GPR_UQ_MAP) */

    /* Variance-gated acquisition: when posterior variance at the dimer
     * midpoint drops below this threshold (eV^2), skip the accurate
     * potential evaluation and use the GP mean. Zero or negative
     * disables the gate (default, MAP-equivalent behaviour). The
     * LAPLACE / EB / SVGD / LAPLACE_SLICE variance is the calibrated
     * choice. Tested sweet spot on d016 PET-MAD: 1e-5. */
    double variance_accept_tau; /**< Default: 0.0 (gate off) */

    /* Relative variance gate: skip accurate eval when posterior
     * variance at the dimer midpoint drops below this fraction of
     * the kernel signal variance (magnSigma2). Magn-invariant version
     * of variance_accept_tau, recommended for production. Defaults
     * are auto-set per uncertainty mode (PSIS-Laplace / INLA-Delta
     * auto-enable at 1e-5 if this and variance_accept_tau are both
     * <= 0); set explicitly to override. */
    double variance_accept_tau_relative; /**< Default: 0.0 (auto) */

    /* PSIS-Laplace / INLA-Delta switches for the LAPLACE_SLICE arm.
     * Non-zero is true. All default to 0 (false) so the LAPLACE_SLICE
     * mode runs the doubling slice sampler (Murray-Adams 2010), which
     * is the validated baseline. Set use_psis_laplace=1 to switch to
     * the Pareto-Smoothed Importance-Sampled Laplace approximation
     * (Vehtari et al 2024 PSIS, arXiv:1507.02646 v9 + standard
     * Laplace proposal). Then:
     *   use_psis_deterministic=1 places K = 1 + 2 p samples on the
     *     principal axes of H^{-1} (CCD axial grid; np-reproducible);
     *     0 keeps the random IS draws (np-fragile, research only).
     *   use_delta_method=1 replaces the per-call sampling loop with
     *     the analytical INLA-Delta variance (Rue 2009 sec 3.2; bench
     *     1.20-1.30x faster than MAP at np in {4, 8, 16}). */
    int use_psis_laplace;       /**< Default: 0 (false) */
    int use_psis_deterministic; /**< Default: 1 (true; only fires when
                                   use_psis_laplace) */
    int use_delta_method;       /**< Default: 0 (false) */
    int use_zbl_prior_mean;     /**< Residual ZBL GP prior mean. Default: 0 */

    int report_level;              /**< 0=silent, 1=summary, 2=verbose, for the
                                        GP fit. The search's own progress
                                        lines go to standard error at every
                                        level.
                                        Default: 2, the unflagged gprd value */
    int es_use_adaptive_threshold; /**< 0=fixed EMD threshold, 1=adaptive.
                                      Default: 0 */
    double es_threshold;  /**< Fixed EMD/RMSD trust threshold. Default: 1.2 */
    double es_adaptive_A; /**< Adaptive physical cap scale. Default: 1.3 */
    double es_adaptive_floor; /**< Adaptive physical cap floor. Default: 0.25 */
    double es_t_min;          /**< Adaptive initial threshold. Default: 0.15 */
    double
        es_delta_explore;  /**< Adaptive threshold growth span. Default: 0.35 */
    int es_half_life;      /**< Adaptive threshold half-life in observations.
                              Default: 50 */
    int use_ff_prior_mean; /**< Teng Morse FF prior mean. Default: 0 */
    int vibrational_stencil; /**< 0 = full Cartesian stencil, 1 = vibrational
                                  directions. Default: 0. Any other value is
                                  rejected. Appended in ABI 1.21; callers
                                  built against an older header must recompile
                                  before passing this struct. */
} gpr_dimer_config_t;

/**
 * @name Build / runtime introspection
 * @brief Query the linalg backend, MPI status, and OpenMP thread budget
 *        without re-compiling the caller against gpridge_config.h.
 *
 * Binding callers (eOn, ASE wrappers, Python ctypes) need to know:
 *  - the active linalg backend (ScaLAPACK requires MPI init,
 *    Eigen does not, Kokkos / cuSolver have GPU prerequisites);
 *  - whether MPI is initialised on this rank (and the rank/size if so);
 *  - what OpenMP thread budget the GPR will use (driven by env vars
 *    OMP_NUM_THREADS / OPENBLAS_NUM_THREADS at construction time).
 * @{
 */

/** @brief Returns a static C string naming the compiled linalg backend:
 *  "slate", "scalapack", "kokkos", "cusolver", "cholmod", "stdpar", or
 *  "eigen".
 *  Caller must NOT free. */
const char* gpr_backend_name(void);

/** @brief Returns 1 if the compiled linalg backend requires MPI to be
 *  initialised before any GPR call (e.g. ScaLAPACK), 0 otherwise. */
int gpr_backend_requires_mpi(void);

/** @brief Returns 1 if MPI_Init has been called on this process (queries
 *  MPI_Initialized). Returns 0 if MPI is not compiled in OR not
 *  initialised. Safe to call before any GPR construction. */
int gpr_mpi_initialized(void);

/** @brief Returns the MPI rank in MPI_COMM_WORLD on this process, or 0 if
 *  MPI is not initialised / not compiled in. */
int gpr_mpi_world_rank(void);

/** @brief Returns the MPI size of MPI_COMM_WORLD on this process, or 1 if
 *  MPI is not initialised / not compiled in. */
int gpr_mpi_world_size(void);

/** @brief Returns the OpenMP thread budget for this process
 *  (omp_get_max_threads). Returns 1 if OpenMP is not compiled in. */
int gpr_omp_max_threads(void);

/** @} */

/* Uncertainty mode constants matching gpr::UncertaintyMode in
 * structures/Structures.h. Use with gpr_dimer_config_t.uncertainty_mode
 * and gpr_neb_config_t.uncertainty_mode.
 *
 * GPR_UQ_LAPLACE_SLICE is the slice-sampling Laplace marginalisation
 * (Murray & Adams 2010 NIPS, Neal 2003 doubling slice). Combined with
 * use_psis_laplace=1 + use_delta_method=1 it enables the analytical
 * INLA-Delta variance (Rue 2009 sec 3.2; bench-validated 1.20-1.30x
 * faster than MAP). */
typedef enum {
    GPR_UQ_MAP = 0,
    GPR_UQ_BMA = 1,
    GPR_UQ_LAPLACE = 2,
    GPR_UQ_EB = 3,
    GPR_UQ_SVGD = 4,
    GPR_UQ_LAPLACE_SLICE = 5 /* PSIS-Laplace + INLA-Delta variance arm */
} gpr_uncertainty_mode_t;

/* Hyperparameter optimiser. Use with gpr_neb_config_t.hyperparameter_mode.
 * GPR_HOPT_SCG selects rgmin's scaled conjugate gradient. */
typedef enum { GPR_HOPT_SCG = 0, GPR_HOPT_INLA = 1 } gpr_hyperparameter_mode_t;

/* Hyperparameter objective. Use with gpr_neb_config_t.hyperparameter_objective.
 */
typedef enum {
    GPR_HOBJ_NLML = 0,
    GPR_HOBJ_LOO = 1
} gpr_hyperparameter_objective_t;

/** @brief Library defaults of every gpr_dimer_config_t field. */
gpr_dimer_config_t gpr_dimer_config_defaults(void);

/**
 * @brief NEB search configuration.
 *
 * The layered-chain knobs (uncertainty_mode, use_psis_laplace,
 * use_psis_deterministic, use_delta_method, rff_features,
 * hyperparameter_mode, max_inner_iter_gp, inner_conv_tol) and the trust
 * fields act in the GP modes GPR_NEB_GP_OIE and GPR_NEB_GP_AIE, which run
 * through gpr_neb_search_gp, gpr_neb_search_gp_potential and
 * gpr_ocineb_search (ABI 1.2): those entry points carry the atoms and the
 * GP settings the surrogate is built from. gpr_neb_search runs
 * GPR_NEB_GP_OIE and GPR_NEB_GP_AIE when n_coords is a multiple of 3, by
 * building all-moving atoms with gpr_atoms_create_simple and calling
 * gpr_neb_search_gp. It returns NULL with GPR_ERR_INVALID_ARG and the
 * message kGpModeWithoutGp only when a GP mode has n_coords % 3 != 0.
 * gpr_neb_search_potential requires a positive multiple of 3 for every
 * mode, then runs a GP mode with all-moving atoms built from atomic_nrs
 * and typed by element. Both return NULL with GPR_ERR_INVALID_ARG and the
 * message kLocalModeEntry for GPR_NEB_GP_LOCAL (the potential entry checks
 * the length first).
 * n_atoms is ignored by the GP entry points, which take the atom count
 * from the atoms handle or from n_coords.
 */
typedef struct {
    gpr_neb_mode_t mode;      /**< Evaluation mode. Default: GPR_NEB_GP_OIE */
    double conv_tol;          /**< Max force convergence. Default: 0.05 */
    int max_outer_iter;       /**< Default: 200 */
    int max_inner_iter;       /**< Legacy AIE inner step count. Default: 100 */
    double inner_step_size;   /**< Steepest descent step. Default: 0.01 */
    double spring_constant;   /**< NEB spring constant k_max. Default: 5.0 */
    int climbing_image;       /**< 0=off, 1=on. Default: 1 */
    double ci_activation_tol; /**< CI activation threshold. Default: 0.5 */
    int n_atoms;              /**< For IDPP init. Default: 0 */
    int use_idpp;             /**< 0=off, 1=on. Default: 0 */
    gpr_acquisition_t acquisition; /**< OIE acquisition. Default: TPE */
    double ucb_kappa;              /**< UCB exploration param. Default: 1.0 */
    int evals_per_iter;            /**< OIE images per outer iter. Default: 1 */
    int use_triplet;               /**< OIE: eval i-1,i,i+1. Default: 0 */
    unsigned int seed;             /**< RNG seed. Default: 42 */
    int verbose;                   /**< Default: 1 */

    /* ---- Layered-chain knobs (GP-OIE modes only) ---------------- */
    gpr_uncertainty_mode_t uncertainty_mode; /**< Default: GPR_UQ_MAP */
    int use_psis_laplace;                    /**< 0=off, 1=on. Default: 0 */
    int use_psis_deterministic; /**< Axial-grid sampler. Default: 1 */
    int use_delta_method;       /**< INLA-Delta variance. Default: 0 */
    int use_zbl_prior_mean;     /**< Residual ZBL GP prior mean. Default: 0 */
    int rff_features;           /**< 0=off, >0 fixed count, -1 selects the count
                                     by held-out validation. Default: 0 */
    gpr_hyperparameter_mode_t hyperparameter_mode; /**< Default: GPR_HOPT_SCG */
    gpr_hyperparameter_objective_t
        hyperparameter_objective; /**< Default: GPR_HOBJ_NLML */
    int max_inner_iter_gp;        /**< GP-only inner steps. Nonpositive selects
                                      condition-driven stopping. Default: 0 */
    double inner_conv_tol;        /**< Inner GP-force tol. Default: 1e-3 */

    /* GPRD/ChemGP-style atomic trust region for GP inner steps. */
    gpr_distance_metric_t trust_metric; /**< Default: GPR_DIST_EMD */
    int use_adaptive_trust;             /**< 0=fixed, 1=adaptive. Default: 0
                                           (fixed-EMD certificate). */
    double trust_radius;                /**< Fixed radius. Default: 0.5 */
    double trust_adaptive_A;            /**< A/sqrt(N) cap. Default: 1.3 */
    double trust_adaptive_floor;        /**< Cap floor. Default: 0.25 */
    double trust_t_min;                 /**< Adaptive floor. Default: 0.15 */
    double trust_delta_explore;         /**< Adaptive span. Default: 0.35 */
    int trust_half_life;                /**< Training half-life. Default: 50 */
    double trust_ratio_at_limit;        /**< MAX_1D_LOG ratio. Default: 0.4 */

    /* ScaLAPACK controls for GP-backed NEB modes. */
    int scalapack_block_size; /**< 0=backend default; >0 requests ScaLAPACK
                                 block size. Default: 0 */
    int scalapack_nprow; /**< 0=backend default; >0 requests BLACS process rows.
                            Default: 0 */

    /* Global L-BFGS band-optimizer controls (mirror gprn CLI --neb-lbfgs-*). */
    double lbfgs_max_move;          /**< Unweighted per-atom Cartesian cap, A.
                                         Not a mass-weighted Matter displacement.
                                         Default: 0.1 (matches GPNEBConfig) */
    int lbfgs_memory;               /**< History size m. Default: 20 */
    double lbfgs_inverse_curvature; /**< Default H0 scaling. Default: 0.01 */
    double
        lbfgs_finite_difference; /**< FD probe for first step. Default: 1e-6 */
    int lbfgs_auto_scale;        /**< 0=off, 1=on. Default: 1 */
    int lbfgs_angle_reset;       /**< 0=off, 1=on. Default: 1 */
    int lbfgs_distance_reset;    /**< 0=off, 1=on. Default: 1 */

    /* Compatibility fields; GP-NEB reparametrization is event-driven. */
    int reparam_period;    /**< Legacy periodic control, retained for ABI
                              compatibility. Default: 0 */
    double reparam_tol;    /**< Legacy spacing control, retained for ABI
                              compatibility. Default: -1 */
    int use_ff_prior_mean; /**< Teng Morse FF prior mean. Default: 0 */

} gpr_neb_config_t;

/** @brief Library defaults of every gpr_neb_config_t field. */
gpr_neb_config_t gpr_neb_config_defaults(void);

/**
 * @brief Local-band knobs (ABI 1.6), the gp_local_* fields of the C++ config.
 * Start from gpr_local_band_config_defaults(). Lengths are Angstrom.
 * force_stop_certificate asks for the band index certificate;
 * certificate_step is the stencil displacement, and 0 keeps the library
 * step. gpr_neb_search_local is the entry point: gpr_neb_search and
 * gpr_neb_search_potential reject GPR_NEB_GP_LOCAL with
 * GPR_ERR_INVALID_ARG (kLocalModeEntry).
 */
typedef struct {
    double fraction; /**< Endpoint-displacement fraction. Default: 0.1 */
    double radius;   /**< Neighbour radius, 0 keeps the fraction. Default: 0 */
    int window;      /**< Retained local observations. Default: 16 */
    double trust;    /**< Polish trust radius. Default: 0.3 */
    int inner_max;   /**< Quasi-Newton iterations per polish. Default: 20 */
    int refit_iters; /**< Marginal-likelihood iterations, 0 keeps the seed.
                          Default: 0 */
    double inner_tol_factor; /**< Polish exit, multiple of conv_tol. Default:
                                0.5 */
    int phase; /**< 1: finish local atoms after the substrate. Default: 1 */
    int refit_every;     /**< Rebuild the residual every this many outers.
                              0 never rebuilds. Default: 4 */
    double noise;        /**< Energy and gradient noise. Default: 1e-3 */
    double pair_cutoff;  /**< Pair spline cutoff, 0 disables it. Default: 9.5 */
    double pair_spacing; /**< Knot spacing, 0 derives it. Default: 0 */
    double far_trust;    /**< Substrate step trust. Default: 0.5 */
    double far_refresh;  /**< Displacement that refreshes the substrate Hessian.
                              Default: 0.05 */
    int initial_sweep; /**< 1: measure the seeded interior first. Default: 1 */
    int batch;         /**< Images measured per round. Default: 1 */
    int batch_growth;  /**< Rounds per extra batch image, 0 holds it. Default: 8
                        */
    int batch_max;     /**< Largest batch. Default: 3 */
    int sweep_images;  /**< Bands this small measure every image. Default: 0 */
    int jacobi;        /**< 1: scale the local block by the baseline Hessian.
                            Default: 0 */
    double grow_radius; /**< Radius that grows a stalled local set, 0 never.
                             Default: 3 */
    int safeguard;      /**< 1: halve a step that raises the surrogate force.
                             Default: 1 */
    int keep_memory; /**< 1: keep quasi-Newton memory across outers. Default: 1
                      */
    int residual;    /**< 1: add the local GP residual. Default: 1 */
    double pair_split;        /**< Pairs beyond this distance are held linear.
                                   0 evaluates every pair. Default: 7 */
    double pair_tail_refresh; /**< Resum the held pairs after this move.
                                 Default: 0 */
    int cycles; /**< Substrate and polish cycles per outer. Default: 2 */
    int sweep;  /**< 1: measure every image after each polish. Default: 0 */
    int force_stop_certificate; /**< 1: certify the stopped band. Default: 0 */
    double certificate_step;    /**< Stencil step. 0 selects the library step.
                                     Default: 0 */
    int vibrational_stencil;    /**< 0 = full Cartesian stencil, 1 = vibrational
                                     directions. Default: 0. Any other value is
                                     rejected. Appended in ABI 1.21; callers
                                     built against an older header must recompile
                                     before passing this struct. The tail padding
                                     of gpr_neb_config_t is not this field: that
                                     struct stays 280 bytes, and the non-local
                                     search takes the choice from
                                     gpr_neb_request_vibrational_stencil. */
} gpr_local_band_config_t;

/** @brief Library defaults of every gpr_local_band_config_t field (ABI 1.6). */
gpr_local_band_config_t gpr_local_band_config_defaults(void);

/**
 * @brief How a periodic band builds its initial path (ABI 1.7).
 * GPLocalBand's "linear", "idpp" and "sidpp".
 */
typedef enum {
    GPR_PERIODIC_BAND_LINEAR = 0,
    GPR_PERIODIC_BAND_IDPP = 1,
    GPR_PERIODIC_BAND_SIDPP = 2
} gpr_periodic_band_initial_t;

/**
 * @brief Periodic local band (ABI 1.7): the choices GPLocalBand makes on top of
 * gpr_local_band_config_t. Start from gpr_periodic_band_config_defaults().
 * Lengths are Angstrom, fmax is eV/Angstrom. convergence_norm -1 keeps the
 * mode's own norm; otherwise it is a gpr_conv_norm_t. The local knobs and
 * the certificate stay on gpr_local_band_config_t and
 * gpr_neb_request_index_certificate: this struct does not repeat them.
 */
typedef struct {
    double fmax;            /**< Force tolerance. Default: 0.05 */
    double spring_constant; /**< Uniform spring, eV/A^2. Default: 5 */
    double max_move;        /**< Per-atom step cap. Default: 0.2 */
    int steps;              /**< Outer-iteration budget. Default: 1000 */
    int climb;              /**< 1: the highest image climbs. Default: 1 */
    int initial;       /**< gpr_periodic_band_initial_t. Default: linear. SIDPP
                          builds the sequential IDPP path. This field alone
                          chooses the initializer: gpr_neb_request_sidpp has no
                          effect on gpr_neb_search_periodic or
                          gpr_neb_search_periodic_potential. */
    unsigned int seed; /**< Default: 42 */
    int verbose;       /**< Default: 0 */
    int convergence_norm; /**< -1, or a gpr_conv_norm_t. Default: -1 */
} gpr_periodic_band_config_t;

/** @brief Library defaults of every gpr_periodic_band_config_t field
 *  (ABI 1.7). */
gpr_periodic_band_config_t gpr_periodic_band_config_defaults(void);

/**
 * @brief Ask the next NEB search on this thread to certify the stopped band
 * (ABI 1.6). enable 0 is the default. step 0 selects the library stencil
 * step; a negative step is GPR_ERR_INVALID_ARG. The request is consumed
 * by that search. gpr_neb_search_local also honours
 * gpr_local_band_config_t::force_stop_certificate. On
 * gpr_neb_search_periodic and gpr_neb_search_periodic_potential a nonzero
 * step takes precedence over gpr_local_band_config_t::certificate_step, and
 * step 0 leaves that field's step in place.
 */
int gpr_neb_request_index_certificate(int enable, double step);

/**
 * @brief Select the IDPP initializer for the next NEB search on this thread
 * (ABI 1.16). enable 1 selects SIDPP and enable 0 selects classic IDPP.
 * SIDPP is the library default. The request is consumed by that search,
 * including when validation rejects the search. It has no effect on
 * gpr_neb_search_periodic or gpr_neb_search_periodic_potential: those take
 * the initializer from gpr_periodic_band_config_t::initial alone, and they
 * still consume the request.
 */
int gpr_neb_request_sidpp(int enable);

/**
 * @brief Choose the true-oracle Hessian stencil for the next non-local NEB
 * search on this thread (ABI 1.21). mode 0 is full, every Cartesian
 * coordinate, and mode 1 is vibrational. Any other value is
 * GPR_ERR_INVALID_ARG. The request is consumed by that search. A local or
 * periodic band takes the choice from gpr_local_band_config_t instead, and
 * still consumes the request. gpr_neb_config_t is unchanged: its tail
 * padding stays unread, so a caller built against ABI 1.14 keeps working.
 */
int gpr_neb_request_vibrational_stencil(int mode);

/**
 * @brief Minimizer configuration.
 */
typedef struct {
    double trust_radius;     /**< Default: 0.1 */
    double conv_tol;         /**< Oracle gradient norm. Default: 5e-3 */
    int max_iter;            /**< Outer surrogate-relaxation cycles (up to 200
                                  inner surrogate steps by default; override
                                  with gpr_minimize_request_max_inner_steps()).
                                  Default: 500 */
    int max_oracle_calls;    /**< Hard cap, 0=unlimited. Default: 0 */
    int gp_train_iter;       /**< SCG iterations for retraining. Default: 300 */
    int n_initial_perturb;   /**< Initial perturbation samples. Default: 4 */
    double perturb_scale;    /**< Perturbation magnitude. Default: 0.1 */
    double max_move;         /**< Max displacement per step. Default: 0.1 */
    int max_training_points; /**< 0=keep all. Default: 0 */
    int fps_history;         /**< 0=no FPS pruning. Default: 0 */
    double jitter_sigma2;    /**< Default: 1e-6 */
    int verbose;             /**< Default: 1 */
    unsigned int seed;       /**< Default: 42 */
} gpr_minimize_config_t;

/** @brief Library defaults of every gpr_minimize_config_t field. */
gpr_minimize_config_t gpr_minimize_config_defaults(void);

/**
 * @brief Set the inner surrogate L-BFGS step cap for the next gpr_minimize
 * call on this thread (ABI 1.18).
 *
 * Each outer cycle (bounded by gpr_minimize_config_t::max_iter) runs up to
 * max_inner_steps inner surrogate L-BFGS steps. The library default is 200;
 * passing a value less than 1 returns GPR_ERR_INVALID_ARG without altering
 * any pending request. The request is consumed by the next gpr_minimize call
 * on the calling thread, including when validation rejects the call. A call
 * takes the request when it starts and leaves none pending while it runs, so
 * a gpr_minimize call made from inside an oracle callback does not inherit
 * its caller's request. A request made in a callback applies to the next call
 * after it, nested or not, and stays pending if no call follows.
 */
int gpr_minimize_request_max_inner_steps(int max_inner_steps);

/** @} */

/* ======================================================================
 * Section 5: Atoms Configuration
 * ====================================================================== */

/**
 * @defgroup gpr_capi_atoms Atoms configuration
 * @ingroup gpr_capi
 * @{
 */

/**
 * @brief Create an atoms configuration handle from descriptor.
 * Returns NULL on failure (check gpr_last_error()).
 */
gpr_atoms_t gpr_atoms_create(const gpr_atoms_config_t* config);

/** @brief Destroy atoms configuration. Destroying NULL or a live handle
 *  clears gpr_last_status() and gpr_last_error(), while preserving a pending
 *  GPR_ERR_ORACLE during cleanup. A second call reports
 *  GPR_ERR_INVALID_ARG through gpr_last_status() and does not free the
 *  handle again. */
void gpr_atoms_destroy(gpr_atoms_t atoms);

/** @brief Number of moving (non-frozen) atoms. */
int gpr_atoms_n_moving(gpr_atoms_t atoms);

/** @brief Number of pair types. */
int gpr_atoms_n_pairtypes(gpr_atoms_t atoms);

/** @} */

/* ======================================================================
 * Section 6: GP/TP Model (Tier 2 -- Low-level)
 * ====================================================================== */

/**
 * @defgroup gpr_capi_model GP/TP model (Tier 2)
 * @ingroup gpr_capi
 * @{
 */

/** @brief Create a GP or TP model. Returns NULL on failure. */
gpr_model_t gpr_model_create(gpr_model_type_t type);

/** @brief Destroy model. Destroying NULL or a live handle clears
 *  gpr_last_status() and gpr_last_error(), while preserving a pending
 *  GPR_ERR_ORACLE during cleanup. A second call reports
 *  GPR_ERR_INVALID_ARG through gpr_last_status() and does not free the
 *  handle again. */
void gpr_model_destroy(gpr_model_t model);

/** @brief Query model type. */
gpr_model_type_t gpr_model_type(gpr_model_t model);

/**
 * @brief Initialize model with configuration and atom setup.
 * Must be called before train(). Can be called again to reconfigure: the
 * model is rebuilt, so it is untrained and later fits start from the library
 * defaults exactly as on a fresh handle.
 */
int gpr_model_init(gpr_model_t model, const gpr_model_config_t* config,
                   gpr_atoms_t atoms);

/**
 * @brief Train the model on observations.
 *
 * When a collapsed output scale hides the observed force, the train may
 * retry once with the gradient-implied output-scale floor. The retry is
 * kept only when the optimizer reports success and the posterior
 * represents the force. gpr_model_fit_iterations then reports the
 * retry's iterations, not the sum of both passes.
 *
 * @param model    Initialized model handle
 * @param R       Positions, row-major (n_obs x n_coords)
 * @param E       Energies (n_obs)
 * @param G       Gradients, row-major (n_obs x n_coords)
 * @param n_obs   Number of observations
 * @param n_coords Coordinate dimension (3 times the number of moving atoms)
 */
int gpr_model_train(gpr_model_t model, const double* R, const double* E,
                    const double* G, int n_obs, int n_coords);

/**
 * @brief Fit all supplied rows by prior-free Gaussian marginal likelihood
 * (ABI 1.13).
 *
 * Every array extent is measured in doubles. `lengthscales_len` must hold the
 * value returned by gpr_model_n_lengthscales. This entry point installs the
 * fitted posterior exactly as gpr_model_train does. When the first start does
 * not converge the fit restarts once, still prior-free; the report's
 * `optimizer_iterations` then covers both passes and gpr_model_fit_restarts
 * returns 1.
 */
int gpr_model_train_marginal_likelihood_checked(
    gpr_model_t model, const double* R, size_t R_len, const double* E,
    size_t E_len, const double* G, size_t G_len, int n_obs, int n_coords,
    gpr_marginal_likelihood_report_t* report, double* lengthscales,
    size_t lengthscales_len);

/**
 * @brief Zero the train-phase walls. The next train or predict accumulates into
 * a fresh sample. Any pointer passed to gpr_train_phase_read may be NULL.
 */
void gpr_train_phase_reset(void);

/**
 * @brief Iterations the last train ran, or -1 when the model is missing.
 *
 * The count is rgmin's SCG steps plus the L-BFGS fallback steps that
 * finish a stalled rgmin SCG fit. After a restarted marginal-likelihood
 * fit this sums both passes. A kept collapsed-scale retry reports the
 * retry's iterations alone, not the sum of the failed pass and the
 * retry. An INLA train counts the Newton steps of that mode search
 * instead. A chemistry-factorized grid that selects a scale reports zero
 * rgmin steps. An atomic-environment fit reports that optimizer's steps.
 */
int gpr_model_fit_iterations(gpr_model_t model);
/**
 * @brief Restarts the last train needed (ABI 1.15).
 *
 * gpr_model_train_marginal_likelihood_checked restarts once when its first
 * start fails to converge and reports 1; every other train reports 0. The
 * count is also written when the restart fails and the fit returns
 * GPR_ERR_OPTIMIZER. GPR_ERR_NULL_HANDLE for a NULL model and
 * GPR_ERR_INVALID_ARG for an uninitialised model or a NULL `out`, which
 * leave `*out` unwritten.
 */
int gpr_model_fit_restarts(gpr_model_t model, int* out);
/**
 * @brief Why the last train stopped, as a static string.
 *
 * "budget" when an rgmin fit exhausts its iteration budget, "library" when
 * it does not. An INLA train uses those two words for its Newton search:
 * "budget" when the search uses its step cap without meeting its gradient
 * tolerance, and "library" otherwise: the gradient test stopped it, or it
 * failed before the cap. A chemistry-factorized grid that selects a scale
 * reports "library". An atomic-environment fit reports "budget" or
 * "library" for that optimizer. "restored scg point" when a rejected
 * L-BFGS fallback restores the SCG point. "wall-clock limit" when the wall is
 * already spent. "non-finite marginal likelihood" when a failed fit keeps a
 * non-finite input marginal likelihood. "unset" before any train.
 * "missing" for a NULL handle. Never NULL. Do not free.
 */
const char* gpr_model_fit_stop_reason(gpr_model_t model);

/**
 * @brief Read the walls accumulated since the last reset.
 * factor is the Cholesky factor, solves are the triangular substitutions,
 * eigen is the stable-basis symmetric eigensolve, kernel is kernel assembly,
 * hessian is the hyperparameter gradient.
 */
void gpr_train_phase_read(double* factor_s, double* solve_s, double* eigen_s,
                          double* kernel_s, double* hessian_s);

/**
 * @brief Read the leaves that sit beside the five train walls.
 * setup is model preparation, descriptor is the dual-kernel features,
 * posterior is the weight solve after the eigensolve, subset is the
 * optimization sample, objective is the marginal likelihood, and
 * condition is the full-data rebuild. Any pointer may be NULL.
 * objective and condition wrap other leaves. The disjoint coverage sum
 * is factor, solve, eigen, kernel, gradient, curvature, energy,
 * schedule, setup, cache, descriptor, posterior, and subset.
 */
void gpr_train_phase_read_leaves(double* setup_s, double* descriptor_s,
                                 double* posterior_s, double* subset_s,
                                 double* objective_s, double* condition_s,
                                 double* cache_s, double* curvature_s,
                                 double* energy_s, double* schedule_s);

/**
 * @brief Incremental update: append observations and retrain.
 */
int gpr_model_update(gpr_model_t model, const double* R_new,
                     const double* E_new, const double* G_new, int n_new,
                     int n_coords);

/**
 * @brief Predict energy and gradient at a query point.
 *
 * @param model    Trained model handle
 * @param R_query  Positions (n_coords)
 * @param E_out    Predicted energy (scalar)
 * @param G_out    Predicted gradient (n_coords, caller-allocated)
 * @param n_coords Coordinate dimension used for training
 */
int gpr_model_predict(gpr_model_t model, const double* R_query, double* E_out,
                      double* G_out, int n_coords);

/**
 * @brief Factors of one trained energy prediction.
 * energy is the library prediction. scale and mean undo the training
 * standardization of the kernel contraction. kstar and weights hold that
 * contraction, in the trained factor order, and order receives their
 * length. capacity is the buffer length for both arrays.
 */
int gpr_model_prediction_factors(gpr_model_t model, const double* R_query,
                                 int n_coords, double* energy, double* scale,
                                 double* mean, double* kstar, double* weights,
                                 int capacity, int* order);

/**
 * @brief Predict variance at a query point.
 */
int gpr_model_predict_variance(gpr_model_t model, const double* R_query,
                               double* var_E_out, double* var_G_out,
                               int n_coords);

/**
 * @brief Predict energy, gradient, and variance in one call.
 */
int gpr_model_predict_full(gpr_model_t model, const double* R_query,
                           double* E_out, double* G_out, double* var_E_out,
                           double* var_G_out, int n_coords);

/**
 * @brief Batch prediction at multiple query points.
 * var_E_out and var_G_out may be NULL to skip variance.
 */
int gpr_model_predict_batch(gpr_model_t model, const double* R_queries,
                            double* E_out, double* G_out, double* var_E_out,
                            double* var_G_out, int n_queries, int n_coords);

/**
 * @brief Extent-checked forms of the training and prediction calls (ABI 1.11).
 *
 * Each takes the length of every caller buffer, in doubles, after the
 * pointer. A call that would read or write past a buffer returns
 * GPR_ERR_INVALID_ARG, with the buffer named in gpr_last_error(), instead of
 * touching memory the caller does not own. The checks are
 *
 * - R, G (train, update): n_obs * n_coords, E: n_obs;
 * - R_query, v, G_out, var_G_out, Hv_out: n_coords;
 * - H_out: n_coords * n_coords;
 * - R_queries, G_out, var_G_out (batch): n_queries * n_coords, E_out and
 *   var_E_out: n_queries.
 *
 * A NULL pointer is not measured: it is rejected, or is an absent optional
 * output, exactly as in the unchecked call, and its length is ignored.
 * Otherwise each call behaves as the call of the same name without the
 * suffix. The Fortran GPModel type calls these.
 */
int gpr_model_train_checked(gpr_model_t model, const double* R, size_t R_len,
                            const double* E, size_t E_len, const double* G,
                            size_t G_len, int n_obs, int n_coords);
/** @brief Extent-checked gpr_model_update (ABI 1.11). */
int gpr_model_update_checked(gpr_model_t model, const double* R_new,
                             size_t R_len, const double* E_new, size_t E_len,
                             const double* G_new, size_t G_len, int n_new,
                             int n_coords);

/**
 * @brief Append rows at the fitted hyperparameters by a Cholesky block update
 * (ABI 1.13).
 *
 * No hyperparameter optimization or full factorization is attempted. Returns
 * GPR_ERR_UNSUPPORTED when the live posterior cannot be extended in place.
 */
int gpr_model_append_fixed_checked(gpr_model_t model, const double* R_new,
                                   size_t R_len, const double* E_new,
                                   size_t E_len, const double* G_new,
                                   size_t G_len, int n_new, int n_coords);

/**
 * @brief Evaluate true-force calibration on held-out rows (ABI 1.13).
 *
 * `G_true` is the true energy gradient; force residual signs are converted
 * internally. The held-out rows are never added to the fitted model.
 * Standardized residuals use latent force variances after removing the
 * reported training-residual multiplier. Exactly deterministic components
 * with exactly zero residual are omitted without a variance floor. The
 * nominal probability must produce a finite, representable central Gaussian
 * quantile.
 */
int gpr_model_calibrate_forces_checked(gpr_model_t model,
                                       const double* R_holdout, size_t R_len,
                                       const double* G_true, size_t G_len,
                                       int n_holdout, int n_coords,
                                       double nominal_probability,
                                       gpr_calibration_report_t* report);

/**
 * @brief Closed-form leave-one-out calibration of all training channels
 * (ABI 1.13).
 *
 * Uses Rasmussen & Williams (2006), section 5.4.2, directly from the active
 * posterior's weights and inverse diagonal. It performs no oracle calls and
 * does not alter the fitted model. The report uses the same residual,
 * coverage, scale and log-density fields as held-out force calibration;
 * `posterior_variance_scale` is 1 because this calculation uses the fitted
 * covariance itself. The nominal probability must produce a finite,
 * representable central Gaussian quantile.
 */
int gpr_model_calibrate_loo_checked(gpr_model_t model,
                                    double nominal_probability,
                                    gpr_calibration_report_t* report);
/** @brief Extent-checked gpr_model_predict (ABI 1.11). */
int gpr_model_predict_checked(gpr_model_t model, const double* R_query,
                              size_t R_len, double* E_out, double* G_out,
                              size_t G_len, int n_coords);
/** @brief Extent-checked gpr_model_predict_variance (ABI 1.11). */
int gpr_model_predict_variance_checked(gpr_model_t model, const double* R_query,
                                       size_t R_len, double* var_E_out,
                                       double* var_G_out, size_t var_G_len,
                                       int n_coords);
/** @brief Extent-checked gpr_model_predict_full (ABI 1.11). */
int gpr_model_predict_full_checked(gpr_model_t model, const double* R_query,
                                   size_t R_len, double* E_out, double* G_out,
                                   size_t G_len, double* var_E_out,
                                   double* var_G_out, size_t var_G_len,
                                   int n_coords);
/** @brief Extent-checked gpr_model_predict_batch (ABI 1.11). */
int gpr_model_predict_batch_checked(gpr_model_t model, const double* R_queries,
                                    size_t R_len, double* E_out, size_t E_len,
                                    double* G_out, size_t G_len,
                                    double* var_E_out, size_t var_E_len,
                                    double* var_G_out, size_t var_G_len,
                                    int n_queries, int n_coords);

/**
 * @brief Dense Hessian of the posterior mean at a query point.
 *
 * H_out is row-major (n_coords x n_coords). The stored matrix is the
 * symmetric part, and a failing call does not write it. The sources are
 * tried in this order. An active posterior whose background and residual
 * kernels are both exact assembles their matrices. Otherwise, when the model
 * is neither an atomic environment nor an active posterior, a prepared HS-SVD
 * operator applied to the identity is the matrix, and it is tried before any
 * exact MAP kernel Hessian. A failed apply is final: it does not fall through
 * to the exact kernel, the action columns or the fourth-order stencil,
 * GPR_ERR_UNSUPPORTED is returned, and H_out is not written. When that
 * operator is not prepared, a MAP kernel with an exact Hessian assembles the
 * matrix from the columns of its exact action. For the inverse-distance
 * squared exponential, each column applies the prepared extended-precision
 * contraction and its pair-local radial blocks. Refusal of an exact term is
 * final and is not replaced by a finite-difference stencil, including in a
 * mean with one exact term and one generic term. A generic term without an
 * analytic contraction is not a refusal; the matrix is then the columns of
 * the prepared mean-Hessian action, whose generic miss uses the fourth-order
 * stencil of the mean gradient. An atomic-environment model skips the exact and
 * HS-SVD assembly and always uses the dispatched product. GPR_ERR_UNSUPPORTED
 * reports a refusal or an unavailable Hessian.
 *
 * @param model    Trained model handle
 * @param R_query  Positions (n_coords)
 * @param H_out    Hessian (n_coords * n_coords, caller-allocated)
 * @param n_coords Coordinate dimension used for training
 */
int gpr_model_predict_hessian(gpr_model_t model, const double* R_query,
                              double* H_out, int n_coords);

/**
 * @brief Extent-checked mean-Hessian prediction (ABI 1.24).
 *
 * R_query must hold at least n_coords doubles and H_out at least
 * n_coords * n_coords doubles. A short buffer returns GPR_ERR_INVALID_ARG
 * before H_out is written.
 */
int gpr_model_predict_hessian_checked(gpr_model_t model, const double* R_query,
                                      size_t R_len, double* H_out, size_t H_len,
                                      int n_coords);

/**
 * @brief One action of the prepared posterior-mean Hessian (ABI 1.8):
 * Hv_out = H(R_query) v.
 *
 * An exact kernel that returns no action, or an action that returns false,
 * refuses, including when that term is one part of a mean whose other term
 * is generic. A kernel without an analytic contraction uses the
 * fourth-order gradient stencil. An atomic-environment model uses the
 * dispatched product. A failing call does not write Hv_out.
 * GPR_ERR_UNSUPPORTED reports a missing action or an action that returns
 * false. GPR_ERR_INTERNAL reports a product whose length is not n_coords.
 *
 * @param model    Trained model handle
 * @param R_query  Positions (n_coords)
 * @param v        Direction (n_coords)
 * @param Hv_out   Product (n_coords, caller-allocated)
 * @param n_coords Coordinate dimension used for training
 */
int gpr_model_predict_hessian_action(gpr_model_t model, const double* R_query,
                                     const double* v, double* Hv_out,
                                     int n_coords);

/**
 * @brief Extent-checked mean-Hessian action (ABI 1.12).
 *
 * R_query, v and Hv_out must each hold at least n_coords doubles. A short
 * buffer returns GPR_ERR_INVALID_ARG before Hv_out is written.
 */
int gpr_model_predict_hessian_action_checked(gpr_model_t model,
                                             const double* R_query,
                                             size_t R_len, const double* v,
                                             size_t v_len, double* Hv_out,
                                             size_t Hv_len, int n_coords);

/**
 * @brief Whether the trained prediction kernel supports a query (ABI 1.12).
 *
 * This is the same correlation-support decision used by the GP active-learning
 * loops; the C API adds no threshold. On success, supported is one inside the
 * kernel support and zero outside it. An initialized but untrained model
 * reports zero.
 */
int gpr_model_prediction_supported(gpr_model_t model, const double* R_query,
                                   int n_coords, int* supported);

/**
 * @brief Extent-checked prediction-support query (ABI 1.12).
 *
 * R_query must hold at least n_coords doubles. A short buffer returns
 * GPR_ERR_INVALID_ARG before supported is written.
 */
int gpr_model_prediction_supported_checked(gpr_model_t model,
                                           const double* R_query, size_t R_len,
                                           int n_coords, int* supported);

/**
 * @brief Certified energy-variance enclosure [lower, upper] for each query
 * (ABI 1.14).
 *
 * Evaluates the HS-SVD MAP bordered Schur variance enclosure
 *   var_E_lower_out[j] <= var_E(x_j) <= var_E_upper_out[j]
 * for n_queries points in R_queries (n_queries * n_coords). Both output
 * arrays have length n_queries. Endpoints are rounded outward to binary64 and
 * scaled by y_scale^2 * calibration_factor.
 *
 * Preconditions and failure modes:
 * - Requires a trained exact-kernel HS-SVD MAP model. Other paths return
 *   GPR_ERR_UNSUPPORTED without writing output buffers.
 * - The noise is the model's likelihood variance plus jitter, floored by the
 *   same condition floor the trained mean, log-determinant and LOO routes
 *   invert, so a noise below that floor (an analytic oracle's 0, or an HVP
 *   roundoff variance) names the posterior the model was trained on. Both
 *   endpoints are the enclosure of that floored noise.
 * - Requires K + sigma2 I to be certified positive definite above the factor's
 *   eigen/QR backward-error bound at that noise. Certification failure returns
 *   GPR_ERR_CHOLESKY. A negative lower endpoint is clamped to zero when the
 *   upper endpoint is nonnegative; a negative upper endpoint returns
 *   GPR_ERR_CHOLESKY.
 */
int gpr_model_predict_energy_variance_interval(gpr_model_t model,
                                               const double* R_queries,
                                               int n_queries, int n_coords,
                                               double* var_E_lower_out,
                                               double* var_E_upper_out);

/**
 * @brief Extent-checked energy-variance enclosure (ABI 1.14).
 *
 * R_queries must hold at least n_queries*n_coords doubles and each output
 * must hold at least n_queries doubles. Short buffers return
 * GPR_ERR_INVALID_ARG without writing either output.
 */
int gpr_model_predict_energy_variance_interval_checked(
    gpr_model_t model, const double* R_queries, size_t R_len, int n_queries,
    int n_coords, double* var_E_lower_out, size_t var_E_lower_len,
    double* var_E_upper_out, size_t var_E_upper_len);

/**
 * @brief Noise a trained model conditions on and the interval's certificate
 * margin (ABI 1.14).
 *
 * All noise values are in the units of gpr_model_get_sigma2.
 * `sigma2_requested` is the likelihood variance plus the jitter,
 * `sigma2_floored` is that noise after the condition floor every mean,
 * log-determinant, LOO and interval route applies (the noise the trained
 * factor inverts), and `floor_active` is 1 when the floor raised it.
 * `certificate_gap` is eps_k - lambda_min_cert of the exact-kernel factor:
 * K + sigma2 I is certified positive definite exactly when sigma2 exceeds it,
 * so it is nonpositive when the factor certifies without noise.
 * `sigma2_interval` is the noise
 * gpr_model_predict_energy_variance_interval certifies, equal to
 * `sigma2_floored`. `certified` is 1 when sigma2_floored exceeds
 * certificate_gap, that is when K + sigma2_floored I is certified positive
 * definite. A platform with no extended-precision working type reports
 * certified 0 and an infinite certificate_gap.
 */
typedef struct gpr_noise_floor_report {
    double sigma2_requested;
    double sigma2_floored;
    double certificate_gap;
    double sigma2_interval;
    int floor_active;
    int certified;
} gpr_noise_floor_report_t;

/**
 * @brief Report the condition-floored noise and certificate gap of a trained
 * model (ABI 1.14).
 *
 * Requires the model the interval supports: a trained exact-kernel HS-SVD MAP
 * model. Other models return GPR_ERR_UNSUPPORTED and leave *out untouched; a
 * factor that cannot be built returns GPR_ERR_CHOLESKY. An output scale that
 * is not 1 (normalization disabled) and not finite and positive with a normal
 * binary64 square returns GPR_ERR_INVALID_ARG. Builds the same
 * factor the interval uses, so a later interval call reuses it.
 */
int gpr_model_get_noise_floor_report(gpr_model_t model,
                                     gpr_noise_floor_report_t* out);

/** @} */

/* ======================================================================
 * Section 6b: Scalar GP and Bayesian Quadrature (ABI 1.17)
 * ====================================================================== */

/**
 * @defgroup gpr_capi_bq Scalar GP and Bayesian quadrature (ABI 1.17)
 * @ingroup gpr_capi
 *
 * A gpr_bq_t holds one scalar Gaussian process over `dimension` inputs and
 * integrates it in closed form over a box or a Gaussian measure.
 *
 * Ownership. gpr_bq_create returns a handle that the caller owns until it
 * passes it to gpr_bq_destroy. Every pointer argument is read or written
 * during the call and stays with the caller; the library copies what it
 * keeps. Row-major flat arrays hold points, one row per point.
 *
 * Single writer. A gpr_bq_t has one writer at a time. A call that changes
 * the handle (gpr_bq_reset, the train, append and fit calls, the set_* calls
 * and gpr_bq_destroy) must not overlap any other call on the same handle.
 * The library takes no lock on the handle; the table that tells a live
 * handle from a destroyed one has its own mutex, so calls on distinct
 * handles may run on different threads at once. A destroyed handle is
 * refused: a second gpr_bq_destroy sets GPR_ERR_INVALID_ARG in
 * gpr_last_status(), and any other call returns GPR_ERR_NULL_HANDLE (the
 * query functions return 0).
 *
 * Failure. Every function that returns int returns GPR_SUCCESS (0) or a
 * negative status and leaves its output buffers unwritten on failure. A
 * `_checked` function takes the length of each caller buffer in doubles
 * and returns GPR_ERR_INVALID_ARG for a short one. GPR_ERR_NOT_TRAINED
 * means the call needs observations. GPR_ERR_CHOLESKY means that the
 * covariance is singular or not positive definite at the hyperparameters the
 * call uses, as when two observations share a location and the noise is zero;
 * a train, append or set function returns it with the model unchanged. Other
 * BayesianQuadratureInferenceError failures, including an eigensolver failure,
 * return GPR_ERR_OPTIMIZER. GPR_ERR_OPTIMIZER means that hyperparameter
 * inference failed (including the case that every trial point of the optimizer
 * failed) and the model kept its previous state; the library does not
 * substitute another treatment.
 * @{
 */

/**
 * @brief Create a scalar GP / Bayesian quadrature handle.
 * @param config Copied; NULL selects gpr_bq_config_defaults(). Fields are
 *               validated (positive dimension, finite non-negative scales).
 * @return A new handle owned by the caller, or NULL with the status and
 *         message in gpr_last_status() / gpr_last_error(): GPR_ERR_INVALID_ARG
 *         for an invalid configuration, or GPR_ERR_UNSUPPORTED for an
 *         unsupported configuration (std::domain_error).
 */
gpr_bq_t gpr_bq_create(const gpr_bq_config_t* config);

/**
 * @brief Destroy a handle from gpr_bq_create.
 * Destroying NULL or a live handle clears gpr_last_status() and
 * gpr_last_error(), while preserving a pending GPR_ERR_ORACLE during cleanup.
 * A handle that is already destroyed is not touched and sets
 * GPR_ERR_INVALID_ARG in gpr_last_status().
 */
void gpr_bq_destroy(gpr_bq_t bq);

/**
 * @brief Replace the configuration and drop every observation and any stored
 * integration box.
 * @param config Copied; NULL selects gpr_bq_config_defaults().
 * @param bq Bayesian quadrature handle.
 * @return GPR_SUCCESS; GPR_ERR_NULL_HANDLE; GPR_ERR_INVALID_ARG for an
 *         invalid configuration or GPR_ERR_UNSUPPORTED for an unsupported
 *         configuration (std::domain_error); either leaves the handle
 *         unchanged.
 */
int gpr_bq_reset(gpr_bq_t bq, const gpr_bq_config_t* config);

/** @brief Input dimension of the configuration; 0 for NULL or a dead handle. */
int gpr_bq_dimension(gpr_bq_t bq);

/** @brief Number of stored observations; 0 for NULL or a dead handle. */
int gpr_bq_n_observations(gpr_bq_t bq);

/**
 * @brief Number of length scales: `dimension` when the configuration is ARD,
 * otherwise 1; 0 for NULL or a dead handle.
 */
int gpr_bq_n_lengthscales(gpr_bq_t bq);

/**
 * @brief Train on n_obs points and infer the integration box from the
 * training extrema.
 * @param X          n_obs * n_dims row-major coordinates (X_len doubles).
 * @param y          n_obs values (y_len doubles).
 * @param noise_var  n_obs non-negative observation variances, or NULL with
 *                   noise_var_len 0 for zero noise.
 * @param n_dims     Must equal gpr_bq_dimension().
 * @param bq Bayesian quadrature handle.
 * @param X_len Length of `X` in elements.
 * @param y_len Length of `y` in elements.
 * @param noise_var_len Length of `noise_var` in elements.
 * @param n_obs Number of training observations.
 * @return GPR_SUCCESS; GPR_ERR_INVALID_ARG for a short buffer, a non-finite
 *         value, a negative variance or a dimension mismatch;
 *         GPR_ERR_CHOLESKY when the covariance cannot be factored;
 *         GPR_ERR_OPTIMIZER when hyperparameter inference fails. A failed
 *         call leaves the model unchanged.
 */
int gpr_bq_train_checked(gpr_bq_t bq, const double* X, size_t X_len,
                         const double* y, size_t y_len, const double* noise_var,
                         size_t noise_var_len, int n_obs, int n_dims);

/**
 * @brief Train and store an explicit integration box. Each lower[d] is
 * finite and strictly below upper[d], and every training coordinate lies in
 * the closed interval. Null noise_var with a zero length stores zero noise,
 * as gpr_bq_train_checked does. The box is kept for later refits and for
 * appended rows.
 * @param lower,upper n_dims values each (lower_len, upper_len doubles).
 * @param bq Bayesian quadrature handle.
 * @param X Row-major training coordinates, one row per observation.
 * @param X_len Length of `X` in elements.
 * @param y Values at the training coordinates.
 * @param y_len Length of `y` in elements.
 * @param noise_var Observation variances, or NULL with length zero for zero
 * noise.
 * @param noise_var_len Length of `noise_var` in elements.
 * @param lower_len Length of `lower` in elements.
 * @param upper_len Length of `upper` in elements.
 * @param n_obs Number of training observations.
 * @param n_dims Number of coordinates per point; equals the handle dimension.
 * @return As gpr_bq_train_checked. A short buffer, a non-finite value, or a
 *         point outside the box returns GPR_ERR_INVALID_ARG and leaves the
 *         model unchanged. A null handle returns GPR_ERR_NULL_HANDLE.
 */
int gpr_bq_train_bounded_checked(gpr_bq_t bq, const double* X, size_t X_len,
                                 const double* y, size_t y_len,
                                 const double* noise_var, size_t noise_var_len,
                                 const double* lower, size_t lower_len,
                                 const double* upper, size_t upper_len,
                                 int n_obs, int n_dims);

/**
 * @brief Append n_new observations to a trained model.
 * @param refit Nonzero re-infers the hyperparameters with the configured
 *              treatment; zero keeps the current length scales and signal
 *              variance.
 * @param bq Bayesian quadrature handle.
 * @param X_new Row-major coordinates of the observations to append.
 * @param X_len Length of `X_new` in elements.
 * @param y_new Values at the coordinates to append.
 * @param y_len Length of `y_new` in elements.
 * @param noise_var_new New observation variances, or NULL with length zero for
 * zero noise.
 * @param noise_var_len Length of `noise_var_new` in elements.
 * @param n_new Number of observations to append.
 * @param n_dims Number of coordinates per point; equals the handle dimension.
 * @return As gpr_bq_train_checked, plus GPR_ERR_NOT_TRAINED before a train.
 *         A stored box rejects a row outside it with GPR_ERR_INVALID_ARG.
 */
int gpr_bq_append_checked(gpr_bq_t bq, const double* X_new, size_t X_len,
                          const double* y_new, size_t y_len,
                          const double* noise_var_new, size_t noise_var_len,
                          int n_new, int n_dims, int refit);

/**
 * @brief Re-infer the hyperparameters of a trained model with the given
 * treatment, which then becomes the configured treatment.
 * @param report            Optional fit report (may be NULL); see
 *                          gpr_bq_fit_report_t, including failed_trials.
 * @param lengthscales_out  Optional; receives gpr_bq_n_lengthscales() values
 *                          (lengthscales_len doubles). NULL needs length 0.
 * @param bq Bayesian quadrature handle.
 * @param mode Hyperparameter treatment to use for the fit.
 * @param lengthscales_len Length of `lengthscales_out` in elements.
 * @return GPR_SUCCESS; GPR_ERR_NULL_HANDLE; GPR_ERR_NOT_TRAINED;
 *         GPR_ERR_INVALID_ARG for an invalid treatment or output buffer;
 *         GPR_ERR_OPTIMIZER when the fit does not produce a finite posterior
 *         (the model is unchanged); GPR_ERR_CHOLESKY for a covariance that
 *         does not factor at fixed hyperparameters; GPR_ERR_ALLOC and
 *         GPR_ERR_SIZE_LIMIT keep their own status, and another runtime error
 *         is GPR_ERR_INTERNAL.
 */
int gpr_bq_fit_hyperparameters_checked(gpr_bq_t bq, gpr_bq_hyper_mode_t mode,
                                       gpr_bq_fit_report_t* report,
                                       double* lengthscales_out,
                                       size_t lengthscales_len);

/**
 * @brief Copy the current length scales out.
 * @param out gpr_bq_n_lengthscales() doubles (out_len doubles). Before a
 *            train these are the configured values.
 * @param bq Bayesian quadrature handle.
 * @param out_len Length of `out` in elements.
 */
int gpr_bq_get_lengthscales_checked(gpr_bq_t bq, double* out, size_t out_len);

/**
 * @brief Pin the length scales. A trained model is rebuilt with them held and
 * the signal variance kept at its current value; the observations and the
 * configured hyperparameter treatment stay unchanged.
 * @param values gpr_bq_n_lengthscales() positive finite doubles
 *               (values_len doubles).
 * @param bq Bayesian quadrature handle.
 * @param values_len Length of `values` in elements.
 * @return GPR_SUCCESS; GPR_ERR_INVALID_ARG for a wrong count or a value
 *         that is not positive and finite; another negative status when
 *         the rebuild fails. A failed call leaves the model unchanged.
 */
int gpr_bq_set_lengthscales_checked(gpr_bq_t bq, const double* values,
                                    size_t values_len);

/** @brief Signal variance of the posterior (squared output unit). `out`
 * receives one double. */
int gpr_bq_get_magn_sigma2(gpr_bq_t bq, double* out);

/**
 * @brief Pin the signal variance. A trained model is rebuilt with it held and
 * the length scales kept (an ARD set stays anisotropic); the configured
 * hyperparameter treatment stays unchanged.
 * @return GPR_ERR_INVALID_ARG unless `value` is positive and finite; another
 *         negative status when the rebuild fails (the model is unchanged).
 */
int gpr_bq_set_magn_sigma2(gpr_bq_t bq, double value);

/** @brief Extra observation-noise variance added to every observation.
 * `out` receives one double. */
int gpr_bq_get_extra_sigma2(gpr_bq_t bq, double* out);

/**
 * @brief Set the extra observation-noise variance. A trained model is refit
 * with its configured hyperparameter treatment.
 * @return GPR_ERR_INVALID_ARG unless `value` is non-negative and finite;
 *         another negative status when the refit fails, such as
 *         GPR_ERR_CHOLESKY for a covariance that no longer factors. A failed
 *         call leaves the stored value and the posterior unchanged.
 */
int gpr_bq_set_extra_sigma2(gpr_bq_t bq, double value);

/**
 * @brief Posterior mean and variance at n_queries points.
 * @param X_queries n_queries * n_dims row-major (X_len doubles).
 * @param mean_out  n_queries doubles (mean_len).
 * @param var_out   n_queries doubles (var_len), or NULL with var_len 0 to
 *                  skip the variance. Variances are of the latent function.
 * @param bq Bayesian quadrature handle.
 * @param X_len Length of `X_queries` in elements.
 * @param mean_len Length of `mean_out` in elements.
 * @param var_len Length of `var_out` in elements.
 * @param n_queries Number of query points.
 * @param n_dims Number of coordinates per point; equals the handle dimension.
 * @return GPR_SUCCESS; GPR_ERR_NOT_TRAINED; GPR_ERR_INVALID_ARG.
 */
int gpr_bq_predict_batch_checked(gpr_bq_t bq, const double* X_queries,
                                 size_t X_len, double* mean_out,
                                 size_t mean_len, double* var_out,
                                 size_t var_len, int n_queries, int n_dims);

/**
 * @brief Kernel mean z_i = integral over the box [lower, upper] of
 * k(x, X_i) dx, at the training points or at explicit points.
 * @param X        n_points * n_dims row-major points (X_len doubles), or
 *                 NULL with X_len 0 to use the stored training points
 *                 (n_points must then equal gpr_bq_n_observations()).
 * @param z_out    n_points doubles (z_len).
 * @param bq Bayesian quadrature handle.
 * @param lower Lower integration bounds, one per coordinate.
 * @param lower_len Length of `lower` in elements.
 * @param upper Upper integration bounds, one per coordinate.
 * @param upper_len Length of `upper` in elements.
 * @param X_len Length of `X` in elements.
 * @param n_points Number of points at which to evaluate the kernel mean.
 * @param n_dims Number of coordinates per point; equals the handle dimension.
 * @param z_len Length of `z_out` in elements.
 * @return GPR_SUCCESS; GPR_ERR_NOT_TRAINED when the model has neither
 *         observations nor positive configured hyperparameters;
 *         GPR_ERR_INVALID_ARG.
 */
int gpr_bq_kernel_mean_checked(gpr_bq_t bq, const double* lower,
                               size_t lower_len, const double* upper,
                               size_t upper_len, const double* X, size_t X_len,
                               int n_points, int n_dims, double* z_out,
                               size_t z_len);

/**
 * @brief Kernel double integral of k over the box, written to *omega_out
 * (output unit squared times volume squared). Same readiness rule as
 * gpr_bq_kernel_mean_checked.
 */
int gpr_bq_kernel_double_integral_checked(gpr_bq_t bq, const double* lower,
                                          size_t lower_len, const double* upper,
                                          size_t upper_len, int n_dims,
                                          double* omega_out);

/**
 * @brief Integral mean and variance over a box. Equivalent to
 * gpr_bq_integrate_report_checked keeping only mean and variance.
 * @param mean_out,var_out One double each.
 * @param bq Bayesian quadrature handle.
 * @param lower Lower integration bounds, one per coordinate.
 * @param lower_len Length of `lower` in elements.
 * @param upper Upper integration bounds, one per coordinate.
 * @param upper_len Length of `upper` in elements.
 * @param n_dims Number of coordinates per point; equals the handle dimension.
 * @return GPR_SUCCESS; GPR_ERR_NOT_TRAINED; GPR_ERR_INVALID_ARG;
 *         GPR_ERR_INTERNAL for another integration exception.
 */
int gpr_bq_integrate_checked(gpr_bq_t bq, const double* lower, size_t lower_len,
                             const double* upper, size_t upper_len, int n_dims,
                             double* mean_out, double* var_out);

/**
 * @brief Integral over a box with the full decomposition of the variance.
 * @param report One struct written on success.
 * @param bq Bayesian quadrature handle.
 * @param lower Lower integration bounds, one per coordinate.
 * @param lower_len Length of `lower` in elements.
 * @param upper Upper integration bounds, one per coordinate.
 * @param upper_len Length of `upper` in elements.
 * @param n_dims Number of coordinates per point; equals the handle dimension.
 * @return As gpr_bq_integrate_checked.
 */
int gpr_bq_integrate_report_checked(gpr_bq_t bq, const double* lower,
                                    size_t lower_len, const double* upper,
                                    size_t upper_len, int n_dims,
                                    gpr_bq_integral_report_t* report);

/**
 * @brief Integrate against a Lebesgue box, the uniform probability on that
 * box, or a Gaussian.
 * @param kind        A gpr_bq_measure_kind_t value; any other value is
 *                    GPR_ERR_INVALID_ARG.
 * @param lower,upper For a box, n_dims values each; ignored for a Gaussian.
 * @param mean        For a Gaussian, n_dims values; ignored for a box.
 * @param covariance  For a Gaussian, n_dims * n_dims row-major symmetric
 *                    positive definite values; ignored for a box.
 * @param mean_out,var_out,mass_out One double each. mass_out receives the
 *                    measure mass: the volume, one, or one.
 * @param bq Bayesian quadrature handle.
 * @param lower_len Length of `lower` in elements.
 * @param upper_len Length of `upper` in elements.
 * @param mean_len Length of `mean` in elements.
 * @param covariance_len Length of `covariance` in elements.
 * @param n_dims Number of coordinates per point; equals the handle dimension.
 * @return GPR_SUCCESS; GPR_ERR_NOT_TRAINED; GPR_ERR_INVALID_ARG (including a
 *         covariance that is not positive definite); GPR_ERR_UNSUPPORTED for a
 *         product Matern kernel under a non-diagonal covariance in more than
 *         two dimensions, where the joint mixture exceeds its node limit.
 */
int gpr_bq_integrate_measure_checked(gpr_bq_t bq, int kind, const double* lower,
                                     size_t lower_len, const double* upper,
                                     size_t upper_len, const double* mean,
                                     size_t mean_len, const double* covariance,
                                     size_t covariance_len, int n_dims,
                                     double* mean_out, double* var_out,
                                     double* mass_out);

/**
 * @brief As gpr_bq_integrate_measure_checked, with the uncertainty split by
 * source. Same measure arguments and failures.
 * @param report One struct written on success.
 * @param bq Bayesian quadrature handle.
 * @param kind Integration measure, a gpr_bq_measure_kind_t value.
 * @param lower Lower integration bounds, one per coordinate.
 * @param lower_len Length of `lower` in elements.
 * @param upper Upper integration bounds, one per coordinate.
 * @param upper_len Length of `upper` in elements.
 * @param mean Gaussian mean, one value per coordinate; ignored for a box.
 * @param mean_len Length of `mean` in elements.
 * @param covariance Row-major Gaussian covariance; ignored for a box.
 * @param covariance_len Length of `covariance` in elements.
 * @param n_dims Number of coordinates per point; equals the handle dimension.
 */
int gpr_bq_integrate_uncertainty_checked(gpr_bq_t bq, int kind,
                                         const double* lower, size_t lower_len,
                                         const double* upper, size_t upper_len,
                                         const double* mean, size_t mean_len,
                                         const double* covariance,
                                         size_t covariance_len, int n_dims,
                                         gpr_bq_uncertainty_t* report);

/**
 * @brief Select the Bayes-Sard mean model with a gpr_bq_basis_t value;
 * GPR_BQ_BASIS_FOLLOW_CONFIG (-1) follows the configuration (`use_prior_mean`:
 * constant when set, none otherwise). A trained model is rebuilt with the new
 * basis.
 * @return GPR_ERR_INVALID_ARG for another value, or when the observations
 *         cannot determine the basis; GPR_ERR_CHOLESKY or GPR_ERR_OPTIMIZER
 *         when rebuilding a trained model fails (the model is unchanged).
 */
int gpr_bq_set_basis(gpr_bq_t bq, int basis);

/**
 * @brief Active basis selection, a gpr_bq_basis_t value written to *basis_out
 * (GPR_BQ_BASIS_FOLLOW_CONFIG until a basis is set).
 */
int gpr_bq_get_basis(gpr_bq_t bq, int* basis_out);

/**
 * @brief Joint posterior of the integrals over [lower, upper_limits[j]] for
 * n_limits nested upper limits.
 * @param upper_limits    n_limits * n_dims row-major (upper_limits_len).
 * @param mean_out        n_limits doubles (mean_len).
 * @param covariance_out  n_limits * n_limits row-major (covariance_len);
 *                        symmetric positive semidefinite, its diagonal the
 *                        marginal variances of gpr_bq_integrate_checked to
 *                        roundoff.
 * @param bq Bayesian quadrature handle.
 * @param lower Lower integration bounds, one per coordinate.
 * @param lower_len Length of `lower` in elements.
 * @param upper_limits_len Length of `upper_limits` in elements.
 * @param n_limits Number of nested upper limits.
 * @param n_dims Number of coordinates per point; equals the handle dimension.
 * @param mean_len Length of `mean_out` in elements.
 * @param covariance_len Length of `covariance_out` in elements.
 */
int gpr_bq_integrate_cumulative_checked(gpr_bq_t bq, const double* lower,
                                        size_t lower_len,
                                        const double* upper_limits,
                                        size_t upper_limits_len, int n_limits,
                                        int n_dims, double* mean_out,
                                        size_t mean_len, double* covariance_out,
                                        size_t covariance_len);

/**
 * @brief Draw n_draws joint samples of the cumulative integrals,
 * deterministic in `seed`.
 * @param draws_out n_draws * n_limits row-major (draws_len doubles).
 * @param bq Bayesian quadrature handle.
 * @param lower Lower integration bounds, one per coordinate.
 * @param lower_len Length of `lower` in elements.
 * @param upper_limits Row-major array of nested upper bounds, one row per
 * limit.
 * @param upper_limits_len Length of `upper_limits` in elements.
 * @param n_limits Number of nested upper limits.
 * @param n_dims Number of coordinates per point; equals the handle dimension.
 * @param n_draws Number of joint posterior draws.
 * @param seed Seed for the reproducible random stream.
 * @param draws_len Length of `draws_out` in elements.
 * @return As gpr_bq_integrate_cumulative_checked; GPR_ERR_INVALID_ARG for a
 *         non-positive n_draws.
 */
int gpr_bq_sample_cumulative_checked(gpr_bq_t bq, const double* lower,
                                     size_t lower_len,
                                     const double* upper_limits,
                                     size_t upper_limits_len, int n_limits,
                                     int n_dims, int n_draws, uint64_t seed,
                                     double* draws_out, size_t draws_len);

/**
 * @brief Variance reduction of the integral from one extra observation at
 * each candidate.
 * @param X_candidates   n_candidates * n_dims row-major.
 * @param cand_noise_var n_candidates non-negative variances, or NULL with
 *                       length 0 for the configured candidate noise.
 * @param delta_var_out  n_candidates doubles (delta_var_len).
 * @param bq Bayesian quadrature handle.
 * @param lower Lower integration bounds, one per coordinate.
 * @param lower_len Length of `lower` in elements.
 * @param upper Upper integration bounds, one per coordinate.
 * @param upper_len Length of `upper` in elements.
 * @param X_cand_len Length of `X_candidates` in elements.
 * @param cand_noise_len Length of `cand_noise_var` in elements.
 * @param n_candidates Number of candidate points.
 * @param n_dims Number of coordinates per point; equals the handle dimension.
 * @param delta_var_len Length of `delta_var_out` in elements.
 */
int gpr_bq_candidate_variance_reduction_checked(
    gpr_bq_t bq, const double* lower, size_t lower_len, const double* upper,
    size_t upper_len, const double* X_candidates, size_t X_cand_len,
    const double* cand_noise_var, size_t cand_noise_len, int n_candidates,
    int n_dims, double* delta_var_out, size_t delta_var_len);

/**
 * @brief Greedily choose batch_size candidates, each conditioned on the
 * ones chosen before it.
 * @param selected_indices_out batch_size candidate indices.
 * @param step_reductions_out  batch_size variance reductions, one per step.
 * @param bq Bayesian quadrature handle.
 * @param lower Lower integration bounds, one per coordinate.
 * @param lower_len Length of `lower` in elements.
 * @param upper Upper integration bounds, one per coordinate.
 * @param upper_len Length of `upper` in elements.
 * @param X_candidates Row-major candidate coordinates, one row per candidate.
 * @param X_cand_len Length of `X_candidates` in elements.
 * @param cand_noise_var Candidate variances; NULL with length zero uses the
 * configured noise.
 * @param cand_noise_len Length of `cand_noise_var` in elements.
 * @param n_candidates Number of candidate points.
 * @param n_dims Number of coordinates per point; equals the handle dimension.
 * @param batch_size Number of candidates to choose, at most n_candidates.
 * @param selected_indices_len Length of `selected_indices_out` in elements.
 * @param step_reductions_len Length of `step_reductions_out` in elements.
 * @return GPR_ERR_NOT_TRAINED before a train; GPR_ERR_INVALID_ARG unless
 *         0 < batch_size <= n_candidates; GPR_ERR_INTERNAL for another
 *         selection exception.
 */
int gpr_bq_select_batch_candidates_checked(
    gpr_bq_t bq, const double* lower, size_t lower_len, const double* upper,
    size_t upper_len, const double* X_candidates, size_t X_cand_len,
    const double* cand_noise_var, size_t cand_noise_len, int n_candidates,
    int n_dims, int batch_size, int* selected_indices_out,
    size_t selected_indices_len, double* step_reductions_out,
    size_t step_reductions_len);

/**
 * @brief Closed-form leave-one-out calibration summary at the given central
 * probability in (0, 1). It makes no oracle call and does not change the
 * model.
 * @param report One struct written on success.
 * @param bq Bayesian quadrature handle.
 * @param nominal_probability Central interval probability, strictly between
 * zero and one.
 */
int gpr_bq_calibrate_loo_checked(gpr_bq_t bq, double nominal_probability,
                                 gpr_calibration_report_t* report);

/**
 * @brief As gpr_bq_calibrate_loo_checked, and also write every standardized
 * leave-one-out score.
 * @param z_scores_out gpr_bq_n_observations() doubles (z_scores_len).
 * @param bq Bayesian quadrature handle.
 * @param nominal_probability Central interval probability, strictly between
 * zero and one.
 * @param report Calibration summary written on success.
 * @param z_scores_len Length of `z_scores_out` in elements.
 */
int gpr_bq_calibrate_loo_scores_checked(gpr_bq_t bq, double nominal_probability,
                                        gpr_bq_loo_report_t* report,
                                        double* z_scores_out,
                                        size_t z_scores_len);

/** @} */

/* ======================================================================
 * Section 6c: Posterior-Mean Derivatives (ABI 1.20)
 * ====================================================================== */

/**
 * @defgroup gpr_capi_derivatives Posterior-mean derivatives (ABI 1.20)
 * @ingroup gpr_capi
 *
 * Batched derivatives and uncertainty of a trained GP model's posterior
 * mean at B points of dimension d = n_coords. Every array is row-major and
 * in the model's native training units: energies and lengths exactly as
 * passed to gpr_model_train. No conversion and no mass weighting happens
 * here; the energy_unit and length_unit tags of gpr_derivative_options_t
 * are echoed into the report so a caller can carry them along.
 *
 * Hessians are exact analytic second derivatives of the posterior mean;
 * a model without an analytic mean Hessian returns GPR_ERR_UNSUPPORTED and
 * never falls back to finite differences. Hessians are raw by default.
 * With project_rigid set, Hessians and actions are projected with
 * P = I - T T^T, where T spans the three translations and three centroid
 * rotations of the point (n_coords must then be 3N).
 *
 * Support: each call computes the posterior energy standard deviation at
 * every point and reports the largest one with its index. When
 * max_energy_std > 0 and that std exceeds it, the call fails closed with
 * GPR_ERR_OUT_OF_SUPPORT, writes the report, and leaves every output
 * buffer untouched. Outputs are never NaN on GPR_SUCCESS: a non-finite
 * intermediate returns an error instead.
 *
 * Covariance and variance outputs are probabilistic estimates under the
 * GP prior and its fitted hyperparameters, never certificates. The Hessian
 * covariances are those of a central difference of the posterior gradient
 * process with step variance_step along each unit direction, so they
 * converge to the Hessian posterior covariance as the step shrinks.
 *
 * Calls on one model handle are serialized by a per-model lock, so any
 * number of threads may call these functions concurrently. Points are
 * processed in order; with one BLAS thread the results are bit-identical
 * from run to run.
 * @{
 */

/** @brief Energy unit tag (ABI 1.20). Labels only; nothing is converted. */
typedef enum {
    GPR_ENERGY_UNIT_NATIVE = 0,
    GPR_ENERGY_UNIT_EV = 1,
    GPR_ENERGY_UNIT_HARTREE = 2,
    GPR_ENERGY_UNIT_KCAL_PER_MOL = 3,
    GPR_ENERGY_UNIT_KJ_PER_MOL = 4
} gpr_energy_unit_t;

/** @brief Length unit tag (ABI 1.20). Labels only; nothing is converted. */
typedef enum {
    GPR_LENGTH_UNIT_NATIVE = 0,
    GPR_LENGTH_UNIT_ANGSTROM = 1,
    GPR_LENGTH_UNIT_BOHR = 2,
    GPR_LENGTH_UNIT_NANOMETER = 3
} gpr_length_unit_t;

/**
 * @brief Options of the derivative primitives (ABI 1.20).
 *
 * Set struct_size to sizeof(gpr_derivative_options_t); fields past
 * struct_size take their defaults. A NULL options pointer means the
 * defaults of gpr_derivative_options_defaults.
 */
typedef struct gpr_derivative_options {
    size_t struct_size;
    int energy_unit;       /**< gpr_energy_unit_t tag (default NATIVE) */
    int length_unit;       /**< gpr_length_unit_t tag (default NATIVE) */
    int project_rigid;     /**< 1: project rigid motions (default 0) */
    double max_energy_std; /**< fail-closed threshold; <= 0 disables it */
    double variance_step;  /**< stencil step of the Hessian covariance in
                                native length units; <= 0 means 1e-3 */
} gpr_derivative_options_t;

/** @brief Defaults of gpr_derivative_options_t with struct_size set. */
gpr_derivative_options_t gpr_derivative_options_defaults(void);

/**
 * @brief Report of one derivative call (ABI 1.20).
 *
 * Set struct_size to sizeof(gpr_derivative_report_t); the library writes
 * only the first struct_size bytes, so an older caller's smaller struct
 * stays valid. Written on GPR_SUCCESS and GPR_ERR_OUT_OF_SUPPORT.
 * Residuals are -1 when gpr_model_mean_hessian_batch was not asked for
 * them.
 */
typedef struct gpr_derivative_report {
    size_t struct_size;
    int energy_unit;
    int length_unit;
    int n_points;
    int projected;
    double max_energy_std;           /**< largest posterior energy std */
    int max_energy_std_point;        /**< its point index */
    double max_translation_residual; /**< max ||H t|| over translations */
    double max_rotation_residual;    /**< max ||H r|| over rotations */
    int factor_appended; /**< gpr_model_condition_fixed: 1 bordered factor,
                              0 refactored at fixed hyperparameters, else -1 */
} gpr_derivative_report_t;

/**
 * @brief Posterior-mean Hessians at n_points points.
 *
 * R holds n_points*n_coords coordinates. H_out receives n_points symmetric
 * n_coords x n_coords Hessians, point-major and row-major. When
 * residuals_out is non-NULL (n_coords = 3N) it receives n_points rows of
 * six norms ||H g_k|| of the raw Hessian against the unit rigid generators
 * g_k (x, y, z translations, then x, y, z rotations about the centroid);
 * a generator that vanishes at the point gives -1.
 */
int gpr_model_mean_hessian_batch(gpr_model_t model,
                                 const gpr_derivative_options_t* options,
                                 const double* R, int n_points, int n_coords,
                                 double* H_out, double* residuals_out,
                                 gpr_derivative_report_t* report);

/** @brief Extent-checked gpr_model_mean_hessian_batch; residuals_len is
 *  ignored when residuals_out is NULL. */
int gpr_model_mean_hessian_batch_checked(
    gpr_model_t model, const gpr_derivative_options_t* options, const double* R,
    size_t R_len, int n_points, int n_coords, double* H_out, size_t H_len,
    double* residuals_out, size_t residuals_len,
    gpr_derivative_report_t* report);

/**
 * @brief Posterior-mean Hessian-vector products at n_points points.
 *
 * V holds n_points blocks of n_vectors row vectors of length n_coords: the
 * vectors of point b are V[(b*n_vectors + i)*n_coords ...]. Hv_out has the
 * same layout and receives H(x_b) v_{b,i} (P H P v with project_rigid).
 */
int gpr_model_mean_hessian_action_batch(gpr_model_t model,
                                        const gpr_derivative_options_t* options,
                                        const double* R, int n_points,
                                        int n_coords, const double* V,
                                        int n_vectors, double* Hv_out,
                                        gpr_derivative_report_t* report);

/** @brief Extent-checked gpr_model_mean_hessian_action_batch. */
int gpr_model_mean_hessian_action_batch_checked(
    gpr_model_t model, const gpr_derivative_options_t* options, const double* R,
    size_t R_len, int n_points, int n_coords, const double* V, size_t V_len,
    int n_vectors, double* Hv_out, size_t Hv_len,
    gpr_derivative_report_t* report);

/**
 * @brief Posterior covariance of the bilinear forms v_i^T H w_j.
 *
 * V holds n_points blocks of n_left vectors and W n_points blocks of
 * n_right vectors, laid out as in gpr_model_mean_hessian_action_batch.
 * cov_out receives one (n_left*n_right)^2 covariance matrix per point,
 * row-major, over the pairs indexed i*n_right + j. A probabilistic
 * estimate, not a bound. The covariance scales as the fourth power of the
 * vector norms: GPR_ERR_UNSUPPORTED, outputs untouched, when an entry
 * overflows, is NaN or underflows the normal double range.
 */
int gpr_model_hessian_bilinear_covariance(
    gpr_model_t model, const gpr_derivative_options_t* options, const double* R,
    int n_points, int n_coords, const double* V, int n_left, const double* W,
    int n_right, double* cov_out, gpr_derivative_report_t* report);

/** @brief Extent-checked gpr_model_hessian_bilinear_covariance. */
int gpr_model_hessian_bilinear_covariance_checked(
    gpr_model_t model, const gpr_derivative_options_t* options, const double* R,
    size_t R_len, int n_points, int n_coords, const double* V, size_t V_len,
    int n_left, const double* W, size_t W_len, int n_right, double* cov_out,
    size_t cov_len, gpr_derivative_report_t* report);

/**
 * @brief Posterior variance of tr(A dH) for one symmetric A per point.
 *
 * A holds n_points symmetric n_coords x n_coords matrices, row-major.
 * var_out receives n_points variances. A probabilistic estimate;
 * GPR_ERR_UNSUPPORTED as for gpr_model_hessian_bilinear_covariance when a
 * variance leaves the normal double range.
 */
int gpr_model_hessian_trace_variance(gpr_model_t model,
                                     const gpr_derivative_options_t* options,
                                     const double* R, int n_points,
                                     int n_coords, const double* A,
                                     double* var_out,
                                     gpr_derivative_report_t* report);

/** @brief Extent-checked gpr_model_hessian_trace_variance. */
int gpr_model_hessian_trace_variance_checked(
    gpr_model_t model, const gpr_derivative_options_t* options, const double* R,
    size_t R_len, int n_points, int n_coords, const double* A, size_t A_len,
    double* var_out, size_t var_len, gpr_derivative_report_t* report);

/**
 * @brief Posterior variance of the energy and of each gradient component.
 *
 * var_E_out receives n_points variances and var_G_out n_points*n_coords
 * component variances, with the support check of this section.
 */
int gpr_model_posterior_variance_batch(gpr_model_t model,
                                       const gpr_derivative_options_t* options,
                                       const double* R, int n_points,
                                       int n_coords, double* var_E_out,
                                       double* var_G_out,
                                       gpr_derivative_report_t* report);

/** @brief Extent-checked gpr_model_posterior_variance_batch. */
int gpr_model_posterior_variance_batch_checked(
    gpr_model_t model, const gpr_derivative_options_t* options, const double* R,
    size_t R_len, int n_points, int n_coords, double* var_E_out,
    size_t var_E_len, double* var_G_out, size_t var_G_len,
    gpr_derivative_report_t* report);

/**
 * @brief Joint posterior covariance of the energy and gradient channels over
 * a batch of points (ABI 1.27).
 *
 * cov_out receives one symmetric matrix of order M = n_points*(1+n_coords),
 * row-major, M*M doubles. The channel of index i is the energy of point i
 * for i < n_points, and the gradient component c of point b at index
 * (1+c)*n_points + b: every energy first, then gradient column 0 of every
 * point, then column 1, and so on. Entries are in squared training units
 * (energy^2, energy^2/length and energy^2/length^2). The matrix covers the
 * whole batch, so a^T cov a is the posterior variance of any linear
 * functional a of those energies and gradients. The support check of this
 * section runs first, and GPR_ERR_UNSUPPORTED is returned, cov_out
 * untouched, when the model does not return a finite matrix of order M.
 *
 * This is the covariance of the latent function. It holds no observation
 * noise and no reported-variance calibration, so its diagonal is not
 * gpr_model_posterior_variance_batch, which is the variance the model
 * reports:
 * - That variance is multiplied by the leave-one-out calibration factor
 *   fitted with the posterior weights. This covariance is not.
 * - A model handle keeps the predictive variance convention, under which
 *   that variance adds the likelihood noise variance of each channel to
 *   the kernel prior. This covariance starts from the kernel alone.
 * - A model handle stays in the MAP uncertainty mode, which only the
 *   dimer and NEB searches change on their own models, so both are taken
 *   at the fitted hyperparameters and neither integrates over them.
 * - For GPR_MODEL_TP that variance carries the Student-t variance
 *   prefactor. This covariance is the conditional covariance of the kernel
 *   without it.
 * report->max_energy_std and the max_energy_std threshold use the reported
 * variance, as for every call of this section. A diagonal entry can be
 * negative by round-off; it is returned as computed.
 */
int gpr_model_posterior_covariance_batch(
    gpr_model_t model, const gpr_derivative_options_t* options, const double* R,
    int n_points, int n_coords, double* cov_out,
    gpr_derivative_report_t* report);

/** @brief Extent-checked gpr_model_posterior_covariance_batch: R_len at
 *  least n_points*n_coords and cov_len at least
 *  (n_points*(1+n_coords))^2. */
int gpr_model_posterior_covariance_batch_checked(
    gpr_model_t model, const gpr_derivative_options_t* options, const double* R,
    size_t R_len, int n_points, int n_coords, double* cov_out, size_t cov_len,
    gpr_derivative_report_t* report);

/**
 * @brief Condition the posterior on new oracle rows with the hyperparameters
 * held fixed, then predict at query points.
 *
 * Appends n_new rows (R_new, E_new, G_new = dE/dR, as in gpr_model_train)
 * without refitting hyperparameters: by a rank-k extension of the existing
 * factor where the backend allows it, otherwise by refactoring at the same
 * hyperparameters (report->factor_appended says which). Either way the
 * result equals a fresh fit at those hyperparameters to roundoff. The
 * caller chooses the rows. The posterior mean energy, gradient and their
 * variances at the n_query points of R_query are written to E_out
 * (n_query), G_out (n_query*n_coords), var_E_out and var_G_out. A model
 * that cannot be refactored with the rows returns GPR_ERR_UNSUPPORTED and
 * is unchanged. With max_energy_std > 0 a query
 * outside the new posterior's support returns GPR_ERR_OUT_OF_SUPPORT with
 * the rows appended and the outputs untouched. project_rigid is ignored.
 */
int gpr_model_condition_fixed(gpr_model_t model,
                              const gpr_derivative_options_t* options,
                              const double* R_new, const double* E_new,
                              const double* G_new, int n_new,
                              const double* R_query, int n_query, int n_coords,
                              double* E_out, double* G_out, double* var_E_out,
                              double* var_G_out,
                              gpr_derivative_report_t* report);

/** @brief Extent-checked gpr_model_condition_fixed. */
int gpr_model_condition_fixed_checked(
    gpr_model_t model, const gpr_derivative_options_t* options,
    const double* R_new, size_t R_new_len, const double* E_new,
    size_t E_new_len, const double* G_new, size_t G_new_len, int n_new,
    const double* R_query, size_t R_query_len, int n_query, int n_coords,
    double* E_out, size_t E_len, double* G_out, size_t G_len, double* var_E_out,
    size_t var_E_len, double* var_G_out, size_t var_G_len,
    gpr_derivative_report_t* report);

/**
 * @brief Hessian-vector-product callback at a fixed point (ABI 1.20).
 *
 * Writes H(positions) * vector (length n_coords) into hv_out. A callback
 * signals failure by writing a non-finite entry to hv_out.
 */
typedef void (*gpr_hvp_fn)(int n_coords, const double* positions,
                           const double* vector, double* hv_out,
                           void* user_data);

/**
 * @brief Condition the posterior on a fixed point with an optional exact
 * Hessian or Hessian-vector-product callback (ABI 1.20).
 *
 * When H_new (row-major n_coords x n_coords) or hvp is non-NULL, n_new must
 * be 1 and at most one of H_new and hvp may be given. The supplied Hessian or
 * HVP operator must be finite and symmetric; an invalid shape, non-finite
 * entry or asymmetric operator returns GPR_ERR_INVALID_ARG before mutating
 * the model or writing outputs (no silent fallback to GP curvature). When
 * recorded, gpr_htst_half at R_new uses the exact Hessian in the Vineyard
 * prefactor instead of GP curvature. When both H_new and hvp are NULL this
 * behaves as gpr_model_condition_fixed.
 */
int gpr_model_condition_fixed_hessian(
    gpr_model_t model, const gpr_derivative_options_t* options,
    const double* R_new, const double* E_new, const double* G_new, int n_new,
    const double* H_new, gpr_hvp_fn hvp, void* user_data, const double* R_query,
    int n_query, int n_coords, double* E_out, double* G_out, double* var_E_out,
    double* var_G_out, gpr_derivative_report_t* report);

/** @brief Extent-checked gpr_model_condition_fixed_hessian; H_new_len is
 *  ignored when H_new is NULL. */
int gpr_model_condition_fixed_hessian_checked(
    gpr_model_t model, const gpr_derivative_options_t* options,
    const double* R_new, size_t R_new_len, const double* E_new,
    size_t E_new_len, const double* G_new, size_t G_new_len, int n_new,
    const double* H_new, size_t H_new_len, gpr_hvp_fn hvp, void* user_data,
    const double* R_query, size_t R_query_len, int n_query, int n_coords,
    double* E_out, size_t E_len, double* G_out, size_t G_len, double* var_E_out,
    size_t var_E_len, double* var_G_out, size_t var_G_len,
    gpr_derivative_report_t* report);

/** @} */

/* ======================================================================
 * Section 6d: Harmonic Rate Prefactors (ABI 1.20)
 * ====================================================================== */

/**
 * @defgroup gpr_capi_htst Harmonic rate prefactors (ABI 1.20)
 * @ingroup gpr_capi
 *
 * Harmonic transition-state theory in the Vineyard form
 *   nu = prod_i nu_i(minimum) / prod'_i nu_i(saddle),
 * nu_i = omega_i / (2 pi), omega_i^2 the eigenvalues of the mass-weighted
 * Hessian on the complement of the projected rigid translations and
 * rotations, the primed product over the real saddle modes. Each
 * stationary point gives one half,
 *   ln_sum = sum_i ln nu_i over its real modes,
 * and ln nu = ln_sum(minimum) - ln_sum(saddle) (gpr_htst_ln_prefactor).
 *
 * Units: the Hessian is in the energy and length units of the oracle or
 * the model, masses in the caller's unit (one per moving atom; NULL means
 * unit masses), and omega_scale converts sqrt(energy / (length^2 mass))
 * to the caller's angular-frequency unit: 1 keeps native units,
 * GPR_HTST_OMEGA_EV_ANGSTROM_AMU gives rad/s for eV, Angstrom and amu.
 * omega_scale and the masses must be positive normal doubles. ln nu_i is
 * formed in log space; a half whose eigenvalues, frequencies, ln_sum or
 * ln_sum_std leave the normal double range has status
 * GPR_HTST_UNAVAILABLE and a message, never an infinite or flushed value.
 * Every call that writes an unavailable half returns GPR_SUCCESS and
 * leaves its message in gpr_last_error().
 *
 * Modes (gpr_htst_mode_t):
 * - GPR_HTST_REFINED (default): the GP posterior-mean Hessian, corrected
 *   direction by direction by oracle Hessian actions (central differences
 *   of the oracle gradient, 2 calls each) along the mode whose estimated
 *   ln nu spread is largest, until one more direction moves ln_sum by less
 *   than tolerance and no unmeasured mode's spread exceeds it. The spread
 *   is the GP curvature variance of Section 6c, a probabilistic estimate.
 * - GPR_HTST_MEASURED: the full central-difference Hessian of the oracle,
 *   2 n_coords calls; the reference the refined mode is tested against.
 * - GPR_HTST_SURROGATE: the GP posterior-mean Hessian alone, no call.
 *
 * Nothing falls back silently: gpr_htst_half_t::status says whether the
 * half converged and has the kind's index, and source says which Hessian
 * it used.
 * @{
 */

/** @brief sqrt(eV / (Angstrom^2 amu)) in rad/s. */
#define GPR_HTST_OMEGA_EV_ANGSTROM_AMU 9.82269385e13

/** @brief Hessian a half is built from (ABI 1.20). */
typedef enum {
    GPR_HTST_REFINED = 0,
    GPR_HTST_MEASURED = 1,
    GPR_HTST_SURROGATE = 2
} gpr_htst_mode_t;

/** @brief Stationary point of a half (ABI 1.20). */
typedef enum {
    GPR_HTST_MINIMUM = 0, /**< no negative mode expected */
    GPR_HTST_SADDLE = 1   /**< one negative mode expected */
} gpr_htst_kind_t;

/** @brief Outcome of a half (ABI 1.20). */
typedef enum {
    GPR_HTST_OK = 0,
    GPR_HTST_NOT_CONVERGED = 1, /**< measurement budget spent first */
    GPR_HTST_WRONG_INDEX =
        2, /**< negative or singular modes are not the kind's */
    GPR_HTST_UNAVAILABLE = 3 /**< no Hessian could be formed, or its
                                  spectrum is not representable */
} gpr_htst_status_t;

/** @brief Where a half's Hessian came from (ABI 1.20). */
typedef enum {
    GPR_HTST_SOURCE_REFINED = 0,
    GPR_HTST_SOURCE_MEASURED = 1,
    GPR_HTST_SOURCE_STENCIL = 2, /**< a search's measured index stencil */
    GPR_HTST_SOURCE_SURROGATE = 3,
    GPR_HTST_SOURCE_CONDITIONED =
        4 /**< a caller-supplied Hessian on the model */
} gpr_htst_source_t;

/** @brief Which stationary point of a search (ABI 1.20). */
typedef enum {
    GPR_HTST_REACTANT = 0,   /**< NEB R_initial, or the minimizer's result */
    GPR_HTST_TRANSITION = 1, /**< the band's climbing image */
    GPR_HTST_PRODUCT = 2     /**< NEB R_final */
} gpr_htst_point_t;

/**
 * @brief Prefactor options (ABI 1.20).
 *
 * Set struct_size to sizeof(gpr_htst_options_t); fields past struct_size
 * take their defaults. NULL means gpr_htst_options_defaults().
 */
typedef struct gpr_htst_options {
    size_t struct_size;
    int enabled;             /**< 1 opts a search in. Struct default 1;
                                  searches stay off until
                                  gpr_request_prefactor. */
    int mode;                /**< gpr_htst_mode_t. Struct default REFINED.
                                  gpr_request_prefactor(NULL) selects
                                  SURROGATE. */
    int project_translation; /**< default 1 */
    int project_rotation;    /**< default 1 */
    int max_measured;        /**< refined directions at most; 0: all */
    double omega_scale;      /**< default 1 (native units) */
    double tolerance;        /**< ln_sum change and spread; default 1e-3 */
    double fd_step;          /**< oracle central-difference step; 1e-3 */
    double variance_step;    /**< GP curvature-variance step; 0: 1e-3 */
} gpr_htst_options_t;

/** @brief Defaults of gpr_htst_options_t with struct_size set. */
gpr_htst_options_t gpr_htst_options_defaults(void);

/**
 * @brief One half of the prefactor (ABI 1.20).
 *
 * Set struct_size to sizeof(gpr_htst_half_t); the library writes only the
 * first struct_size bytes. ln_sum is in ln of the frequency unit set by
 * omega_scale. ln_sum_std is the GP-variance estimate of the spread of
 * ln_sum: the root-sum-square, over the positive modes with a component
 * outside the oracle-measured directions, of sqrt(var_i) / (2 lambda_i),
 * the standard deviation of ln nu_i from the mode's diagonal curvature
 * variance var_i. Covariance between modes is not included. An estimate,
 * never a certificate, and 0 for a measured Hessian. oracle_calls counts
 * this half's own oracle calls. omega_scale records the option the half
 * was computed with, so halves in different units are not combined.
 */
typedef struct gpr_htst_half {
    size_t struct_size;
    int status; /**< gpr_htst_status_t */
    int kind;   /**< gpr_htst_kind_t */
    int source; /**< gpr_htst_source_t */
    int n_coords;
    int n_projected; /**< rigid modes removed */
    int n_modes;     /**< real modes in ln_sum */
    int n_negative;
    int oracle_calls;
    int n_measured; /**< oracle-measured directions */
    int converged;
    double ln_sum;
    double ln_sum_std;
    double imaginary_frequency; /**< abs(nu) of the unstable saddle mode */
    double omega_scale; /**< gpr_htst_options_t::omega_scale of ln_sum and
                             the frequencies */
} gpr_htst_half_t;

/**
 * @brief The half of a caller's Hessian (no oracle, no model).
 *
 * H is n_coords x n_coords row-major at x (n_coords). masses holds
 * n_masses = n_coords / 3 values or is NULL with n_masses 0.
 * frequencies_out, when non-NULL, receives n_coords values: the
 * vibrational frequencies ascending by eigenvalue (an unstable mode as
 * -abs(nu)), then zeros for the projected modes.
 */
int gpr_htst_half_from_hessian(const gpr_htst_options_t* options,
                               const double* masses, int n_masses,
                               const double* H, const double* x, int n_coords,
                               int kind, double* frequencies_out,
                               gpr_htst_half_t* half);

/** @brief Extent-checked gpr_htst_half_from_hessian. */
int gpr_htst_half_from_hessian_checked(
    const gpr_htst_options_t* options, const double* masses, size_t masses_len,
    int n_masses, const double* H, size_t H_len, const double* x, size_t x_len,
    int n_coords, int kind, double* frequencies_out, size_t frequencies_len,
    gpr_htst_half_t* half);

/**
 * @brief The half at x from a trained model and an oracle.
 *
 * The mode of options picks the Hessian: REFINED needs both, MEASURED
 * only the oracle (model may be NULL; when non-NULL and initialized, its
 * geometry projection and mass rules apply as in REFINED and SURROGATE),
 * SURROGATE only the model (oracle may be NULL). measured_out, when non-NULL,
 * receives n_coords flags in the order of frequencies_out: 1 for a mode at
 * least 99% inside the oracle-measured directions. A failed oracle returns
 * GPR_ERR_ORACLE.
 */
int gpr_htst_half(gpr_model_t model, gpr_oracle_fn oracle, void* user_data,
                  const gpr_htst_options_t* options, const double* masses,
                  int n_masses, const double* x, int n_coords, int kind,
                  double* frequencies_out, int* measured_out,
                  gpr_htst_half_t* half);

/** @brief Extent-checked gpr_htst_half. */
int gpr_htst_half_checked(gpr_model_t model, gpr_oracle_fn oracle,
                          void* user_data, const gpr_htst_options_t* options,
                          const double* masses, size_t masses_len, int n_masses,
                          const double* x, size_t x_len, int n_coords, int kind,
                          double* frequencies_out, size_t frequencies_len,
                          int* measured_out, size_t measured_len,
                          gpr_htst_half_t* half);

/**
 * @brief ln nu = minimum->ln_sum - saddle->ln_sum and its spread
 * sqrt(std_min^2 + std_saddle^2). GPR_ERR_INVALID_ARG unless the halves
 * are a GPR_HTST_MINIMUM and a GPR_HTST_SADDLE with status OK or
 * NOT_CONVERGED, struct_size covers omega_scale, both have the same
 * n_coords, finite ln_sum and finite non-negative ln_sum_std, the minimum
 * has exactly one more real (positive) mode than the saddle (n_modes),
 * and ln nu and its spread are finite. Outputs are untouched on failure.
 * GPR_ERR_UNIT_MISMATCH when the halves were computed with different
 * omega_scale values: their ln_sum are in different frequency units.
 */
int gpr_htst_ln_prefactor(const gpr_htst_half_t* minimum,
                          const gpr_htst_half_t* saddle, double* ln_nu,
                          double* ln_nu_std);

/**
 * @brief Opt this thread's later searches into prefactor halves.
 *
 * Searches do not compute halves until this call. It covers every
 * gpr_neb_search* entry, including local and periodic bands, and
 * gpr_minimize. NULL options opt in with enabled = 1 and
 * GPR_HTST_SURROGATE: the half reuses the search's own evaluations
 * through a GP fitted on the ones nearest the point, and that mode adds
 * no oracle call. The NEB stores the reactant, the climbing image and the
 * product; the minimizer stores its result. A climbing image whose index
 * stencil the search measured (gpr_neb_request_index_certificate) uses
 * that measured Hessian instead. REFINED or MEASURED spend oracle calls
 * after the search; those calls reach the caller's callback and are
 * counted in the half, not in the search's reports. Pass enabled = 0 to
 * turn the request off. The settings persist on the thread until the next
 * call. Explicit masses are copied and consumed by the next search.
 *
 * A half that cannot be formed is still stored, with status
 * GPR_HTST_UNAVAILABLE and a message. gpr_search_prefactor and
 * gpr_neb_result_prefactor return GPR_SUCCESS for that half. They return
 * GPR_ERR_UNSUPPORTED only when the search did not opt in or has no half
 * at that point. A request whose coordinates are not a whole number of
 * atoms fails the search with GPR_ERR_INVALID_ARG, except a classic
 * gpr_neb_search* on such coordinates (a two-dimensional surface): it runs
 * without halves and the reads return GPR_ERR_UNSUPPORTED. Nothing else is
 * dropped and nothing is replaced by another mode.
 */
int gpr_request_prefactor(const gpr_htst_options_t* options,
                          const double* masses, int n_masses);

/**
 * @brief A half of the last search on this thread.
 *
 * GPR_ERR_UNSUPPORTED when that search did not opt in or has no half at
 * this point (a minimizer has only GPR_HTST_REACTANT). A stored half with
 * status GPR_HTST_UNAVAILABLE is still returned: the search opted in and
 * that point could not form a Hessian. frequencies_out and measured_out
 * are as in gpr_htst_half and may be NULL; otherwise n_coords must be the
 * search's moving coordinates. A negative n_coords is GPR_ERR_INVALID_ARG
 * whether or not the buffers are NULL.
 */
int gpr_search_prefactor(int point, gpr_htst_half_t* half,
                         double* frequencies_out, int* measured_out,
                         int n_coords);

/** @brief Extent-checked gpr_search_prefactor. */
int gpr_search_prefactor_checked(int point, gpr_htst_half_t* half,
                                 double* frequencies_out,
                                 size_t frequencies_len, int* measured_out,
                                 size_t measured_len, int n_coords);

/** @brief A half of a GP NEB result, as gpr_search_prefactor. */
int gpr_neb_result_prefactor(gpr_neb_t result, int point, gpr_htst_half_t* half,
                             double* frequencies_out, int* measured_out,
                             int n_coords);

/** @brief Extent-checked gpr_neb_result_prefactor. */
int gpr_neb_result_prefactor_checked(gpr_neb_t result, int point,
                                     gpr_htst_half_t* half,
                                     double* frequencies_out,
                                     size_t frequencies_len, int* measured_out,
                                     size_t measured_len, int n_coords);

/** @} */

/* ======================================================================
 * Section 6e: Free-energy surrogate on collective variables (ABI 1.23)
 * ====================================================================== */

/**
 * @defgroup gpr_capi_fes Free-energy surrogate (ABI 1.23)
 * @ingroup gpr_capi
 *
 * A gpr_fes_t holds a Gaussian process over a free energy F(s) on a
 * `dimension`-dimensional collective-variable space. It observes F at
 * points s, each with its own noise variance, and optionally the gradient
 * of F at some of those points. The prior is the squared-exponential
 * kernel of the scaled distance (one length scale, or one per coordinate
 * when ard is set) around a constant mean equal to the arithmetic mean of
 * the observed F. F must be a free energy: a bias potential, or a biased
 * histogram that has not been reweighted, is not one.
 *
 * Ownership. gpr_fes_create returns a handle that the caller owns until it
 * passes it to gpr_fes_destroy. Every pointer argument is read or written
 * during the call and stays with the caller; the library copies what it
 * keeps, including both configurations. Arrays are row-major, one row per
 * point, and every length counts elements, not bytes.
 *
 * Single writer. A gpr_fes_t has one writer at a time: gpr_fes_train_checked
 * and gpr_fes_destroy must not overlap any other call on the same handle.
 * A destroyed handle is refused: a second gpr_fes_destroy sets
 * GPR_ERR_INVALID_ARG in gpr_last_status(), and any other call returns
 * GPR_ERR_NULL_HANDLE (the query functions return 0).
 *
 * Failure. Every function that returns int returns GPR_SUCCESS (0) or a
 * negative status and leaves its outputs unwritten on failure. A train call
 * that fails keeps the previous posterior. GPR_ERR_CHOLESKY means the
 * training covariance does not factor at the fitted hyperparameters;
 * GPR_ERR_OPTIMIZER means hyperparameter inference diverged.
 *
 * Size-prefixed structures. gpr_fes_config_t, gpr_fes_rate_config_t and
 * gpr_fes_rate_report_t begin with struct_size. An init function writes the
 * first min(out_size, sizeof) bytes of the defaults and sets struct_size to
 * that count; a call reads or writes only the first struct_size bytes, so a
 * caller compiled against an older, shorter structure keeps working when
 * fields are appended. Fields past struct_size take their defaults.
 * @{
 */

/** @brief Free-energy surrogate configuration (ABI 1.23). */
typedef struct {
    size_t struct_size;
    /** Kernel family; only GPR_BQ_KERNEL_SE is supported. */
    gpr_bq_kernel_t kernel;
    /** 1 for one length scale per coordinate, 0 for one shared scale. */
    int ard;
} gpr_fes_config_t;

/**
 * @brief Write the default gpr_fes_config_t (squared exponential, shared
 * length scale) into the first min(out_size, sizeof) bytes of out.
 * @return GPR_SUCCESS, or GPR_ERR_INVALID_ARG for a NULL out or an out_size
 *         smaller than struct_size.
 */
int gpr_fes_config_init(gpr_fes_config_t* out, size_t out_size);

/**
 * @brief Create an untrained free-energy surrogate.
 * @param model_config Copied; NULL selects gpr_model_config_defaults().
 *        sigma2 and jitter_sigma2 are added to the noise variance of every
 *        F observation, in the unit of F squared, and never to a gradient
 *        observation; magn_sigma2 > 0 fixes the signal variance and 0
 *        fits it; max_iter, tol_func, tol_sol and report_level (in [0, 255])
 *        drive the SCG fit of the signal variance and length scales, which
 *        minimises the negative log marginal likelihood plus a MAP penalty:
 *        a half-Cauchy prior on the signal standard deviation, a
 *        half-Student-t prior on each length scale over the standard
 *        deviation of the points along its coordinates, and a log barrier
 *        below a data-set ceiling on a fitted signal variance, the priors
 *        and barrier weighted by min(1e-4 + 1e-3 n, 0.5) for n training
 *        rows. max_iter 0 keeps the initial values: length scales at the
 *        standard deviation of the points along each coordinate (with ard)
 *        or the root mean of their variances (without), and the signal
 *        variance at the larger of the variance of F and the mean squared
 *        gradient component times its squared length scale. optim_alg
 *        must be GPR_OPT_SCG. const_sigma2, use_zbl_prior_mean and
 *        use_ff_prior_mean must be zero. prior_mu, prior_nu, prior_s2 and
 *        the tp_hyperprior fields are not read: the prior mean is the mean
 *        of the observed F.
 * @param fes_config Copied; NULL selects gpr_fes_config_init().
 * @param grad_noise_var dimension non-negative variances, copied; entry k
 *        is added to component k of every observed gradient, in the unit of
 *        F squared per unit of coordinate k squared. NULL with length 0
 *        selects (sigma2 + jitter_sigma2) / spread_k^2 at each train, with
 *        spread_k the standard deviation of the training points along k, so
 *        rescaling a coordinate rescales its gradient noise with it.
 * @param dimension Number of collective variables; must be positive.
 * @param grad_noise_var_len Length of `grad_noise_var` in elements.
 * @return A new handle owned by the caller, or NULL with the status in
 *         gpr_last_status(): GPR_ERR_INVALID_ARG for a non-positive
 *         dimension, an invalid field or a grad_noise_var whose length is
 *         not dimension or that holds a negative or non-finite entry,
 *         GPR_ERR_UNSUPPORTED for a kernel other than GPR_BQ_KERNEL_SE or a
 *         model option the surrogate does not implement.
 */
gpr_fes_t gpr_fes_create(int dimension, const gpr_model_config_t* model_config,
                         const gpr_fes_config_t* fes_config,
                         const double* grad_noise_var,
                         size_t grad_noise_var_len);

/**
 * @brief Destroy a handle from gpr_fes_create. Destroying NULL or a live
 * handle clears gpr_last_status(); a destroyed handle is not touched and
 * sets GPR_ERR_INVALID_ARG.
 */
void gpr_fes_destroy(gpr_fes_t fes);

/** @brief Collective-variable dimension, or 0 for NULL or a dead handle. */
int gpr_fes_dimension(gpr_fes_t fes);

/** @brief Number of training points, or 0 before training, for NULL or for
 *  a dead handle. */
int gpr_fes_n_observations(gpr_fes_t fes);

/**
 * @brief Noise variances from relative sample weights:
 * noise[i] = reference_variance * max(w) / max(w[i], min_relative_weight *
 * max(w)). The result is unchanged when every weight is scaled by the same
 * factor, and min_relative_weight caps the largest noise at
 * reference_variance / min_relative_weight.
 *
 * This is an approximation: it treats the variance of each F estimate as
 * inversely proportional to its weight (a histogram count, an effective
 * sample size or a reweighting factor). It ignores correlation between
 * samples and between neighbouring bins; use estimated variances when the
 * estimator provides them.
 *
 * @param weights n_obs positive finite weights.
 * @param reference_variance Noise variance at the largest weight; positive.
 * @param min_relative_weight In (0, 1].
 * @param noise_var_out n_obs variances, written only on success.
 * @param weights_len Length of `weights` in elements.
 * @param noise_var_len Length of `noise_var_out` in elements.
 * @param n_obs Number of weights and noise variances.
 * @return GPR_SUCCESS, or GPR_ERR_INVALID_ARG for an invalid argument or a
 *         variance that overflows a double.
 */
int gpr_fes_noise_from_weights_checked(const double* weights,
                                       size_t weights_len,
                                       double reference_variance,
                                       double min_relative_weight,
                                       double* noise_var_out,
                                       size_t noise_var_len, int n_obs);

/**
 * @brief Replace the training data and fit the hyperparameters.
 *
 * @param s n_obs x dimension collective-variable points.
 * @param F n_obs free energies.
 * @param F_noise_var n_obs non-negative noise variances of F, or NULL with
 *        length 0 for zero.
 * @param grad_F n_obs x dimension gradients of F.
 * @param grad_noise_var n_obs x dimension non-negative gradient noise
 *        variances.
 * @param grad_present n_obs flags, 1 where the row's gradient is observed
 *        and 0 where it is not; the gradient entries of a 0 row are not
 *        read. grad_F, grad_noise_var and grad_present are all NULL with
 *        length 0 (values only) or all given.
 * @param fes Free-energy surrogate handle.
 * @param s_len Length of `s` in elements.
 * @param F_len Length of `F` in elements.
 * @param F_noise_var_len Length of `F_noise_var` in elements.
 * @param grad_F_len Length of `grad_F` in elements.
 * @param grad_noise_var_len Length of `grad_noise_var` in elements.
 * @param grad_present_len Length of `grad_present` in elements.
 * @param n_obs Number of training observations.
 * @param dimension Number of collective variables; equals the handle dimension.
 * @return GPR_SUCCESS; GPR_ERR_NULL_HANDLE; GPR_ERR_INVALID_ARG for a short
 *         buffer, a dimension that differs from the handle, a non-finite
 *         value, a negative variance, a flag other than 0 or 1, points with
 *         no spread, points with no spread along a coordinate when
 *         gradients are observed and gpr_fes_create took no grad_noise_var,
 *         or constant data with a fitted signal variance;
 *         GPR_ERR_CHOLESKY; GPR_ERR_OPTIMIZER. On failure the handle keeps
 *         its previous posterior.
 */
int gpr_fes_train_checked(gpr_fes_t fes, const double* s, size_t s_len,
                          const double* F, size_t F_len,
                          const double* F_noise_var, size_t F_noise_var_len,
                          const double* grad_F, size_t grad_F_len,
                          const double* grad_noise_var,
                          size_t grad_noise_var_len,
                          const uint8_t* grad_present, size_t grad_present_len,
                          int n_obs, int dimension);

/**
 * @brief Posterior mean of F at each query point, with its gradient and the
 * latent posterior variance of F when requested.
 *
 * @param s_query n_queries x dimension points.
 * @param F_out n_queries means.
 * @param grad_F_out n_queries x dimension gradients of the mean, or NULL
 *        with length 0.
 * @param var_F_out n_queries variances of the latent F (no observation
 *        noise), or NULL with length 0.
 * @param fes Free-energy surrogate handle.
 * @param s_query_len Length of `s_query` in elements.
 * @param F_len Length of `F_out` in elements.
 * @param grad_F_len Length of `grad_F_out` in elements.
 * @param var_F_len Length of `var_F_out` in elements.
 * @param n_queries Number of query points.
 * @param dimension Number of collective variables; equals the handle dimension.
 * @return GPR_SUCCESS; GPR_ERR_NULL_HANDLE; GPR_ERR_NOT_TRAINED;
 *         GPR_ERR_INVALID_ARG for a short buffer, a dimension that differs
 *         from the handle or a non-finite query.
 */
int gpr_fes_predict_batch_checked(gpr_fes_t fes, const double* s_query,
                                  size_t s_query_len, double* F_out,
                                  size_t F_len, double* grad_F_out,
                                  size_t grad_F_len, double* var_F_out,
                                  size_t var_F_len, int n_queries,
                                  int dimension);

/** @brief Posterior-sampled Kramers rate configuration (ABI 1.23). */
typedef struct {
    size_t struct_size;
    /** Joint posterior draws; at least 2. Default 2048. */
    int posterior_samples;
    /** Seed of the reproducible normal stream. Default 0. */
    uint64_t seed;
    /** Inverse temperature 1 / kT in the inverse units of F; positive.
     *  Default 0, which the rate call rejects. */
    double beta;
    /** Probability inside the equal-tailed intervals; in (0, 1). Default
     *  0.95. */
    double credible_mass;
    /** The saddle search stops when ||l .* grad F|| / sqrt(signal variance)
     *  <= saddle_tolerance, with grad F the gradient of the posterior mean
     *  and l the length scales; positive. Default 1e-6. */
    double saddle_tolerance;
} gpr_fes_rate_config_t;

/** @brief Summary of the accepted posterior rate draws (ABI 1.23). */
typedef struct {
    size_t struct_size;
    double barrier_mean;
    double barrier_std;
    double barrier_lower;
    double barrier_upper;
    double prefactor_mean;
    double prefactor_std;
    double rate_mean;
    double rate_std;
    double rate_lower;
    double rate_upper;
    int samples_requested;
    int samples_accepted;
    /** ||l .* grad F|| / sqrt(signal variance) of the posterior mean at the
     *  saddle; at most saddle_tolerance. */
    double saddle_gradient_norm;
} gpr_fes_rate_report_t;

/**
 * @brief Write the default gpr_fes_rate_config_t into the first
 * min(out_size, sizeof) bytes of out.
 * @return GPR_SUCCESS, or GPR_ERR_INVALID_ARG for a NULL out or an out_size
 *         smaller than struct_size.
 */
int gpr_fes_rate_config_init(gpr_fes_rate_config_t* out, size_t out_size);

/**
 * @brief Overdamped Kramers-Langer rate from path point reactant_index to
 * product_index, with its uncertainty from joint posterior function draws.
 *
 * The saddle is the stationary point of the posterior mean of F with one
 * negative Hessian eigenvalue. The search starts at the interior path point
 * with the highest mean and takes eigenvector-following Newton steps, uphill
 * along the lowest Hessian mode and downhill along the others, until the
 * gradient meets saddle_tolerance. The saddle must lie within one length
 * scale of the path between reactant and product and not beyond either end.
 *
 * Each draw samples F and its Hessian at the reactant and at the saddle
 * jointly from the posterior. Its barrier is F(saddle) - F(reactant) and its
 * rate is
 * k = abs(kappa) / (2 pi) sqrt(det H_reactant / abs(det H_saddle))
 * exp(-beta barrier), with kappa the negative eigenvalue of beta D H_saddle
 * and D = diag(diffusion). A
 * draw counts only when its barrier is positive, H_reactant is positive
 * definite and H_saddle has exactly one negative eigenvalue. Means, sample
 * standard deviations and
 * equal-tailed credible_mass intervals (type-7 quantiles) are over the
 * accepted draws; the barrier interval and covariance therefore include the
 * correlation between F at the two points.
 *
 * @param path n_path x dimension points, n_path >= 3.
 * @param diffusion dimension positive diagonal entries of the diffusion
 *        tensor; entry k in the squared unit of coordinate k per time.
 * @param config Read up to config->struct_size; required.
 * @param report Written up to min(report->struct_size, sizeof) only on
 *        success, with struct_size set to that count.
 * @param fes Free-energy surrogate handle.
 * @param path_len Length of `path` in elements.
 * @param n_path Number of path points; at least three.
 * @param dimension Number of collective variables; equals the handle dimension.
 * @param reactant_index Zero-based index of the reactant along the path.
 * @param product_index Zero-based index of the product along the path.
 * @param diffusion_len Length of `diffusion` in elements.
 * @return GPR_SUCCESS; GPR_ERR_NULL_HANDLE; GPR_ERR_NOT_TRAINED;
 *         GPR_ERR_INVALID_ARG for a short path, out-of-range or adjacent
 *         indices, a diffusion whose length is not dimension or that holds
 *         an entry that is not positive and finite, or an invalid
 *         configuration; GPR_ERR_NOT_CONVERGED when
 *         the search finds no index-one saddle on the path within its step
 *         limit; GPR_ERR_UNSUPPORTED when the mean barrier at the saddle is
 *         not positive, when fewer than 90% of the draws are accepted, or
 *         for a surrogate whose posterior is not an exact squared-exponential
 *         Gaussian process.
 */
int gpr_fes_rate_path_checked(gpr_fes_t fes, const double* path,
                              size_t path_len, int n_path, int dimension,
                              int reactant_index, int product_index,
                              const double* diffusion, size_t diffusion_len,
                              const gpr_fes_rate_config_t* config,
                              gpr_fes_rate_report_t* report);

/** @} */

/* ======================================================================
 * Section 6f: Scalar surrogate and parameter search (ABI 1.26)
 * ====================================================================== */

/**
 * @defgroup gpr_capi_sgp Scalar surrogate and parameter search (ABI 1.26)
 * @ingroup gpr_capi
 *
 * A gpr_sgp_t is a Gaussian process on a `dimension`-dimensional parameter
 * vector with one scalar output, for an oracle that returns a value and,
 * optionally, the variance of its noise. The kernel is a radial shape of
 * the scaled Euclidean distance with one length scale per coordinate. A
 * gpr_psearch_t minimizes such an oracle over a box by ask and tell: the
 * caller reports evaluated rows and receives the next batch to evaluate.
 *
 * Kernel. Both handles take a gpr_bq_kernel_t value and accept
 * GPR_BQ_KERNEL_SE, GPR_BQ_KERNEL_MATERN32_ISOTROPIC and
 * GPR_BQ_KERNEL_MATERN52_ISOTROPIC. The product kernels are refused with
 * GPR_ERR_UNSUPPORTED.
 *
 * Noise. Rows are observed either all with a noise variance each or all
 * without one. Without, every row shares the noise variance
 * hyperparameter. A call that would mix the two returns
 * GPR_ERR_INVALID_ARG.
 *
 * Ownership. A create call returns a handle that the caller owns until it
 * passes it to the matching destroy call. Every pointer argument is read
 * or written during the call and stays with the caller. Arrays are
 * row-major, one row per point, and every length counts elements.
 *
 * Single writer. A handle has one writer at a time. A destroyed handle is
 * refused: a second destroy sets GPR_ERR_INVALID_ARG in gpr_last_status(),
 * and any other call returns GPR_ERR_NULL_HANDLE (gpr_sgp_n_observations
 * returns 0).
 *
 * Failure. Every function that returns int, except gpr_sgp_n_observations,
 * returns GPR_SUCCESS (0) or a negative status, leaves its outputs
 * unwritten on failure and keeps the previous state of the handle.
 * GPR_ERR_CHOLESKY means a covariance did not factor, GPR_ERR_OPTIMIZER
 * that no start of a hyperparameter fit had a finite likelihood, and
 * GPR_ERR_NOT_TRAINED that the call needs observations, a fit or a
 * feasible observation that the handle does not have yet.
 * @{
 */

/**
 * @brief Create a scalar surrogate with unit length scales, unit signal
 * variance, a noise variance of 1e-8 and a zero mean.
 * @param dimension Number of coordinates, positive.
 * @param kernel A gpr_bq_kernel_t value, see the group description.
 * @return A new handle owned by the caller, or NULL with the status in
 *         gpr_last_status(): GPR_ERR_INVALID_ARG for a non-positive
 *         dimension or an unknown kernel value, GPR_ERR_UNSUPPORTED for a
 *         product kernel.
 */
gpr_sgp_t gpr_sgp_create(int dimension, int kernel);

/**
 * @brief Destroy a handle from gpr_sgp_create. Destroying NULL or a live
 * handle clears gpr_last_status(); a destroyed handle is not touched and
 * sets GPR_ERR_INVALID_ARG.
 */
void gpr_sgp_destroy(gpr_sgp_t sgp);

/** @brief Number of observed rows, or 0 for NULL or a dead handle. */
int gpr_sgp_n_observations(gpr_sgp_t sgp);

/**
 * @brief Select the radial shape. The observations and hyperparameters
 * stay; the surrogate needs a new gpr_sgp_fit_checked before a prediction.
 * @return GPR_SUCCESS; GPR_ERR_NULL_HANDLE; GPR_ERR_INVALID_ARG for an
 *         unknown value; GPR_ERR_UNSUPPORTED for a product kernel.
 */
int gpr_sgp_set_kernel(gpr_sgp_t sgp, int kernel);

/**
 * @brief Select the mean with a gpr_bq_basis_t value: GPR_BQ_BASIS_NONE
 * (zero, the default), GPR_BQ_BASIS_CONSTANT or GPR_BQ_BASIS_AFFINE
 * (1 and every coordinate). The coefficients are fitted by generalized
 * least squares together with the process at each fit.
 * @return GPR_SUCCESS; GPR_ERR_NULL_HANDLE; GPR_ERR_INVALID_ARG for any
 *         other value, GPR_BQ_BASIS_FOLLOW_CONFIG included.
 */
int gpr_sgp_set_mean_basis(gpr_sgp_t sgp, int basis);

/**
 * @brief Set the hyperparameters.
 * @param sgp               Scalar surrogate handle.
 * @param length_scales     One positive value per coordinate, or a single
 *                          value for every coordinate.
 * @param length_scales_len 1 or the dimension.
 * @param signal_variance   Positive prior variance k(x, x).
 * @param noise_variance    Non-negative shared noise variance. Rows
 *                          observed with their own variance ignore it.
 * @return GPR_SUCCESS; GPR_ERR_NULL_HANDLE; GPR_ERR_INVALID_ARG.
 */
int gpr_sgp_set_hyperparameters_checked(gpr_sgp_t sgp,
                                        const double* length_scales,
                                        size_t length_scales_len,
                                        double signal_variance,
                                        double noise_variance);

/**
 * @brief Read the hyperparameters, as set or as the last fit left them.
 * @param sgp                   Scalar surrogate handle.
 * @param length_scales_out     Receives one value per coordinate.
 * @param length_scales_len     At least the dimension.
 * @param signal_variance_out   Optional.
 * @param noise_variance_out    Optional.
 * @return GPR_SUCCESS; GPR_ERR_NULL_HANDLE; GPR_ERR_INVALID_ARG for a NULL
 *         or short length_scales_out.
 */
int gpr_sgp_get_hyperparameters_checked(gpr_sgp_t sgp,
                                        double* length_scales_out,
                                        size_t length_scales_len,
                                        double* signal_variance_out,
                                        double* noise_variance_out);

/**
 * @brief Append observed rows.
 * @param sgp           Scalar surrogate handle.
 * @param X             n_obs x n_dims parameter vectors, row-major.
 * @param X_len         Length of X buffer (at least n_obs * n_dims).
 * @param y             n_obs values.
 * @param y_len         Length of y buffer (at least n_obs).
 * @param noise_var     n_obs non-negative noise variances, or NULL with
 *                      length 0 for rows that share the noise variance
 *                      hyperparameter.
 * @param noise_var_len Length of noise_var buffer (0 or at least n_obs).
 * @param n_obs         Number of observation rows.
 * @param n_dims        Must equal the dimension of the handle.
 * @return GPR_SUCCESS; GPR_ERR_NULL_HANDLE; GPR_ERR_INVALID_ARG for a
 *         short buffer, a non-finite value, a negative variance, a wrong
 *         n_dims, or rows with a variance after rows without one (or the
 *         reverse). The surrogate needs a new gpr_sgp_fit_checked.
 */
int gpr_sgp_observe_checked(gpr_sgp_t sgp, const double* X, size_t X_len,
                            const double* y, size_t y_len,
                            const double* noise_var, size_t noise_var_len,
                            int n_obs, int n_dims);

/**
 * @brief Condition the surrogate on the observed rows.
 * @param sgp       Scalar surrogate handle.
 * @param optimize  Nonzero: first maximize the log marginal likelihood
 *                  over the length scales, the signal variance and, when
 *                  the rows carry no variance of their own, the noise
 *                  variance, by L-BFGS with an analytic gradient from
 *                  n_starts starting points. The first start is the
 *                  current hyperparameters.
 * @param n_starts  Positive when optimize is nonzero; ignored otherwise.
 * @param log_marginal_likelihood_out Optional; receives the log marginal
 *                  likelihood of the conditioned surrogate.
 * @return GPR_SUCCESS; GPR_ERR_NULL_HANDLE; GPR_ERR_INVALID_ARG;
 *         GPR_ERR_NOT_TRAINED without observations; GPR_ERR_CHOLESKY;
 *         GPR_ERR_OPTIMIZER.
 */
int gpr_sgp_fit_checked(gpr_sgp_t sgp, int optimize, int n_starts,
                        double* log_marginal_likelihood_out);

/**
 * @brief Predict mean and standard deviation at query rows.
 * @param sgp             Scalar surrogate handle.
 * @param X_queries       n_queries x n_dims parameter vectors.
 * @param X_len           Length of X_queries buffer (at least n_queries *
 * n_dims).
 * @param n_queries       Number of query rows.
 * @param n_dims          Number of coordinates per row (must match surrogate
 * dimension).
 * @param query_noise_var 0 for the standard deviation of the latent
 *                        (noise-free) function; a positive value is added
 *                        to the variance, which gives the spread of a new
 *                        run with that noise variance.
 * @param mean_out        n_queries values.
 * @param mean_len        Length of mean_out buffer (at least n_queries).
 * @param std_out         n_queries values, or NULL with length 0.
 * @param std_len         Length of std_out buffer (0 or at least n_queries).
 * @return GPR_SUCCESS; GPR_ERR_NULL_HANDLE; GPR_ERR_INVALID_ARG;
 *         GPR_ERR_NOT_TRAINED before a fit or after a change that needs a
 *         new one.
 */
int gpr_sgp_predict_checked(gpr_sgp_t sgp, const double* X_queries,
                            size_t X_len, int n_queries, int n_dims,
                            double query_noise_var, double* mean_out,
                            size_t mean_len, double* std_out, size_t std_len);

/**
 * @brief Score independent reductions of observation noise (ABI 1.27).
 * @param sgp            Scalar surrogate handle.
 * @param query          One parameter vector, with one value per dimension.
 * @param query_len      Length of query buffer (at least surrogate dimension).
 * @param reductions     One nonnegative reduction per fitted row, in variance
 *                       units and no larger than that row's observation noise.
 * @param reductions_len Length of reductions buffer (at least fitted row
 * count).
 * @param gains_out      The decrease in latent predictive variance at query for
 *                       each row considered alone. The fitted nugget stays
 * fixed.
 * @param gains_len      Length of gains_out buffer (at least fitted row count).
 * @return GPR_SUCCESS; GPR_ERR_NULL_HANDLE; GPR_ERR_INVALID_ARG;
 *         GPR_ERR_NOT_TRAINED before a fit or after a change that requires it.
 */
int gpr_sgp_noise_reduction_checked(gpr_sgp_t sgp, const double* query,
                                    size_t query_len, const double* reductions,
                                    size_t reductions_len, double* gains_out,
                                    size_t gains_len);

/**
 * @brief Create a parameter search over a box.
 *
 * The search minimizes. Its surrogate is fitted to the standardized
 * losses on the unit cube, and its hyperparameters are refitted by
 * marginal likelihood before each proposal once there are
 * max(2 * dimension + 2, 6) rows.
 *
 * @param lower,upper   Bounds of each axis, dimension values each, with
 *        upper > lower.
 * @param lower_len     Length of lower buffer (at least dimension).
 * @param upper_len     Length of upper buffer (at least dimension).
 * @param axis_kind     One gpr_psearch_axis_t value per axis, or NULL with
 *        length 0 for linear axes. A logarithmic axis needs a positive
 *        lower bound.
 * @param axis_kind_len Length of axis_kind buffer (0 or at least dimension).
 * @param dimension     Number of search axes.
 * @param kernel        A gpr_bq_kernel_t value, see the group description.
 * @param noisy         Nonzero for a noisy loss: the incumbent is then the
 *        smallest posterior mean at the evaluated points instead of the
 *        smallest observed loss, and an evaluated point may be proposed
 *        again.
 * @return A new handle owned by the caller, or NULL with the status in
 *         gpr_last_status(): GPR_ERR_INVALID_ARG or GPR_ERR_UNSUPPORTED.
 */
gpr_psearch_t gpr_psearch_create(const double* lower, size_t lower_len,
                                 const double* upper, size_t upper_len,
                                 const int* axis_kind, size_t axis_kind_len,
                                 int dimension, int kernel, int noisy);

/**
 * @brief Destroy a handle from gpr_psearch_create. Destroying NULL or a
 * live handle clears gpr_last_status(); a destroyed handle is not touched
 * and sets GPR_ERR_INVALID_ARG.
 */
void gpr_psearch_destroy(gpr_psearch_t search);

/**
 * @brief Restrict an axis to a list of values, such as the divisors of a
 * core count. The list replaces the bounds and the kind of that axis.
 * @param search      Parameter search handle.
 * @param axis        Zero-based axis index.
 * @param values      Distinct finite values. Their order is the order the
 *                    surrogate sees unless categorical is set.
 * @param values_len  Number of entries in values.
 * @param categorical Nonzero: the values are unordered labels, compared
 *                    only for equality.
 * @return GPR_SUCCESS; GPR_ERR_NULL_HANDLE; GPR_ERR_INVALID_ARG for a bad
 *         axis, an empty, repeated or non-finite list, or a call after
 *         the first observation or proposal.
 */
int gpr_psearch_set_allowed_values_checked(gpr_psearch_t search, int axis,
                                           const double* values,
                                           size_t values_len, int categorical);

/**
 * @brief Report evaluated rows.
 * @param search         Parameter search handle.
 * @param X              n_obs x n_dims parameter vectors. A value off the
 *                       lattice of a discrete axis is moved to the nearest
 *                       lattice value; a value outside the box is clamped.
 * @param X_len          Length of X buffer (at least n_obs * n_dims).
 * @param y              n_obs losses. A row whose run produced no loss holds
 *                       NaN and needs a positive constraint value.
 * @param y_len          Length of y buffer (at least n_obs).
 * @param noise_var      n_obs noise variances, or NULL with length 0.
 * @param noise_var_len  Length of noise_var buffer (0 or at least n_obs).
 * @param constraint     n_obs constraint values, feasible at or below zero,
 *                       or NULL with length 0. NaN marks a row without one. A
 *                       caller that knows only the outcome passes -1 for a
 *                       feasible row and +1 for an infeasible one. The
 *                       feasibility model is a GP regression on these values,
 *                       not a classifier, so with such labels the probability
 *                       it yields is a ranking score.
 * @param constraint_len Length of constraint buffer (0 or at least n_obs).
 * @param n_obs          Number of evaluated rows.
 * @param n_dims         Number of coordinates per row (must match search
 * dimension).
 * @return GPR_SUCCESS; GPR_ERR_NULL_HANDLE; GPR_ERR_INVALID_ARG. On
 *         failure no row of the call is recorded.
 */
int gpr_psearch_observe_checked(gpr_psearch_t search, const double* X,
                                size_t X_len, const double* y, size_t y_len,
                                const double* noise_var, size_t noise_var_len,
                                const double* constraint, size_t constraint_len,
                                int n_obs, int n_dims);

/**
 * @brief Propose up to q parameter vectors to evaluate next.
 *
 * Without observations the rows are Halton points. Otherwise they
 * maximize expected improvement, times the probability of feasibility
 * when constraint values were reported, one after the other under the
 * constant liar with the incumbent as the lie.
 *
 * @param search         Parameter search handle.
 * @param q              Positive batch size.
 * @param X_out          q x n_dims values; the first *n_proposed_out rows
 *                       are written.
 * @param X_len          Length of X_out buffer (at least q * n_dims).
 * @param n_dims         Number of coordinates per row (must match search
 * dimension).
 * @param n_proposed_out Receives the number of rows, which is below q
 *                       when a discrete box has fewer unevaluated points.
 * @return GPR_SUCCESS; GPR_ERR_NULL_HANDLE; GPR_ERR_INVALID_ARG;
 *         GPR_ERR_CHOLESKY.
 */
int gpr_psearch_propose_checked(gpr_psearch_t search, int q, double* X_out,
                                size_t X_len, int n_dims, int* n_proposed_out);

/**
 * @brief The incumbent: the feasible evaluated row with the smallest
 * loss, or with the smallest posterior mean for a noisy search.
 * @param search   Parameter search handle.
 * @param x_out    dimension values.
 * @param x_len    Length of x_out buffer (at least search dimension).
 * @param loss_out Optional; that loss or posterior mean.
 * @return GPR_SUCCESS; GPR_ERR_NULL_HANDLE; GPR_ERR_INVALID_ARG;
 *         GPR_ERR_NOT_TRAINED without a feasible observation;
 *         GPR_ERR_CHOLESKY.
 */
int gpr_psearch_best_checked(gpr_psearch_t search, double* x_out, size_t x_len,
                             double* loss_out);

/** @} */

/* ======================================================================
 * Section 7: Hyperparameter Access (Tier 2)
 * ====================================================================== */

/**
 * @defgroup gpr_capi_hyper Hyperparameter access (Tier 2)
 * @ingroup gpr_capi
 * @{
 */

/** @brief Number of kernel lengthscale parameters. */
int gpr_model_n_lengthscales(gpr_model_t model);

/** @brief Get lengthscale values into caller-allocated array. */
int gpr_model_get_lengthscales(gpr_model_t model, double* out);

/** @brief Set lengthscale values. */
int gpr_model_set_lengthscales(gpr_model_t model, const double* values,
                               int n_values);

/** @brief Get signal variance (magnSigma2). */
int gpr_model_get_magn_sigma2(gpr_model_t model, double* out);

/** @brief Set signal variance. */
int gpr_model_set_magn_sigma2(gpr_model_t model, double value);

/** @brief Get physical output-noise variance (sigma2). */
int gpr_model_get_sigma2(gpr_model_t model, double* out);

/** @brief Set a positive finite physical output-noise variance and refresh a
 *  trained model's noise-dependent posterior state. */
int gpr_model_set_sigma2(gpr_model_t model, double value);

/** @brief Report of the held-out random-feature selection (ABI 1.9). */
typedef struct gpr_rff_selection {
    int accepted;  /**< 1 when a count was accepted. */
    int deferred;  /**< 1 when fewer than two geometries deferred selection. */
    int automatic; /**< 1 when automatic selection is enabled. */
    int features;  /**< Accepted count, otherwise 0. */
    int start_features;
    int limit_features;
    int fit_geometries;
    int holdout_geometries;
    int full_geometries;
    int cartesian_dimension;
    int joint_rows;
    double force_tol_fraction;
    double force_convergence_tolerance;
    double energy_tolerance;
    double force_tolerance;
    double energy_noise;
    double gradient_noise;
    double max_energy_error; /**< RFF posterior vs exact posterior, eV. */
    double max_force_error;  /**< RFF posterior vs exact posterior, eV/A. */
    double max_energy_oracle_error; /**< RFF vs held-out energy, eV. */
    double max_force_oracle_error;  /**< RFF vs held-out force, eV/A. */
    double exact_energy_oracle_error;
    double exact_force_oracle_error;
    long long exact_gram_bytes;
    long long memory_cap_bytes;
    long long full_gram_bytes;
} gpr_rff_selection_t;

/**
 * @brief Set the random-feature count or turn held-out selection on (ABI 1.9).
 *
 * `n_features` > 0 installs a fixed count and clears automatic selection.
 * `n_features` == 0 turns the random-feature model off. `n_features` == -1
 * turns automatic selection on. `force_tol_fraction` is used only for -1:
 * 0 derives the fraction from the gradient noise, and any other value must
 * lie in [0, 1). The selection itself runs on the next train or update.
 */
int gpr_model_set_rff_features(gpr_model_t model, int n_features,
                               double force_tol_fraction);

/** @brief Copy the stored selection. Before a train this is the empty report.
 */
int gpr_model_get_rff_selection(gpr_model_t model, gpr_rff_selection_t* out);

/**
 * @brief Enable or disable rigid-motion nullspace deflation on training
 * factorizations (ABI 1.22).
 *
 * `enabled` must be 0 (off, default) or 1 (on). Changing the flag invalidates
 * any cached posterior factorization on the model so the next prediction
 * requires re-training. Returns GPR_ERR_INVALID_ARG for an uninitialised
 * model, a Student-t model with `enabled != 0`, or a value other than 0 or 1.
 * Returns GPR_ERR_UNSUPPORTED on ScaLAPACK builds when `enabled != 0`.
 */
int gpr_model_set_rigid_null_deflation(gpr_model_t model, int enabled);

/**
 * @brief Query whether rigid-motion nullspace deflation is enabled (ABI 1.22).
 *
 * Writes 1 to `*out` if enabled, 0 otherwise. Leaves `*out` untouched on
 * failure.
 */
int gpr_model_get_rigid_null_deflation(gpr_model_t model, int* out);

/** @brief Get the initialized model's numerical diagonal jitter variance. */
int gpr_model_get_jitter(gpr_model_t model, double* out);

/**
 * @brief Select the posterior solver for the next train (ABI 1.19).
 * The value is a gpr_hssvd_backend_t, the same encoding as
 * gpr_model_config_t::use_hssvd_backend. DEFAULT (0) keeps the library
 * HS-SVD selection. HSSVD (1) selects it. CHOLESKY (2) selects Cholesky.
 * Any other value is rejected and leaves the model unchanged. A trained
 * posterior keeps the solver it was conditioned with until a successful
 * gpr_model_train, gpr_model_update or
 * gpr_model_train_marginal_likelihood_checked. A call that returns an
 * error leaves that solver in place and keeps the selection pending.
 */
int gpr_model_set_hssvd_backend(gpr_model_t model, int selection);

/** @brief Get the selected solver, a gpr_hssvd_backend_t (ABI 1.19). */
int gpr_model_get_hssvd_backend(gpr_model_t model, int* out);

/** @brief Number of training observations currently stored. */
int gpr_model_n_observations(gpr_model_t model);

/**
 * @brief Get posterior mean weights (alpha vector).
 * Size = n_obs * (1 + n_coords). Returns GPR_ERR_NOT_TRAINED if untrained.
 * n is the output buffer capacity in doubles and must be at least Size.
 * Extra capacity is left unchanged. An invalid buffer is not written.
 * A trained model that does not store a vector of that length (the exact
 * solve was replaced) returns GPR_ERR_UNSUPPORTED and does not write.
 */
int gpr_model_get_alpha(gpr_model_t model, double* out, int n);

/** @brief TP-specific: get signal variance prefactor (valid after training). */
int gpr_model_tp_prefactor(gpr_model_t model, double* out);

/** @} */

/* ======================================================================
 * Section 7b: Potential Wrapper (rgpot / C callback)
 * ====================================================================== */

/**
 * @defgroup gpr_capi_potential Potential wrapper
 * @ingroup gpr_capi
 * @{
 */

/**
 * @brief Wrap a C force-with-uncertainty callback as a PotentialWrapper.
 *
 * This is the C ABI for `pot::PotentialWrapper::from_force_with_uncertainty`,
 * which is the factory `from_rgpot` uses after converting rgpot layouts.
 * rgpot C++ types cannot be named here; pass a callback that evaluates the
 * same PES. Returns NULL on failure (check gpr_last_error()).
 */
gpr_potential_t gpr_potential_from_force_with_uncertainty(
    gpr_force_with_uncertainty_fn fn, void* user_data);

/**
 * @brief Wrap a plain force callback (the gpr_dimer_search signature) as a
 * potential handle (ABI 1.1). The callback's energy_noise_rms slot is the
 * energy-noise RMS channel and may be NULL. Returns NULL on failure.
 */
gpr_potential_t gpr_potential_from_force(gpr_force_fn fn, void* user_data);

/** @brief Destroy a potential handle. Destroying NULL or a live handle clears
 *  gpr_last_status() and gpr_last_error(), while preserving a pending
 *  GPR_ERR_ORACLE during cleanup. A second call reports GPR_ERR_INVALID_ARG
 *  through gpr_last_status() and does not free the handle again. */
void gpr_potential_destroy(gpr_potential_t pot);

/**
 * @brief Evaluate energy and forces. energy_noise_rms may be NULL.
 * When non-NULL, it receives the energy-noise RMS channel (a standard
 * deviation in eV, not a variance).
 */
int gpr_potential_force(gpr_potential_t pot, long n_atoms, const double* R,
                        const int* atomic_nrs, double* F, double* energy,
                        double* energy_noise_rms, const double* box);

/**
 * @brief Evaluate energy, forces, and both uncertainty channels.
 * energy_noise_rms and force_noise_rms may be NULL.
 */
int gpr_potential_force_with_uncertainty(gpr_potential_t pot, long n_atoms,
                                         const double* R, const int* atomic_nrs,
                                         double* F, double* energy,
                                         double* energy_noise_rms,
                                         double* force_noise_rms,
                                         const double* box);

/** @} */

/* ======================================================================
 * Section 8: Tier 1 -- Dimer Search
 * ====================================================================== */

/**
 * @defgroup gpr_capi_dimer Dimer search (Tier 1)
 * @ingroup gpr_capi
 * @{
 */

/**
 * @brief GP-accelerated dimer saddle point search.
 *
 * @param force_fn     Force callback
 * @param user_data    Opaque pointer passed to force_fn
 * @param atoms        Atomic configuration
 * @param R_init       Initial midpoint positions (3*n_atoms_total)
 * @param orient_init  Initial dimer orientation (3*n_atoms_total, unit vector)
 * @param config       Dimer configuration
 * @param R_obs        Initial observation positions (n_init_obs x n_coords),
 * NULL to skip
 * @param E_obs        Initial observation energies (n_init_obs), NULL to skip
 * @param G_obs        Initial observation gradients (n_init_obs x n_coords),
 * NULL to skip
 * @param n_init_obs   Number of initial observations (0 if none)
 * @param R_saddle     Output saddle point positions (3*n_atoms_total)
 * @param E_saddle     Output saddle point energy relative to the energy of
 *                     the first measured point (the dimer's zero level;
 *                     gpr_dimer_search_report returns that level)
 * @param orient_out   Output final orientation (3*n_atoms_total), may be NULL
 * @param curvature    Output final curvature, may be NULL
 * @param n_force_calls Output total true force evaluations, may be NULL
 * @param n_gp_calls   Output total GP evaluations, may be NULL
 */
int gpr_dimer_search(gpr_force_fn force_fn, void* user_data, gpr_atoms_t atoms,
                     const double* R_init, const double* orient_init,
                     const gpr_dimer_config_t* config, const double* R_obs,
                     const double* E_obs, const double* G_obs, int n_init_obs,
                     double* R_saddle, double* E_saddle, double* orient_out,
                     double* curvature, int* n_force_calls, int* n_gp_calls);

/**
 * @brief Same as gpr_dimer_search, but takes a PotentialWrapper handle.
 *
 * Use this to attach an rgpot-backed PES wrapped with
 * gpr_potential_from_force_with_uncertainty (the C path for
 * PotentialWrapper::from_rgpot).
 */
int gpr_dimer_search_potential(gpr_potential_t pot, gpr_atoms_t atoms,
                               const double* R_init, const double* orient_init,
                               const gpr_dimer_config_t* config,
                               const double* R_obs, const double* E_obs,
                               const double* G_obs, int n_init_obs,
                               double* R_saddle, double* E_saddle,
                               double* orient_out, double* curvature,
                               int* n_force_calls, int* n_gp_calls);

/** @brief Why a dimer search stopped (ABI 1.1). */
typedef enum {
    GPR_DIMER_STOP_UNSPECIFIED = 0,
    GPR_DIMER_STOP_FORCE_CONVERGED = 1,
    GPR_DIMER_STOP_MEASURED_NON_DESCENT = 2,
    GPR_DIMER_STOP_DEGENERATE_PROBE = 3,
    GPR_DIMER_STOP_UNINFORMATIVE_ROTATION = 4,
    GPR_DIMER_STOP_ALIGNMENT_LOSS = 5,
    GPR_DIMER_STOP_ITERATION_BUDGET = 6,
    GPR_DIMER_STOP_INTERATOMIC_COLLAPSE = 7,
    GPR_DIMER_STOP_INVALID_ATOMS = 8,
    GPR_DIMER_STOP_ORACLE_BUDGET = 9,
    GPR_DIMER_STOP_INVALID_PARAMETERS = 10,
    /** ABI 1.2: a stencil refusal next to a complete measured expansion
        with no negative curvature (an index-zero midpoint). */
    GPR_DIMER_STOP_MEASURED_INDEX_ZERO = 11,
    /** ABI 1.10: the true force fell under tolerance, but the index
        stencil there did not measure exactly one negative mode. */
    GPR_DIMER_STOP_UNCERTIFIED_FORCE_STOP = 12
} gpr_dimer_stop_t;

/**
 * @brief Outcome of gpr_dimer_search_report (ABI 1.1). The caller sets
 * struct_size = sizeof(gpr_dimer_report_t); the library fills only the
 * fields that fit, so a struct extended at the end stays compatible.
 */
typedef struct {
    size_t struct_size;
    int converged;            /**< 1 when the force criterion is met and
                                   the index certificate there measures
                                   one negative mode */
    gpr_dimer_stop_t stop;    /**< Why the search stopped */
    double curvature;         /**< Curvature along the final orientation */
    double final_force_norm;  /**< Force in the configured norm */
    long n_force_calls;       /**< True oracle evaluations */
    long n_gp_calls;          /**< GP surrogate evaluations */
    long n_iterations;        /**< Outer relaxation phases */
    int max_oracle_calls;     /**< Input: budget of oracle calls, never
                                   exceeded; 0 = none */
    double energy_zero_level; /**< E_saddle + energy_zero_level is the
                                   absolute saddle energy */
    double certificate_step;  /**< Input (ABI 1.5): Cartesian displacement
                                   of the stencil that certifies the
                                   midpoint the force loop stopped on, in
                                   the coordinate unit. 0, the default,
                                   selects the library stencil step */
    long n_certificate_calls; /**< (ABI 1.5) True oracle evaluations the
                                   certificate spent after the force stop;
                                   not part of n_force_calls. Both count
                                   toward max_oracle_calls */
    int certified;            /**< (ABI 1.5) 1 when the certificate found
                                   one negative mode */
} gpr_dimer_report_t;

/**
 * @brief gpr_dimer_search_potential with a report (ABI 1.1). report must not be
 * NULL and report->struct_size must be set. A search that stops without
 * meeting the force criterion returns GPR_SUCCESS with converged = 0; the
 * stop field says why. Errors return a status code as elsewhere.
 */
int gpr_dimer_search_report(gpr_potential_t pot, gpr_atoms_t atoms,
                            const double* R_init, const double* orient_init,
                            const gpr_dimer_config_t* config,
                            const double* R_obs, const double* E_obs,
                            const double* G_obs, int n_init_obs,
                            double* R_saddle, double* E_saddle,
                            double* orient_out, gpr_dimer_report_t* report);

/**
 * @brief Rows of a training set to keep (ABI 1.28).
 *
 * Called with the n_rows configurations the GP is about to be conditioned
 * on, row-major in positions (n_rows by n_coords, moving coordinates). Write
 * the indices of the rows to keep into keep (room for n_rows entries) and
 * their count into n_keep. Indices outside [0, n_rows) and repeats are
 * ignored. Return 0 to apply the list, nonzero to keep every row.
 */
typedef int (*gpr_retain_rows_fn)(int n_rows, int n_coords,
                                  const double* positions, int* keep,
                                  int* n_keep, void* user_data);

/**
 * @brief How a search bounds its training set (ABI 1.28).
 *
 * The caller sets struct_size = sizeof(gpr_training_config_t); the library
 * reads only the fields that fit. retain_rows runs first, then, when
 * max_observations > 0, the FPS-EMD cap (doi:10.1002/cphc.202500730): the
 * latest configurations, then the farthest in EMD.
 */
typedef struct gpr_training_config_t {
    size_t struct_size;
    int max_observations;           /**< Configurations kept by FPS-EMD;
                                         0 keeps every configuration. Default: 0 */
    gpr_retain_rows_fn retain_rows; /**< User row selection, NULL for none */
    void* retain_user_data;         /**< Passed to retain_rows */
} gpr_training_config_t;

/** @brief Defaults: no bound, no callback, struct_size set (ABI 1.28). */
gpr_training_config_t gpr_training_config_defaults(void);

/**
 * @brief gpr_dimer_search_report with a training-set bound and a user row
 * selection (ABI 1.28). training may be NULL, which is
 * gpr_dimer_search_report.
 */
int gpr_dimer_search_training(gpr_potential_t pot, gpr_atoms_t atoms,
                              const double* R_init, const double* orient_init,
                              const gpr_dimer_config_t* config,
                              const gpr_training_config_t* training,
                              const double* R_obs, const double* E_obs,
                              const double* G_obs, int n_init_obs,
                              double* R_saddle, double* E_saddle,
                              double* orient_out, gpr_dimer_report_t* report);

/** @} */

/* ======================================================================
 * Section 9: Tier 1 -- NEB Search
 * ====================================================================== */

/**
 * @defgroup gpr_capi_neb NEB search (Tier 1)
 * @ingroup gpr_capi
 * @{
 */

/**
 * @brief NEB path optimization. GPR_NEB_STANDARD, GPR_NEB_AIE and
 * GPR_NEB_OIE run without a surrogate. GPR_NEB_GP_OIE and GPR_NEB_GP_AIE,
 * including the value from gpr_neb_config_defaults, run when n_coords is
 * a multiple of 3: the call builds all-moving atoms with
 * gpr_atoms_create_simple and continues in gpr_neb_search_gp, using the
 * gprn NEB model. A GP mode whose n_coords is not a multiple of 3
 * returns NULL with GPR_ERR_INVALID_ARG (kGpModeWithoutGp). That is the
 * only GP-mode rejection. GPR_NEB_GP_LOCAL returns NULL with
 * GPR_ERR_INVALID_ARG (kLocalModeEntry) at any length.
 * gpr_neb_search_gp is the entry that takes an atoms handle and a model
 * config.
 *
 * Returns a result handle (NULL on failure). Caller must destroy
 * with gpr_neb_result_destroy().
 *
 * @param oracle     Energy/gradient callback (simple signature)
 * @param user_data  Opaque pointer passed to oracle
 * @param R_initial  Initial state positions (n_coords)
 * @param R_final    Final state positions (n_coords)
 * @param n_coords   Coordinate dimension
 * @param n_images   Number of intermediate images (excluding endpoints)
 * @param config     NEB configuration
 */
gpr_neb_t gpr_neb_search(gpr_oracle_fn oracle, void* user_data,
                         const double* R_initial, const double* R_final,
                         int n_coords, int n_images,
                         const gpr_neb_config_t* config);

/**
 * @brief Local band (ABI 1.6). The result is the same opaque handle as the
 * other NEB entries; destroy it with gpr_neb_result_destroy. A failure returns
 * NULL and leaves the reason in gpr_last_error_message().
 *
 * atoms NULL means every coordinate moves and n_coords is 3 times the
 * atom count. A non-NULL atoms handle is the gpr_neb_search_gp layout:
 * R_initial and R_final hold every atom, frozen atoms stay at R_initial,
 * and the band moves the others. box is 9 doubles, row-major, or NULL
 * for an isolated system. config NULL selects gpr_neb_config_defaults();
 * local NULL selects gpr_local_band_config_defaults(). The mode is
 * GPR_NEB_GP_LOCAL either way.
 */
gpr_neb_t gpr_neb_search_local(gpr_oracle_fn oracle, void* user_data,
                               gpr_atoms_t atoms, const double* box,
                               const double* R_initial, const double* R_final,
                               int n_coords, int n_images,
                               const gpr_neb_config_t* config,
                               const gpr_local_band_config_t* local);

/**
 * @brief gpr_neb_search_local over a PotentialWrapper (ABI 1.6). With atoms
 * NULL, atomic_nrs has length n_coords/3 and names the moving atoms.
 * With atoms set, the descriptor's atomic numbers are used and
 * atomic_nrs may be NULL.
 */
gpr_neb_t gpr_neb_search_local_potential(
    gpr_potential_t pot, const int* atomic_nrs, const double* box,
    gpr_atoms_t atoms, const double* R_initial, const double* R_final,
    int n_coords, int n_images, const gpr_neb_config_t* config,
    const gpr_local_band_config_t* local);

/**
 * @brief Periodic local band (ABI 1.7), the C binding of GPLocalBand.
 *
 * Same arguments and the same opaque result as gpr_neb_search_local.
 * periodic NULL selects gpr_periodic_band_config_defaults() (uniform
 * springs, a linear path, the whole band under fmax, max_move 0.2).
 * local NULL selects gpr_local_band_config_defaults(). A non-NULL box
 * is the periodic cell, 9 doubles, rows a, b, c; NULL is isolated.
 * atoms NULL means every coordinate moves. The search does not certify;
 * gpr_neb_request_index_certificate, called before it, does, and the
 * report's certified, index and n_certificate_calls record the outcome.
 */
gpr_neb_t gpr_neb_search_periodic(gpr_oracle_fn oracle, void* user_data,
                                  gpr_atoms_t atoms, const double* box,
                                  const double* R_initial,
                                  const double* R_final, int n_coords,
                                  int n_images,
                                  const gpr_periodic_band_config_t* periodic,
                                  const gpr_local_band_config_t* local);

/** @brief gpr_neb_search_periodic over a PotentialWrapper (ABI 1.7). */
gpr_neb_t gpr_neb_search_periodic_potential(
    gpr_potential_t pot, const int* atomic_nrs, const double* box,
    gpr_atoms_t atoms, const double* R_initial, const double* R_final,
    int n_coords, int n_images, const gpr_periodic_band_config_t* periodic,
    const gpr_local_band_config_t* local);

/**
 * @brief gpr_neb_search over a PotentialWrapper. n_coords must be a
 * positive multiple of 3, and atomic_nrs, box, both endpoints and config
 * must be non-NULL. A GP mode then builds atoms from atomic_nrs
 * (gpr_atoms_simple with those numbers, every atom moving) with one atom
 * type per element in order of first appearance, as the gprn NEB reader
 * types a frame, and continues in gpr_neb_search_gp_potential; being a GP
 * mode is not an error. A length that is not a multiple of 3 fails that
 * check for every mode, including GPR_NEB_GP_LOCAL. A local mode that
 * passes the length check returns NULL with GPR_ERR_INVALID_ARG
 * (kLocalModeEntry). A NULL potential is GPR_ERR_INVALID_ARG; a potential
 * that is not live is GPR_ERR_NULL_HANDLE.
 *
 * Use this to attach an rgpot-backed PES wrapped with
 * gpr_potential_from_force_with_uncertainty. atomic_nrs has length
 * n_coords/3; box is 9 doubles, row-major 3x3. The NEB oracle is
 * energy and gradient = -force, matching makeLazyPotentialOracle.
 */
gpr_neb_t gpr_neb_search_potential(gpr_potential_t pot, const int* atomic_nrs,
                                   const double* box, const double* R_initial,
                                   const double* R_final, int n_coords,
                                   int n_images,
                                   const gpr_neb_config_t* config);

/** @brief 1 if converged, 0 otherwise. */
int gpr_neb_result_converged(gpr_neb_t result);

/** @brief How a NEB result converged (ABI 1.1). */
typedef enum {
    GPR_NEB_NOT_CONVERGED = 0,
    GPR_NEB_FORCE_TOLERANCE = 1,  /**< Climbing-image force below conv_tol */
    GPR_NEB_MODEL_NOISE_FLOOR = 2 /**< Force at the resolution of the model */
} gpr_neb_status_t;

/** @brief gpr_neb_status_t of the result; GPR_NEB_NOT_CONVERGED for NULL. */
int gpr_neb_result_convergence_status(gpr_neb_t result);

/** @brief Total oracle evaluations. */
int gpr_neb_result_oracle_calls(gpr_neb_t result);

/** @brief Number of outer iterations performed. */
int gpr_neb_result_outer_iterations(gpr_neb_t result);

/** @brief Forward barrier (reported saddle image energy minus reactant energy).
 */
double gpr_neb_result_barrier(gpr_neb_t result);

/** @brief Index of highest-energy image. */
int gpr_neb_result_max_energy_image(gpr_neb_t result);

/** @brief Total number of images (including endpoints = n_images + 2). */
int gpr_neb_result_n_images(gpr_neb_t result);

/**
 * @brief Get positions for image i (0-based).
 * n_coords must equal the full image length, frozen atoms included.
 * Any other count is GPR_ERR_INVALID_ARG and out is not written.
 */
int gpr_neb_result_image_positions(gpr_neb_t result, int image_idx, double* out,
                                   int n_coords);

/** @brief Get energy for image i. */
int gpr_neb_result_image_energy(gpr_neb_t result, int image_idx, double* out);

/**
 * @brief Get all image energies into an array of size n_images_total.
 * n_total must equal gpr_neb_result_n_images(). Any other count is
 * GPR_ERR_INVALID_ARG and out is not written.
 */
int gpr_neb_result_all_energies(gpr_neb_t result, double* out, int n_total);

/** @brief Destroy NEB result. Destroying NULL or a live handle clears
 *  gpr_last_status() and gpr_last_error(), while preserving a pending
 *  GPR_ERR_ORACLE during cleanup. A second call reports
 *  GPR_ERR_INVALID_ARG through gpr_last_status() and does not free the
 *  handle again. */
void gpr_neb_result_destroy(gpr_neb_t result);

/** @} */

/* ======================================================================
 * Section 9b: Tier 1 -- GP-accelerated NEB and OCINEB (ABI 1.2)
 * ====================================================================== */

/**
 * @defgroup gpr_capi_neb_gp GP-accelerated NEB and OCINEB (Tier 1)
 * @ingroup gpr_capi
 * @{
 */

/**
 * @brief Outcome of a NEB run (ABI 1.2), read from any result handle with
 * gpr_neb_result_report. The caller sets struct_size =
 * sizeof(gpr_neb_report_t); the library fills only the fields that fit,
 * so a struct extended at the end stays compatible.
 */
typedef struct {
    size_t struct_size;
    int converged;          /**< 1 when the band met its criterion */
    int convergence_status; /**< gpr_neb_status_t */
    int gp_used;            /**< 1 when a GP surrogate relaxed the band */
    int max_energy_image;   /**< Index of the highest image */
    long oracle_calls;      /**< Band oracle evaluations (endpoints, design,
                                 acquisitions, validation) */
    long oracle_calls_to_convergence; /**< oracle_calls without the
                                           post-convergence validation */
    long callback_calls;              /**< Every oracle evaluation the run made,
                                           band and dimer bursts together */
    long outer_iterations;            /**< Outer iterations */
    long hyperparameter_refits;       /**< GP hyperparameter optimizations */
    double barrier;                   /**< E(max image) - E(image 0) */
    double reverse_barrier;           /**< E(max image) - E(last image) */
    int dimer_ran;                    /**< OCINEB: 1 when a dimer burst ran */
    int dimer_converged;              /**< OCINEB: 1 when the run converged */
    long dimer_oracle_calls;          /**< OCINEB: evaluations of the bursts */
    long mmf_bursts;                  /**< OCINEB: number of bursts */
    int certified;                    /**< (ABI 1.6) 1 when the band index
                                           certificate holds */
    int index;                        /**< (ABI 1.6) Negative-mode count of that
                                           certificate. 0 when none was stored */
    long n_certificate_calls;         /**< (ABI 1.6) True oracle evaluations the
                                           certificate spent. Not part of
                                           oracle_calls_to_convergence */
    /** (ABI 1.25) Rows loaded from a seed. Not part of oracle_calls. */
    int prior_observations;
} gpr_neb_report_t;

/**
 * @brief Fill report from a result of any NEB entry point (ABI 1.2).
 * report must not be NULL and report->struct_size must be set;
 * GPR_ERR_NULL_HANDLE for a NULL result.
 */
int gpr_neb_result_report(gpr_neb_t result, gpr_neb_report_t* report);

/**
 * @brief GP-accelerated NEB (ABI 1.2): the band relaxes on a GP surrogate of
 * the oracle and the oracle evaluates the images the acquisition selects.
 *
 * The coordinates are those of every atom of the atoms handle: R_initial
 * and R_final have n_coords = 3 * n_atoms_total values and the oracle
 * receives and returns full-length arrays. Frozen atoms stay at their
 * R_initial positions; the band moves the other atoms only, and the result
 * accessors return full-length images. The GP kernel types the atoms by
 * atom_types and takes the frozen atoms within actdist_fro into its
 * environment (0 selects the gprn radius, 30.3 Angstrom). The atomic
 * numbers of the descriptor, when given, key the band's contact floor.
 *
 * @param oracle     Energy/gradient callback over all 3 * n_atoms_total
 *                   coordinates
 * @param user_data  Opaque pointer passed to oracle
 * @param atoms      Atom typing and frozen atoms (gpr_atoms_create)
 * @param model      GP settings; NULL selects those of the gprn NEB driver
 *                   (sigma2 = jitter_sigma2 = 1e-4, 400 SCG iterations at
 *                   tolerance 1e-3). gpr_model_config_defaults() carries
 *                   those same noise values. optim_alg must be
 *                   GPR_OPT_SCG; the TP fields are ignored.
 * @param R_initial  Initial state positions (n_coords)
 * @param R_final    Final state positions (n_coords)
 * @param n_coords   3 * n_atoms_total
 * @param n_images   Number of intermediate images (excluding endpoints)
 * @param config     NEB configuration; mode must be GPR_NEB_GP_OIE or
 *                   GPR_NEB_GP_AIE
 * @return Result handle, NULL on failure (gpr_last_status says why).
 */
gpr_neb_t gpr_neb_search_gp(gpr_oracle_fn oracle, void* user_data,
                            gpr_atoms_t atoms, const gpr_model_config_t* model,
                            const double* R_initial, const double* R_final,
                            int n_coords, int n_images,
                            const gpr_neb_config_t* config);

/**
 * @brief gpr_neb_search_gp over a PotentialWrapper handle (ABI 1.2). The atomic
 * numbers passed to the potential are those of the atoms descriptor
 * (1 when it gave none). box is 9 doubles, row-major 3x3, or NULL for an
 * isolated system; a periodic box also sets the band's and the kernel's
 * minimum-image lattice.
 */
gpr_neb_t gpr_neb_search_gp_potential(gpr_potential_t pot, gpr_atoms_t atoms,
                                      const double* box,
                                      const gpr_model_config_t* model,
                                      const double* R_initial,
                                      const double* R_final, int n_coords,
                                      int n_images,
                                      const gpr_neb_config_t* config);

/**
 * @brief OCINEB controls (ABI 1.2): the minimum-mode dimer bursts that drive
 * the climbing image of a GP band onto the saddle. Start from
 * gpr_ocineb_config_defaults().
 */
typedef struct {
    int use_mmf;                  /**< 1: run the bursts. Default: 1 */
    double trigger_force;         /**< Band force that hands over to the dimer;
                                       0 selects trigger_factor. Default: 0 */
    double trigger_factor;        /**< Hand over once the band force falls to
                                       this fraction of its value at the first
                                       eligible outer iteration. Default: 0.31 */
    long max_steps;               /**< Burst step cap; 0 = condition-driven.
                                       Default: 0 */
    double alignment_cos_tol;     /**< Minimum absolute cosine between the dimer
                                     axis and the band tangent. Default: 0.85 */
    double force_tolerance;       /**< Dimer force criterion. Default: 0.05 */
    int dimer_max_phases;         /**< 0 = condition-driven. Default: 0 */
    int dimer_max_inner_iter;     /**< 0 = condition-driven. Default: 0 */
    int dimer_max_rot_iter;       /**< Rotations per translation. Default: 10 */
    int dimer_eval_image1;        /**< 1: measure the dimer's second image.
                                       Default: 1 */
    double perturb_along_tangent; /**< Step along the initial mode before
                                       each burst; 0 = none. Default: 0.05 */
    double max_burst_displacement; /**< Per-burst displacement cap of the
                                        climbing image (EMD); 0 = none.
                                        Default: 0 */
} gpr_ocineb_config_t;

/** @brief Library defaults of every gpr_ocineb_config_t field (ABI 1.2). */
gpr_ocineb_config_t gpr_ocineb_config_defaults(void);

/**
 * @brief GP-NEB with interleaved dimer bursts on the climbing image (ABI 1.2),
 * the band-to-dimer handover of gprn. Arguments as gpr_neb_search_gp, plus
 * the OCINEB controls; oci NULL selects gpr_ocineb_config_defaults().
 * gpr_neb_result_report gives the dimer accounting.
 */
gpr_neb_t gpr_ocineb_search(gpr_oracle_fn oracle, void* user_data,
                            gpr_atoms_t atoms, const gpr_model_config_t* model,
                            const double* R_initial, const double* R_final,
                            int n_coords, int n_images,
                            const gpr_neb_config_t* config,
                            const gpr_ocineb_config_t* oci);

/** @} */

/* ======================================================================
 * Section 10: Tier 1 -- Minimizer
 * ====================================================================== */

/**
 * @defgroup gpr_capi_minimize Minimizer (Tier 1)
 * @ingroup gpr_capi
 * @{
 */

/**
 * @brief GP-accelerated geometry minimization.
 *
 * The GP-predicted gradient only proposes a stop; converged is set when an
 * actual oracle evaluation at that exact position has gradient norm below
 * conv_tol. R_final, E_final and G_final are always an exact oracle
 * evaluation at R_final (never a surrogate prediction or an averaged
 * near-coincident row): the converged point, or the lowest-energy evaluation
 * when the search did not converge. Every oracle call counts toward
 * max_oracle_calls, which is never exceeded. Each outer cycle (bounded by
 * max_iter) runs up to 200 inner surrogate L-BFGS steps by default, or the
 * cap set by gpr_minimize_request_max_inner_steps() on this thread.
 *
 * @param oracle         Energy/gradient callback
 * @param user_data      Opaque pointer
 * @param R_init         Initial positions (n_coords)
 * @param n_coords       Coordinate dimension
 * @param atoms          Atomic configuration (for GP kernel)
 * @param config         Minimizer configuration
 * @param R_final        Output optimized positions (n_coords)
 * @param E_final        Output final energy
 * @param G_final        Output final gradient (n_coords), may be NULL
 * @param converged      Output 1=converged 0=not, may be NULL
 * @param n_oracle_calls Output total oracle evaluations, may be NULL
 */
int gpr_minimize(gpr_oracle_fn oracle, void* user_data, const double* R_init,
                 int n_coords, gpr_atoms_t atoms,
                 const gpr_minimize_config_t* config, double* R_final,
                 double* E_final, double* G_final, int* converged,
                 int* n_oracle_calls);

/** @} */

/* ======================================================================
 * Section 11: Analytical Potentials (Tier 3)
 * ====================================================================== */

/**
 * @defgroup gpr_capi_potentials Analytical potentials (Tier 3)
 * @ingroup gpr_capi
 * @{
 */

/**
 * @brief Lennard-Jones energy and gradient.
 * @param x      Positions (3*n_atoms)
 * @param n_atoms Number of atoms
 * @param epsilon LJ well depth
 * @param sigma LJ zero-crossing distance
 * @param E_out Output energy (scalar)
 * @param G_out Output gradient (3*n_atoms, caller-allocated)
 */
int gpr_potential_lj(const double* x, int n_atoms, double epsilon, double sigma,
                     double* E_out, double* G_out);

/** @brief Muller-Brown 2D potential. xy=[x,y], G_out=[dE/dx,dE/dy]. */
int gpr_potential_muller_brown(const double* xy, double* E_out, double* G_out);

/** @brief LEPS collinear potential.
 *  r=[r_AB,r_BC], G_out=[dE/dr_AB,dE/dr_BC]. */
int gpr_potential_leps(const double* r, double* E_out, double* G_out);

/**
 * @brief Oracle adapters: wrap analytical potentials as gpr_oracle_fn.
 * Pass directly to gpr_neb_search() or gpr_minimize().
 */

/** @brief LJ oracle parameters. Pass pointer as user_data. */
typedef struct {
    int n_atoms;
    double epsilon;
    double sigma;
} gpr_lj_params_t;

/** @brief Oracle adapter for LJ. user_data must point to gpr_lj_params_t. */
void gpr_oracle_lj(int n_coords, const double* positions, double* energy,
                   double* gradient, void* user_data);

/** @brief Oracle adapter for Muller-Brown. user_data ignored (pass NULL). */
void gpr_oracle_muller_brown(int n_coords, const double* positions,
                             double* energy, double* gradient, void* user_data);

/** @brief Oracle adapter for LEPS. user_data ignored (pass NULL). */
void gpr_oracle_leps(int n_coords, const double* positions, double* energy,
                     double* gradient, void* user_data);

/** @} */

/* ======================================================================
 * Section 12: Runtime Configuration (ABI 1.1)
 *
 * Process-wide settings that gprd and gprn take as --linalg-mode,
 * --linalg-threads and --training-product-library. Set them before a
 * search starts and not while one runs.
 * ====================================================================== */

/**
 * @defgroup gpr_capi_runtime Runtime configuration
 * @ingroup gpr_capi
 * @{
 */

/**
 * @brief Select the distributed factorization: "reproducible" (tile-ordered
 * kernels, the same bits at every rank and thread count; the default) or
 * "library" (ScaLAPACK or SLATE routines with threaded BLAS). The mode also
 * selects the symmetric eigensolver of the HS-SVD kernel factorization.
 * Both modes run Eigen's self-adjoint solver on the host (driver
 * eigen_selfadjoint). "library" uses cuSOLVER at one rank when a GPU is
 * present, and ScaLAPACK pdsyev from order 1 across ranks when unconstrained
 * reductions are enabled. The Cholesky routines
 * of single-process backends do not depend on the mode. GPR_ERR_INVALID_ARG
 * for any other name.
 */
int gpr_set_linalg_mode(const char* mode);

/** @brief "reproducible" or "library". Never NULL. */
const char* gpr_linalg_mode(void);

/** @brief Dense linear-algebra thread count (>= 1). */
int gpr_set_linalg_threads(int threads);

/**
 * @brief Nonzero selects Eigen's factor and triangular solves for the next
 * train. Zero selects the OpenMP panel kernels. The two one-thread
 * timings are the serial baselines a scaling note reports together.
 */
int gpr_set_library_serial(int enabled);

/**
 * @brief Select the product the training matrices use. NULL or "" selects the
 * native backend; "scheme2:fp64[...]" or "scheme2:int8[...]" an in-process
 * Scheme II engine (options :moduli=N :bits=B :provider=mkl|onednn|builtin
 * :library=PATH, :provider=cuda for the device engine); any other string is
 * the path of a library implementing gpr_training_product_*_v1.
 * GPR_ERR_INVALID_ARG for a malformed specification, GPR_ERR_UNSUPPORTED
 * when a library or provider cannot be loaded. On failure the previous
 * selection stays.
 */
int gpr_set_training_product(const char* spec);

/** @brief 1 when a Scheme II engine or a product library is selected,
 *  else 0. */
int gpr_training_product_configured(void);

/**
 * @brief Check that the AOTInductor model package at path (a .pt2) runs on this
 * host's CPU before anything loads it. GPR_SUCCESS when it does or when
 * the file names no instruction set; GPR_ERR_UNSUPPORTED naming the
 * missing extensions otherwise; GPR_ERR_INVALID_ARG when the file cannot
 * be read.
 */
int gpr_check_model_package(const char* path);

/** @} */

#ifdef __cplusplus
}
#endif

#endif /* GPRIDGE_C_H */
