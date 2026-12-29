/**
 * @file engine_c_abi.h
 * @brief Generic C ABI for rgpot engine plugins.
 *
 * One symbol set for every heavy backend: an engine shared library
 * (libuma_engine.so, libmetatomic_engine.so, ...) exports these
 * functions, backend selection is which library the host dlopens, and
 * configuration travels as a versioned binary message. The in-tree core
 * engines use a Cap'n Proto flat-array message on the shared
 * Potentials.capnp wire (the engine names its root params struct, e.g.
 * UmaParams); a standalone backend may document its own magic structure.
 * Adding a backend therefore needs no new host code or core ABI header.
 *
 * Units: positions Angstrom, energy eV, forces eV/Angstrom.
 *
 * The optional coordinate transform lets the host inject a
 * pre-evaluation map over (positions, box) — for example the
 * molecular-box convention that recenters a gas-phase molecule in a
 * large fixed cell so compiled static-shape graphs see a constant
 * edge count. The engine applies it to its own scratch copy; the
 * caller's buffers are never mutated.
 *
 * Conventions:
 *
 * - Return values are three-valued: 0 success, positive recoverable
 *   (the evaluation failed at this input, the caller may back off or
 *   evaluate elsewhere), negative fatal (the instance is unusable).
 * - Codes the engines in this repository return: 1 invalid argument, 2 the
 *   evaluation or the setting failed (the reason is in
 *   rgpot_engine_last_error), 3 the backend does not support the operation,
 *   -2 acquiring an engine or handle lock failed (leaving the handle
 *   unusable), and for force the host transform's own nonzero code. Any
 *   negative code is fatal, including -1, which an engine backed by a worker
 *   process returns when that worker exits or breaks its protocol; destroy
 *   the handle instead of retrying it.
 *
 * Thread safety of a handle. Any thread may call force and force_batch on any
 * handle. What happens inside depends on the backend's capabilities
 * (rgpot_engine_caps().reentrancy): 0 shared instance, calls run
 * concurrently on one handle; 1 per instance, the engine admits one call at a
 * time per handle; 2 process serial, the engine admits one call at a time in
 * the process across all handles of the library. A host that wants
 * parallelism from a backend that reports 1 or 2 creates one handle per
 * worker (1 only). rgpot_engine_set_num_threads,
 * rgpot_engine_set_charge_spin, rgpot_engine_set_periodic,
 * rgpot_engine_set_scc_rescue, rgpot_engine_select_orbitals,
 * rgpot_engine_set_callbacks, rgpot_engine_set_cache, rgpot_engine_hint
 * and rgpot_engine_destroy must not run concurrently with a call on the
 * same handle. rgpot_engine_last_error, rgpot_engine_last_eval_flags and
 * rgpot_engine_model_digest may run at any time.
 * - Capability discovery is by symbol presence: entry points marked
 *   optional are probed with dlsym. An absent symbol means the engine
 *   does not support the operation, and rgpot_engine_hvp is supported only
 *   when rgpot_engine_caps also reports analytic_hvp; a static
 *   (non-learning) engine simply omits the learning set.
 * - Engines with internal mutable state (learning surrogates) carry a
 *   monotone model-state counter. Any refit, hyperparameter change,
 *   or observation incorporation increments it; host-visible caches
 *   keyed on model output are valid only within one counter value.
 *   Acquisition (delegating a point to the oracle callback and
 *   returning its result verbatim) never increments the counter;
 *   incorporation happens only at declared boundaries (a batch call,
 *   a certify event, an explicit host hint), each of which may
 *   increment it and fire on_model_update.
 * - The surrogate of a learning engine is a function of the positions.
 *   The atomic numbers and the box of the first evaluation on a handle
 *   belong to it, and the engine need not compare those of a later call
 *   with them. A host creates one handle per system.
 */
#pragma once

#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

#ifdef _WIN32
#ifdef RGPOT_ENGINE_BUILD
#define RGPOT_ENGINE_API __declspec(dllexport)
#else
#define RGPOT_ENGINE_API __declspec(dllimport)
#endif
#else
#define RGPOT_ENGINE_API __attribute__((visibility("default")))
#endif

typedef struct RgpotEnginePot RgpotEnginePot;

/**
 * Optional host-side transform applied by the engine to its scratch
 * copy of (positions, box) before evaluation. positions holds
 * 3*nAtoms doubles, box 9 doubles (row-major). Return 0 on success;
 * nonzero aborts the force call with that code. A batch engine may invoke the
 * transform concurrently for different systems. Each invocation completes
 * before the force or force_batch call returns; the engine must not retain the
 * function pointer, user pointer, positions, or box.
 */
typedef int (*rgpot_engine_coord_transform)(void *user, long nAtoms,
                                            double *positions, double *box);

/**
 * ABI identity. `RGPOT_ENGINE_ABI_VERSION` is the major: an incompatible change
 * increments it, and a host compares it for equality. Additions that leave
 * every existing call valid (a new optional symbol, a new field at the end of
 * a size-prefixed struct) increment `RGPOT_ENGINE_ABI_MINOR`. The layout
 * revision increments when an existing struct changes size or field order.
 * Hosts that read only `rgpot_engine_abi_version()` keep working across minor
 * bumps; `rgpot_engine_abi_stamp()` is optional and an engine without it is
 * minor 0, layout 1.
 */
#define RGPOT_ENGINE_ABI_VERSION 1
#define RGPOT_ENGINE_ABI_MINOR 14
#define RGPOT_ENGINE_ABI_LAYOUT_REVISION 1

#define RGPOT_ENGINE_OK 0
#define RGPOT_ENGINE_ERR_INVALID 1
#define RGPOT_ENGINE_ERR_EVAL 2
#define RGPOT_ENGINE_ERR_UNSUPPORTED 3
/** Negative fatal code returned when acquiring an engine or handle lock fails. */
#define RGPOT_ENGINE_ERR_LOCK (-2)

RGPOT_ENGINE_API int rgpot_engine_abi_version(void);

/**
 * Nonzero when the engine runtime is available and can create instances; 0
 * when unavailable. Every engine in this repository exports it and a host
 * calls it before `rgpot_engine_create`. A host treats an engine that does not
 * export it as available.
 */
RGPOT_ENGINE_API int rgpot_engine_available(void);

/**
 * Create a potential from the engine's versioned configuration message.
 * In-tree core engines take a word-aligned Cap'n Proto flat array whose root
 * is their params arm in Potentials.capnp. Standalone engines document their
 * own message next to the library. Returns NULL on failure with a message in
 * errbuf.
 */
RGPOT_ENGINE_API RgpotEnginePot *rgpot_engine_create(const void *config,
                                                     size_t config_len,
                                                     char *errbuf,
                                                     size_t errlen);

/**
 * Gate settings for a learning engine, passed as the config blob.
 *
 * GprParams of Potentials.capnp carries the same settings and names the
 * oracle. This fixed-layout struct is for a host that writes no Cap'n
 * Proto and registers its oracle with rgpot_engine_set_callbacks. An
 * engine tells the two apart by the magic word.
 */
#define RGPOT_ENGINE_GPR_GATE_MAGIC 0x47505247u /* "GRPG" */
#define RGPOT_ENGINE_GPR_GATE_VERSION 1u

typedef struct {
  unsigned magic;   /**< RGPOT_ENGINE_GPR_GATE_MAGIC */
  unsigned version; /**< RGPOT_ENGINE_GPR_GATE_VERSION */
  /** Answer from the model below this multiple of its likelihood noise. */
  double sigmaLoFactor;
  /** Above this multiple the geometry is not learned from. Positive
   *  infinity sets no bound, which a model without training data needs. */
  double sigmaHiFactor;
  /** Predicted force magnitude under this (eV/Angstrom) forces a
   *  ground-truth call, so a driver's convergence claim is checked
   *  rather than trusted. Non-positive disables the certificate. */
  double certifyBelowForce;
  /** Refit cadence in training-set appends; zero refits at every
   *  incorporation boundary. */
  unsigned long long refitTrainingRevisions;
} RgpotEngineGprGate;

RGPOT_ENGINE_API void rgpot_engine_destroy(RgpotEnginePot *pot);

/**
 * Energy + forces. transform (with transform_user) may be NULL;
 * variance may be NULL. Returns 0 on success.
 */
RGPOT_ENGINE_API int rgpot_engine_force(
    RgpotEnginePot *pot, long nAtoms, const double *positions,
    const int *atomicNrs, double *forces, double *energy, double *variance,
    const double *box, rgpot_engine_coord_transform transform,
    void *transform_user);

/* ------------------------------------------------------------------ */
/* Optional symbols: probe with dlsym; absence means unsupported.     */
/* ------------------------------------------------------------------ */

/** Attach a persistent result cache. Use a separate directory for each
 * model unless the engine fingerprints its parameters, as the metatomic engine
 * does, including the charge and spin. A successful attachment starts the
 * counters at zero. The handle owns the cache. A null path detaches it and
 * leaves the stored results on disk. A failure leaves the existing attachment
 * intact. The cache has no size cap and never evicts; remove the directory to
 * bound it. The path is UTF-8 on Windows. Requires exclusive use of pot.
 * Returns 3 for a build without cache support or a composite handle whose
 * per-term records the result cache cannot preserve. */
RGPOT_ENGINE_API int rgpot_engine_set_cache(RgpotEnginePot *pot,
                                            const char *path);

/** Read kernel-computed and cache-served geometry results since attachment.
 * Returns 3 when no cache is attached. For an exact interval, wait for all
 * outstanding evaluations before sampling. */
RGPOT_ENGINE_API int rgpot_engine_cache_counts(RgpotEnginePot *pot,
                                               uint64_t *computed,
                                               uint64_t *served);

/**
 * Analytic Hessian-vector product H(positions) * direction, in eV/Angstrom
 * for a direction in Angstrom. direction and hv_out hold 3*nAtoms doubles
 * and must not overlap. Returns RGPOT_ENGINE_OK (0) on success,
 * RGPOT_ENGINE_ERR_INVALID (1) for invalid or overlapping arguments, and
 * RGPOT_ENGINE_ERR_UNSUPPORTED (3) when the backend does not support
 * analytic HVP.
 */
RGPOT_ENGINE_API int rgpot_engine_hvp(
    RgpotEnginePot *pot, long nAtoms, const double *positions,
    const int *atomicNrs, const double *direction, double *hv_out,
    const double *box);

/**
 * Roundoff report of a derivative evaluation. `tracked` is nonzero when the
 * engine counts its arithmetic: then `operations` times the machine epsilon
 * times `scale` is the engine's first-order estimate of the roundoff of the
 * returned derivatives, `scale` being in the units of the jet. It is an
 * estimate from an operation count, not a rigorous bound. For a batch,
 * `operations` is the sum over the systems and `scale` the largest. When
 * `tracked` is 0 the other fields are 0.
 */
typedef struct {
  int tracked;
  long long operations;
  double scale;
} RgpotEngineDerivativeReport;

/**
 * Directional derivatives of the gradient to higher order, for nSystems
 * systems sharing one composition (atomicNrs, nAtoms), in one call.
 * positions and directions hold nSystems * 3 * nAtoms doubles, boxes
 * nSystems * 9. jet_out holds order * nSystems * 3 * nAtoms doubles laid out
 * [order][system][3 * nAtoms]: block k - 1 of system s is the k-th derivative
 * with respect to t of the gradient of the energy at positions_s + t *
 * directions_s, at t = 0, in eV/Angstrom for directions in Angstrom (each
 * derivative of the gradient is a force; the Angstrom of the line parameter
 * is absorbed by the direction). These are exact derivatives, not Taylor
 * coefficients. Order 1 is the Hessian-vector product. The highest order the
 * engine serves is RgpotEngineCaps.jet_order. report may be NULL.
 * directions and jet_out must not overlap each other or any other input.
 * Returns RGPOT_ENGINE_OK (0) on success, RGPOT_ENGINE_ERR_INVALID (1) for
 * invalid or overlapping arguments or order < 1, RGPOT_ENGINE_ERR_UNSUPPORTED
 * (3) when the backend serves no jet or order exceeds jet_order, and
 * RGPOT_ENGINE_ERR_EVAL (2) when the evaluation fails.
 * Nothing is written to jet_out or report unless the call succeeds.
 */
RGPOT_ENGINE_API int rgpot_engine_taylor_jet(
    RgpotEnginePot *pot, long nSystems, long nAtoms, const double *positions,
    const int *atomicNrs, const double *directions, long order,
    double *jet_out, RgpotEngineDerivativeReport *report, const double *boxes);

/**
 * Exact energy Hessian, row-major (3*nAtoms)^2 doubles, in eV/Angstrom^2.
 * hessian_out must not overlap positions, atomicNrs or box. Returns
 * RGPOT_ENGINE_OK (0) on success, RGPOT_ENGINE_ERR_INVALID (1) for invalid
 * or overlapping arguments, and RGPOT_ENGINE_ERR_UNSUPPORTED (3) when the
 * backend advertises neither analytic_hessian nor analytic_hvp. A backend
 * with analytic_hessian writes the matrix from its dense Hessian; one with
 * only analytic_hvp gets the analytic product on each unit direction as the
 * columns. It is never a finite difference.
 */
RGPOT_ENGINE_API int rgpot_engine_hessian(
    RgpotEnginePot *pot, long nAtoms, const double *positions,
    const int *atomicNrs, double *hessian_out, const double *box);

/**
 * Strided-uniform batched evaluation: nSystems systems sharing one
 * composition (atomicNrs, nAtoms). positions and forces hold
 * 3*nAtoms*nSystems doubles with system stride 3*nAtoms, energies
 * nSystems doubles, variances likewise (may be NULL), boxes
 * 9*nSystems doubles with system stride 9. The transform is applied
 * per system to the engine's scratch copy. For learning engines this
 * call is also an incorporation boundary. A grouped variant (batches
 * of uniform groups) is a separate symbol, never a flag here.
 */
RGPOT_ENGINE_API int rgpot_engine_force_batch(
    RgpotEnginePot *pot, long nSystems, long nAtoms, const double *positions,
    const int *atomicNrs, double *forces, double *energies, double *variances,
    const double *boxes, rgpot_engine_coord_transform transform,
    void *transform_user);

/**
 * Monotone model-state counter for engines with internal mutable
 * state. Increments on every refit / hyperparameter change /
 * observation incorporation; host caches keyed on model output are
 * valid only while the value is unchanged. Static engines omit the
 * symbol (equivalent to a counter frozen at 0).
 */
RGPOT_ENGINE_API unsigned long long rgpot_engine_model_state(
    const RgpotEnginePot *pot);

/** Why a learning engine delegated a point to the oracle. */
typedef enum {
  RGPOT_ACQUIRE_VARIANCE = 1, /**< predictive variance above sigma_lo */
  RGPOT_ACQUIRE_CERTIFY = 2,  /**< verifying a surrogate convergence claim */
  RGPOT_ACQUIRE_BATCH = 3,    /**< batched acquisition sweep */
  RGPOT_ACQUIRE_REJECT = 4    /**< geometry above sigma_hi, evaluated but
                                   not incorporated */
} rgpot_engine_acquire_reason;

/**
 * Host callbacks for learning engines. oracle evaluates the ground
 * truth (same conventions and three-valued return as
 * rgpot_engine_force; variance is absent because the oracle is
 * exact). on_acquire fires when the engine delegates a point;
 * on_model_update fires after each incorporation with the new
 * model-state value and marks the boundary at which history-based
 * host state (quasi-Newton memory, cached factorizations) must be
 * reset. Either notification pointer may be NULL.
 */
typedef struct {
  void *ctx;
  int (*oracle)(void *ctx, long nAtoms, const double *positions,
                const int *atomicNrs, double *forces, double *energy,
                const double *box);
  void (*on_acquire)(void *ctx, rgpot_engine_acquire_reason reason);
  void (*on_model_update)(void *ctx, unsigned long long model_state);
} RgpotEngineCallbacks;

/**
 * Register host callbacks. A NULL callbacks pointer clears the registration.
 *
 * On success the struct is copied and the engine uses the new ctx from then
 * on. It must not use a previously registered ctx after the call returns, so
 * the host may free that ctx once a replacing or clearing call has returned
 * zero. The new ctx must stay valid until a later successful call replaces or
 * clears it, or until rgpot_engine_destroy returns.
 *
 * On nonzero return the previous registration remains in effect and the
 * engine must not retain the supplied struct or its ctx, so the host may free
 * that ctx. Engines built before this was stated, under the same 1.5 identity,
 * may have kept it; a host that cannot tell must keep every ctx it supplied
 * valid until rgpot_engine_destroy returns. EngineSession in rgpot-core does
 * that for refused contexts.
 *
 * rgpot_engine_create takes no callbacks, so a host can register them only on
 * a handle that create has already returned. A learning engine therefore
 * creates without an oracle and requires one before its first evaluation: an
 * evaluation that needs the oracle before one is registered fails with a
 * nonzero code.
 */
RGPOT_ENGINE_API int rgpot_engine_set_callbacks(
    RgpotEnginePot *pot, const RgpotEngineCallbacks *callbacks);

/**
 * Runtime hint/tunable message: a Cap'n Proto flat-array whose root is
 * the engine's hint arm on the shared Potentials.capnp wire (never a
 * string-keyed channel). Also the host-initiated incorporation
 * boundary for learning engines: a NULL msg with msg_len 0 changes no
 * setting, declares the boundary alone, and succeeds when no acquired
 * point waits for one. The engine validates the resulting
 * configuration as a whole before it takes effect; on failure the
 * previous configuration stays active and errbuf holds the reason.
 */
RGPOT_ENGINE_API int rgpot_engine_hint(RgpotEnginePot *pot, const void *msg,
                                       size_t msg_len, char *errbuf,
                                       size_t errlen);

/** Compatibility identity of the loaded engine (see RGPOT_ENGINE_ABI_MINOR). */
typedef struct {
  unsigned short abi_major;
  unsigned short abi_minor;
  unsigned short layout_revision;
} RgpotEngineAbiStamp;

/** The loaded engine's identity. */
RGPOT_ENGINE_API RgpotEngineAbiStamp rgpot_engine_abi_stamp(void);

/**
 * Nonzero when this plugin serves the host described by `host_stamp`: equal
 * major, equal layout revision, and a plugin minor no newer than the host's.
 * NULL returns 0.
 */
RGPOT_ENGINE_API int rgpot_engine_abi_compatible(
    const RgpotEngineAbiStamp *host_stamp);

/**
 * Concurrency and evaluation capabilities, the engine-side image of rgpot's
 * PotCaps. `size` is sizeof(RgpotEngineCaps) on the host; the engine fills
 * the fields that fit and sets `size` to the size it wrote.
 * reentrancy: 0 one instance may be called from many threads, 1 one instance
 * per thread, 2 every evaluation in the process is serialized.
 */
typedef struct {
  unsigned size;
  int reentrancy;
  int per_image_instances; /**< clone one instance per NEB image */
  int batched;             /**< force_batch is served natively */
  int periodic;            /**< periodic boundary conditions supported */
  int stress;              /**< cell stress is available */
  int group_collective;    /**< every rank of a group enters each call */
  int orbital_selection;   /**< select_orbitals is supported */
  int orbital_copy;        /**< copy_orbitals is supported */
  int analytic_hvp;        /**< rgpot_engine_hvp is exact for this potential */
  int jet_order;           /**< highest order of rgpot_engine_taylor_jet; 0 none */
  int analytic_hessian;    /**< rgpot_engine_hessian is the exact energy Hessian */
} RgpotEngineCaps;

RGPOT_ENGINE_API int rgpot_engine_caps(const RgpotEnginePot *pot,
                                       RgpotEngineCaps *out);

/**
 * Message of the last failed call on this instance (create errors go to its
 * errbuf). Copies at most `len - 1` bytes and NUL-terminates; returns the
 * full message length, 0 when there is none. Reading does not clear it; the
 * next successful call does.
 */
RGPOT_ENGINE_API size_t rgpot_engine_last_error(const RgpotEnginePot *pot,
                                                char *buf, size_t len);

/** Short name of the backend the library serves, for example "uma". */
RGPOT_ENGINE_API const char *rgpot_engine_name(void);

/**
 * Version of the engine build: "<name>/<rgpot version>". The pointer refers to
 * static storage.
 */
RGPOT_ENGINE_API const char *rgpot_engine_version(void);

/**
 * SHA-256 of the model file or archive the instance loaded, as 64 lowercase
 * hexadecimal digits. Copies at most `len - 1` bytes and NUL-terminates;
 * returns the digest length (64), or 0 when the backend has no model file or
 * the file cannot be read. The digest is computed on first request and kept.
 */
RGPOT_ENGINE_API size_t rgpot_engine_model_digest(const RgpotEnginePot *pot,
                                                  char *buf, size_t len);

/**
 * Backend thread settings: intra-op and inter-op worker threads of the
 * engine's tensor runtime. A value below 1 leaves that setting alone. Process
 * wide in effect, and the inter-op count can be set once before the first
 * evaluation; a refused setting returns a positive code with the reason in
 * last_error. Returns 0 on success and 3 for a backend without a tensor
 * runtime. UmaParams and MetatomicParams carry the same two counts and apply
 * them at create.
 */
RGPOT_ENGINE_API int rgpot_engine_set_num_threads(RgpotEnginePot *pot,
                                                  int intra_op, int inter_op);

/**
 * Change the total charge and spin the next evaluations assume. Returns 0 when
 * the values reach the backend, 1 for a NULL pot or a negative spin, and 3 for
 * a backend without a charge or spin or a value the backend or task cannot
 * take (for example spin 0 on Metatomic or Skala, or spin > 100 on UMA); a
 * refused call changes nothing and leaves the reason in last_error. A
 * UMA package was exported for one charge and spin; a mismatch is reported by
 * the next force call. A Metatomic model reads those it declares in
 * requested_inputs, and one it does not read must stay at charge 0 or
 * multiplicity 1.
 */
RGPOT_ENGINE_API int rgpot_engine_set_charge_spin(RgpotEnginePot *pot,
                                                  int charge, int spin);

/**
 * Name the cell vectors the system repeats along, for every later evaluation
 * on the handle (minor 12). periodic[k] is nonzero when the system repeats
 * along row k of the box and 0 when that direction is open: a slab has one
 * open direction, a wire two, a cluster three. A new handle repeats along all
 * three, and three nonzero flags bring that back. The engine does not read the
 * row of an open direction, so the host may leave it zero. The atoms are not
 * wrapped along an open direction. Force, batch, Hessian-vector and Taylor-jet
 * calls all follow the flags.
 *
 * Returns 0 on success, 1 for a NULL argument, and 3 for flags the backend
 * cannot follow, with the reason in last_error; a refused call changes
 * nothing. A backend that is not periodic accepts three zero flags and three
 * nonzero ones, and answers the same for both. With open directions an
 * evaluation returns 2 when a periodic row is zero or two periodic rows are
 * parallel. Must not run concurrently with another call on the same handle.
 *
 * Optional symbol: a host looks it up, and an engine without it repeats every
 * system along all three rows.
 */
RGPOT_ENGINE_API int rgpot_engine_set_periodic(RgpotEnginePot *pot,
                                               const int periodic[3]);

/**
 * Name the calculation the next force belongs to. A backend that keeps a
 * converged wavefunction per key (a band image, a ring-polymer bead) parks
 * the one it is leaving and restores the one stored under `key`. A key with
 * nothing stored starts from the wavefunction already in hand.
 * On CPMD backends, accepting a key seeds the next SCF from the session's
 * current converged orbitals or from the orbitals stored for that key.
 * Returns 0 on success (clearing last_error), 1 when pot is NULL (invalid
 * argument, leaving last_error unchanged), 2 when the backend's
 * orbital-selection hook fails with an exception, and 3 when the backend has
 * no orbital selection or refuses key through Unsupported; codes 2 and 3
 * record the reason in last_error. Must not run concurrently with a force
 * on the same handle.
 */
RGPOT_ENGINE_API int rgpot_engine_select_orbitals(RgpotEnginePot *pot,
                                                  long long key);

/**
 * Copy stored orbitals from one key to another.
 * Returns 0 on success (clearing last_error), 1 when pot is NULL (invalid
 * argument, leaving last_error unchanged), 2 when the backend's orbital-copy
 * hook fails with an exception, and 3 when the backend has no orbital-copy
 * primitive or refuses the copy through Unsupported; codes 2 and 3 record
 * the reason in last_error.
 */
RGPOT_ENGINE_API int rgpot_engine_copy_orbitals(RgpotEnginePot *pot,
                                                long long from_key,
                                                long long to_key);

/**
 * Neighbor-list declaration. An engine exporting this symbol expects
 * the host to provision every declared list before evaluation; an
 * engine omitting it self-provisions (the UMA molecular-box engine
 * builds its own complete graph). strict zero permits over-inclusion.
 */
typedef struct {
  double cutoff;  /**< Angstrom */
  int full_list;  /**< 1 full, 0 half */
  int strict;     /**< 0: over-inclusion tolerated */
} RgpotEngineNeighborOptions;

/**
 * Writes up to capacity declarations into opts and returns the total
 * count (call with capacity 0 to size). Declarations may change after
 * on_model_update; hosts re-query on that boundary.
 */
RGPOT_ENGINE_API long rgpot_engine_neighbor_options(
    const RgpotEnginePot *pot, RgpotEngineNeighborOptions *opts,
    long capacity);

/**
 * One term of a composite engine (a weighted sum of child potentials) as the
 * last successful force call on the handle left it. energy and stress are the
 * term's own values before its weight: eV and eV/Angstrom^3.
 */
typedef struct {
  double weight;
  double energy;
  double stress[9];
  int enabled;    /**< 0: switched off, never evaluated */
  int evaluated;  /**< 0 for a disabled term and before the first call */
  int has_stress; /**< stress holds the term's stress */
} RgpotEngineComponent;

/**
 * Per-term record of the last successful force call. Writes up to capacity
 * entries into out and returns the total count (call with capacity 0 to
 * size); returns 0 for a backend that is not a sum and -1 for a NULL pot.
 * forces, when not NULL, receives capacity blocks of 3*nAtoms doubles
 * (nAtoms of the last call, eV/Angstrom), term-major, zero for a term that
 * was not evaluated. With rgpot_engine_force_batch the record is the last
 * system of the batch.
 */
RGPOT_ENGINE_API long rgpot_engine_last_components(
    const RgpotEnginePot *pot, RgpotEngineComponent *out, double *forces,
    long capacity);

/**
 * Name of term index of a composite engine. Copies at most `len - 1` bytes
 * and NUL-terminates; returns the full name length, 0 for an index out of
 * range or a backend that is not a sum.
 */
RGPOT_ENGINE_API size_t rgpot_engine_component_name(const RgpotEnginePot *pot,
                                                    long index, char *buf,
                                                    size_t len);

/**
 * Bits of rgpot_engine_last_eval_flags, minor 14. A set bit qualifies an
 * evaluation that returned success; 0 is a plain evaluation.
 *
 * - RGPOT_ENGINE_EVAL_SCC_RESCUED: the SCC did not converge at the
 *   configured settings and converged only after the engine's rescue (a
 *   smeared occupation at a higher electronic temperature, then a single
 *   point at the configured temperature from that density). The state it
 *   reaches can lie far from the one a plain SCC reaches.
 * - RGPOT_ENGINE_EVAL_SCC_RETRIED: the first SCC attempt did not converge
 *   and a second attempt at the configured settings, from the engine's own
 *   guess, did.
 * - RGPOT_ENGINE_EVAL_CACHED: the attached result cache served the answer,
 *   so the call evaluated nothing and the bits of the evaluation that
 *   stored it are unknown.
 */
#define RGPOT_ENGINE_EVAL_SCC_RESCUED 0x1u
#define RGPOT_ENGINE_EVAL_SCC_RETRIED 0x2u
#define RGPOT_ENGINE_EVAL_CACHED 0x4u

/**
 * Evaluation flags of the last rgpot_engine_force or
 * rgpot_engine_force_batch call on the handle, minor 14: one
 * RGPOT_ENGINE_EVAL_* bit set per system, in system order. Writes up to
 * capacity values into flags and returns the number of systems the last
 * call evaluated (call with capacity 0 to size): 1 after force, nSystems
 * after force_batch, 0 before the first call and after a failed one. -1 for
 * a NULL pot. A backend that tells nothing about its evaluations reports
 * 0 for each system. May run at any time.
 */
RGPOT_ENGINE_API long rgpot_engine_last_eval_flags(const RgpotEnginePot *pot,
                                                   uint64_t *flags,
                                                   long capacity);

/**
 * Turn the SCC rescue of the backend on (nonzero, the default of every
 * engine in this repository) or off (0), minor 14. With it off, an SCC that
 * does not converge fails the evaluation with RGPOT_ENGINE_ERR_EVAL and a
 * last_error that says so, instead of returning a rescued answer. Returns 0
 * on success, 1 for a NULL pot, 2 when the setting fails and 3 for a backend
 * without an SCC rescue; codes 2 and 3 record the reason in last_error. Must
 * not run concurrently with a call on the same handle.
 */
RGPOT_ENGINE_API int rgpot_engine_set_scc_rescue(RgpotEnginePot *pot,
                                                 int enabled);

/**
 * Source revision the engine library was built from (a git short hash), or
 * "" when the build had none to record, minor 14. Together with
 * rgpot_engine_version it identifies the build. The pointer refers to
 * static storage.
 */
RGPOT_ENGINE_API const char *rgpot_engine_source_revision(void);

#define RGPOT_ENGINE_UNLOAD_RESIDENT 0
#define RGPOT_ENGINE_UNLOAD_SAFE 1

/**
 * Unload policy of the library, minor 7. A host keeps every engine library
 * loaded for the life of the process unless this returns
 * RGPOT_ENGINE_UNLOAD_SAFE and rgpot_engine_abi_stamp reports minor 7 or
 * later. Only then may the host dlclose the library, and only after
 * rgpot_engine_destroy has returned for every handle. Return
 * RGPOT_ENGINE_UNLOAD_SAFE only when no thread, TLS destructor, atexit
 * handler or callback of the library outlives its last handle and it links
 * no runtime that keeps process state (OpenMP, CUDA, Torch, MPI, GROMACS,
 * LAMMPS, OpenMM).
 */
RGPOT_ENGINE_API int rgpot_engine_unload_policy(void);

#ifdef __cplusplus
}
#endif
