#ifndef POT_BRIDGE_H
#define POT_BRIDGE_H

/**
 * @brief C API for the RPC potential client bridge.
 *
 * This header provides a C-compatible interface to the distributed potential
 * calculation client, allowing integration with Fortran or other languages with
 * a C interface, e.g. Julia.
 */

#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/* MSVC shared builds need an explicit export or pot_client_bridge.lib is not
 * produced and meson install fails looking for the import library. */
#if defined(_WIN32) || defined(_WIN64)
#  if defined(POT_BRIDGE_BUILD)
#    define POT_BRIDGE_API __declspec(dllexport)
#  else
#    define POT_BRIDGE_API __declspec(dllimport)
#  endif
#else
#  define POT_BRIDGE_API
#endif

/**
 * @brief Opaque handle to the client context.
 *
 * A client keeps one connection between calculations. When the server closed
 * it, for example in a restart, the next calculation opens another one. When
 * it breaks while a calculation waits for its answer, that calculation fails
 * and the next one connects again; no geometry is sent a second time.
 *
 * A client belongs to the thread of its first calculation. Use one client per
 * thread; a calculation from another thread fails with a message.
 */
typedef struct PotClient PotClient;

/**
 * @brief Creates a client. The first calculation connects to the server.
 * @param host Target server hostname or IP address.
 * @param port Network port of the potential server.
 * @return Pointer to the client context or @c NULL on failure.
 * @see pot_get_last_error
 */
POT_BRIDGE_API PotClient *pot_client_init(const char *host, int32_t port);

/**
 * @brief Frees all resources associated with the client.
 * @param client The opaque client handle to release.
 * @return Void.
 */
POT_BRIDGE_API void pot_client_free(PotClient *client);

/**
 * @brief Select the keyed orbitals used by following calculations.
 * @param client The opaque client handle.
 * @param key Image or bead key.
 * @return 0 on success, non-zero when @a client is invalid.
 */
POT_BRIDGE_API int32_t pot_client_select_orbitals(PotClient *client,
                                                  int64_t key);

/**
 * @brief Executes a remote potential calculation.
 * @pre The @a client must be successfully initialized.
 * @param client The opaque client handle.
 * @param natoms Total number of atoms in the system.
 * @param pos Array of flattened atomic coordinates.
 * @param atmnrs Array of atomic numbers.
 * @param box Simulation cell vectors in row-major order.
 * @param out_energy Pointer to store the calculated energy.
 * @param out_forces Buffer to store the calculated forces.
 * @return 0 on success, non-zero on failure.
 */
POT_BRIDGE_API int32_t pot_calculate(PotClient *client, int32_t natoms, const double *pos,
                      const int32_t *atmnrs, const double *box,
                      double *out_energy, double *out_forces);

/**
 * @brief Calculates many systems, without waiting for one answer before the
 * next request.
 *
 * The systems follow one another in every array, so system @c i starts after
 * the atoms of the systems before it. They may have different sizes. The
 * results are those of @c pot_calculate for each system. On failure no output
 * is written, and the error message names the geometry, counted from 0.
 * @param client The opaque client handle.
 * @param nsystems Number of systems; 0 succeeds without a server.
 * @param natoms Number of atoms of each system.
 * @param pos Flattened coordinates, 3 per atom.
 * @param atmnrs Atomic numbers, 1 per atom.
 * @param box Cell vectors in row-major order, 9 per system.
 * @param out_energies Buffer for 1 energy per system.
 * @param out_forces Buffer for 3 force components per atom.
 * @return 0 on success, non-zero on failure.
 */
POT_BRIDGE_API int32_t pot_calculate_batch(PotClient *client, int32_t nsystems,
                                           const int32_t *natoms,
                                           const double *pos,
                                           const int32_t *atmnrs,
                                           const double *box,
                                           double *out_energies,
                                           double *out_forces);

/**
 * @brief Calculates the exact product of the Hessian with one direction for
 * each of many systems.
 *
 * The arrays and the errors follow @c pot_calculate_batch. A server whose
 * potential has no analytic Hessian-vector product is refused. To apply
 * several directions to one geometry, repeat the geometry.
 * @param client The opaque client handle.
 * @param nsystems Number of systems; 0 succeeds without a server.
 * @param natoms Number of atoms of each system.
 * @param pos Flattened coordinates, 3 per atom.
 * @param atmnrs Atomic numbers, 1 per atom.
 * @param box Cell vectors in row-major order, 9 per system.
 * @param directions Direction components, 3 per atom.
 * @param out_products Buffer for 3 product components per atom.
 * @return 0 on success, non-zero on failure.
 */
POT_BRIDGE_API int32_t pot_calculate_hvp_batch(
    PotClient *client, int32_t nsystems, const int32_t *natoms,
    const double *pos, const int32_t *atmnrs, const double *box,
    const double *directions, double *out_products);

/**
 * @brief What an engine library said with a result of the last calculation.
 *
 * An engine can say something with a successful result, such as that the
 * result may belong to a higher state than the ground state. The first time that a process receives a message it also
 * goes to standard error, as @c rgpot: @c \<engine\>: @c \<message\>.
 * @param client The opaque client handle.
 * @param system Index of the system in the last batch, counted from 0; 0 after
 * @c pot_calculate.
 * @return One line @c \<engine\>: @c \<message\> for each message. An empty
 * string when the engine said nothing, when the server is too old to tell,
 * after a calculation that failed and for an index out of range. The string
 * is valid until the next calculation with this client.
 */
POT_BRIDGE_API const char *pot_get_engine_message(PotClient *client,
                                                  int32_t system);

/**
 * @brief Retrieves the most recent error message.
 * @param client The opaque client handle.
 * @return String containing the error description.
 */
POT_BRIDGE_API const char *pot_get_last_error(PotClient *client);

#ifdef __cplusplus
}
#endif

#endif // POT_BRIDGE_H
