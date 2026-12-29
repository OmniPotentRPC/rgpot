/* MIT License
 * Copyright 2023--present rgpot developers
 *
 * A stand-in for the released liborcac that runs no ORCA. It exports the
 * same dynamic symbols as that library (orcac_abi1_exports.txt). A session's
 * energy is -0.25 Hartree per atom and its gradient is 0.1 * (i + 1)
 * Hartree/Bohr. When ORCAC_FAKE_ENGINE_LOG names a file, a successful
 * create writes the kind of message it received and the message bytes in
 * hex, so a test can decode them with the vendored schema. ORCAC_FAKE_FAIL
 * makes the next energy call fail the way the released replay script does
 * when that variable is set: ok is 0 and the message is
 * "orca exited with status <value>".
 *
 * Multiplicity is read from the message instead of from a side channel.
 * ORCAParams stores an int32 as its value xor the schema default, and the
 * multiplicity default is 1, so the stored high half of the first data
 * word xor 1 is the multiplicity. A PotentialConfig whose union is the
 * orca arm has one data word and five pointers; the discriminant in that
 * data word is 25 for the vendored schema, and the first pointer is the
 * ORCAParams. Both shapes are what ORCACPot sends.
 */

#include <stddef.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "rgpot/ORCACPot/orcac.h"

struct OrcaCSession {
  char error[1024];
};

static char g_error[1024];

static uint32_t read_u32(const unsigned char *p) {
  return (uint32_t)p[0] | ((uint32_t)p[1] << 8) | ((uint32_t)p[2] << 16) |
         ((uint32_t)p[3] << 24);
}

static uint64_t read_u64(const unsigned char *p) {
  return (uint64_t)read_u32(p) | ((uint64_t)read_u32(p + 4) << 32);
}

static int fail_msg(const char *msg) {
  snprintf(g_error, sizeof(g_error), "%s", msg);
  return -1;
}

static void log_message(const char *kind, const void *bytes, size_t n) {
  const char *log = getenv("ORCAC_FAKE_ENGINE_LOG");
  const unsigned char *p = bytes;
  FILE *fp;
  size_t i;
  if (log == NULL || *log == '\0') {
    return;
  }
  fp = fopen(log, "w");
  if (fp == NULL) {
    return;
  }
  fprintf(fp, "kind %s\n", kind);
  for (i = 0; i < n; ++i) {
    fprintf(fp, "%02x", p[i]);
  }
  fputc('\n', fp);
  fclose(fp);
}

/* Multiplicity from an ORCAParams struct pointer at word ptr_at. */
static int multiplicity_of(const unsigned char *seg, size_t nwords, size_t ptr_at,
                           int *out) {
  uint64_t w;
  uint32_t offset;
  uint32_t data_words;
  size_t data_at;
  uint32_t stored;
  if (ptr_at >= nwords) {
    return fail_msg("fake orcac: truncated orca message");
  }
  w = read_u64(seg + ptr_at * 8);
  if (w == 0) {
    return fail_msg("fake orcac: missing orca parameters");
  }
  if ((w & 3u) != 0) {
    return fail_msg("fake orcac: unrecognized orca message");
  }
  offset = (uint32_t)((w >> 2) & 0x3fffffffu);
  data_words = (uint32_t)((w >> 32) & 0xffffu);
  if (data_words < 1) {
    *out = 1;
    return 0;
  }
  data_at = ptr_at + 1 + (size_t)offset;
  if (data_at >= nwords) {
    return fail_msg("fake orcac: truncated orca message");
  }
  stored = read_u32(seg + data_at * 8 + 4);
  *out = (int)(stored ^ 1u);
  return 0;
}

/* 0 when the message is an ORCAParams or a PotentialConfig orca arm with
 * multiplicity at least 1. The log is written only then. */
static int accept(const void *bytes, size_t n) {
  const unsigned char *p;
  const unsigned char *seg;
  uint32_t seg_words;
  uint64_t root;
  uint32_t offset;
  uint32_t data_words;
  uint32_t ptr_words;
  int mult = 1;
  const char *kind;
  if (bytes == NULL || n < 16 || (n % 8) != 0) {
    return fail_msg("fake orcac: truncated orca message");
  }
  p = bytes;
  if (read_u32(p) != 0) {
    return fail_msg("fake orcac: multi-segment orca message");
  }
  seg_words = read_u32(p + 4);
  if ((size_t)seg_words * 8 + 8 != n) {
    return fail_msg("fake orcac: truncated orca message");
  }
  seg = p + 8;
  root = read_u64(seg);
  if ((root & 3u) != 0) {
    return fail_msg("fake orcac: unrecognized orca message");
  }
  offset = (uint32_t)((root >> 2) & 0x3fffffffu);
  data_words = (uint32_t)((root >> 32) & 0xffffu);
  ptr_words = (uint32_t)((root >> 48) & 0xffffu);
  if (offset == 0 && data_words == 4 && ptr_words == 5) {
    kind = "params";
    if (multiplicity_of(seg, seg_words, 0, &mult) != 0) {
      return -1;
    }
  } else if (offset == 0 && data_words == 1 && ptr_words == 5) {
    unsigned tag;
    kind = "config";
    if (seg_words < 3) {
      return fail_msg("fake orcac: truncated orca message");
    }
    /* One data word, offset 0, so it occupies segment word 1. */
    tag = (unsigned)seg[8] | ((unsigned)seg[9] << 8);
    if (tag != 25) {
      return fail_msg("fake orcac: PotentialConfig orca arm is not set");
    }
    if (multiplicity_of(seg, seg_words, 2, &mult) != 0) {
      return -1;
    }
  } else {
    return fail_msg("fake orcac: unrecognized orca message");
  }
  if (mult < 1) {
    return fail_msg("fake orcac: multiplicity must be at least 1");
  }
  log_message(kind, bytes, n);
  return 0;
}

static OrcaCSession *create_session(const void *bytes, size_t n) {
  OrcaCSession *s;
  g_error[0] = '\0';
  if (accept(bytes, n) != 0) {
    return NULL;
  }
  s = calloc(1, sizeof(*s));
  if (s == NULL) {
    fail_msg("fake orcac: out of memory");
    return NULL;
  }
  return s;
}

static void set_result_error(OrcaCResult *r, OrcaCSession *session, const char *msg) {
  snprintf(r->message, sizeof(r->message), "%s", msg);
  snprintf(g_error, sizeof(g_error), "%s", msg);
  if (session != NULL) {
    snprintf(session->error, sizeof(session->error), "%s", msg);
  }
}

static OrcaCResult eval_gradient(OrcaCSession *session, int n_atoms, const double *positions,
                                 const int *atomic_numbers, double *grad) {
  OrcaCResult r;
  const char *fail;
  const char *note;
  int i;
  memset(&r, 0, sizeof(r));
  if (session == NULL || n_atoms <= 0 || positions == NULL || atomic_numbers == NULL ||
      grad == NULL) {
    set_result_error(&r, session, "fake orcac: bad energy_gradient arguments");
    return r;
  }
  fail = getenv("ORCAC_FAKE_FAIL");
  if (fail != NULL && *fail != '\0') {
    char msg[128];
    snprintf(msg, sizeof(msg), "orca exited with status %s", fail);
    set_result_error(&r, session, msg);
    return r;
  }
  r.ok = 1;
  r.energy_h = -0.25 * (double)n_atoms;
  for (i = 0; i < n_atoms * 3; ++i) {
    grad[i] = 0.1 * (double)(i + 1);
  }
  note = getenv("RGPOT_FAKE_ENGINE_NOTE");
  if (note != NULL) {
    snprintf(r.message, sizeof(r.message), "%s", note);
  }
  return r;
}

static OrcaCResult not_used(void) {
  OrcaCResult r;
  memset(&r, 0, sizeof(r));
  set_result_error(&r, NULL, "fake orcac: not used");
  return r;
}

RGPOT_ORCAC_API const char *orcac_version(void) { return "0.1.1-fake"; }

RGPOT_ORCAC_API int orcac_c_abi_version(void) { return RGPOT_ORCAC_C_ABI_VERSION; }

RGPOT_ORCAC_API int orcac_abi_version(void) { return ORCAC_ABI_VERSION; }

RGPOT_ORCAC_API int orcac_available(void) { return 0; }

RGPOT_ORCAC_API const char *orcac_last_error(void) { return g_error; }

RGPOT_ORCAC_API int orcac_resolve_executable(const char *requested, char *out, size_t capacity) {
  (void)requested;
  (void)out;
  (void)capacity;
  return fail_msg("fake orcac: not used");
}

RGPOT_ORCAC_API int orcac_capabilities_result(void *capabilities_capnp,
                                             size_t capabilities_capnp_capacity_bytes,
                                             size_t *capabilities_capnp_size_bytes) {
  (void)capabilities_capnp;
  (void)capabilities_capnp_capacity_bytes;
  if (capabilities_capnp_size_bytes != NULL) {
    *capabilities_capnp_size_bytes = 0;
  }
  return fail_msg("fake orcac: not used");
}

RGPOT_ORCAC_API OrcaCSession *orcac_session_create(const void *params_capnp,
                                                  size_t params_capnp_size_bytes) {
  return create_session(params_capnp, params_capnp_size_bytes);
}

RGPOT_ORCAC_API OrcaCSession *orcac_session_create_from_config(const void *config_capnp,
                                                              size_t config_capnp_size_bytes) {
  return create_session(config_capnp, config_capnp_size_bytes);
}

RGPOT_ORCAC_API OrcaCSession *orcac_session_create_from_spec(const void *spec_capnp,
                                                            size_t spec_capnp_size_bytes) {
  (void)spec_capnp;
  (void)spec_capnp_size_bytes;
  fail_msg("fake orcac: not used");
  return NULL;
}

RGPOT_ORCAC_API int orcac_session_set_params(OrcaCSession *session, const void *params_capnp,
                                            size_t params_capnp_size_bytes) {
  (void)session;
  (void)params_capnp;
  (void)params_capnp_size_bytes;
  return fail_msg("fake orcac: not used");
}

RGPOT_ORCAC_API int orcac_session_configure(OrcaCSession *session, const void *config_capnp,
                                           size_t config_capnp_size_bytes) {
  (void)session;
  (void)config_capnp;
  (void)config_capnp_size_bytes;
  return fail_msg("fake orcac: not used");
}

RGPOT_ORCAC_API void orcac_session_destroy(OrcaCSession *session) { free(session); }

RGPOT_ORCAC_API int orcac_session_reset(OrcaCSession *session) {
  (void)session;
  return 0;
}

RGPOT_ORCAC_API int orcac_session_set_charge_multiplicity(OrcaCSession *session, int charge,
                                                         int multiplicity) {
  (void)session;
  (void)charge;
  (void)multiplicity;
  return 0;
}

RGPOT_ORCAC_API OrcaCResult orcac_session_energy_gradient(OrcaCSession *session, int n_atoms,
                                                         const double *positions_ang,
                                                         const int *atomic_numbers,
                                                         double *grad_h_bohr) {
  return eval_gradient(session, n_atoms, positions_ang, atomic_numbers, grad_h_bohr);
}

RGPOT_ORCAC_API OrcaCResult orcac_session_energy_forces(OrcaCSession *session, int n_atoms,
                                                       const double *positions_ang,
                                                       const int *atomic_numbers,
                                                       double *forces_h_bohr) {
  (void)session;
  (void)n_atoms;
  (void)positions_ang;
  (void)atomic_numbers;
  (void)forces_h_bohr;
  return not_used();
}

RGPOT_ORCAC_API OrcaCResult orcac_session_energy(OrcaCSession *session, int n_atoms,
                                                const double *positions_ang,
                                                const int *atomic_numbers) {
  (void)session;
  (void)n_atoms;
  (void)positions_ang;
  (void)atomic_numbers;
  return not_used();
}

RGPOT_ORCAC_API int orcac_session_reused_orbitals(const OrcaCSession *session) {
  (void)session;
  return 0;
}

RGPOT_ORCAC_API const char *orcac_session_last_error(const OrcaCSession *session) {
  if (session == NULL) {
    return g_error;
  }
  return session->error;
}

RGPOT_ORCAC_API const char *orcac_session_run_directory(const OrcaCSession *session) {
  (void)session;
  return "";
}

RGPOT_ORCAC_API const char *orcac_session_executable(const OrcaCSession *session) {
  (void)session;
  return "";
}

RGPOT_ORCAC_API OrcaCResult orcac_energy_gradient(int n_atoms, const double *positions_ang,
                                                 const int *atomic_numbers,
                                                 const void *params_capnp,
                                                 size_t params_capnp_size_bytes,
                                                 double *grad_h_bohr) {
  (void)n_atoms;
  (void)positions_ang;
  (void)atomic_numbers;
  (void)params_capnp;
  (void)params_capnp_size_bytes;
  (void)grad_h_bohr;
  return not_used();
}

RGPOT_ORCAC_API OrcaCResult orcac_energy_forces(int n_atoms, const double *positions_ang,
                                               const int *atomic_numbers, const void *params_capnp,
                                               size_t params_capnp_size_bytes,
                                               double *forces_h_bohr) {
  (void)n_atoms;
  (void)positions_ang;
  (void)atomic_numbers;
  (void)params_capnp;
  (void)params_capnp_size_bytes;
  (void)forces_h_bohr;
  return not_used();
}

RGPOT_ORCAC_API int orcac_render_input(const void *params_capnp, size_t params_capnp_size_bytes,
                                      int n_atoms, const double *positions_ang,
                                      const int *atomic_numbers, const char *moinp, char *buffer,
                                      size_t capacity, size_t *needed) {
  (void)params_capnp;
  (void)params_capnp_size_bytes;
  (void)n_atoms;
  (void)positions_ang;
  (void)atomic_numbers;
  (void)moinp;
  (void)buffer;
  (void)capacity;
  if (needed != NULL) {
    *needed = 0;
  }
  return fail_msg("fake orcac: not used");
}

RGPOT_ORCAC_API int orcac_parse_engrad(const char *text, size_t length, int n_atoms,
                                      double *energy_h, double *grad_h_bohr, int *atomic_numbers) {
  (void)text;
  (void)length;
  (void)n_atoms;
  (void)energy_h;
  (void)grad_h_bohr;
  (void)atomic_numbers;
  return fail_msg("fake orcac: not used");
}

RGPOT_ORCAC_API int orcac_output_reports_scf_failure(const char *text, size_t length) {
  (void)text;
  (void)length;
  return 0;
}
