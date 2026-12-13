/* MIT License
 * Copyright 2023--present rgpot developers
 *
 * A stand-in for libpotlibc_engine.so. It speaks the engine ABI and the
 * version-2 potlibc create message, and it carries no surface.
 */
#include "rgpot/engine_c_abi.h"
#include "rgpot/potlibc_engine.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

struct RgpotEnginePot {
  char error[256];
};

static void copy_message(char *destination, size_t capacity, const char *text) {
  if (destination == NULL || capacity == 0) {
    return;
  }
  snprintf(destination, capacity, "%s", text);
}

int rgpot_engine_abi_version(void) { return RGPOT_ENGINE_ABI_VERSION; }

int rgpot_engine_available(void) { return 1; }

RgpotEnginePot *rgpot_engine_create(const void *config, size_t config_len,
                                    char *errbuf, size_t errlen) {
  RgpotPotlibcConfigV2 message;
  RgpotEnginePot *pot;
  if (config == NULL || config_len < sizeof message) {
    copy_message(errbuf, errlen, "potlibc engine requires RgpotPotlibcConfigV2");
    return NULL;
  }
  memcpy(&message, config, sizeof message);
  if (message.magic != RGPOT_POTLIBC_CONFIG_MAGIC ||
      message.version != RGPOT_POTLIBC_CONFIG_VERSION ||
      message.reserved != 0) {
    copy_message(errbuf, errlen, "potlibc config version is unknown");
    return NULL;
  }
  if (message.surface_id[0] == '\0') {
    copy_message(errbuf, errlen,
                 "potlibc engine config needs a NUL-terminated surface id");
    return NULL;
  }
  if (message.atom_count == 99) {
    copy_message(errbuf, errlen, "potlibc atom count 99 is refused");
    return NULL;
  }
  if (strcmp(message.surface_id, "fixture") != 0) {
    if (errbuf != NULL && errlen > 0) {
      snprintf(errbuf, errlen, "unknown potlibc surface %s", message.surface_id);
    }
    return NULL;
  }
  pot = calloc(1, sizeof *pot);
  if (pot == NULL) {
    copy_message(errbuf, errlen, "potlibc engine allocation failed");
    return NULL;
  }
  return pot;
}

void rgpot_engine_destroy(RgpotEnginePot *pot) { free(pot); }

int rgpot_engine_force(RgpotEnginePot *pot, long n_atoms, const double *positions,
                       const int *atomic_numbers, double *forces, double *energy,
                       double *variance, const double *box,
                       rgpot_engine_coord_transform transform,
                       void *transform_user) {
  long component;
  double sum;
  (void)atomic_numbers;
  (void)transform;
  (void)transform_user;
  if (pot == NULL || n_atoms < 1 || positions == NULL || forces == NULL ||
      energy == NULL || box == NULL) {
    if (pot != NULL) {
      snprintf(pot->error, sizeof pot->error,
               "potlibc force rejected a null buffer");
    }
    return RGPOT_ENGINE_ERR_INVALID;
  }
  sum = 0.0;
  for (component = 0; component < 3 * n_atoms; ++component) {
    sum += positions[component];
    forces[component] = -positions[component];
  }
  *energy = sum;
  if (variance != NULL) {
    *variance = 0.0;
  }
  pot->error[0] = '\0';
  return RGPOT_ENGINE_OK;
}

size_t rgpot_engine_last_error(const RgpotEnginePot *pot, char *buf, size_t len) {
  size_t full;
  size_t copied;
  if (pot == NULL) {
    return 0;
  }
  full = strlen(pot->error);
  if (buf != NULL && len > 0) {
    copied = full < len - 1 ? full : len - 1;
    memcpy(buf, pot->error, copied);
    buf[copied] = '\0';
  }
  return full;
}
