#pragma once
// MIT License
// Copyright 2023--present rgpot developers

/**
 * @file eindir_abi.hpp
 * @brief Complete @c eindir_objective_t layout so @c rgpot.h compiles.
 *
 * cbindgen emits @c eindir_objective_t as an unresolved name because
 * @c parse_deps is false. The member list matches eindir-core 0.8.1
 * @c #[repr(C)] @c eindir_objective_t: the fields through @c free_fn,
 * then the appended @c descriptor. @c eindir_abi_stamp_t is the stamp
 * eindir-core 0.6 added and 0.8.1 keeps (ABI minor 2, objective layout
 * 3). Skip this stub when the real eindir header is present.
 */

#ifndef RGPOT_EINDIR_ABI_HPP
#define RGPOT_EINDIR_ABI_HPP

#if !defined(EINDIR_CORE_H) && !defined(EINDIR_OBJECTIVE_T_DEFINED)

#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef struct eindir_objective_descriptor_t {
  const char *schema_id;
  const char *producer_id;
  const char *length_unit;
  const char *energy_unit;
  int32_t energy_sign;
  int32_t gradient_sign;
  uint64_t operations;
  int32_t tensor_device_type;
  int32_t tensor_dtype_code;
  uint8_t tensor_dtype_bits;
  uint8_t tensor_dtype_lanes;
  uint32_t tensor_layout;
  uint32_t callback_lifetime;
} eindir_objective_descriptor_t;

typedef struct eindir_objective_t {
  size_t dim;
  double *low;
  double *high;
  void *eval_fn;
  void *grad_fn;
  void *user_data;
  void *free_fn;
  const eindir_objective_descriptor_t *descriptor;
} eindir_objective_t;

#define EINDIR_OBJECTIVE_T_DEFINED 1

#ifdef __cplusplus
}
#endif

#endif

#if !defined(EINDIR_CORE_H) && !defined(EINDIR_ABI_STAMP_T_DEFINED)

#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef struct eindir_abi_stamp_t {
  uint32_t abi_major;
  uint32_t abi_minor;
  uint32_t objective_layout;
  size_t objective_size;
  size_t objective_align;
  uint32_t dlpack_major;
  uint32_t dlpack_minor;
  uint64_t features;
} eindir_abi_stamp_t;

#define EINDIR_ABI_STAMP_T_DEFINED 1

#ifdef __cplusplus
}
#endif

#endif

#endif
