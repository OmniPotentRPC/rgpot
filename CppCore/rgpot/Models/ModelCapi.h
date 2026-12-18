#pragma once
// MIT License
// Copyright 2023--present rgpot developers

#include <stddef.h>

#if defined(_WIN32)
#if defined(RGPOT_MODEL_BUILD)
#define RGPOT_MODEL_API __declspec(dllexport)
#else
#define RGPOT_MODEL_API __declspec(dllimport)
#endif
#else
#define RGPOT_MODEL_API __attribute__((visibility("default")))
#endif

#ifdef __cplusplus
extern "C" {
#endif

typedef struct rgpot_builtin_model rgpot_builtin_model;

typedef struct rgpot_muller_brown_config {
  double amplitude[4];
  double a[4];
  double b[4];
  double c[4];
  double x0[4];
  double y0[4];
} rgpot_muller_brown_config;

typedef struct rgpot_leps_collinear_bond {
  double d;
  double alpha;
  double re;
  double s;
} rgpot_leps_collinear_bond;

typedef struct rgpot_leps_collinear_config {
  rgpot_leps_collinear_bond ab;
  rgpot_leps_collinear_bond bc;
  rgpot_leps_collinear_bond ac;
} rgpot_leps_collinear_config;

typedef enum rgpot_builtin_kind {
  RGPOT_BUILTIN_ECKART = 1,
  RGPOT_BUILTIN_MULLER_BROWN = 2,
  RGPOT_BUILTIN_MODIFIED_MULLER_BROWN = 3,
  RGPOT_BUILTIN_LEPS_HH2 = 4,
  RGPOT_BUILTIN_LEPS_HCL2 = 5,
  RGPOT_BUILTIN_LEPS_FH2 = 6,
  RGPOT_BUILTIN_CBE = 7
} rgpot_builtin_kind;

/*
 * Construct one fixed-parameter analytic model by enum tag.
 * Returns NULL on failure; call rgpot_builtin_model_last_error() for details.
 */
RGPOT_MODEL_API rgpot_builtin_model *
rgpot_builtin_model_new(rgpot_builtin_kind kind);

/*
 * Fill a config with the published Muller-Brown parameters, then construct a
 * model from it. Passing NULL to the constructor uses those defaults.
 */
RGPOT_MODEL_API void
rgpot_muller_brown_config_default(rgpot_muller_brown_config *config);

RGPOT_MODEL_API rgpot_builtin_model *
rgpot_builtin_muller_brown_new(const rgpot_muller_brown_config *config);

/*
 * Construct a DoubleWell model with caller-provided parameters.
 * The model is analytic and supports both calculate and hvp.
 * Returns NULL on failure; call rgpot_builtin_model_last_error() for details.
 */
RGPOT_MODEL_API rgpot_builtin_model *rgpot_builtin_double_well_new(
    size_t dimensions, double v0, double x0, double omega, double coupling);

/*
 * Construct a CoupledProtonWell model with caller-provided parameters.
 * Returns NULL on failure; call rgpot_builtin_model_last_error() for details.
 */
RGPOT_MODEL_API rgpot_builtin_model *rgpot_builtin_coupled_proton_well_new(
    double v0, double x0, double spring);

/*
 * Collinear LEPS in eV and Angstrom. A NULL config selects the historical
 * preset. On failure the constructor returns NULL, the evaluator returns 1,
 * errno is EINVAL, and rgpot_builtin_model_last_error() has the reason.
 * A successful evaluation leaves errno at 0.
 */
RGPOT_MODEL_API void rgpot_leps_collinear_config_historical(
    rgpot_leps_collinear_config *config);

RGPOT_MODEL_API rgpot_builtin_model *rgpot_builtin_leps_collinear_new(
    const rgpot_leps_collinear_config *config);

RGPOT_MODEL_API int rgpot_builtin_leps_collinear_eval(
    rgpot_builtin_model *model, double r_ab, double r_bc, double *energy,
    double gradient[2]);

RGPOT_MODEL_API void
rgpot_builtin_model_free(rgpot_builtin_model *model);

RGPOT_MODEL_API size_t
rgpot_builtin_model_dimensions(const rgpot_builtin_model *model);

/*
 * Evaluate row-major batches in rgpot native units (eV and angstrom).
 * `forces` is -dE/dx and has count*dimensions entries.
 */
RGPOT_MODEL_API int rgpot_builtin_model_calculate(
    rgpot_builtin_model *model, size_t count, const double *coordinates,
    double *energies, double *forces);

/*
 * Apply the model's existing analytic Hessian-vector hook to each row.
 * No finite-difference scheme or dense Hessian is used.
 */
RGPOT_MODEL_API int rgpot_builtin_model_hvp(
    rgpot_builtin_model *model, size_t count, const double *coordinates,
    const double *directions, double *products);

RGPOT_MODEL_API const char *rgpot_builtin_model_last_error(void);

#ifdef __cplusplus
}
#endif
