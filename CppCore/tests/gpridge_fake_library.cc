// MIT License
// Copyright 2023--present rgpot developers
//
// A stand-in for libgpridge that conditions no Gaussian process. It exports
// the functions of gpridge_c.h that rgpot calls and nothing else.
//
// With x0 the first training row, k = 4 eV/Angstrom^2 and s2 the noise
// variance in use, a model answers
//   energy   mean of the training energies + k/2 |x - x0|^2
//   variance s2 + |x - x0|^2 (in eV^2)
//   support  while |x - x0| < 5 Angstrom, and an error from 50 Angstrom on.
// A fit takes seven iterations and sets the length scales to 1, 2, 3, ...
// and the signal variance to 2.
//
// Two silent changes of gpridge are kept: a count of three random features
// leaves the exact posterior in place, and a jitter of zero leaves a
// Cholesky factor where HS-SVD was selected.
//
// When GPRIDGE_FAKE_LOG names a file, every training call writes what the
// model was given there, as key=value lines.
//
// GPRIDGE_FAKE_ABI_MAJOR and GPRIDGE_FAKE_ABI_MINOR set the reported ABI,
// GPRIDGE_FAKE_LACKS_ACTION leaves one function out, and
// GPRIDGE_FAKE_EMPTY leaves all of them out.

#include <gpridge_c.h>

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <limits>
#include <string>
#include <vector>

#define FAKE_API __attribute__((visibility("default")))

#ifdef GPRIDGE_FAKE_EMPTY

extern "C" FAKE_API int another_library() { return 0; }

#else

#ifndef GPRIDGE_FAKE_ABI_MAJOR
#define GPRIDGE_FAKE_ABI_MAJOR GPR_C_ABI_MAJOR
#endif
#ifndef GPRIDGE_FAKE_ABI_MINOR
#define GPRIDGE_FAKE_ABI_MINOR GPR_C_ABI_MINOR
#endif

struct gpr_atoms_s {
  std::vector<int> frozen, types, numbers;
  std::vector<double> positions;
  double activation = 0.0;

  [[nodiscard]] int moving() const {
    return static_cast<int>(std::count(frozen.begin(), frozen.end(), 0));
  }
  [[nodiscard]] int pairs() const {
    const int n = 1 + *std::max_element(types.begin(), types.end());
    return n * (n + 1) / 2;
  }
};

struct gpr_model_s {
  gpr_model_type_t process = GPR_MODEL_GP;
  gpr_model_config_t config{};
  gpr_atoms_s atoms;
  bool initialized = false;
  std::string fit = "none";
  std::vector<double> lengths;
  double signal = 1.0;
  int features = 0;
  double features_fraction = 0.0;
  int deflation = 0;
  int rows = 0;
  double mean = 0.0;
  double scale = 1.0;
  std::vector<double> origin;

  [[nodiscard]] bool approximate() const {
    return features != 0 && features != 3;
  }
  [[nodiscard]] bool hssvd() const {
    return !approximate() && config.jitter_sigma2 != 0.0 &&
           config.use_hssvd_backend != GPR_HSSVD_BACKEND_CHOLESKY;
  }
};

namespace {

constexpr double kStiffness = 4.0;
constexpr double kSupport = 5.0;
constexpr double kReach = 50.0;

thread_local std::string last_error_text;

int fail(int status, const std::string &why) {
  last_error_text = "fake gpridge: " + why;
  return status;
}

double squaredDistance(const gpr_model_s &model, const double *x) {
  double sum = 0.0;
  for (std::size_t k = 0; k < model.origin.size(); ++k) {
    sum += (x[k] - model.origin[k]) * (x[k] - model.origin[k]);
  }
  return sum;
}

template <class List> std::string joined(const List &list) {
  std::string out;
  for (const auto value : list) {
    out += (out.empty() ? "" : " ") + std::to_string(value);
  }
  return out;
}

void log(const gpr_model_s &model) {
  const char *path = std::getenv("GPRIDGE_FAKE_LOG");
  if (path == nullptr || *path == '\0') {
    return;
  }
  const gpr_model_config_t &c = model.config;
  std::ofstream out(path);
  out.precision(17);
  out << "process=" << (model.process == GPR_MODEL_TP ? "TP" : "GP")
      << "\nfit=" << model.fit << "\nsigma2=" << c.sigma2
      << "\njitter_sigma2=" << c.jitter_sigma2
      << "\nmagn_sigma2=" << c.magn_sigma2
      << "\nconst_sigma2=" << c.const_sigma2 << "\nprior_mu=" << c.prior_mu
      << "\nprior_nu=" << c.prior_nu << "\nprior_s2=" << c.prior_s2
      << "\noptim_alg=" << c.optim_alg << "\nmax_iter=" << c.max_iter
      << "\ntol_func=" << c.tol_func << "\ntol_sol=" << c.tol_sol
      << "\nreport_level=" << c.report_level
      << "\ntp_hyperprior_a=" << c.tp_hyperprior_a
      << "\ntp_hyperprior_b=" << c.tp_hyperprior_b
      << "\nuse_zbl_prior_mean=" << c.use_zbl_prior_mean
      << "\nuse_ff_prior_mean=" << c.use_ff_prior_mean
      << "\nuse_hssvd_backend=" << c.use_hssvd_backend
      << "\nfeatures=" << model.features
      << "\nfeatures_fraction=" << model.features_fraction
      << "\ndeflation=" << model.deflation << "\nrows=" << model.rows
      << "\nis_frozen=" << joined(model.atoms.frozen)
      << "\natom_types=" << joined(model.atoms.types)
      << "\natomic_nrs=" << joined(model.atoms.numbers)
      << "\npositions=" << joined(model.atoms.positions)
      << "\nactdist_fro=" << model.atoms.activation << "\n";
}

int train(gpr_model_t model, const double *R, std::size_t R_len,
          const double *E, std::size_t E_len, const double *G,
          std::size_t G_len, int n_obs, int n_coords) {
  if (model == nullptr || !model->initialized) {
    return fail(GPR_ERR_INVALID_ARG, "no model");
  }
  if (R == nullptr || E == nullptr || G == nullptr || n_obs < 1 ||
      n_coords != 3 * model->atoms.moving() ||
      R_len < static_cast<std::size_t>(n_obs) *
                  static_cast<std::size_t>(n_coords) ||
      G_len < R_len || E_len < static_cast<std::size_t>(n_obs)) {
    return fail(GPR_ERR_INVALID_ARG, "bad rows");
  }
  model->rows = n_obs;
  model->origin.assign(R, R + n_coords);
  model->mean = 0.0;
  for (int i = 0; i < n_obs; ++i) {
    model->mean += E[i] / n_obs;
  }
  double sum = 0.0;
  for (int i = 0; i < n_obs; ++i) {
    sum += (E[i] - model->mean) * (E[i] - model->mean);
  }
  model->scale = n_obs > 1 && sum > 0.0 ? std::sqrt(sum / (n_obs - 1)) : 1.0;
  model->signal = 2.0;
  for (std::size_t p = 0; p < model->lengths.size(); ++p) {
    model->lengths[p] = 1.0 + static_cast<double>(p);
  }
  log(*model);
  return GPR_SUCCESS;
}

} // namespace

extern "C" {

FAKE_API int gpr_abi_check(int header_major, int header_minor) {
  return header_major == GPRIDGE_FAKE_ABI_MAJOR &&
                 header_minor <= GPRIDGE_FAKE_ABI_MINOR
             ? GPR_SUCCESS
             : fail(GPR_ERR_ABI, "other ABI");
}

FAKE_API void gpr_abi_version(int *major, int *minor) {
  *major = GPRIDGE_FAKE_ABI_MAJOR;
  *minor = GPRIDGE_FAKE_ABI_MINOR;
}

FAKE_API const char *gpr_version(void) { return "fake"; }

FAKE_API const char *gpr_last_error(void) { return last_error_text.c_str(); }

FAKE_API const char *gpr_status_name(int status) {
  switch (status) {
  case GPR_SUCCESS:
    return "GPR_SUCCESS";
  case GPR_ERR_INVALID_ARG:
    return "GPR_ERR_INVALID_ARG";
  case GPR_ERR_INTERNAL:
    return "GPR_ERR_INTERNAL";
  default:
    return "GPR_ERR";
  }
}

FAKE_API gpr_atoms_t gpr_atoms_create(const gpr_atoms_config_t *config) {
  const int n = config->n_atoms_total;
  auto *out = new gpr_atoms_s;
  out->frozen.assign(config->is_frozen, config->is_frozen + n);
  out->types.assign(config->atom_types, config->atom_types + n);
  out->numbers.assign(config->atomic_nrs, config->atomic_nrs + n);
  out->positions.assign(config->positions, config->positions + 3 * n);
  out->activation = config->actdist_fro;
  return out;
}

FAKE_API void gpr_atoms_destroy(gpr_atoms_t atoms) { delete atoms; }

FAKE_API int gpr_atoms_n_pairtypes(gpr_atoms_t atoms) {
  return atoms->pairs();
}

FAKE_API gpr_model_t gpr_model_create(gpr_model_type_t type) {
  auto *out = new gpr_model_s;
  out->process = type;
  return out;
}

FAKE_API void gpr_model_destroy(gpr_model_t model) { delete model; }

FAKE_API int gpr_model_init(gpr_model_t model, const gpr_model_config_t *config,
                            gpr_atoms_t atoms) {
  model->config = *config;
  model->atoms = *atoms;
  model->lengths.assign(static_cast<std::size_t>(atoms->pairs()), 1.0);
  model->initialized = true;
  return GPR_SUCCESS;
}

FAKE_API int gpr_model_train_checked(gpr_model_t model, const double *R,
                                     size_t R_len, const double *E,
                                     size_t E_len, const double *G,
                                     size_t G_len, int n_obs, int n_coords) {
  model->fit = "map";
  return train(model, R, R_len, E, E_len, G, G_len, n_obs, n_coords);
}

FAKE_API int gpr_model_train_marginal_likelihood_checked(
    gpr_model_t model, const double *R, size_t R_len, const double *E,
    size_t E_len, const double *G, size_t G_len, int n_obs, int n_coords,
    gpr_marginal_likelihood_report_t *report, double *lengthscales,
    size_t lengthscales_len) {
  if (report == nullptr || lengthscales == nullptr ||
      lengthscales_len < model->lengths.size()) {
    return fail(GPR_ERR_INVALID_ARG, "short report");
  }
  model->fit = "marginal likelihood";
  return train(model, R, R_len, E, E_len, G, G_len, n_obs, n_coords);
}

FAKE_API int gpr_model_fit_iterations(gpr_model_t model) {
  return std::min(7, model->config.max_iter);
}

FAKE_API const char *gpr_model_fit_stop_reason(gpr_model_t model) {
  return model->config.max_iter < 7 ? "budget" : "library";
}

FAKE_API int gpr_model_predict_batch_checked(
    gpr_model_t model, const double *R_queries, size_t R_len, double *E_out,
    size_t E_len, double *G_out, size_t G_len, double *var_E_out,
    size_t var_E_len, double *var_G_out, size_t, int n_queries, int n_coords) {
  const auto width = static_cast<std::size_t>(n_coords);
  const auto count = static_cast<std::size_t>(n_queries);
  if (model->rows == 0 || width != model->origin.size() ||
      R_len < count * width || E_len < count || G_len < count * width ||
      (var_E_out != nullptr && var_E_len < count) || var_G_out != nullptr) {
    return fail(GPR_ERR_INVALID_ARG, "bad query");
  }
  for (std::size_t q = 0; q < count; ++q) {
    const double *x = R_queries + q * width;
    const double r2 = squaredDistance(*model, x);
    if (!(r2 < kReach * kReach)) {
      return fail(GPR_ERR_INTERNAL, "prediction is not finite");
    }
    E_out[q] = model->mean + 0.5 * kStiffness * r2;
    for (std::size_t k = 0; k < width; ++k) {
      G_out[q * width + k] = kStiffness * (x[k] - model->origin[k]);
    }
    if (var_E_out != nullptr) {
      var_E_out[q] = model->config.sigma2 + r2;
    }
  }
  return GPR_SUCCESS;
}

FAKE_API int gpr_model_predict_hessian_checked(gpr_model_t, const double *,
                                               size_t, double *H_out,
                                               size_t H_len, int n_coords) {
  const auto width = static_cast<std::size_t>(n_coords);
  if (H_len < width * width) {
    return fail(GPR_ERR_INVALID_ARG, "short Hessian");
  }
  std::fill_n(H_out, width * width, 0.0);
  for (std::size_t k = 0; k < width; ++k) {
    // Not uniform, so a test sees where each coordinate goes.
    H_out[k * width + k] = kStiffness + static_cast<double>(k);
  }
  return GPR_SUCCESS;
}

#ifndef GPRIDGE_FAKE_LACKS_ACTION
FAKE_API int gpr_model_predict_hessian_action_checked(
    gpr_model_t, const double *, size_t, const double *v, size_t v_len,
    double *Hv_out, size_t Hv_len, int n_coords) {
  const auto width = static_cast<std::size_t>(n_coords);
  if (v_len < width || Hv_len < width) {
    return fail(GPR_ERR_INVALID_ARG, "short product");
  }
  for (std::size_t k = 0; k < width; ++k) {
    Hv_out[k] = (kStiffness + static_cast<double>(k)) * v[k];
  }
  return GPR_SUCCESS;
}
#endif

FAKE_API int gpr_model_prediction_supported_checked(gpr_model_t model,
                                                    const double *R_query,
                                                    size_t, int,
                                                    int *supported) {
  *supported = squaredDistance(*model, R_query) < kSupport * kSupport ? 1 : 0;
  return GPR_SUCCESS;
}

FAKE_API int gpr_model_prediction_factors(gpr_model_t model, const double *,
                                          int, double *energy, double *scale,
                                          double *mean, double *, double *,
                                          int capacity, int *order) {
  if (!model->hssvd()) {
    return fail(GPR_ERR_INTERNAL, "no HS-SVD factors");
  }
  *energy = 0.0;
  *scale = model->scale;
  *mean = model->mean;
  *order = capacity;
  return GPR_SUCCESS;
}

FAKE_API int gpr_model_n_lengthscales(gpr_model_t model) {
  return static_cast<int>(model->lengths.size());
}

FAKE_API int gpr_model_get_lengthscales(gpr_model_t model, double *out) {
  std::copy(model->lengths.begin(), model->lengths.end(), out);
  return GPR_SUCCESS;
}

FAKE_API int gpr_model_set_lengthscales(gpr_model_t model, const double *values,
                                        int n_values) {
  if (n_values != static_cast<int>(model->lengths.size())) {
    return fail(GPR_ERR_INVALID_ARG, "other count of length scales");
  }
  model->lengths.assign(values, values + n_values);
  return GPR_SUCCESS;
}

FAKE_API int gpr_model_get_magn_sigma2(gpr_model_t model, double *out) {
  *out = model->signal;
  return GPR_SUCCESS;
}

FAKE_API int gpr_model_set_magn_sigma2(gpr_model_t model, double value) {
  model->signal = value;
  return GPR_SUCCESS;
}

FAKE_API int gpr_model_get_sigma2(gpr_model_t model, double *out) {
  *out = model->config.sigma2;
  return GPR_SUCCESS;
}

FAKE_API int gpr_model_set_sigma2(gpr_model_t model, double value) {
  model->config.sigma2 = value;
  return GPR_SUCCESS;
}

FAKE_API int gpr_model_set_rff_features(gpr_model_t model, int n_features,
                                        double force_tol_fraction) {
  model->features = n_features;
  model->features_fraction = force_tol_fraction;
  return GPR_SUCCESS;
}

FAKE_API int gpr_model_get_rff_selection(gpr_model_t model,
                                         gpr_rff_selection_t *out) {
  *out = {};
  out->automatic = model->features == -1 ? 1 : 0;
  // A selection wants two rows.
  out->accepted = out->automatic != 0 && model->rows > 1 ? 1 : 0;
  out->features = out->accepted != 0 ? 5 : 0;
  return GPR_SUCCESS;
}

FAKE_API int gpr_model_set_rigid_null_deflation(gpr_model_t model,
                                                int enabled) {
  model->deflation = enabled;
  return GPR_SUCCESS;
}

FAKE_API int gpr_model_get_alpha(gpr_model_t model, double *out, int n) {
  if (model->approximate()) {
    return fail(GPR_ERR_UNSUPPORTED, "the exact solve was replaced");
  }
  std::fill_n(out, n, 0.0);
  return GPR_SUCCESS;
}

} // extern "C"

#endif
