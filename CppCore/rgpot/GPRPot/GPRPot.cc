// MIT License
// Copyright 2023--present rgpot developers

#include "rgpot/GPRPot/GPRPot.hpp"

#include "rgpot/GPRPot/detail/GpridgeApi.hpp"
#include "rgpot/GPRPot/detail/ModelData.hpp"
#include "rgpot/ParamHash.hpp"
#include "rgpot/elements.hpp"
#include "rgpot/stress.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <mutex>
#include <set>
#include <type_traits>
#include <utility>

namespace rgpot {

using gpr_detail::distance;
using gpr_detail::FittedKernel;
using gpr_detail::FrozenSite;
using gpr_detail::GpridgeApi;
using gpr_detail::Grown;
using gpr_detail::ModelData;
using gpr_detail::samePlace;

namespace {

using AtomsHandle =
    std::unique_ptr<std::remove_pointer_t<gpr_atoms_t>, void (*)(gpr_atoms_t)>;
using ModelHandle =
    std::unique_ptr<std::remove_pointer_t<gpr_model_t>, void (*)(gpr_model_t)>;

/// @p value in 15 digits, or in 17 when those do not read back the same.
/// libc++ has std::to_chars for a double from macOS 13.3 on.
std::string number(double value) {
  char text[32];
  std::snprintf(text, sizeof(text), "%.15g", value);
  if (std::strtod(text, nullptr) != value) {
    std::snprintf(text, sizeof(text), "%.17g", value);
  }
  return text;
}

std::string element(int atomic_number) {
  const auto z = static_cast<std::size_t>(atomic_number);
  return atomic_number >= 1 && z <= elements::symbols.size()
             ? std::string(elements::symbols[z - 1])
             : "atomic number " + std::to_string(atomic_number);
}

[[noreturn]] void refuse(const std::string &why) {
  throw std::invalid_argument("GPRPot: " + why);
}

/// The fields of @p config that describe a fit and are not at their
/// defaults.
std::string fitFields(const GPRConfig &config) {
  const GPRConfig plain;
  std::string names;
  const auto note = [&](bool differs, const char *name) {
    if (differs) {
      names += std::string(" ") + name;
    }
  };
  note(config.process != plain.process, "process");
  note(config.fit_objective != plain.fit_objective, "fit_objective");
  note(config.prior_mean != plain.prior_mean, "prior_mean");
  note(config.likelihood_noise_variance != plain.likelihood_noise_variance,
       "likelihood_noise_variance");
  note(config.max_iterations != plain.max_iterations, "max_iterations");
  note(config.function_tolerance != plain.function_tolerance,
       "function_tolerance");
  note(config.solution_tolerance != plain.solution_tolerance,
       "solution_tolerance");
  note(config.student_t_shape != plain.student_t_shape, "student_t_shape");
  note(config.student_t_scale != plain.student_t_scale, "student_t_scale");
  note(config.frozen_activation_radius != plain.frozen_activation_radius,
       "frozen_activation_radius");
  note(config.rff_features != plain.rff_features, "rff_features");
  note(config.rff_force_tolerance_fraction !=
           plain.rff_force_tolerance_fraction,
       "rff_force_tolerance_fraction");
  note(config.use_rigid_null_deflation != plain.use_rigid_null_deflation,
       "use_rigid_null_deflation");
  return names;
}

/// Throws std::invalid_argument for a value out of range and for two fields
/// that cannot hold together. gpridge takes several of these and answers
/// with another model than the one asked for.
void checkConfig(const GPRConfig &config) {
  const auto positive = [](double value, const char *name) {
    if (!(value > 0.0) || !std::isfinite(value)) {
      refuse(std::string(name) + " is " + number(value) +
             ", and it is a positive number");
    }
  };
  const auto notNegative = [](double value, const char *name) {
    if (!(value >= 0.0) || !std::isfinite(value)) {
      refuse(std::string(name) + " is " + number(value) +
             ", and it is zero or a positive number");
    }
  };
  positive(config.likelihood_noise_variance, "likelihood_noise_variance");
  positive(config.function_tolerance, "function_tolerance");
  positive(config.solution_tolerance, "solution_tolerance");
  positive(config.student_t_shape, "student_t_shape");
  positive(config.student_t_scale, "student_t_scale");
  notNegative(config.frozen_activation_radius, "frozen_activation_radius");
  notNegative(config.jitter_variance, "jitter_variance");
  constexpr auto kMost =
      static_cast<std::uint32_t>(std::numeric_limits<int>::max());
  if (config.max_iterations < 1 || config.max_iterations > kMost) {
    refuse("max_iterations is " + std::to_string(config.max_iterations) +
           ", and it is 1 to " + std::to_string(kMost));
  }
  if (config.rff_features < -1) {
    refuse("rff_features is " + std::to_string(config.rff_features) +
           ", and it is -1, zero or a count");
  }
  if (!(config.rff_force_tolerance_fraction >= 0.0 &&
        config.rff_force_tolerance_fraction < 1.0)) {
    refuse("rff_force_tolerance_fraction is " +
           number(config.rff_force_tolerance_fraction) +
           ", and it lies in [0, 1)");
  }
  if (config.rff_force_tolerance_fraction != 0.0 && config.rff_features != -1) {
    refuse("rff_force_tolerance_fraction is read when rff_features is -1");
  }

  const GPRConfig plain;
  if (config.process == GPRProcess::StudentT) {
    if (config.fit_objective != plain.fit_objective ||
        config.rff_features != 0 || config.use_rigid_null_deflation) {
      refuse("process StudentT takes the MaximumAPosteriori fit_objective "
             "alone, without rff_features and use_rigid_null_deflation");
    }
  } else if (config.student_t_shape != plain.student_t_shape ||
             config.student_t_scale != plain.student_t_scale) {
    refuse("student_t_shape and student_t_scale are read with process "
           "StudentT");
  }
  if (config.rff_features != 0 &&
      (config.posterior_solver != plain.posterior_solver ||
       config.use_rigid_null_deflation)) {
    refuse("rff_features replaces the exact factorization, which "
           "posterior_solver and use_rigid_null_deflation describe");
  }
}

int solverSelection(GPRPosteriorSolver solver) {
  switch (solver) {
  case GPRPosteriorSolver::HsSvd:
    return GPR_HSSVD_BACKEND_HSSVD;
  case GPRPosteriorSolver::Cholesky:
    return GPR_HSSVD_BACKEND_CHOLESKY;
  case GPRPosteriorSolver::LibraryDefault:
    break;
  }
  return GPR_HSSVD_BACKEND_DEFAULT;
}

} // namespace

struct GPRPot::Impl {
  const GpridgeApi *api = nullptr;
  AtomsHandle atoms{nullptr, nullptr};
  ModelHandle model{nullptr, nullptr};

  std::vector<int> atomic_numbers; ///< Of a call, N.
  std::vector<int> types;          ///< N.
  std::vector<int> is_frozen;      ///< N.
  std::vector<std::size_t> moving; ///< The atoms gpridge gets, in order.
  struct Site : FrozenSite {
    std::size_t atom = 0; ///< The atom of the last call that was here.
  };
  std::vector<Site> sites;
  double activation_radius = 0.0;
  bool answer_outside_support = false;
  bool predict_variance = true;

  GPRModelReport report;
  std::uint64_t params_key = 0;
  std::mutex mutex; ///< Over the handles and Site::atom.

  Impl(const GPRConfig &config, const ModelData &data,
       const FittedKernel *fitted);

  /// @p what with the reason of the call that returned @p status.
  [[noreturn]] void fail(GPRErrorCode code, const std::string &what,
                         int status) const {
    throw GPRError(code, "GPRPot: " + what + ": " + api->failure(status),
                   status);
  }

  [[nodiscard]] int coordinates() const {
    return static_cast<int>(3 * moving.size());
  }

  /// A model of @p data under @p solver, before its rows.
  ModelHandle initialized(const GPRConfig &config, const FittedKernel *fitted,
                          int solver) const;
  void train(gpr_model_t target, const ModelData &data) const;
  void fit(const GPRConfig &config, const ModelData &data);
  /// @p numbering lists the types of the file in the order of gpridge's.
  void restore(const GPRConfig &config, const ModelData &data,
               const FittedKernel &fitted, const std::vector<int> &numbering);
  /// The shift and scale of the energies @p source works with. An error for
  /// a posterior other than HS-SVD.
  int outputTransform(gpr_model_t source, const ModelData &data, double &mean,
                      double &scale) const;
  void describe(const GPRConfig &config, const ModelData &data);

  /// Appends the moving coordinates of @p in to @p moved, after the checks
  /// that the call passes the atoms of the model and stays near its rows.
  void gather(const ForceInput &in, std::vector<double> &moved);
  /// Names how the atoms of @p in differ from those of the model.
  [[noreturn]] void refuseAtoms(const ForceInput &in) const;
};

GPRPot::Impl::Impl(const GPRConfig &config, const ModelData &data,
                   const FittedKernel *fitted)
    : atomic_numbers(data.atomic_numbers), types(data.types),
      is_frozen(data.is_frozen),
      activation_radius(config.frozen_activation_radius),
      answer_outside_support(config.answer_outside_support),
      predict_variance(config.predict_variance) {
  for (std::size_t i = 0; i < is_frozen.size(); ++i) {
    if (is_frozen[i] == 0) {
      moving.push_back(i);
    }
  }
  for (const FrozenSite &site : data.sites) {
    sites.push_back({site, 0});
  }

  // gpridge gets the moving atoms, at their places in the first row, and
  // the active frozen atoms. It numbers pairs of types that run from zero.
  std::vector<int> numbers, given, frozen;
  std::vector<double> places;
  for (const std::size_t i : moving) {
    numbers.push_back(atomic_numbers[i]);
    given.push_back(types[i]);
    frozen.push_back(0);
  }
  places.assign(data.positions.data(),
                data.positions.data() + 3 * moving.size());
  for (const Site &site : sites) {
    if (site.active) {
      numbers.push_back(site.atomic_number);
      given.push_back(site.type);
      frozen.push_back(1);
      places.insert(places.end(), site.position.begin(), site.position.end());
    }
  }
  const std::set<int> distinct(given.begin(), given.end());
  std::vector<int> dense;
  for (const int type : given) {
    dense.push_back(static_cast<int>(
        std::distance(distinct.begin(), distinct.find(type))));
  }

  const GPRPriorMean prior_mean =
      fitted != nullptr ? fitted->prior_mean : config.prior_mean;
  constexpr int kLastRadius = 96;
  for (const int z : numbers) {
    if (prior_mean != GPRPriorMean::Constant && z > kLastRadius) {
      refuse("the ZBL and Morse prior means have covalent radii up to " +
             element(kLastRadius) + ", and the model has " + element(z));
    }
  }

  api = &gpr_detail::gpridge(config.library_path);
  Grown<gpr_atoms_config_t> list;
  list.value.n_atoms_total = static_cast<int>(numbers.size());
  list.value.is_frozen = frozen.data();
  list.value.atom_types = dense.data();
  list.value.atomic_nrs = numbers.data();
  list.value.positions = places.data();
  list.value.actdist_fro = 0.0;
  atoms = {api->atoms_create(&list.value), api->atoms_destroy};
  if (atoms == nullptr) {
    throw GPRError(GPRErrorCode::FitFailed,
                   "GPRPot: gpridge refused the atoms: " + api->reason());
  }

  if (fitted != nullptr) {
    restore(config, data, *fitted,
            std::vector<int>(distinct.begin(), distinct.end()));
  } else {
    fit(config, data);
  }
  describe(config, data);
}

ModelHandle GPRPot::Impl::initialized(const GPRConfig &config,
                                      const FittedKernel *fitted,
                                      int solver) const {
  const GPRPriorMean prior_mean =
      fitted != nullptr ? fitted->prior_mean : config.prior_mean;
  ModelHandle out{api->model_create(config.process == GPRProcess::StudentT
                                        ? GPR_MODEL_TP
                                        : GPR_MODEL_GP),
                  api->model_destroy};
  if (out == nullptr) {
    throw GPRError(GPRErrorCode::FitFailed,
                   "GPRPot: gpridge made no model: " + api->reason());
  }
  Grown<gpr_model_config_t> list;
  gpr_model_config_t &options = list.value;
  options.sigma2 = fitted != nullptr ? fitted->noise_variance
                                     : config.likelihood_noise_variance;
  options.jitter_sigma2 = config.jitter_variance;
  // The values of gpr_model_config_defaults() in gpridge 1.5 for the five
  // fields its fit does not read.
  options.magn_sigma2 = 0.0;
  options.const_sigma2 = 0.0;
  options.prior_mu = 0.0;
  options.prior_nu = 20.0;
  options.prior_s2 = 1.0;
  options.optim_alg = GPR_OPT_SCG;
  // A restored model takes its rows through the same call as a fit, and its
  // hyperparameters afterwards.
  options.max_iter =
      fitted != nullptr ? 1 : static_cast<int>(config.max_iterations);
  options.tol_func = config.function_tolerance;
  options.tol_sol = config.solution_tolerance;
  options.report_level = 0;
  options.tp_hyperprior_a = config.student_t_shape;
  options.tp_hyperprior_b = config.student_t_scale;
  options.use_zbl_prior_mean = prior_mean == GPRPriorMean::ZBL ? 1 : 0;
  options.use_ff_prior_mean = prior_mean == GPRPriorMean::Morse ? 1 : 0;
  options.use_hssvd_backend = solver;
  if (const int status = api->model_init(out.get(), &options, atoms.get());
      status != GPR_SUCCESS) {
    fail(GPRErrorCode::FitFailed, "gpridge refused the model", status);
  }
  return out;
}

void GPRPot::Impl::train(gpr_model_t target, const ModelData &data) const {
  const int status = api->model_train_checked(
      target, data.positions.data(), data.positions.size(),
      data.energies.data(), data.energies.size(), data.gradients.data(),
      data.gradients.size(), static_cast<int>(data.energies.size()),
      coordinates());
  if (status != GPR_SUCCESS) {
    fail(GPRErrorCode::FitFailed, "the fit failed", status);
  }
}

int GPRPot::Impl::outputTransform(gpr_model_t source, const ModelData &data,
                                  double &mean, double &scale) const {
  const std::size_t values =
      data.energies.size() * (1 + 3 * moving.size());
  std::vector<double> covariance(values), weights(values);
  double energy = 0.0;
  int order = 0;
  return api->model_prediction_factors(
      source, data.positions.data(), coordinates(), &energy, &scale, &mean,
      covariance.data(), weights.data(), static_cast<int>(values), &order);
}

void GPRPot::Impl::fit(const GPRConfig &config, const ModelData &data) {
  const std::size_t values =
      data.energies.size() * (1 + 3 * moving.size());
  if (config.rff_features > 0 &&
      static_cast<std::size_t>(config.rff_features) > values / 2) {
    refuse("rff_features is " + std::to_string(config.rff_features) + ", and " +
           std::to_string(values) + " training values carry at most " +
           std::to_string(values / 2));
  }
  if (config.use_rigid_null_deflation && !sites.empty()) {
    refuse("use_rigid_null_deflation is for a model without frozen atoms");
  }

  model = initialized(config, nullptr, solverSelection(config.posterior_solver));
  if (config.rff_features != 0) {
    if (const int status = api->model_set_rff_features(
            model.get(), config.rff_features,
            config.rff_force_tolerance_fraction);
        status != GPR_SUCCESS) {
      fail(GPRErrorCode::FitFailed, "gpridge refused rff_features", status);
    }
  }
  if (config.use_rigid_null_deflation) {
    if (const int status =
            api->model_set_rigid_null_deflation(model.get(), 1);
        status != GPR_SUCCESS) {
      fail(GPRErrorCode::FitFailed,
           "gpridge refused use_rigid_null_deflation", status);
    }
  }

  if (config.fit_objective == GPRFitObjective::MarginalLikelihood) {
    Grown<gpr_marginal_likelihood_report_t> summary;
    std::vector<double> lengths(static_cast<std::size_t>(
        std::max(0, api->model_n_lengthscales(model.get()))));
    const int status = api->model_train_marginal_likelihood_checked(
        model.get(), data.positions.data(), data.positions.size(),
        data.energies.data(), data.energies.size(), data.gradients.data(),
        data.gradients.size(), static_cast<int>(data.energies.size()),
        coordinates(), &summary.value, lengths.data(), lengths.size());
    if (status != GPR_SUCCESS) {
      fail(GPRErrorCode::FitFailed, "the marginal-likelihood fit failed",
           status);
    }
  } else {
    train(model.get(), data);
  }
  report.fit_iterations = api->model_fit_iterations(model.get());
  report.fit_stop_reason = api->model_fit_stop_reason(model.get());

  // gpridge keeps the exact posterior when it cannot build the features, and
  // a Cholesky factor when it cannot build the HS-SVD basis. Neither call
  // reports it.
  if (config.rff_features != 0) {
    Grown<gpr_rff_selection_t> selection;
    std::vector<double> weights(values);
    const int chosen =
        api->model_get_rff_selection(model.get(), &selection.value);
    const bool exact = api->model_get_alpha(model.get(), weights.data(),
                                            static_cast<int>(values)) !=
                       GPR_ERR_UNSUPPORTED;
    if (exact || (config.rff_features == -1 &&
                  (chosen != GPR_SUCCESS || selection.value.accepted == 0))) {
      throw GPRError(GPRErrorCode::FitFailed,
                     "GPRPot: gpridge kept the exact posterior instead of "
                     "rff_features " +
                         std::to_string(config.rff_features));
    }
    report.rff_features = config.rff_features == -1
                              ? selection.value.features
                              : config.rff_features;
  }
  if (config.posterior_solver == GPRPosteriorSolver::HsSvd) {
    double mean = 0.0, scale = 0.0;
    if (const int status = outputTransform(model.get(), data, mean, scale);
        status != GPR_SUCCESS) {
      fail(GPRErrorCode::FitFailed,
           "gpridge kept another posterior_solver than HsSvd", status);
    }
  }
}

void GPRPot::Impl::restore(const GPRConfig &config, const ModelData &data,
                           const FittedKernel &fitted,
                           const std::vector<int> &numbering) {
  // gpridge numbers the pairs of types over their upper triangle, row by
  // row. The file numbers the pairs its own way.
  std::vector<double> lengths;
  for (std::size_t a = 0; a < numbering.size(); ++a) {
    for (std::size_t b = a; b < numbering.size(); ++b) {
      const int slot =
          fitted.pair_types[static_cast<std::size_t>(numbering[a]) *
                                static_cast<std::size_t>(fitted.types) +
                            static_cast<std::size_t>(numbering[b])];
      // A pair that no two atoms form has no entry in the covariance.
      lengths.push_back(fitted.length_scales.size() == 1
                            ? fitted.length_scales.front()
                        : slot >= 0
                            ? fitted.length_scales[static_cast<std::size_t>(
                                  slot)]
                            : 1.0);
    }
  }
  if (api->atoms_n_pairtypes(atoms.get()) != static_cast<int>(lengths.size())) {
    throw GPRError(GPRErrorCode::AbiMismatch,
                   "GPRPot: " + api->path + ": " +
                       std::to_string(api->atoms_n_pairtypes(atoms.get())) +
                       " pairs of " + std::to_string(numbering.size()) +
                       " atom types, and a trained state needs " +
                       std::to_string(lengths.size()));
  }

  const auto conditioned = [&](int solver) {
    ModelHandle out = initialized(config, &fitted, solver);
    train(out.get(), data);
    int status = api->model_set_lengthscales(out.get(), lengths.data(),
                                             static_cast<int>(lengths.size()));
    if (status == GPR_SUCCESS) {
      status = api->model_set_magn_sigma2(out.get(), fitted.signal_variance);
    }
    if (status == GPR_SUCCESS) {
      status = api->model_set_sigma2(out.get(), fitted.noise_variance);
    }
    if (status != GPR_SUCCESS) {
      fail(GPRErrorCode::FitFailed,
           "gpridge refused the hyperparameters of the trained state", status);
    }
    return out;
  };

  // The hyperparameters refer to energies shifted and scaled by the values
  // in the file. gpridge derives both from the rows again, and its HS-SVD
  // models report them.
  ModelHandle basis = conditioned(GPR_HSSVD_BACKEND_HSSVD);
  double mean = 0.0, scale = 0.0;
  if (const int status = outputTransform(basis.get(), data, mean, scale);
      status != GPR_SUCCESS) {
    fail(GPRErrorCode::FitFailed,
         "the energy scale of the trained state could not be compared", status);
  }
  constexpr double kSame = 1e-12;
  const double reach = std::max(std::abs(fitted.output_mean),
                                fitted.output_scale);
  if (!(std::abs(mean - fitted.output_mean) <= kSame * reach) ||
      !(std::abs(scale - fitted.output_scale) <= kSame * fitted.output_scale)) {
    throw GPRError(
        GPRErrorCode::ModelFile,
        "GPRPot: trained state " + config.model_path +
            ": its hyperparameters refer to an energy offset of " +
            number(fitted.output_mean) + " eV and a scale of " +
            number(fitted.output_scale) + " eV, and its rows give " +
            number(mean) + " eV and " + number(scale) + " eV");
  }
  model = config.posterior_solver == GPRPosteriorSolver::Cholesky
              ? conditioned(GPR_HSSVD_BACKEND_CHOLESKY)
              : std::move(basis);
  report.fit_stop_reason = "restored";
}

void GPRPot::Impl::describe(const GPRConfig &config, const ModelData &data) {
  report.observations = data.energies.size();
  report.length_scales.resize(static_cast<std::size_t>(
      std::max(0, api->model_n_lengthscales(model.get()))));
  const auto known = [&](int status) {
    if (status != GPR_SUCCESS) {
      fail(GPRErrorCode::FitFailed, "the model has no hyperparameters", status);
    }
  };
  known(api->model_get_lengthscales(model.get(), report.length_scales.data()));
  known(api->model_get_magn_sigma2(model.get(), &report.signal_variance));
  known(api->model_get_sigma2(model.get(), &report.noise_variance));

  Fnv1a hash;
  hash.u64(kKernelVersion);
  hash.str(api->library_version);
  for (const auto *list : {&atomic_numbers, &types, &is_frozen}) {
    hash.u64(list->size());
    for (const int value : *list) {
      hash.i64(value);
    }
  }
  for (const Site &site : sites) {
    hash.i64(site.type);
    hash.b8(site.active);
    for (const double value : site.position) {
      hash.f64(value);
    }
  }
  for (const auto *list : {&data.positions, &data.energies, &data.gradients,
                           &std::as_const(report.length_scales)}) {
    hash.u64(list->size());
    for (const double value : *list) {
      hash.f64(value);
    }
  }
  hash.f64(report.signal_variance);
  hash.f64(report.noise_variance);
  hash.u64(static_cast<std::uint64_t>(config.process));
  hash.u64(static_cast<std::uint64_t>(config.prior_mean));
  hash.u64(static_cast<std::uint64_t>(config.posterior_solver));
  hash.f64(config.student_t_shape);
  hash.f64(config.student_t_scale);
  hash.i64(report.rff_features);
  hash.b8(config.use_rigid_null_deflation);
  hash.f64(config.jitter_variance);
  hash.f64(activation_radius);
  hash.b8(answer_outside_support);
  hash.b8(predict_variance);
  params_key = hash.h;
}

void GPRPot::Impl::refuseAtoms(const ForceInput &in) const {
  for (std::size_t i = 0; i < in.nAtoms; ++i) {
    if (std::find(atomic_numbers.begin(), atomic_numbers.end(),
                  in.atmnrs[i]) == atomic_numbers.end()) {
      throw GPRError(GPRErrorCode::UnknownElement,
                     "GPRPot: atom " + std::to_string(i) + " is " +
                         element(in.atmnrs[i]) +
                         ", which is not in the training set");
    }
  }
  if (in.nAtoms != atomic_numbers.size()) {
    throw GPRError(GPRErrorCode::AtomMismatch,
                   "GPRPot: the call has " + std::to_string(in.nAtoms) +
                       " atoms, and the model has " +
                       std::to_string(atomic_numbers.size()));
  }
  const auto at = static_cast<std::size_t>(std::distance(
      atomic_numbers.begin(),
      std::mismatch(atomic_numbers.begin(), atomic_numbers.end(), in.atmnrs)
          .first));
  throw GPRError(GPRErrorCode::AtomMismatch,
                 "GPRPot: atom " + std::to_string(at) + " is " +
                     element(in.atmnrs[at]) + ", and the model has " +
                     element(atomic_numbers[at]) + " there");
}

void GPRPot::Impl::gather(const ForceInput &in, std::vector<double> &moved) {
  if (in.nAtoms != atomic_numbers.size() ||
      !std::equal(atomic_numbers.begin(), atomic_numbers.end(), in.atmnrs)) {
    refuseAtoms(in);
  }

  for (Site &site : sites) {
    const auto here = [&](std::size_t i) {
      return is_frozen[i] != 0 && types[i] == site.type &&
             atomic_numbers[i] == site.atomic_number &&
             samePlace(in.pos + 3 * i, site.position.data());
    };
    std::size_t atom = site.atom;
    for (std::size_t i = 0; i < in.nAtoms && !here(atom); ++i) {
      atom = i;
    }
    if (!here(atom)) {
      throw GPRError(GPRErrorCode::AtomMismatch,
                     "GPRPot: the model has a frozen " +
                         element(site.atomic_number) + " at (" +
                         number(site.position[0]) + ", " +
                         number(site.position[1]) + ", " +
                         number(site.position[2]) +
                         ") Angstrom, and the call has none there");
    }
    site.atom = atom;
  }

  const std::size_t start = moved.size();
  for (const std::size_t i : moving) {
    moved.insert(moved.end(), in.pos + 3 * i, in.pos + 3 * i + 3);
  }
  if (answer_outside_support) {
    return;
  }
  for (const Site &site : sites) {
    for (std::size_t k = start; !site.active && k < moved.size(); k += 3) {
      if (distance(moved.data() + k, site.position.data()) <
          activation_radius) {
        throw GPRError(GPRErrorCode::OutsideSupport,
                       "GPRPot: atom " +
                           std::to_string(moving[(k - start) / 3]) +
                           " is within frozen_activation_radius of frozen "
                           "atom " +
                           std::to_string(site.atom) +
                           ", which the model leaves out");
      }
    }
  }
  int supported = 0;
  if (const int status = api->model_prediction_supported_checked(
          model.get(), moved.data() + start, moved.size() - start,
          coordinates(), &supported);
      status != GPR_SUCCESS) {
    fail(GPRErrorCode::EvaluationFailed,
         "the support of the geometry is unknown", status);
  }
  if (supported == 0) {
    throw GPRError(GPRErrorCode::OutsideSupport,
                   "GPRPot: no training row is close to the geometry; "
                   "answer_outside_support takes the prediction anyway");
  }
}

GPRPot::GPRPot() : Potential(PotType::GPR) {}

GPRPot::GPRPot(GPRConfig config)
    : Potential(PotType::GPR), m_config(std::move(config)) {
  if (m_config.model_path.empty() == m_config.training_path.empty()) {
    refuse("set one of model_path and training_path");
  }
  checkConfig(m_config);
  if (m_config.model_path.empty()) {
    m_impl = std::make_unique<Impl>(
        m_config,
        gpr_detail::modelData(
            gpr_detail::loadTrainingArchive(m_config.training_path),
            m_config.frozen_activation_radius),
        nullptr);
    return;
  }
  if (const std::string fields = fitFields(m_config); !fields.empty()) {
    refuse("model_path names a finished fit, and the configuration sets" +
           fields);
  }
  const gpr_detail::TrainedState state =
      gpr_detail::loadTrainedState(m_config.model_path);
  m_impl = std::make_unique<Impl>(m_config, state.data, &state.kernel);
}

GPRPot::GPRPot(GPRConfig config, const GPRTrainingSet &training)
    : Potential(PotType::GPR), m_config(std::move(config)) {
  if (!m_config.model_path.empty() || !m_config.training_path.empty()) {
    refuse("model_path and training_path are empty beside rows in memory");
  }
  checkConfig(m_config);
  if (const std::string problem = gpr_detail::trainingSetProblem(training);
      !problem.empty()) {
    refuse("the training set " + problem);
  }
  m_impl = std::make_unique<Impl>(
      m_config,
      gpr_detail::modelData(training, m_config.frozen_activation_radius),
      nullptr);
}

GPRPot::~GPRPot() = default;

GPRPot::Impl &GPRPot::ready() const {
  if (m_impl == nullptr) {
    throw GPRError(GPRErrorCode::NotConfigured, "GPRPot: no model is loaded");
  }
  return *m_impl;
}

void GPRPot::forceImpl(const ForceInput &in, ForceOut *out) const {
  forceBatchImpl({.nSystems = 1, .in = &in, .out = out});
}

void GPRPot::forceBatchImpl(const ForceBatch &batch) const {
  Impl &impl = ready();
  const std::size_t systems = batch.nSystems;
  const auto width = static_cast<std::size_t>(impl.coordinates());
  if (systems == 0) {
    return;
  }
  if (systems > static_cast<std::size_t>(std::numeric_limits<int>::max())) {
    refuse("the batch has more systems than an int counts");
  }
  const std::lock_guard<std::mutex> lock(impl.mutex);
  std::vector<double> moved;
  moved.reserve(systems * width);
  for (std::size_t s = 0; s < systems; ++s) {
    impl.gather(batch.in[s], moved);
  }
  std::vector<double> energies(systems), gradients(systems * width);
  std::vector<double> variances(impl.predict_variance ? systems : 0);
  const int status = impl.api->model_predict_batch_checked(
      impl.model.get(), moved.data(), moved.size(), energies.data(),
      energies.size(), gradients.data(), gradients.size(),
      impl.predict_variance ? variances.data() : nullptr, variances.size(),
      nullptr, 0, static_cast<int>(systems), impl.coordinates());
  if (status != GPR_SUCCESS) {
    impl.fail(GPRErrorCode::EvaluationFailed, "the prediction failed", status);
  }
  for (std::size_t s = 0; s < systems; ++s) {
    ForceOut &out = batch.out[s];
    out.energy = energies[s];
    out.variance = impl.predict_variance ? variances[s] : 0.0;
    clearStress(&out);
    std::fill_n(out.F, 3 * batch.in[s].nAtoms, 0.0);
    const double *gradient = gradients.data() + s * width;
    for (const std::size_t atom : impl.moving) {
      for (std::size_t axis = 0; axis < 3; ++axis) {
        out.F[3 * atom + axis] = -*gradient++;
      }
    }
  }
}

void GPRPot::hessianVectorImpl(const ForceInput &in, const double *direction,
                               double *out) const {
  Impl &impl = ready();
  const std::lock_guard<std::mutex> lock(impl.mutex);
  std::vector<double> moved;
  impl.gather(in, moved);
  std::vector<double> along;
  for (std::size_t i = 0; i < in.nAtoms; ++i) {
    const double *v = direction + 3 * i;
    if (impl.is_frozen[i] == 0) {
      along.insert(along.end(), v, v + 3);
    } else if (v[0] != 0.0 || v[1] != 0.0 || v[2] != 0.0) {
      refuse("the direction moves frozen atom " + std::to_string(i));
    }
  }
  std::vector<double> product(moved.size());
  const int status = impl.api->model_predict_hessian_action_checked(
      impl.model.get(), moved.data(), moved.size(), along.data(), along.size(),
      product.data(), product.size(), impl.coordinates());
  if (status != GPR_SUCCESS) {
    impl.fail(GPRErrorCode::EvaluationFailed,
              "the Hessian-vector product failed", status);
  }
  std::fill_n(out, 3 * in.nAtoms, 0.0);
  for (std::size_t k = 0; k < product.size(); ++k) {
    out[3 * impl.moving[k / 3] + k % 3] = product[k];
  }
}

void GPRPot::hessianImpl(const ForceInput &in, double *out) const {
  Impl &impl = ready();
  const std::lock_guard<std::mutex> lock(impl.mutex);
  std::vector<double> moved;
  impl.gather(in, moved);
  const std::size_t width = moved.size();
  std::vector<double> block(width * width);
  const int status = impl.api->model_predict_hessian_checked(
      impl.model.get(), moved.data(), width, block.data(), block.size(),
      impl.coordinates());
  if (status != GPR_SUCCESS) {
    impl.fail(GPRErrorCode::EvaluationFailed, "the Hessian failed", status);
  }
  const std::size_t full = 3 * in.nAtoms;
  std::fill_n(out, full * full, 0.0);
  const auto place = [&](std::size_t k) {
    return 3 * impl.moving[k / 3] + k % 3;
  };
  for (std::size_t row = 0; row < width; ++row) {
    for (std::size_t column = 0; column < width; ++column) {
      out[place(row) * full + place(column)] = block[row * width + column];
    }
  }
}

std::uint64_t GPRPot::paramsKey() const noexcept {
  return m_impl != nullptr ? m_impl->params_key : 0;
}

const GPRModelReport &GPRPot::report() const noexcept {
  static const GPRModelReport none;
  return m_impl != nullptr ? m_impl->report : none;
}

const std::vector<int> &GPRPot::atomicNumbers() const noexcept {
  static const std::vector<int> none;
  return m_impl != nullptr ? m_impl->atomic_numbers : none;
}

const std::string &GPRPot::libraryPath() const noexcept {
  static const std::string none;
  return m_impl != nullptr ? m_impl->api->path : none;
}

const std::string &GPRPot::libraryVersion() const noexcept {
  static const std::string none;
  return m_impl != nullptr ? m_impl->api->library_version : none;
}

} // namespace rgpot
