// MIT License
// Copyright 2023--present rgpot developers
//
// GPRPot against gpridge itself: the same model driven through the C
// interface by hand, derivatives against differences, the training rows, and
// the trained states that gpridge wrote.
//
// GPRIDGE_LIBRARY names libgpridge, and a library it names has to open. When
// it is unset the default name is tried, and the cases that call gpridge are
// skipped when there is no such library.

#include <algorithm>
#include <cmath>
#include <functional>
#include <future>
#include <memory>
#include <string>
#include <utility>
#include <vector>

#include <catch2/catch_all.hpp>
#include <gpridge_c.h>

#include "gpr_posterior.hpp"
#include "gpr_test_support.hpp"
#include "rgpot/GPRPot/detail/GpridgeApi.hpp"
#include "rgpot/abi/DynLib.hpp"

using rgpot::GPRConfig;
using rgpot::GPRErrorCode;
using rgpot::GPRFitObjective;
using rgpot::GPRPosteriorSolver;
using rgpot::GPRPot;
using rgpot::GPRPriorMean;
using rgpot::GPRProcess;
using rgpot::GPRTrainingSet;
using namespace rgpot::testgpr;

namespace {

#define GPR_TEST_FUNCTIONS(apply)                                              \
  apply(abi_version)                                                           \
  apply(last_error)                                                            \
  apply(status_name)                                                           \
  apply(atoms_create)                                                          \
  apply(atoms_destroy)                                                         \
  apply(model_config_defaults)                                                 \
  apply(model_create)                                                          \
  apply(model_destroy)                                                         \
  apply(model_init)                                                            \
  apply(model_set_rff_features)                                                \
  apply(model_set_rigid_null_deflation)                                        \
  apply(model_train_checked)                                                   \
  apply(model_train_marginal_likelihood_checked)                               \
  apply(model_fit_iterations)                                                  \
  apply(model_fit_stop_reason)                                                 \
  apply(model_predict_full_checked)                                            \
  apply(model_predict_hessian_checked)                                         \
  apply(model_predict_hessian_action_checked)                                  \
  apply(model_prediction_supported_checked)                                    \
  apply(model_n_lengthscales)                                                  \
  apply(model_get_lengthscales)                                                \
  apply(model_get_magn_sigma2)                                                 \
  apply(model_get_sigma2)

/// gpridge as a caller without rgpot opens it.
struct Library {
#define GPR_TEST_MEMBER(name) decltype(&::gpr_##name) name = nullptr;
  GPR_TEST_FUNCTIONS(GPR_TEST_MEMBER)
#undef GPR_TEST_MEMBER

  void require(int status, const char *call) const {
    INFO(call << ": " << status_name(status) << ": " << last_error());
    REQUIRE(status == GPR_SUCCESS);
  }
};

std::unique_ptr<const Library> openLibrary(const std::string &path) {
  auto out = std::make_unique<Library>();
  rgpot::DynLib handle;
  handle.open(path, false);
#define GPR_TEST_RESOLVE(name)                                                 \
  out->name = handle.sym<decltype(out->name)>("gpr_" #name);
  GPR_TEST_FUNCTIONS(GPR_TEST_RESOLVE)
#undef GPR_TEST_RESOLVE
  handle.release();
  return out;
}

const Library &library() {
  static const std::unique_ptr<const Library> opened =
      openLibrary(gpridgeLibrary());
  return *opened;
}

/// The entries of @p full that belong to atoms which move.
std::vector<double> overMoving(const std::vector<double> &full,
                               const std::vector<int> &frozen) {
  std::vector<double> out;
  for (std::size_t k = 0; k < full.size(); ++k) {
    if (frozen.empty() || frozen[(k / 3) % kNumbers.size()] == 0) {
      out.push_back(full[k]);
    }
  }
  return out;
}

struct Settings {
  gpr_model_type_t process = GPR_MODEL_GP;
  gpr_model_config_t config{};
  bool marginal_likelihood = false;
  int features = 0;
  double features_fraction = 0.0;
  bool deflation = false;
  std::vector<int> types = {2, 0, 0, 1, 2}; ///< By atomic number.

  Settings() {
    // The defaults that gpridge_c.h documents.
    config.sigma2 = 1e-4;
    config.jitter_sigma2 = 1e-4;
    config.prior_nu = 20.0;
    config.prior_s2 = 1.0;
    config.optim_alg = GPR_OPT_SCG;
    config.max_iter = 400;
    config.tol_func = 1e-3;
    config.tol_sol = 1e-3;
    config.tp_hyperprior_a = 1e-20;
    config.tp_hyperprior_b = 1e-20;
    config.use_hssvd_backend = GPR_HSSVD_BACKEND_HSSVD;
  }
};

/// A model that a caller of gpridge sets up without rgpot: the atoms in the
/// order of the rows, every one at its place in kBase.
class Direct {
public:
  struct Point {
    double energy = 0.0;
    double variance = 0.0;
    std::vector<double> gradient;
  };

  Direct(const Settings &settings, const GPRTrainingSet &set, double size)
      : m_gpr(library()) {
    std::vector<int> frozen = set.is_frozen;
    frozen.resize(kNumbers.size(), 0);
    m_width = 3 * static_cast<int>(
                      std::count(frozen.begin(), frozen.end(), 0));
    const auto places = times(kBase, size);
    rgpot::gpr_detail::Grown<gpr_atoms_config_t> atoms;
    atoms.value.n_atoms_total = static_cast<int>(kNumbers.size());
    atoms.value.is_frozen = frozen.data();
    atoms.value.atom_types = settings.types.data();
    atoms.value.atomic_nrs = kNumbers.data();
    atoms.value.positions = places.data();
    m_atoms = {m_gpr.atoms_create(&atoms.value), m_gpr.atoms_destroy};
    m_model = {m_gpr.model_create(settings.process), m_gpr.model_destroy};
    REQUIRE(m_atoms != nullptr);
    REQUIRE(m_model != nullptr);
    rgpot::gpr_detail::Grown<gpr_model_config_t> config;
    config.value = settings.config;
    m_gpr.require(
        m_gpr.model_init(m_model.get(), &config.value, m_atoms.get()),
        "gpr_model_init");
    if (settings.features != 0) {
      m_gpr.require(m_gpr.model_set_rff_features(m_model.get(),
                                                 settings.features,
                                                 settings.features_fraction),
                    "gpr_model_set_rff_features");
    }
    if (settings.deflation) {
      m_gpr.require(m_gpr.model_set_rigid_null_deflation(m_model.get(), 1),
                    "gpr_model_set_rigid_null_deflation");
    }
    const auto R = overMoving(set.positions, set.is_frozen);
    const auto G = overMoving(set.gradients, set.is_frozen);
    const auto &E = set.energies;
    const int rows = static_cast<int>(E.size());
    if (settings.marginal_likelihood) {
      rgpot::gpr_detail::Grown<gpr_marginal_likelihood_report_t> report;
      std::vector<double> lengths(static_cast<std::size_t>(
          m_gpr.model_n_lengthscales(m_model.get())));
      m_gpr.require(m_gpr.model_train_marginal_likelihood_checked(
                        m_model.get(), R.data(), R.size(), E.data(), E.size(),
                        G.data(), G.size(), rows, m_width, &report.value,
                        lengths.data(), lengths.size()),
                    "gpr_model_train_marginal_likelihood_checked");
    } else {
      m_gpr.require(m_gpr.model_train_checked(m_model.get(), R.data(), R.size(),
                                              E.data(), E.size(), G.data(),
                                              G.size(), rows, m_width),
                    "gpr_model_train_checked");
    }
  }

  /// The prediction at @p x, which holds the moving coordinates alone.
  [[nodiscard]] Point at(const std::vector<double> &x) const {
    Point out;
    out.gradient.resize(x.size());
    std::vector<double> gradient_variance(x.size());
    m_gpr.require(m_gpr.model_predict_full_checked(
                      m_model.get(), x.data(), x.size(), &out.energy,
                      out.gradient.data(), x.size(), &out.variance,
                      gradient_variance.data(), x.size(), m_width),
                  "gpr_model_predict_full_checked");
    return out;
  }
  [[nodiscard]] std::vector<double>
  hessian(const std::vector<double> &x) const {
    std::vector<double> out(x.size() * x.size());
    m_gpr.require(
        m_gpr.model_predict_hessian_checked(m_model.get(), x.data(), x.size(),
                                            out.data(), out.size(), m_width),
        "gpr_model_predict_hessian_checked");
    return out;
  }
  [[nodiscard]] std::vector<double>
  product(const std::vector<double> &x, const std::vector<double> &v) const {
    std::vector<double> out(x.size());
    m_gpr.require(m_gpr.model_predict_hessian_action_checked(
                      m_model.get(), x.data(), x.size(), v.data(), v.size(),
                      out.data(), out.size(), m_width),
                  "gpr_model_predict_hessian_action_checked");
    return out;
  }
  [[nodiscard]] bool supported(const std::vector<double> &x) const {
    int out = -1;
    m_gpr.require(m_gpr.model_prediction_supported_checked(
                      m_model.get(), x.data(), x.size(), m_width, &out),
                  "gpr_model_prediction_supported_checked");
    return out == 1;
  }
  /// The length scales, the signal variance and the noise variance.
  [[nodiscard]] std::vector<double> hyperparameters() const {
    const auto count = static_cast<std::size_t>(
        m_gpr.model_n_lengthscales(m_model.get()));
    std::vector<double> out(count + 2);
    m_gpr.require(m_gpr.model_get_lengthscales(m_model.get(), out.data()),
                  "gpr_model_get_lengthscales");
    m_gpr.require(
        m_gpr.model_get_magn_sigma2(m_model.get(), out.data() + count),
        "gpr_model_get_magn_sigma2");
    m_gpr.require(
        m_gpr.model_get_sigma2(m_model.get(), out.data() + count + 1),
        "gpr_model_get_sigma2");
    return out;
  }
  [[nodiscard]] int iterations() const {
    return m_gpr.model_fit_iterations(m_model.get());
  }
  [[nodiscard]] std::string stopReason() const {
    return m_gpr.model_fit_stop_reason(m_model.get());
  }

private:
  const Library &m_gpr;
  std::unique_ptr<gpr_atoms_s, void (*)(gpr_atoms_t)> m_atoms{nullptr, nullptr};
  std::unique_ptr<gpr_model_s, void (*)(gpr_model_t)> m_model{nullptr, nullptr};
  int m_width = 0;
};

/// The largest entry of |a - b|.
double apart(const std::vector<double> &a, const std::vector<double> &b) {
  REQUIRE(a.size() == b.size());
  double out = 0.0;
  for (std::size_t k = 0; k < a.size(); ++k) {
    // The negated comparison keeps a NaN.
    const double gap = std::abs(a[k] - b[k]);
    out = !(gap <= out) ? gap : out;
  }
  return out;
}

double largest(const std::vector<double> &a) {
  return apart(a, std::vector<double>(a.size(), 0.0));
}

/// Checks @p got against @p want to 1e-12 of the largest entry of @p want.
void same(const char *what, const std::vector<double> &got,
          const std::vector<double> &want) {
  const double gap = apart(got, want) / largest(want);
  INFO(what << " differs by " << gap << " of its largest entry");
  CHECK(gap <= 1e-12);
}

std::vector<double> minus(std::vector<double> a) {
  return times(std::move(a), -1.0);
}

rgpot::ForceInput input(const std::vector<double> &x) {
  return {kNumbers.size(), x.data(), kNumbers.data(), kNoCell.data()};
}

std::vector<double> hessian(const GPRPot &pot, const std::vector<double> &x) {
  std::vector<double> out(x.size() * x.size(), std::nan(""));
  pot.hessianImpl(input(x), out.data());
  return out;
}

std::vector<double> product(const GPRPot &pot, const std::vector<double> &x,
                            const std::vector<double> &v) {
  std::vector<double> out(x.size(), std::nan(""));
  pot.hessianVectorImpl(input(x), v.data(), out.data());
  return out;
}

/// A direction that moves no frozen atom.
std::vector<double> direction(const std::vector<int> &frozen) {
  std::mt19937 random(23);
  std::vector<double> out = displaced(random, 1.0, frozen);
  for (std::size_t k = 0; k < out.size(); ++k) {
    out[k] -= kBase[k];
  }
  return out;
}

/// One option of a fit as GPRPot takes it and as gpridge does.
struct Option {
  std::string name;
  std::function<void(GPRConfig &)> here;
  std::function<void(Settings &)> there;
  std::size_t rows = 10;
  std::vector<int> frozen{};
  double size = 1.0;
  /// Whether another prediction than under the defaults shows it was taken.
  bool shows = true;
};

const std::vector<int> kSlab = {0, 1, 1, 0, 1};
// The ZBL mean ends at 0.75 of the sum of the covalent radii.
constexpr double kPressed = 0.7;

std::vector<Option> options() {
  const auto none = [](GPRConfig &) {};
  const auto nothing = [](Settings &) {};
  return {
      {"the defaults", none, nothing, 10, {}, 1.0, false},
      {"noise and jitter",
       [](GPRConfig &c) {
         c.likelihood_noise_variance = 1e-6;
         c.jitter_variance = 0.0;
       },
       [](Settings &s) {
         s.config.sigma2 = 1e-6;
         s.config.jitter_sigma2 = 0.0;
       }},
      {"marginal likelihood",
       [](GPRConfig &c) {
         c.fit_objective = GPRFitObjective::MarginalLikelihood;
       },
       [](Settings &s) { s.marginal_likelihood = true; }},
      {"Student-t process",
       [](GPRConfig &c) {
         c.process = GPRProcess::StudentT;
         c.student_t_shape = 3.0;
         c.student_t_scale = 2.0;
       },
       [](Settings &s) {
         s.process = GPR_MODEL_TP;
         s.config.tp_hyperprior_a = 3.0;
         s.config.tp_hyperprior_b = 2.0;
       }},
      {"Student-t process on the HS-SVD basis",
       [](GPRConfig &c) {
         c.process = GPRProcess::StudentT;
         c.posterior_solver = GPRPosteriorSolver::HsSvd;
       },
       [](Settings &s) { s.process = GPR_MODEL_TP; }},
      {"ZBL prior mean",
       [](GPRConfig &c) { c.prior_mean = GPRPriorMean::ZBL; },
       [](Settings &s) { s.config.use_zbl_prior_mean = 1; },
       10,
       {},
       kPressed},
      {"Morse prior mean",
       [](GPRConfig &c) { c.prior_mean = GPRPriorMean::Morse; },
       [](Settings &s) { s.config.use_ff_prior_mean = 1; }},
      {"Morse prior mean with frozen atoms",
       [](GPRConfig &c) { c.prior_mean = GPRPriorMean::Morse; },
       [](Settings &s) { s.config.use_ff_prior_mean = 1; },
       10,
       kSlab},
      {"Cholesky factor",
       [](GPRConfig &c) { c.posterior_solver = GPRPosteriorSolver::Cholesky; },
       [](Settings &s) {
         s.config.use_hssvd_backend = GPR_HSSVD_BACKEND_CHOLESKY;
       },
       10,
       {},
       1.0,
       false},
      {"HS-SVD basis",
       [](GPRConfig &c) { c.posterior_solver = GPRPosteriorSolver::HsSvd; },
       nothing,
       10,
       {},
       1.0,
       false},
      {"random features",
       [](GPRConfig &c) { c.rff_features = 200; },
       [](Settings &s) { s.features = 200; },
       40},
      {"selected random features",
       [](GPRConfig &c) {
         c.rff_features = -1;
         c.rff_force_tolerance_fraction = 0.5;
       },
       [](Settings &s) {
         s.features = -1;
         s.features_fraction = 0.5;
       },
       60},
      {"deflated rigid motions",
       [](GPRConfig &c) { c.use_rigid_null_deflation = true; },
       [](Settings &s) { s.deflation = true; }},
      {"frozen atoms", none, nothing, 10, kSlab, 1.0, false},
      {"a short fit", [](GPRConfig &c) { c.max_iterations = 5; },
       [](Settings &s) { s.config.max_iter = 5; }},
      {"tighter tolerances",
       [](GPRConfig &c) {
         c.function_tolerance = 1e-9;
         c.solution_tolerance = 1e-9;
       },
       [](Settings &s) {
         s.config.tol_func = 1e-9;
         s.config.tol_sol = 1e-9;
       }},
  };
}

} // namespace

TEST_CASE("a configuration starts from the defaults of gpridge", "[gpridge]") {
  const Library &gpr = library();
  int major = 0, minor = 0;
  gpr.abi_version(&major, &minor);
  if (minor != GPR_C_ABI_MINOR) {
    // The struct comes back by value, so its size is part of the call.
    SKIP("the library has C ABI " << major << "." << minor
                                  << ", and the header here has "
                                  << GPR_C_ABI_MAJOR << "."
                                  << GPR_C_ABI_MINOR);
  }
  const gpr_model_config_t theirs = gpr.model_config_defaults();
  const GPRConfig ours;
  CHECK(ours.likelihood_noise_variance == theirs.sigma2);
  CHECK(ours.jitter_variance == theirs.jitter_sigma2);
  CHECK(static_cast<int>(ours.max_iterations) == theirs.max_iter);
  CHECK(ours.function_tolerance == theirs.tol_func);
  CHECK(ours.solution_tolerance == theirs.tol_sol);
  CHECK(ours.student_t_shape == theirs.tp_hyperprior_a);
  CHECK(ours.student_t_scale == theirs.tp_hyperprior_b);
  CHECK(theirs.use_zbl_prior_mean == 0);
  CHECK(theirs.use_ff_prior_mean == 0);
  CHECK(theirs.optim_alg == GPR_OPT_SCG);
}

TEST_CASE("a model answers as gpridge called by hand", "[gpridge]") {
  library();
  for (const Option &option : options()) {
    DYNAMIC_SECTION(option.name) {
      const auto set = rows(option.rows, option.frozen, option.size);
      GPRConfig config;
      option.here(config);
      const GPRPot pot(config, set);
      Settings settings;
      option.there(settings);
      const Direct direct(settings, set, option.size);

      const auto &report = pot.report();
      auto hyperparameters = report.length_scales;
      hyperparameters.push_back(report.signal_variance);
      hyperparameters.push_back(report.noise_variance);
      same("the hyperparameters", hyperparameters, direct.hyperparameters());
      CHECK(report.fit_iterations == direct.iterations());
      CHECK(report.fit_stop_reason == direct.stopReason());
      CHECK(report.observations == option.rows);

      const GPRPot plain(GPRConfig{}, set);
      const auto geometries = queries(3, option.frozen, option.size);
      const auto answers = askAll(pot, kNumbers, geometries);
      const auto v = direction(option.frozen);
      double shown = 0.0;
      for (std::size_t q = 0; q < geometries.size(); ++q) {
        INFO("geometry " << q);
        const auto &x = geometries[q];
        const auto moved = overMoving(x, option.frozen);
        const auto want = direct.at(moved);
        const auto &got = answers[q];
        same("the energy", {got.energy}, {want.energy});
        same("the variance", {got.variance}, {want.variance});
        CHECK(want.variance > 0.0);
        same("the forces", overMoving(got.forces, option.frozen),
             minus(want.gradient));
        same("the Hessian-vector product",
             overMoving(product(pot, x, v), option.frozen),
             direct.product(moved, overMoving(v, option.frozen)));
        CHECK(direct.supported(moved));

        // The frozen atoms take rows and columns of zeros.
        const auto full = hessian(pot, x);
        std::vector<double> block;
        double elsewhere = 0.0;
        for (std::size_t k = 0; k < full.size(); ++k) {
          const std::size_t row = k / x.size() / 3, column = k % x.size() / 3;
          if (option.frozen.empty() ||
              (option.frozen[row] == 0 && option.frozen[column] == 0)) {
            block.push_back(full[k]);
          } else {
            elsewhere += std::abs(full[k]);
          }
        }
        same("the Hessian", block, direct.hessian(moved));
        CHECK(elsewhere == 0.0);

        const auto other = ask(plain, kNumbers, x);
        shown = std::max(shown, apart(other.forces, got.forces) /
                                    largest(other.forces));
      }
      INFO("the forces differ by " << shown
                                   << " from those under the defaults");
      if (option.shows) {
        CHECK(shown > 1e-11);
      } else {
        CHECK(shown < 1e-9);
      }
    }
  }
}

TEST_CASE("atom types share length scales as in gpridge", "[gpridge]") {
  library();
  auto set = rows(10);
  set.atom_types = {6, 1, 1, 6, 6}; // C with O
  Settings settings;
  settings.types = {1, 0, 0, 1, 1};
  const GPRPot pot(GPRConfig{}, set);
  const Direct direct(settings, set, 1.0);
  CHECK(pot.report().length_scales.size() == 3);
  const auto x = queries(1).front();
  const auto got = ask(pot, kNumbers, x);
  const auto want = direct.at(x);
  same("the energy", {got.energy}, {want.energy});
  same("the forces", got.forces, minus(want.gradient));
}

TEST_CASE("forces and Hessians are derivatives", "[gpridge]") {
  library();
  for (const char *name :
       {"the defaults", "Student-t process", "ZBL prior mean",
        "Morse prior mean", "random features", "deflated rigid motions",
        "frozen atoms"}) {
    DYNAMIC_SECTION(name) {
      const auto all = options();
      const Option &option =
          *std::find_if(all.begin(), all.end(), [&](const Option &each) {
            return each.name == name;
          });
      GPRConfig config;
      option.here(config);
      const GPRPot pot(config, rows(option.rows, option.frozen, option.size));
      const auto x = queries(1, option.frozen, option.size).front();
      const auto v = direction(option.frozen);

      // A central difference with step h is off by c h^2 + d h^4 + ... .
      const auto central = [&](double h) {
        std::vector<std::vector<double>> around;
        for (std::size_t k = 0; k < x.size(); ++k) {
          for (const double side : {h, -h}) {
            if (option.frozen.empty() || option.frozen[k / 3] == 0) {
              around.push_back(x);
              around.back()[k] += side;
            }
          }
        }
        const auto answers = askAll(pot, kNumbers, around);
        std::vector<double> out;
        for (std::size_t k = 0; k < answers.size(); k += 2) {
          out.push_back((answers[k].energy - answers[k + 1].energy) /
                        (2.0 * h));
        }
        return out;
      };
      const auto along = [&](double h) {
        auto ahead = x, behind = x;
        for (std::size_t k = 0; k < x.size(); ++k) {
          ahead[k] += h * v[k];
          behind[k] -= h * v[k];
        }
        const auto answers = askAll(pot, kNumbers, {ahead, behind});
        auto out = overMoving(answers[1].forces, option.frozen);
        const auto forward = overMoving(answers[0].forces, option.frozen);
        for (std::size_t k = 0; k < out.size(); ++k) {
          out[k] = (out[k] - forward[k]) / (2.0 * h);
        }
        return out;
      };
      const auto converges =
          [&](const std::string &what,
              const std::function<std::vector<double>(double)> &difference,
              const std::vector<double> &exact) {
            const double h = 8e-3;
            const auto coarse = difference(h), middle = difference(h / 2),
                       fine = difference(h / 4);
            const double order =
                std::log2(apart(coarse, middle) / apart(middle, fine));
            INFO(what << ": order " << order << ", errors "
                      << apart(coarse, exact) << " " << apart(middle, exact)
                      << " " << apart(fine, exact));
            CHECK(std::abs(order - 2.0) < 0.02);
            // Two steps cancel c, and what is left is d h^4. Its fifteenth
            // of the change from one such value to the next is allowed
            // twice, for the terms behind d.
            std::vector<double> rough = middle, best = fine;
            for (std::size_t k = 0; k < fine.size(); ++k) {
              rough[k] += (middle[k] - coarse[k]) / 3.0;
              best[k] += (fine[k] - middle[k]) / 3.0;
            }
            INFO("extrapolated: " << apart(best, exact) << " against "
                                  << apart(best, rough) << " between steps");
            CHECK(apart(best, exact) < apart(best, rough) * 2.0 / 15.0);
          };
      converges("the forces", central,
                minus(overMoving(ask(pot, kNumbers, x).forces, option.frozen)));
      converges("the Hessian-vector product", along,
                overMoving(product(pot, x, v), option.frozen));

      const auto matrix = hessian(pot, x);
      const std::size_t n = x.size();
      std::vector<double> applied(n, 0.0), turned(n * n);
      for (std::size_t row = 0; row < n; ++row) {
        for (std::size_t column = 0; column < n; ++column) {
          applied[row] += matrix[row * n + column] * v[column];
          turned[column * n + row] = matrix[row * n + column];
        }
      }
      same("the product with the Hessian", applied, product(pot, x, v));
      CHECK(turned == matrix);
    }
  }
}

TEST_CASE("a model passes through its rows within the noise", "[gpridge]") {
  library();
  // With C the covariance of the n training values y, noise s^2 included,
  // the model misses them by s^2 C^-1 y. Where the marginal likelihood does
  // not grow with s^2, y' C^-2 y <= tr C^-1 <= n / s^2, so the mean square
  // of the misses is at most s^2. The rows carry no noise, so the likelihood
  // falls with every s^2 assumed here. The jitter is a fraction of the
  // variance of the energies and counts as noise.
  const auto set = rows(10);
  double mean = 0.0, spread = 0.0;
  for (const double energy : set.energies) {
    mean += energy / 10.0;
  }
  for (const double energy : set.energies) {
    spread += (energy - mean) * (energy - mean) / 9.0;
  }
  double last = 1.0;
  const std::vector<std::pair<double, double>> assumed = {
      {1e-4, 1e-4}, {1e-4, 0.0}, {1e-6, 0.0}, {1e-8, 0.0}};
  for (const auto &[noise, jitter] : assumed) {
    GPRConfig config;
    config.likelihood_noise_variance = noise;
    config.jitter_variance = jitter;
    const GPRPot pot(config, set);
    std::vector<std::vector<double>> geometries;
    for (std::size_t r = 0; r < 10; ++r) {
      const auto begin = set.positions.begin() + static_cast<long>(15 * r);
      geometries.emplace_back(begin, begin + 15);
    }
    const auto answers = askAll(pot, kNumbers, geometries);
    double square = 0.0;
    for (std::size_t r = 0; r < 10; ++r) {
      square += std::pow(answers[r].energy - set.energies[r], 2);
      for (std::size_t k = 0; k < 15; ++k) {
        square +=
            std::pow(answers[r].forces[k] + set.gradients[15 * r + k], 2);
      }
      // The noise of an observation is part of its variance.
      CHECK(answers[r].variance >= noise);
      CHECK(answers[r].variance <= 2.0 * (noise + jitter * spread));
    }
    const double miss = std::sqrt(square / 160.0);
    INFO("noise " << noise << " jitter " << jitter << ": rms miss " << miss);
    CHECK(miss <= std::sqrt(noise + jitter * spread));
    CHECK(miss < last);
    last = miss;
  }
}

TEST_CASE("a trained state holds the documented posterior", "[formula]") {
  for (const StoredState &state : storedStates()) {
    DYNAMIC_SECTION(state.name) {
      const Posterior model(state, 1e-4), bare(state, 0.0);
      for (const auto &[x, energy, gradient] : predictionsOf(state.name)) {
        const auto moved = overMoving(x, state.frozen());
        const auto point = model.at(moved);
        INFO("energy off by " << std::abs(point.energy - energy) << " of "
                              << point.energy_error << ", gradient by "
                              << apart(point.gradient, gradient) << " of "
                              << point.gradient_error);
        CHECK(std::abs(point.energy - energy) <= point.energy_error);
        CHECK(apart(point.gradient, gradient) <= point.gradient_error);
        // The bounds are narrow enough to see a jitter of 1e-4.
        CHECK(apart(bare.at(moved).gradient, gradient) >
              10.0 * point.gradient_error);
      }
    }
  }
}

TEST_CASE("a trained state of gpridge is restored", "[gpridge]") {
  library();
  const Scratch scratch;
  for (const StoredState &state : storedStates()) {
    for (const auto solver :
         {GPRPosteriorSolver::LibraryDefault, GPRPosteriorSolver::Cholesky}) {
      DYNAMIC_SECTION(state.name << " with solver "
                                 << static_cast<int>(solver)) {
        GPRConfig config;
        config.model_path = scratch.state(state.name);
        config.posterior_solver = solver;
        const GPRPot pot(config);
        // Another factorization rounds otherwise, within the bounds of the
        // posterior that both solve for.
        const Posterior model(state, config.jitter_variance);
        for (const auto &[x, energy, gradient] : predictionsOf(state.name)) {
          const auto bound = model.at(overMoving(x, state.frozen()));
          const auto answer = ask(pot, kNumbers, x);
          const auto forces = overMoving(answer.forces, state.frozen());
          INFO("energy off by " << std::abs(answer.energy - energy) << " of "
                                << bound.energy_error << ", forces by "
                                << apart(forces, minus(gradient)) << " of "
                                << bound.gradient_error);
          CHECK(std::abs(answer.energy - energy) <= bound.energy_error);
          CHECK(apart(forces, minus(gradient)) <= bound.gradient_error);
        }
      }
    }
  }
}

TEST_CASE("gpridge decides how far a model reaches", "[gpridge]") {
  library();
  const auto set = rows(10);
  const Direct direct(Settings{}, set, 1.0);
  const auto near = times(kBase, 1.5), far = times(kBase, 4.0);
  REQUIRE(direct.supported(near));
  REQUIRE_FALSE(direct.supported(far));
  GPRConfig config;
  const GPRPot careful(config, set);
  CHECK(std::isfinite(ask(careful, kNumbers, near).energy));
  refused([&] { ask(careful, kNumbers, far); }, GPRErrorCode::OutsideSupport,
          "no training row is close to the geometry");
  config.answer_outside_support = true;
  const GPRPot bold(config, set);
  const auto answer = ask(bold, kNumbers, far);
  same("the energy", {answer.energy}, {direct.at(far).energy});
  same("the variance", {answer.variance}, {direct.at(far).variance});

  // Two atoms in one place have no inverse distance.
  auto merged = kBase;
  std::copy_n(merged.begin() + 3, 3, merged.begin() + 6);
  const auto error =
      refused([&] { ask(bold, kNumbers, merged); },
              GPRErrorCode::EvaluationFailed, "the prediction failed: ");
  CHECK(error.status() == GPR_ERR_INTERNAL);
}

TEST_CASE("two models do not touch each other", "[gpridge]") {
  library();
  struct Model {
    GPRConfig config;
    GPRTrainingSet set;
    std::vector<std::vector<double>> geometries;
    std::vector<Answer> alone;

    void unchanged(const std::vector<Answer> &answers) const {
      REQUIRE(answers.size() == alone.size());
      for (std::size_t q = 0; q < answers.size(); ++q) {
        INFO("geometry " << q);
        same("the energy", {answers[q].energy}, {alone[q].energy});
        same("the variance", {answers[q].variance}, {alone[q].variance});
        same("the forces", answers[q].forces, alone[q].forces);
      }
    }
  };
  std::vector<Model> models(2);
  models[0].set = rows(6);
  models[0].geometries = queries(8);
  models[1].config.prior_mean = GPRPriorMean::Morse;
  models[1].set = rows(9, kSlab);
  models[1].geometries = queries(8, kSlab);
  for (Model &model : models) {
    const GPRPot pot(model.config, model.set);
    model.alone = askAll(pot, kNumbers, model.geometries);
  }

  SECTION("in turn on one thread") {
    const GPRPot first(models[0].config, models[0].set);
    const GPRPot second(models[1].config, models[1].set);
    std::vector<Answer> answers[2];
    for (std::size_t q = 0; q < 8; ++q) {
      answers[0].push_back(ask(first, kNumbers, models[0].geometries[q]));
      answers[1].push_back(ask(second, kNumbers, models[1].geometries[q]));
    }
    models[0].unchanged(answers[0]);
    models[1].unchanged(answers[1]);
  }
  SECTION("fits included, on two threads at once") {
    std::vector<std::future<std::vector<Answer>>> answers;
    for (const Model &model : models) {
      answers.push_back(std::async(std::launch::async, [&model] {
        std::vector<Answer> out;
        for (const auto &x : model.geometries) {
          const GPRPot pot(model.config, model.set);
          out.push_back(ask(pot, kNumbers, x));
        }
        return out;
      }));
    }
    models[0].unchanged(answers[0].get());
    models[1].unchanged(answers[1].get());
  }
}
