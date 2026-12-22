#pragma once
// MIT License
// Copyright 2023--present rgpot developers
//
// libgpridge at run time: the functions of its C interface that rgpot calls,
// and the only place that opens the library and checks its ABI. The
// declarations are those of third_party/gpridge/gpridge_c.h. Not installed.

#include <gpridge_c.h>

#include <string>

namespace rgpot {
namespace gpr_detail {

/// The oldest C ABI that has every function below with the struct layouts of
/// the vendored header: gpridge 1.0.0.
inline constexpr int kAbiMajor = 1;
inline constexpr int kAbiMinor = 26;
static_assert(kAbiMajor == GPR_C_ABI_MAJOR && kAbiMinor <= GPR_C_ABI_MINOR);

// Every function rgpot calls, without its gpr_ prefix.
#define RGPOT_GPRIDGE_FUNCTIONS(apply)                                         \
  apply(abi_check)                                                             \
  apply(abi_version)                                                           \
  apply(version)                                                               \
  apply(last_error)                                                            \
  apply(status_name)                                                           \
  apply(atoms_create)                                                          \
  apply(atoms_destroy)                                                         \
  apply(atoms_n_pairtypes)                                                     \
  apply(model_create)                                                          \
  apply(model_destroy)                                                         \
  apply(model_init)                                                            \
  apply(model_train_checked)                                                   \
  apply(model_train_marginal_likelihood_checked)                               \
  apply(model_fit_iterations)                                                  \
  apply(model_fit_stop_reason)                                                 \
  apply(model_predict_batch_checked)                                           \
  apply(model_predict_hessian_checked)                                         \
  apply(model_predict_hessian_action_checked)                                  \
  apply(model_prediction_supported_checked)                                    \
  apply(model_prediction_factors)                                              \
  apply(model_n_lengthscales)                                                  \
  apply(model_get_lengthscales)                                                \
  apply(model_set_lengthscales)                                                \
  apply(model_get_magn_sigma2)                                                 \
  apply(model_set_magn_sigma2)                                                 \
  apply(model_get_sigma2)                                                      \
  apply(model_set_sigma2)                                                      \
  apply(model_set_rff_features)                                                \
  apply(model_get_rff_selection)                                               \
  apply(model_set_rigid_null_deflation)                                        \
  apply(model_get_alpha)

/// An open libgpridge that passed the ABI check.
struct GpridgeApi {
  std::string path;            ///< The candidate it was opened from.
  std::string library_version; ///< gpr_version().

#define RGPOT_GPRIDGE_MEMBER(name) decltype(&::gpr_##name) name = nullptr;
  RGPOT_GPRIDGE_FUNCTIONS(RGPOT_GPRIDGE_MEMBER)
#undef RGPOT_GPRIDGE_MEMBER

  /// The reason the last failed call left on this thread.
  [[nodiscard]] std::string reason() const;
  /// The name of @p status and that reason.
  [[nodiscard]] std::string failure(int status) const;
};

/// A gpridge struct with room behind it. gpridge appends fields to structs
/// that carry no size, and reads zero in such a field as unset, so a newer
/// library than the vendored header must find zeros there and may write
/// there.
template <class T> struct Grown {
  T value{};
  unsigned char reserve[256] = {};
};

/// The library named by @p library_path, else by GPRIDGE_LIBRARY, else by
/// the default names. The first candidate that opens decides. It stays
/// mapped until the process ends. Throws GPRError with
/// GPRErrorCode::LibraryNotFound or GPRErrorCode::AbiMismatch.
[[nodiscard]] const GpridgeApi &gpridge(const std::string &library_path);

} // namespace gpr_detail
} // namespace rgpot
