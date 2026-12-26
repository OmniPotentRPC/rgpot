#pragma once
// MIT License
// Copyright 2023--present rgpot developers
//
// What a GPRPot model is conditioned on, from rows in memory, from a training
// archive, or from the trained state gpridge writes. Not installed.

#include "rgpot/GPRPot/GPRPot.hpp"

#include <array>
#include <cmath>
#include <string>
#include <vector>

namespace rgpot {
namespace gpr_detail {

/// Angstrom, between two points of three coordinates.
inline double distance(const double *a, const double *b) {
  return std::hypot(a[0] - b[0], a[1] - b[1], a[2] - b[2]);
}

/// Whether @p a and @p b are one place. A coordinate written with six
/// decimals moves by at most half of the bound.
inline bool samePlace(const double *a, const double *b) {
  constexpr double kBound = 1e-6;
  return std::abs(a[0] - b[0]) <= kBound && std::abs(a[1] - b[1]) <= kBound &&
         std::abs(a[2] - b[2]) <= kBound;
}

/// A frozen atom whose place the model knows.
struct FrozenSite {
  int atomic_number = 0;
  int type = 0; ///< In the numbering of ModelData::types.
  std::array<double, 3> position{};
  bool active = true; ///< Part of the covariance.
};

/// The atoms of a call and the rows over those that move.
struct ModelData {
  std::vector<int> atomic_numbers; ///< N.
  std::vector<int> types;          ///< N.
  std::vector<int> is_frozen;      ///< N.
  std::vector<FrozenSite> sites;
  std::vector<double> positions; ///< n x 3M over the moving atoms, Angstrom.
  std::vector<double> energies;  ///< n, eV.
  std::vector<double> gradients; ///< n x 3M, eV/Angstrom.
};

/// The hyperparameters of a trained state.
struct FittedKernel {
  int types = 0;               ///< T, of the file.
  std::vector<int> pair_types; ///< T x T; -1 for a pair the kernel lacks.
  std::vector<double> length_scales; ///< One per pair type, or one for all.
  double signal_variance = 0.0; ///< Of the energies scaled by output_scale.
  double noise_variance = 0.0;  ///< eV^2.
  double output_mean = 0.0;     ///< eV.
  double output_scale = 0.0;    ///< eV.
  GPRPriorMean prior_mean = GPRPriorMean::Constant;
};

struct TrainedState {
  ModelData data;
  FittedKernel kernel;
};

/// What keeps @p training from describing a model; empty when nothing does.
[[nodiscard]] std::string trainingSetProblem(const GPRTrainingSet &training);

/// @p training over its moving atoms. A frozen atom is active when
/// @p activation_radius is zero or a moving atom comes closer than that in
/// some row. @p training has no problem.
[[nodiscard]] ModelData modelData(const GPRTrainingSet &training,
                                  double activation_radius);

/// The rows of a NumPy archive. Throws GPRError with GPRErrorCode::ModelFile.
[[nodiscard]] GPRTrainingSet loadTrainingArchive(const std::string &path);

/// The rows and hyperparameters of a gp-state.npz file. Throws GPRError with
/// GPRErrorCode::ModelFile, also for a model that gpridge's C interface
/// cannot rebuild.
[[nodiscard]] TrainedState loadTrainedState(const std::string &path);

} // namespace gpr_detail
} // namespace rgpot
