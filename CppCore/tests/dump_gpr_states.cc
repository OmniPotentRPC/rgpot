// MIT License
// Copyright 2023--present rgpot developers
//
// Writes the trained states under CppCore/tests/data/gpr: trains each model
// with gpridge, saves it with gpridge's own writer, reads the archive with
// NpzReader.hpp, and prints its arrays as text beside what the model that was
// saved predicts:
//
//   moving   every atom moves
//   morse    the same rows with the Morse prior mean
//   frozen   two frozen atoms in the covariance and one left out
//
// The predictions hold R (3 x 3N), E (3) and G over the moving atoms. gpridge
// does not install its writer, so this needs a build tree of gpridge 1.5.3:
// take the compile line of managers/io/GpState.cpp from its
// compile_commands.json, add -I CppCore of this source root behind it, link
// libgpridge, and run from this source root. The build does not run it.

#include "gpr/ml/GaussianProcessRegression.h"
#include "managers/io/GpState.h"
#include "structures/Structures.h"

#include <algorithm>
#include <filesystem>
#include <fstream>
#include <string>
#include <vector>

#include "gpr_rows.hpp"
#include "gpr_states.hpp"

namespace npz = rgpot::npz;
namespace testgpr = rgpot::testgpr;
using rgpot::testio::npy_payload;
using testgpr::Role;

namespace {

/// The atoms as gpridge's C interface sets them up from gpr_atoms_config_t,
/// with the types numbered in the order the elements appear.
gpr::AtomsConfiguration atomsOf(const std::vector<Role> &roles) {
  const std::vector<int> types = {0, 1, 1, 2, 0};
  constexpr int kTypes = 3;
  const int n = static_cast<int>(roles.size());
  gpr::AtomsConfiguration out;
  out.pairtype.resize(kTypes, kTypes);
  for (int a = 0; a < kTypes; ++a) {
    for (int b = a; b < kTypes; ++b) {
      out.pairtype(a, b) = out.pairtype(b, a) = out.n_pt++;
    }
  }
  const auto count = [&](Role role) {
    return static_cast<int>(std::count(roles.begin(), roles.end(), role));
  };
  out.positions.resize(1, 3 * n);
  out.is_frozen.resize(1, n);
  out.type.resize(1, n);
  out.atomicNrs.resize(1, n);
  out.id.resize(1, n);
  out.atoms_mov.type.resize(1, count(Role::Moving));
  out.atoms_mov.positions.resize(1, 3 * count(Role::Moving));
  if (count(Role::Frozen) > 0) {
    out.atoms_froz_active.resize(count(Role::Frozen));
  }
  if (count(Role::Left) > 0) {
    out.atoms_froz_inactive.resize(count(Role::Left));
  }
  int moving = 0, frozen = 0, left = 0;
  for (int i = 0; i < n; ++i) {
    const auto atom = static_cast<std::size_t>(i);
    const Role role = roles[atom];
    for (int axis = 0; axis < 3; ++axis) {
      out.positions(0, 3 * i + axis) =
          testgpr::kBase[3 * atom + static_cast<std::size_t>(axis)];
    }
    out.is_frozen(0, i) = role == Role::Moving ? MOVING_ATOM : FROZEN_ATOM;
    out.type(0, i) = types[atom];
    out.atomicNrs(0, i) = testgpr::kNumbers[atom];
    out.id(0, i) = i;
    auto &group = role == Role::Moving   ? out.atoms_mov
                  : role == Role::Frozen ? out.atoms_froz_active
                                         : out.atoms_froz_inactive;
    const int at = role == Role::Moving   ? moving++
                   : role == Role::Frozen ? frozen++
                                          : left++;
    group.type(0, at) = types[atom];
    gpr::coord::set(group.positions, 0, at, gpr::coord::at(out.positions, i));
  }
  return out;
}

gpr::InputParameters parameters() {
  gpr::InputParameters out;
  out.gp_sigma2.value = 1e-4;
  out.sigma2.value = 1e-4;
  out.jitter_sigma2.value = 1e-4;
  out.magnSigma2.value = 0.0;
  out.constSigma2.value = 0.0;
  out.prior_mu.value = 0.0;
  out.prior_nu.value = 20.0;
  out.prior_s2.value = 1.0;
  out.max_iter.value = 400;
  out.tolerance_func.value = 1e-3;
  out.tolerance_sol.value = 1e-3;
  out.report_level.value = 0;
  out.optimization_alg.value = "SCG_opt";
  return out;
}

void dump(const testgpr::StoredState &state) {
  const std::vector<int> frozen = state.frozen();
  std::vector<int> moving;
  for (std::size_t i = 0; i < frozen.size(); ++i) {
    for (int axis = 0; frozen[i] == 0 && axis < 3; ++axis) {
      moving.push_back(static_cast<int>(3 * i) + axis);
    }
  }
  const auto width = static_cast<int>(moving.size());
  const auto set = testgpr::rows(10, frozen);
  const int count = static_cast<int>(set.energies.size());
  gpr::Observation rows;
  rows.R.resize(count, width);
  rows.E.resize(count, 1);
  rows.G.resize(count, width);
  for (int r = 0; r < count; ++r) {
    const std::size_t start =
        static_cast<std::size_t>(r) * testgpr::kBase.size();
    rows.E(r, 0) = set.energies[static_cast<std::size_t>(r)];
    for (int k = 0; k < width; ++k) {
      const auto at = start + static_cast<std::size_t>(moving[k]);
      rows.R(r, k) = set.positions[at];
      rows.G(r, k) = set.gradients[at];
    }
  }

  auto atoms = atomsOf(state.roles);
  gpr::GaussianProcessRegression model;
  model.initialize(parameters(), atoms);
  model.setUseFFPriorMean(state.morse);
  model.setHssvdBackend(true);
  model.setHyperparameters(rows, atoms);
  model.optimize(rows);
  const std::string archive =
      (std::filesystem::temp_directory_path() / (state.name + "-gp-state.npz"))
          .string();
  gpr::io::saveTrainedGpState(archive, model, rows, atoms);
  auto arrays = npz::load_npz(archive, "dump_gpr_states", "trained state");
  std::filesystem::remove(archive);

  const auto queries = testgpr::queries(3, frozen);
  std::vector<double> places, energies, gradients;
  for (const auto &x : queries) {
    gpr::Observation query;
    query.R.resize(1, width);
    for (int k = 0; k < width; ++k) {
      query.R(0, k) = x[static_cast<std::size_t>(moving[k])];
    }
    model.calculatePotentialDispatched(query);
    places.insert(places.end(), x.begin(), x.end());
    energies.push_back(query.E(0, 0));
    for (int k = 0; k < width; ++k) {
      gradients.push_back(query.G(0, k));
    }
  }
  const auto predicted = [&](const char *name, const std::vector<double> &values,
                             const std::vector<std::size_t> &shape) {
    arrays[testgpr::kPredicted + name] =
        npz::parse_npy(npy_payload(values, shape), name);
  };
  predicted("R", places, {queries.size(), testgpr::kBase.size()});
  predicted("E", energies, {queries.size()});
  predicted("G", gradients, {queries.size(), moving.size()});

  std::ofstream out(testgpr::storedPath(state.name));
  out << "# A trained state of gpridge 1.5.3 and what it predicts, written by\n"
         "# CppCore/tests/dump_gpr_states.cc and read by gpr_states.hpp.\n";
  testgpr::writeArrays(out, arrays);
}

} // namespace

int main() {
  for (const auto &state : testgpr::storedStates()) {
    dump(state);
  }
  return 0;
}
