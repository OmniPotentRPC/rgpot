#pragma once
// MIT License
// Copyright 2023--present rgpot developers

/**
 * @file DofMap.hpp
 * @brief Degrees-of-freedom coordinate maps and Jacobian-transpose pullbacks.
 *
 * Potentials in rgpot take Cartesian site coordinates, atomic numbers and a
 * 3x3 cell, and return energy, Cartesian site forces (-dE/dr) and optional
 * Cauchy stress. Optimizers and structure searches frequently vary a different
 * set of coordinates:
 *
 * - FreeAtomsMap: identity map on Cartesian site coordinates.
 * - FrozenAtomsMap: per-atom, per-axis mask (matching readcon's fixed[3]),
 *   supporting both reduced free coordinates and full-size projected forces.
 * - RigidBodiesMap: rigid molecules placed from centres and SO(3) rotation
 *   vectors, returning net forces, spatial torques and exact dE/dtheta via
 *   the SO(3) left Jacobian, with optional free or frozen ungrouped atoms.
 * - VariableCellMap: fractional site coordinates and 3x3 cell matrix H,
 *   pulling back site forces and Cauchy stress into exact (dE/ds, dE/dH).
 *
 * Every map leaves PotentialBase, ForceInput, ForceOut and existing callers
 * that pass no map untouched.
 */

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "rgpot/ForceStructs.hpp"
#include "rgpot/Potential.hpp"
#include "rgpot/stress.hpp"
#include "rgpot/types/AtomMatrix.hpp"

namespace rgpot::dof {

/// Cartesian site geometry produced by a map's forward transform.
struct SiteGeometry {
  types::AtomMatrix positions;               ///< Cartesian positions (N x 3), Angstrom.
  std::array<std::array<double, 3>, 3> box{}; ///< Row-major 3x3 cell, Angstrom.
  bool has_box = false;                      ///< True when the map owns box.
};

/// Result of evaluating a potential through a degrees-of-freedom map.
struct DofEvaluation {
  double energy = 0.0;                        ///< Potential energy, eV.
  std::vector<double> gradient;               ///< Energy gradient dE/dq.
  double variance = 0.0;                      ///< Optional variance, eV^2.
  types::AtomMatrix site_positions;           ///< Evaluated sites (N x 3), Angstrom.
  types::AtomMatrix site_forces;              ///< Unconstrained forces (N x 3), eV/Angstrom.
  std::array<std::array<double, 3>, 3> box{}; ///< Evaluated 3x3 cell, Angstrom.
  bool has_stress = false;                    ///< True when Cauchy stress was produced.
  std::array<double, 9> stress{};             ///< Row-major Cauchy stress, eV/Angstrom^3.
};

/// Definition of one rigid body in its body-fixed reference frame.
struct RigidBody {
  std::vector<std::size_t> atom_indices;              ///< System atom indices belonging to this body.
  std::vector<std::array<double, 3>> local_positions; ///< Body-frame offsets d_a, Angstrom.

  /// Build a rigid body from Cartesian positions, placing the pivot at the
  /// mass-weighted centre of mass when @p masses is non-empty or the geometric
  /// centroid otherwise. Returns the body and its initial pivot centre.
  static std::pair<RigidBody, std::array<double, 3>>
  fromPositions(const std::vector<std::size_t> &indices,
                const types::AtomMatrix &positions,
                const std::vector<double> &masses = {}) {
    if (indices.empty()) {
      throw std::invalid_argument("RigidBody: atom_indices must not be empty");
    }
    if (positions.cols() != 3) {
      throw std::invalid_argument("RigidBody: positions must have 3 columns");
    }
    if (!masses.empty() && masses.size() != indices.size()) {
      throw std::invalid_argument(
          "RigidBody: masses length must match atom_indices length");
    }
    const std::size_t n_atoms = positions.rows();
    std::vector<std::uint8_t> seen(n_atoms, 0);
    std::array<double, 3> centre{0.0, 0.0, 0.0};
    double total_weight = 0.0;
    for (std::size_t k = 0; k < indices.size(); ++k) {
      const std::size_t idx = indices[k];
      if (idx >= n_atoms) {
        throw std::invalid_argument("RigidBody: atom index out of range");
      }
      if (seen[idx] != 0) {
        throw std::invalid_argument("RigidBody: duplicate atom index");
      }
      seen[idx] = 1;
      const double w = masses.empty() ? 1.0 : masses[k];
      if (!std::isfinite(w) || !(w > 0.0)) {
        throw std::invalid_argument(
            "RigidBody: masses must be finite and positive");
      }
      for (std::size_t d = 0; d < 3; ++d) {
        const double coord = positions(idx, d);
        if (!std::isfinite(coord)) {
          throw std::invalid_argument(
              "RigidBody: position coordinate is not finite");
        }
        centre[d] += w * coord;
      }
      total_weight += w;
    }
    for (double &c : centre) {
      c /= total_weight;
    }
    RigidBody body;
    body.atom_indices = indices;
    body.local_positions.resize(indices.size());
    for (std::size_t k = 0; k < indices.size(); ++k) {
      const std::size_t idx = indices[k];
      for (std::size_t d = 0; d < 3; ++d) {
        body.local_positions[k][d] = positions(idx, d) - centre[d];
      }
    }
    return {std::move(body), centre};
  }
};

/// Net spatial forces, spatial torques and rotation-vector gradients per body.
struct RigidBodyForces {
  std::vector<std::array<double, 3>> forces;           ///< Net force sum_a F_a, eV/Angstrom.
  std::vector<std::array<double, 3>> torques;          ///< Spatial torque sum_a (R d_a) x F_a, eV.
  std::vector<std::array<double, 3>> rotvec_gradients; ///< Exact dE/dtheta = -J_L(theta)^T tau, eV/rad.
  std::vector<double> free_gradients;                  ///< -F_k for free ungrouped coordinates, eV/Angstrom.
};

namespace detail {

inline void requireFiniteVec(const std::vector<double> &v, const char *who) {
  for (std::size_t i = 0; i < v.size(); ++i) {
    if (!std::isfinite(v[i])) {
      throw std::invalid_argument(std::string(who) +
                                  ": non-finite coordinate at index " +
                                  std::to_string(i));
    }
  }
}

inline void requireAtomMatrix(const types::AtomMatrix &m, std::size_t n_atoms,
                              const char *who, const char *what) {
  if (m.rows() != n_atoms || m.cols() != 3) {
    throw std::invalid_argument(std::string(who) + ": " + what +
                                " must have shape (" +
                                std::to_string(n_atoms) + ", 3)");
  }
}

inline std::array<double, 3> cross3(const std::array<double, 3> &a,
                                    const std::array<double, 3> &b) noexcept {
  return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2],
          a[0] * b[1] - a[1] * b[0]};
}

inline std::array<double, 3>
mat3Vec(const std::array<double, 9> &M,
        const std::array<double, 3> &v) noexcept {
  return {M[0] * v[0] + M[1] * v[1] + M[2] * v[2],
          M[3] * v[0] + M[4] * v[1] + M[5] * v[2],
          M[6] * v[0] + M[7] * v[1] + M[8] * v[2]};
}

/// SO(3) scalar coefficients A = sin(phi)/phi, B = (1-cos(phi))/phi^2,
/// C = (phi-sin(phi))/phi^3, smooth through phi = 0 and phi = 2*pi*k.
inline void so3Coeffs(double phi2, double &A, double &B, double &C) noexcept {
  if (phi2 < 1.0e-8) {
    const double phi4 = phi2 * phi2;
    const double phi6 = phi4 * phi2;
    A = 1.0 - phi2 / 6.0 + phi4 / 120.0 - phi6 / 5040.0;
    B = 0.5 - phi2 / 24.0 + phi4 / 720.0 - phi6 / 40320.0;
    C = (1.0 / 6.0) - phi2 / 120.0 + phi4 / 5040.0 - phi6 / 362880.0;
  } else {
    const double phi = std::sqrt(phi2);
    const double s_half = std::sin(0.5 * phi);
    A = std::sin(phi) / phi;
    B = (2.0 * s_half * s_half) / phi2;
    C = (phi - std::sin(phi)) / (phi2 * phi);
  }
}

inline std::array<double, 9>
flattenBox(const std::array<std::array<double, 3>, 3> &box) noexcept {
  std::array<double, 9> flat{};
  static_assert(sizeof(box) == 9 * sizeof(double));
  std::memcpy(flat.data(), static_cast<const void *>(&box), sizeof(flat));
  return flat;
}

inline std::array<std::array<double, 3>, 3>
unflattenBox(const std::array<double, 9> &flat) noexcept {
  std::array<std::array<double, 3>, 3> box{};
  static_assert(sizeof(box) == 9 * sizeof(double));
  std::memcpy(static_cast<void *>(&box), flat.data(), sizeof(flat));
  return box;
}

/// Invert a row-major 3x3 cell matrix H and return |det(H)|.
inline double invertCell3x3(const std::array<double, 9> &H,
                            std::array<double, 9> &inv) {
  for (double v : H) {
    if (!std::isfinite(v)) {
      throw std::invalid_argument(
          "VariableCellMap: cell matrix contains non-finite values");
    }
  }
  const double h0 = H[0], h1 = H[1], h2 = H[2];
  const double h3 = H[3], h4 = H[4], h5 = H[5];
  const double h6 = H[6], h7 = H[7], h8 = H[8];

  const double c00 = h4 * h8 - h5 * h7;
  const double c01 = h5 * h6 - h3 * h8;
  const double c02 = h3 * h7 - h4 * h6;
  const double det = h0 * c00 + h1 * c01 + h2 * c02;
  const double vol = std::abs(det);
  if (!std::isfinite(vol) || !(vol > 0.0)) {
    throw std::invalid_argument(
        "VariableCellMap: cell matrix is singular (zero volume)");
  }
  const double inv_det = 1.0 / det;
  inv[0] = c00 * inv_det;
  inv[1] = (h2 * h7 - h1 * h8) * inv_det;
  inv[2] = (h1 * h5 - h2 * h4) * inv_det;
  inv[3] = c01 * inv_det;
  inv[4] = (h0 * h8 - h2 * h6) * inv_det;
  inv[5] = (h2 * h3 - h0 * h5) * inv_det;
  inv[6] = c02 * inv_det;
  inv[7] = (h1 * h6 - h0 * h7) * inv_det;
  inv[8] = (h0 * h4 - h1 * h3) * inv_det;
  for (double v : inv) {
    if (!std::isfinite(v)) {
      throw std::invalid_argument(
          "VariableCellMap: cell matrix inversion overflowed");
    }
  }
  return vol;
}

/// Evaluate any PotentialBase at Cartesian sites with optional stress via the
/// existing PotentialBase::forceBatch interface (zero ABI changes).
inline DofEvaluation
evalPotential(PotentialBase &pot, const types::AtomMatrix &positions,
              const std::vector<int> &atmnrs,
              const std::array<std::array<double, 3>, 3> &box,
              bool compute_stress) {
  const std::size_t n_atoms = positions.rows();
  if (positions.cols() != 3) {
    throw std::invalid_argument("DofMap: positions must have 3 columns");
  }
  if (atmnrs.size() != n_atoms) {
    throw std::invalid_argument(
        "DofMap: atomic_numbers length must match atom count");
  }
  types::AtomMatrix forces = types::AtomMatrix::Zero(n_atoms, 3);
  const std::array<double, 9> flat = flattenBox(box);
  ForceInput fi{.nAtoms = n_atoms,
                .pos = positions.data(),
                .atmnrs = atmnrs.data(),
                .box = flat.data(),
                .compute_stress = compute_stress};
  ForceOut fo{.F = forces.data(),
              .energy = 0.0,
              .variance = 0.0,
              .stress = {},
              .has_stress = 0};
  ForceBatch batch{.nSystems = 1, .in = &fi, .out = &fo};
  pot.forceBatch(batch);

  DofEvaluation out;
  out.energy = fo.energy;
  out.variance = fo.variance;
  out.site_positions = positions;
  out.site_forces = std::move(forces);
  out.box = box;
  out.has_stress = fo.has_stress != 0;
  std::copy(fo.stress, fo.stress + 9, out.stress.begin());
  return out;
}

} // namespace detail

/// Identity degrees-of-freedom map on Cartesian site coordinates.
class FreeAtomsMap {
public:
  explicit FreeAtomsMap(std::size_t n_atoms) : n_atoms_(n_atoms) {}

  [[nodiscard]] std::size_t nAtoms() const noexcept { return n_atoms_; }
  [[nodiscard]] std::size_t nDof() const noexcept { return 3 * n_atoms_; }

  [[nodiscard]] types::AtomMatrix
  forward(const std::vector<double> &q) const {
    if (q.size() != nDof()) {
      throw std::invalid_argument("FreeAtomsMap::forward: expected " +
                                  std::to_string(nDof()) + " coordinates");
    }
    detail::requireFiniteVec(q, "FreeAtomsMap::forward");
    types::AtomMatrix pos(n_atoms_, 3);
    if (!q.empty()) {
      std::memcpy(pos.data(), q.data(), q.size() * sizeof(double));
    }
    return pos;
  }

  [[nodiscard]] std::vector<double>
  pack(const types::AtomMatrix &positions) const {
    detail::requireAtomMatrix(positions, n_atoms_, "FreeAtomsMap::pack",
                              "positions");
    std::vector<double> q(nDof());
    if (!q.empty()) {
      std::memcpy(q.data(), positions.data(), q.size() * sizeof(double));
    }
    detail::requireFiniteVec(q, "FreeAtomsMap::pack");
    return q;
  }

  [[nodiscard]] std::vector<double>
  pullback(const types::AtomMatrix &forces) const {
    detail::requireAtomMatrix(forces, n_atoms_, "FreeAtomsMap::pullback",
                              "forces");
    std::vector<double> grad(nDof());
    const double *src = forces.data();
    for (std::size_t k = 0; k < grad.size(); ++k) {
      grad[k] = -src[k];
    }
    return grad;
  }

  [[nodiscard]] DofEvaluation
  evaluate(PotentialBase &pot, const std::vector<double> &q,
           const std::vector<int> &atmnrs,
           const std::array<std::array<double, 3>, 3> &box,
           bool compute_stress = false) const {
    types::AtomMatrix pos = forward(q);
    DofEvaluation res =
        detail::evalPotential(pot, pos, atmnrs, box, compute_stress);
    res.gradient = pullback(res.site_forces);
    return res;
  }

private:
  std::size_t n_atoms_;
};

/// Frozen-atom mask per atom and per Cartesian direction (matching readcon's
/// AtomDatum.fixed[3]). Supports reduced free variables and full projected
/// site forces/gradients.
class FrozenAtomsMap {
public:
  FrozenAtomsMap(const types::AtomMatrix &reference_positions,
                 const std::vector<std::array<std::uint8_t, 3>> &fixed)
      : n_atoms_(reference_positions.rows()),
        reference_(reference_positions), fixed_(3 * n_atoms_, 0) {
    if (reference_positions.cols() != 3) {
      throw std::invalid_argument(
          "FrozenAtomsMap: reference_positions must have 3 columns");
    }
    if (fixed.size() != n_atoms_) {
      throw std::invalid_argument(
          "FrozenAtomsMap: fixed mask length must match atom count");
    }
    for (std::size_t i = 0; i < n_atoms_; ++i) {
      for (std::size_t d = 0; d < 3; ++d) {
        if (!std::isfinite(reference_(i, d))) {
          throw std::invalid_argument(
              "FrozenAtomsMap: reference_positions contains non-finite value");
        }
        const std::size_t flat = 3 * i + d;
        if (fixed[i][d] != 0) {
          fixed_[flat] = 1;
        } else {
          free_indices_.push_back(flat);
        }
      }
    }
  }

  FrozenAtomsMap(const types::AtomMatrix &reference_positions,
                 const std::vector<std::uint8_t> &fixed_atoms)
      : FrozenAtomsMap(reference_positions,
                       expandAtomMask(fixed_atoms, reference_positions.rows())) {
  }

  [[nodiscard]] std::size_t nAtoms() const noexcept { return n_atoms_; }
  [[nodiscard]] std::size_t nDof() const noexcept {
    return free_indices_.size();
  }
  [[nodiscard]] const types::AtomMatrix &referencePositions() const noexcept {
    return reference_;
  }
  [[nodiscard]] const std::vector<std::uint8_t> &fixedMask() const noexcept {
    return fixed_;
  }
  [[nodiscard]] const std::vector<std::size_t> &freeIndices() const noexcept {
    return free_indices_;
  }

  [[nodiscard]] types::AtomMatrix
  forward(const std::vector<double> &q) const {
    if (q.size() != free_indices_.size()) {
      throw std::invalid_argument("FrozenAtomsMap::forward: expected " +
                                  std::to_string(free_indices_.size()) +
                                  " coordinates");
    }
    detail::requireFiniteVec(q, "FrozenAtomsMap::forward");
    types::AtomMatrix pos = reference_;
    double *dst = pos.data();
    for (std::size_t m = 0; m < free_indices_.size(); ++m) {
      dst[free_indices_[m]] = q[m];
    }
    return pos;
  }

  [[nodiscard]] std::vector<double>
  pack(const types::AtomMatrix &positions) const {
    detail::requireAtomMatrix(positions, n_atoms_, "FrozenAtomsMap::pack",
                              "positions");
    std::vector<double> q(free_indices_.size());
    const double *src = positions.data();
    for (std::size_t m = 0; m < free_indices_.size(); ++m) {
      const double v = src[free_indices_[m]];
      if (!std::isfinite(v)) {
        throw std::invalid_argument(
            "FrozenAtomsMap::pack: non-finite position");
      }
      q[m] = v;
    }
    return q;
  }

  /// Pull back Cartesian forces into reduced gradient dE/dq on free axes.
  [[nodiscard]] std::vector<double>
  pullback(const types::AtomMatrix &forces) const {
    detail::requireAtomMatrix(forces, n_atoms_, "FrozenAtomsMap::pullback",
                              "forces");
    std::vector<double> grad(free_indices_.size());
    const double *src = forces.data();
    for (std::size_t m = 0; m < free_indices_.size(); ++m) {
      grad[m] = -src[free_indices_[m]];
    }
    return grad;
  }

  /// Project Cartesian forces to exact zero on every frozen direction.
  [[nodiscard]] types::AtomMatrix
  projectForces(const types::AtomMatrix &forces) const {
    detail::requireAtomMatrix(forces, n_atoms_,
                              "FrozenAtomsMap::projectForces", "forces");
    types::AtomMatrix out = forces;
    double *dst = out.data();
    for (std::size_t k = 0; k < fixed_.size(); ++k) {
      if (fixed_[k] != 0) {
        dst[k] = 0.0;
      }
    }
    return out;
  }

  /// Project a Cartesian gradient (N x 3) to exact zero on frozen directions.
  [[nodiscard]] types::AtomMatrix
  projectGradient(const types::AtomMatrix &gradient) const {
    return projectForces(gradient);
  }

  /// Evaluate potential at reduced coordinates @p q and return reduced gradient.
  [[nodiscard]] DofEvaluation
  evaluate(PotentialBase &pot, const std::vector<double> &q,
           const std::vector<int> &atmnrs,
           const std::array<std::array<double, 3>, 3> &box,
           bool compute_stress = false) const {
    types::AtomMatrix pos = forward(q);
    DofEvaluation res =
        detail::evalPotential(pot, pos, atmnrs, box, compute_stress);
    res.gradient = pullback(res.site_forces);
    return res;
  }

  /// Evaluate potential at full @p positions and return full-length gradient
  /// (3 * nAtoms) with exact 0.0 on every frozen direction and identical energy.
  [[nodiscard]] DofEvaluation
  evaluateProjected(PotentialBase &pot, const types::AtomMatrix &positions,
                    const std::vector<int> &atmnrs,
                    const std::array<std::array<double, 3>, 3> &box,
                    bool compute_stress = false) const {
    detail::requireAtomMatrix(positions, n_atoms_,
                              "FrozenAtomsMap::evaluateProjected", "positions");
    DofEvaluation res =
        detail::evalPotential(pot, positions, atmnrs, box, compute_stress);
    res.gradient.resize(3 * n_atoms_);
    const double *f = res.site_forces.data();
    for (std::size_t k = 0; k < fixed_.size(); ++k) {
      res.gradient[k] = (fixed_[k] != 0) ? 0.0 : -f[k];
    }
    return res;
  }

private:
  static std::vector<std::array<std::uint8_t, 3>>
  expandAtomMask(const std::vector<std::uint8_t> &fixed_atoms,
                 std::size_t n_atoms) {
    if (fixed_atoms.size() != n_atoms) {
      throw std::invalid_argument(
          "FrozenAtomsMap: fixed_atoms length must match atom count");
    }
    std::vector<std::array<std::uint8_t, 3>> out(n_atoms);
    for (std::size_t i = 0; i < n_atoms; ++i) {
      const std::uint8_t v = fixed_atoms[i] != 0 ? 1 : 0;
      out[i] = {v, v, v};
    }
    return out;
  }

  std::size_t n_atoms_;
  types::AtomMatrix reference_;
  std::vector<std::uint8_t> fixed_;
  std::vector<std::size_t> free_indices_;
};

/// Rigid-body degrees-of-freedom map: each rigid body has 6 coordinates
/// (centre c in R^3, rotation vector theta in R^3) placing sites at
/// r_a = c + exp([theta]_x) d_a. Ungrouped atoms may be free or frozen.
class RigidBodiesMap {
public:
  RigidBodiesMap(std::size_t n_atoms, std::vector<RigidBody> bodies)
      : RigidBodiesMap(types::AtomMatrix::Zero(n_atoms, 3), std::move(bodies),
                       {}) {}

  RigidBodiesMap(
      const types::AtomMatrix &reference_positions,
      std::vector<RigidBody> bodies,
      const std::vector<std::array<std::uint8_t, 3>> &fixed_ungrouped = {})
      : n_atoms_(reference_positions.rows()),
        reference_(reference_positions), bodies_(std::move(bodies)) {
    if (reference_positions.cols() != 3) {
      throw std::invalid_argument(
          "RigidBodiesMap: reference_positions must have 3 columns");
    }
    if (!fixed_ungrouped.empty() && fixed_ungrouped.size() != n_atoms_) {
      throw std::invalid_argument(
          "RigidBodiesMap: fixed_ungrouped length must match atom count");
    }
    for (std::size_t i = 0; i < n_atoms_; ++i) {
      for (std::size_t d = 0; d < 3; ++d) {
        if (!std::isfinite(reference_(i, d))) {
          throw std::invalid_argument(
              "RigidBodiesMap: reference_positions contains non-finite value");
        }
      }
    }
    std::vector<std::uint8_t> assigned(n_atoms_, 0);
    for (const RigidBody &b : bodies_) {
      if (b.atom_indices.empty()) {
        throw std::invalid_argument(
            "RigidBodiesMap: each rigid body must contain at least one atom");
      }
      if (b.atom_indices.size() != b.local_positions.size()) {
        throw std::invalid_argument(
            "RigidBodiesMap: atom_indices and local_positions lengths differ");
      }
      for (std::size_t k = 0; k < b.atom_indices.size(); ++k) {
        const std::size_t idx = b.atom_indices[k];
        if (idx >= n_atoms_) {
          throw std::invalid_argument(
              "RigidBodiesMap: body atom index out of range");
        }
        if (assigned[idx] != 0) {
          throw std::invalid_argument(
              "RigidBodiesMap: atom belongs to more than one rigid body");
        }
        assigned[idx] = 1;
        for (double c : b.local_positions[k]) {
          if (!std::isfinite(c)) {
            throw std::invalid_argument(
                "RigidBodiesMap: local_positions contains non-finite value");
          }
        }
      }
    }
    for (std::size_t i = 0; i < n_atoms_; ++i) {
      if (assigned[i] != 0) {
        continue;
      }
      for (std::size_t d = 0; d < 3; ++d) {
        const bool is_fixed =
            !fixed_ungrouped.empty() && fixed_ungrouped[i][d] != 0;
        if (!is_fixed) {
          free_ungrouped_.push_back(3 * i + d);
        }
      }
    }
  }

  /// SO(3) exponential map R(theta) = exp([theta]_x), row-major 3x3.
  [[nodiscard]] static std::array<double, 9>
  rotationMatrix(const std::array<double, 3> &rotvec) noexcept {
    const double tx = rotvec[0];
    const double ty = rotvec[1];
    const double tz = rotvec[2];
    const double phi2 = tx * tx + ty * ty + tz * tz;
    double A = 0.0, B = 0.0, C = 0.0;
    detail::so3Coeffs(phi2, A, B, C);
    return {1.0 - B * (ty * ty + tz * tz), B * tx * ty - A * tz,
            B * tx * tz + A * ty,          B * tx * ty + A * tz,
            1.0 - B * (tx * tx + tz * tz), B * ty * tz - A * tx,
            B * tx * tz - A * ty,          B * ty * tz + A * tx,
            1.0 - B * (tx * tx + ty * ty)};
  }

  /// SO(3) left Jacobian J_L(theta) satisfying
  /// exp([theta + dtheta]_x) = exp([J_L(theta) dtheta]_x) exp([theta]_x) + O(|dtheta|^2).
  [[nodiscard]] static std::array<double, 9>
  leftJacobian(const std::array<double, 3> &rotvec) noexcept {
    const double tx = rotvec[0];
    const double ty = rotvec[1];
    const double tz = rotvec[2];
    const double phi2 = tx * tx + ty * ty + tz * tz;
    double A = 0.0, B = 0.0, C = 0.0;
    detail::so3Coeffs(phi2, A, B, C);
    return {1.0 - C * (ty * ty + tz * tz), C * tx * ty - B * tz,
            C * tx * tz + B * ty,          C * tx * ty + B * tz,
            1.0 - C * (tx * tx + tz * tz), C * ty * tz - B * tx,
            C * tx * tz - B * ty,          C * ty * tz + B * tx,
            1.0 - C * (tx * tx + ty * ty)};
  }

  [[nodiscard]] std::size_t nAtoms() const noexcept { return n_atoms_; }
  [[nodiscard]] std::size_t nBodies() const noexcept { return bodies_.size(); }
  [[nodiscard]] std::size_t nFreeUngrouped() const noexcept {
    return free_ungrouped_.size();
  }
  [[nodiscard]] std::size_t nDof() const noexcept {
    return 6 * bodies_.size() + free_ungrouped_.size();
  }
  [[nodiscard]] const std::vector<RigidBody> &bodies() const noexcept {
    return bodies_;
  }
  [[nodiscard]] const std::vector<std::size_t> &
  freeUngroupedIndices() const noexcept {
    return free_ungrouped_;
  }

  /// Pack body centres, rotation vectors and optional ungrouped site positions
  /// into a flat coordinate vector of length nDof().
  [[nodiscard]] std::vector<double>
  pack(const std::vector<std::array<double, 3>> &centres,
       const std::vector<std::array<double, 3>> &rotvecs,
       const types::AtomMatrix *positions = nullptr) const {
    if (centres.size() != bodies_.size() || rotvecs.size() != bodies_.size()) {
      throw std::invalid_argument(
          "RigidBodiesMap::pack: centres and rotvecs lengths must match nBodies");
    }
    std::vector<double> q(nDof(), 0.0);
    for (std::size_t b = 0; b < bodies_.size(); ++b) {
      for (std::size_t d = 0; d < 3; ++d) {
        q[6 * b + d] = centres[b][d];
        q[6 * b + 3 + d] = rotvecs[b][d];
      }
    }
    const std::size_t offset = 6 * bodies_.size();
    const types::AtomMatrix &src =
        (positions != nullptr) ? *positions : reference_;
    detail::requireAtomMatrix(src, n_atoms_, "RigidBodiesMap::pack",
                              "positions");
    const double *raw = src.data();
    for (std::size_t m = 0; m < free_ungrouped_.size(); ++m) {
      q[offset + m] = raw[free_ungrouped_[m]];
    }
    detail::requireFiniteVec(q, "RigidBodiesMap::pack");
    return q;
  }

  /// Place all rigid-body atoms and ungrouped atoms at Cartesian sites.
  [[nodiscard]] types::AtomMatrix
  forward(const std::vector<double> &q) const {
    if (q.size() != nDof()) {
      throw std::invalid_argument("RigidBodiesMap::forward: expected " +
                                  std::to_string(nDof()) + " coordinates");
    }
    detail::requireFiniteVec(q, "RigidBodiesMap::forward");
    types::AtomMatrix pos = reference_;
    for (std::size_t b = 0; b < bodies_.size(); ++b) {
      const std::array<double, 3> c{q[6 * b], q[6 * b + 1], q[6 * b + 2]};
      const std::array<double, 3> theta{q[6 * b + 3], q[6 * b + 4],
                                        q[6 * b + 5]};
      const std::array<double, 9> R = rotationMatrix(theta);
      const RigidBody &body = bodies_[b];
      for (std::size_t k = 0; k < body.atom_indices.size(); ++k) {
        const std::array<double, 3> p =
            detail::mat3Vec(R, body.local_positions[k]);
        const std::size_t idx = body.atom_indices[k];
        pos(idx, 0) = c[0] + p[0];
        pos(idx, 1) = c[1] + p[1];
        pos(idx, 2) = c[2] + p[2];
      }
    }
    const std::size_t offset = 6 * bodies_.size();
    double *dst = pos.data();
    for (std::size_t m = 0; m < free_ungrouped_.size(); ++m) {
      dst[free_ungrouped_[m]] = q[offset + m];
    }
    return pos;
  }

  /// Pull back Cartesian site forces into body forces, spatial torques,
  /// exact rotation-vector gradients dE/dtheta and free ungrouped gradients.
  [[nodiscard]] RigidBodyForces
  pullbackBodyForces(const std::vector<double> &q,
                     const types::AtomMatrix &forces) const {
    if (q.size() != nDof()) {
      throw std::invalid_argument(
          "RigidBodiesMap::pullbackBodyForces: expected " +
          std::to_string(nDof()) + " coordinates");
    }
    detail::requireFiniteVec(q, "RigidBodiesMap::pullbackBodyForces");
    detail::requireAtomMatrix(forces, n_atoms_,
                              "RigidBodiesMap::pullbackBodyForces", "forces");

    RigidBodyForces out;
    out.forces.resize(bodies_.size());
    out.torques.resize(bodies_.size());
    out.rotvec_gradients.resize(bodies_.size());
    out.free_gradients.resize(free_ungrouped_.size());

    for (std::size_t b = 0; b < bodies_.size(); ++b) {
      const std::array<double, 3> theta{q[6 * b + 3], q[6 * b + 4],
                                        q[6 * b + 5]};
      const std::array<double, 9> R = rotationMatrix(theta);
      std::array<double, 3> f_net{0.0, 0.0, 0.0};
      std::array<double, 3> tau{0.0, 0.0, 0.0};
      const RigidBody &body = bodies_[b];
      for (std::size_t k = 0; k < body.atom_indices.size(); ++k) {
        const std::size_t idx = body.atom_indices[k];
        const std::array<double, 3> fa{forces(idx, 0), forces(idx, 1),
                                       forces(idx, 2)};
        const std::array<double, 3> pa =
            detail::mat3Vec(R, body.local_positions[k]);
        const std::array<double, 3> cross = detail::cross3(pa, fa);
        for (std::size_t d = 0; d < 3; ++d) {
          f_net[d] += fa[d];
          tau[d] += cross[d];
        }
      }
      out.forces[b] = f_net;
      out.torques[b] = tau;

      // Exact pullback: dE/dtheta = -J_L(theta)^T * tau
      //   = -(tau - B*(theta x tau) + C*(theta x (theta x tau))).
      const double phi2 =
          theta[0] * theta[0] + theta[1] * theta[1] + theta[2] * theta[2];
      double A = 0.0, B = 0.0, C = 0.0;
      detail::so3Coeffs(phi2, A, B, C);
      const std::array<double, 3> t_cross_tau = detail::cross3(theta, tau);
      const std::array<double, 3> t_cross2 = detail::cross3(theta, t_cross_tau);
      for (std::size_t d = 0; d < 3; ++d) {
        out.rotvec_gradients[b][d] =
            -(tau[d] - B * t_cross_tau[d] + C * t_cross2[d]);
      }
    }

    const double *raw = forces.data();
    for (std::size_t m = 0; m < free_ungrouped_.size(); ++m) {
      out.free_gradients[m] = -raw[free_ungrouped_[m]];
    }
    return out;
  }

  /// Pull back Cartesian site forces into flat gradient dE/dq of length nDof().
  [[nodiscard]] std::vector<double>
  pullback(const std::vector<double> &q,
           const types::AtomMatrix &forces) const {
    const RigidBodyForces bf = pullbackBodyForces(q, forces);
    return flattenBodyGradient(bf);
  }

  /// Evaluate potential and return both DofEvaluation and per-body forces/torques.
  [[nodiscard]] std::pair<DofEvaluation, RigidBodyForces>
  evaluateBodies(PotentialBase &pot, const std::vector<double> &q,
                 const std::vector<int> &atmnrs,
                 const std::array<std::array<double, 3>, 3> &box,
                 bool compute_stress = false) const {
    types::AtomMatrix pos = forward(q);
    DofEvaluation res =
        detail::evalPotential(pot, pos, atmnrs, box, compute_stress);
    RigidBodyForces bf = pullbackBodyForces(q, res.site_forces);
    res.gradient = flattenBodyGradient(bf);
    return {std::move(res), std::move(bf)};
  }

  [[nodiscard]] DofEvaluation
  evaluate(PotentialBase &pot, const std::vector<double> &q,
           const std::vector<int> &atmnrs,
           const std::array<std::array<double, 3>, 3> &box,
           bool compute_stress = false) const {
    return evaluateBodies(pot, q, atmnrs, box, compute_stress).first;
  }

private:
  [[nodiscard]] std::vector<double>
  flattenBodyGradient(const RigidBodyForces &bf) const {
    std::vector<double> grad(nDof(), 0.0);
    for (std::size_t b = 0; b < bodies_.size(); ++b) {
      for (std::size_t d = 0; d < 3; ++d) {
        grad[6 * b + d] = -bf.forces[b][d];
        grad[6 * b + 3 + d] = bf.rotvec_gradients[b][d];
      }
    }
    const std::size_t offset = 6 * bodies_.size();
    for (std::size_t m = 0; m < bf.free_gradients.size(); ++m) {
      grad[offset + m] = bf.free_gradients[m];
    }
    return grad;
  }

  std::size_t n_atoms_;
  types::AtomMatrix reference_;
  std::vector<RigidBody> bodies_;
  std::vector<std::size_t> free_ungrouped_;
};

/// Variable-cell degrees-of-freedom map: fractional site coordinates s (N x 3)
/// and row-major cell matrix H (3 x 3), with r_i = s_i H. Pulls back Cartesian
/// forces F and Cauchy stress sigma into exact (dE/ds, dE/dH):
///   dE/ds_i = -F_i H^T,
///   dE/dH   = |det(H)| H^{-T} sigma.
class VariableCellMap {
public:
  explicit VariableCellMap(std::size_t n_atoms)
      : n_atoms_(n_atoms), ref_frac_(3 * n_atoms, 0.0),
        ref_cell_{1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0} {
    free_site_indices_.resize(3 * n_atoms);
    for (std::size_t k = 0; k < 3 * n_atoms; ++k) {
      free_site_indices_[k] = k;
    }
    for (std::size_t k = 0; k < 9; ++k) {
      free_cell_indices_.push_back(k);
    }
  }

  VariableCellMap(
      const types::AtomMatrix &reference_positions,
      const std::array<std::array<double, 3>, 3> &reference_box,
      const std::vector<std::array<std::uint8_t, 3>> &fixed_sites = {},
      const std::array<std::uint8_t, 9> &fixed_cell = {})
      : n_atoms_(reference_positions.rows()), ref_frac_(3 * n_atoms_, 0.0),
        ref_cell_(detail::flattenBox(reference_box)) {
    if (reference_positions.cols() != 3) {
      throw std::invalid_argument(
          "VariableCellMap: reference_positions must have 3 columns");
    }
    if (!fixed_sites.empty() && fixed_sites.size() != n_atoms_) {
      throw std::invalid_argument(
          "VariableCellMap: fixed_sites length must match atom count");
    }
    std::array<double, 9> inv{};
    (void)detail::invertCell3x3(ref_cell_, inv);
    for (std::size_t i = 0; i < n_atoms_; ++i) {
      const double rx = reference_positions(i, 0);
      const double ry = reference_positions(i, 1);
      const double rz = reference_positions(i, 2);
      if (!std::isfinite(rx) || !std::isfinite(ry) || !std::isfinite(rz)) {
        throw std::invalid_argument(
            "VariableCellMap: reference_positions contains non-finite value");
      }
      // s = r * H^{-1}
      ref_frac_[3 * i + 0] = rx * inv[0] + ry * inv[3] + rz * inv[6];
      ref_frac_[3 * i + 1] = rx * inv[1] + ry * inv[4] + rz * inv[7];
      ref_frac_[3 * i + 2] = rx * inv[2] + ry * inv[5] + rz * inv[8];
      for (std::size_t d = 0; d < 3; ++d) {
        const bool is_fixed = !fixed_sites.empty() && fixed_sites[i][d] != 0;
        if (!is_fixed) {
          free_site_indices_.push_back(3 * i + d);
        }
      }
    }
    for (std::size_t k = 0; k < 9; ++k) {
      if (fixed_cell[k] == 0) {
        free_cell_indices_.push_back(k);
      }
    }
  }

  [[nodiscard]] std::size_t nAtoms() const noexcept { return n_atoms_; }
  [[nodiscard]] std::size_t nFreeSiteDof() const noexcept {
    return free_site_indices_.size();
  }
  [[nodiscard]] std::size_t nFreeCellDof() const noexcept {
    return free_cell_indices_.size();
  }
  [[nodiscard]] std::size_t nDof() const noexcept {
    return free_site_indices_.size() + free_cell_indices_.size();
  }

  /// Pack Cartesian positions and cell matrix into active (s, H) variables.
  [[nodiscard]] std::vector<double>
  pack(const types::AtomMatrix &positions,
       const std::array<std::array<double, 3>, 3> &box) const {
    detail::requireAtomMatrix(positions, n_atoms_, "VariableCellMap::pack",
                              "positions");
    const std::array<double, 9> H = detail::flattenBox(box);
    std::array<double, 9> inv{};
    (void)detail::invertCell3x3(H, inv);

    std::vector<double> frac(3 * n_atoms_);
    for (std::size_t i = 0; i < n_atoms_; ++i) {
      const double rx = positions(i, 0);
      const double ry = positions(i, 1);
      const double rz = positions(i, 2);
      if (!std::isfinite(rx) || !std::isfinite(ry) || !std::isfinite(rz)) {
        throw std::invalid_argument(
            "VariableCellMap::pack: non-finite position");
      }
      frac[3 * i + 0] = rx * inv[0] + ry * inv[3] + rz * inv[6];
      frac[3 * i + 1] = rx * inv[1] + ry * inv[4] + rz * inv[7];
      frac[3 * i + 2] = rx * inv[2] + ry * inv[5] + rz * inv[8];
    }

    std::vector<double> q(nDof());
    for (std::size_t m = 0; m < free_site_indices_.size(); ++m) {
      q[m] = frac[free_site_indices_[m]];
    }
    const std::size_t offset = free_site_indices_.size();
    for (std::size_t m = 0; m < free_cell_indices_.size(); ++m) {
      q[offset + m] = H[free_cell_indices_[m]];
    }
    return q;
  }

  /// Map active (s, H) variables to Cartesian sites r_i = s_i H and 3x3 box H.
  [[nodiscard]] SiteGeometry forward(const std::vector<double> &q) const {
    if (q.size() != nDof()) {
      throw std::invalid_argument("VariableCellMap::forward: expected " +
                                  std::to_string(nDof()) + " coordinates");
    }
    detail::requireFiniteVec(q, "VariableCellMap::forward");
    std::vector<double> frac = ref_frac_;
    for (std::size_t m = 0; m < free_site_indices_.size(); ++m) {
      frac[free_site_indices_[m]] = q[m];
    }
    std::array<double, 9> H = ref_cell_;
    const std::size_t offset = free_site_indices_.size();
    for (std::size_t m = 0; m < free_cell_indices_.size(); ++m) {
      H[free_cell_indices_[m]] = q[offset + m];
    }
    std::array<double, 9> inv{};
    (void)detail::invertCell3x3(H, inv);

    SiteGeometry out;
    out.positions = types::AtomMatrix(n_atoms_, 3);
    for (std::size_t i = 0; i < n_atoms_; ++i) {
      const double s0 = frac[3 * i + 0];
      const double s1 = frac[3 * i + 1];
      const double s2 = frac[3 * i + 2];
      out.positions(i, 0) = s0 * H[0] + s1 * H[3] + s2 * H[6];
      out.positions(i, 1) = s0 * H[1] + s1 * H[4] + s2 * H[7];
      out.positions(i, 2) = s0 * H[2] + s1 * H[5] + s2 * H[8];
    }
    out.box = detail::unflattenBox(H);
    out.has_box = true;
    return out;
  }

  /// Pull back Cartesian forces and row-major Cauchy stress into dE/dq.
  [[nodiscard]] std::vector<double>
  pullback(const std::vector<double> &q, const types::AtomMatrix &forces,
           const std::array<double, 9> &stress) const {
    if (q.size() != nDof()) {
      throw std::invalid_argument("VariableCellMap::pullback: expected " +
                                  std::to_string(nDof()) + " coordinates");
    }
    detail::requireFiniteVec(q, "VariableCellMap::pullback");
    detail::requireAtomMatrix(forces, n_atoms_, "VariableCellMap::pullback",
                              "forces");
    for (double s : stress) {
      if (!std::isfinite(s)) {
        throw std::invalid_argument(
            "VariableCellMap::pullback: stress contains non-finite value");
      }
    }
    std::array<double, 9> H = ref_cell_;
    const std::size_t offset = free_site_indices_.size();
    for (std::size_t m = 0; m < free_cell_indices_.size(); ++m) {
      H[free_cell_indices_[m]] = q[offset + m];
    }
    std::array<double, 9> inv{};
    const double vol = detail::invertCell3x3(H, inv);

    // dE/ds_{i,a} = -sum_b H_{a,b} F_{i,b}
    std::vector<double> grad_s(3 * n_atoms_, 0.0);
    for (std::size_t i = 0; i < n_atoms_; ++i) {
      const double fx = forces(i, 0);
      const double fy = forces(i, 1);
      const double fz = forces(i, 2);
      grad_s[3 * i + 0] = -(H[0] * fx + H[1] * fy + H[2] * fz);
      grad_s[3 * i + 1] = -(H[3] * fx + H[4] * fy + H[5] * fz);
      grad_s[3 * i + 2] = -(H[6] * fx + H[7] * fy + H[8] * fz);
    }

    // dE/dH_{k,b} = V * sum_a (H^{-1})_{a,k} * stress_{a,b} = V * (H^{-T} * stress)_{k,b}
    std::array<double, 9> grad_H{};
    for (std::size_t k = 0; k < 3; ++k) {
      for (std::size_t b = 0; b < 3; ++b) {
        double sum = 0.0;
        for (std::size_t a = 0; a < 3; ++a) {
          sum += inv[3 * a + k] * stress[3 * a + b];
        }
        grad_H[3 * k + b] = vol * sum;
      }
    }

    std::vector<double> grad(nDof());
    for (std::size_t m = 0; m < free_site_indices_.size(); ++m) {
      grad[m] = grad_s[free_site_indices_[m]];
    }
    for (std::size_t m = 0; m < free_cell_indices_.size(); ++m) {
      grad[offset + m] = grad_H[free_cell_indices_[m]];
    }
    return grad;
  }

  /// Evaluate potential with compute_stress = true when any cell entry is
  /// free, and pull back forces and Cauchy stress into dE/dq.
  [[nodiscard]] DofEvaluation evaluate(PotentialBase &pot,
                                       const std::vector<double> &q,
                                       const std::vector<int> &atmnrs) const {
    SiteGeometry geom = forward(q);
    const bool need_stress = !free_cell_indices_.empty();
    DofEvaluation res = detail::evalPotential(pot, geom.positions, atmnrs,
                                              geom.box, need_stress);
    if (need_stress && !res.has_stress) {
      throw std::runtime_error(
          "VariableCellMap::evaluate: potential did not return Cauchy stress");
    }
    res.gradient = pullback(q, res.site_forces, res.stress);
    return res;
  }

private:
  std::size_t n_atoms_;
  std::vector<double> ref_frac_;
  std::array<double, 9> ref_cell_;
  std::vector<std::size_t> free_site_indices_;
  std::vector<std::size_t> free_cell_indices_;
};

} // namespace rgpot::dof
