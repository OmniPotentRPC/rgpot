// MIT License
// Copyright 2023--present rgpot developers
//
// Python bindings for rgpot::dof coordinate maps and pullbacks.

#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <nanobind/nanobind.h>
#include <nanobind/ndarray.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/vector.h>

#include "pot_holder.hpp"
#include "rgpot/DofMap.hpp"

namespace rgpot::pybind {

namespace dof_detail {

using BoolArr = nb::ndarray<const bool, nb::c_contig, nb::device::cpu>;
using U8Arr = nb::ndarray<const std::uint8_t, nb::c_contig, nb::device::cpu>;

inline AtomMatrix read_atom_matrix(const F64 &arr, const char *name) {
  rgbind::check_f64_rank(arr, 2, name);
  if (arr.shape(1) != 3) {
    const std::string msg =
        std::string(name) + ": expected shape (N, 3), got " + shape_of(arr);
    throw nb::value_error(msg.c_str());
  }
  const std::size_t n = static_cast<std::size_t>(arr.shape(0));
  AtomMatrix out(n, 3);
  if (n != 0) {
    std::memcpy(out.data(), arr.data(), n * 3 * sizeof(double));
  }
  return out;
}

inline std::vector<double> read_vec1d(const F64 &arr, const char *name) {
  rgbind::check_f64_rank(arr, 1, name);
  const std::size_t n = static_cast<std::size_t>(arr.shape(0));
  return std::vector<double>(arr.data(), arr.data() + n);
}

inline std::array<double, 3> read_vec3(const F64 &arr, const char *name) {
  rgbind::check_f64_rank(arr, 1, name);
  if (arr.shape(0) != 3) {
    const std::string msg =
        std::string(name) + ": expected shape (3,), got " + shape_of(arr);
    throw nb::value_error(msg.c_str());
  }
  return {arr.data()[0], arr.data()[1], arr.data()[2]};
}

inline std::vector<std::array<double, 3>> read_vec3_list(const F64 &arr,
                                                         const char *name) {
  rgbind::check_f64_rank(arr, 2, name);
  if (arr.shape(1) != 3) {
    const std::string msg =
        std::string(name) + ": expected shape (M, 3), got " + shape_of(arr);
    throw nb::value_error(msg.c_str());
  }
  const std::size_t m = static_cast<std::size_t>(arr.shape(0));
  std::vector<std::array<double, 3>> out(m);
  const double *p = arr.data();
  for (std::size_t i = 0; i < m; ++i) {
    out[i] = {p[3 * i], p[3 * i + 1], p[3 * i + 2]};
  }
  return out;
}

inline std::array<std::array<double, 3>, 3> read_box3x3(const F64 &arr,
                                                        const char *name) {
  rgbind::check_f64_2d(arr, 3, 3, name);
  std::array<std::array<double, 3>, 3> box{};
  const double *p = arr.data();
  for (std::size_t i = 0; i < 3; ++i) {
    for (std::size_t j = 0; j < 3; ++j) {
      box[i][j] = p[3 * i + j];
    }
  }
  return box;
}

inline std::array<double, 9> read_mat3x3_flat(const F64 &arr,
                                              const char *name) {
  rgbind::check_f64_2d(arr, 3, 3, name);
  std::array<double, 9> flat{};
  std::memcpy(flat.data(), arr.data(), 9 * sizeof(double));
  return flat;
}

inline nb::ndarray<nb::numpy, double, nb::c_contig>
mat3x3_to_numpy(const std::array<double, 9> &flat) {
  double *buf = new double[9];
  std::memcpy(buf, flat.data(), 9 * sizeof(double));
  nb::capsule owner(
      buf, [](void *p) noexcept { delete[] static_cast<double *>(p); });
  return nb::ndarray<nb::numpy, double, nb::c_contig>(buf, {3, 3}, owner);
}

inline nb::ndarray<nb::numpy, double, nb::c_contig>
box_to_numpy(const std::array<std::array<double, 3>, 3> &box) {
  double *buf = new double[9];
  for (std::size_t i = 0; i < 3; ++i) {
    for (std::size_t j = 0; j < 3; ++j) {
      buf[3 * i + j] = box[i][j];
    }
  }
  nb::capsule owner(
      buf, [](void *p) noexcept { delete[] static_cast<double *>(p); });
  return nb::ndarray<nb::numpy, double, nb::c_contig>(buf, {3, 3}, owner);
}

inline nb::ndarray<nb::numpy, double, nb::c_contig>
vec3_to_numpy(const std::array<double, 3> &v) {
  double *buf = new double[3];
  std::memcpy(buf, v.data(), 3 * sizeof(double));
  nb::capsule owner(
      buf, [](void *p) noexcept { delete[] static_cast<double *>(p); });
  return nb::ndarray<nb::numpy, double, nb::c_contig>(buf, {3}, owner);
}

inline nb::ndarray<nb::numpy, double, nb::c_contig>
vec3_list_to_numpy(const std::vector<std::array<double, 3>> &rows) {
  const std::size_t m = rows.size();
  double *buf = new double[m == 0 ? 1 : 3 * m];
  for (std::size_t i = 0; i < m; ++i) {
    buf[3 * i + 0] = rows[i][0];
    buf[3 * i + 1] = rows[i][1];
    buf[3 * i + 2] = rows[i][2];
  }
  nb::capsule owner(
      buf, [](void *p) noexcept { delete[] static_cast<double *>(p); });
  return nb::ndarray<nb::numpy, double, nb::c_contig>(buf, {m, 3}, owner);
}

inline nb::ndarray<nb::numpy, bool, nb::c_contig>
bool_matrix_to_numpy(const std::vector<std::uint8_t> &mask, std::size_t rows,
                     std::size_t cols) {
  const std::size_t n = rows * cols;
  bool *buf = new bool[n == 0 ? 1 : n];
  for (std::size_t i = 0; i < n; ++i) {
    buf[i] = mask[i] != 0;
  }
  nb::capsule owner(buf,
                    [](void *p) noexcept { delete[] static_cast<bool *>(p); });
  return nb::ndarray<nb::numpy, bool, nb::c_contig>(buf, {rows, cols}, owner);
}

inline std::vector<std::size_t> read_index_list(nb::handle obj,
                                                const char *name) {
  auto check_nonneg = [&](long long v) -> std::size_t {
    if (v < 0) {
      throw nb::value_error(
          (std::string(name) + ": atom indices must be non-negative").c_str());
    }
    return static_cast<std::size_t>(v);
  };
  if (nb::isinstance<nb::list>(obj) || nb::isinstance<nb::tuple>(obj)) {
    std::vector<std::size_t> out;
    out.reserve(static_cast<std::size_t>(nb::len(obj)));
    for (nb::handle item : obj) {
      if (nb::isinstance<nb::bool_>(item) || !nb::isinstance<nb::int_>(item)) {
        throw nb::type_error(
            (std::string(name) + ": expected a sequence of integers").c_str());
      }
      out.push_back(check_nonneg(nb::cast<long long>(item)));
    }
    return out;
  }
  try {
    const I64 arr = nb::cast<I64>(obj, false);
    if (arr.ndim() != 1) {
      throw nb::value_error(
          (std::string(name) + ": expected a 1D integer array").c_str());
    }
    std::vector<std::size_t> out(static_cast<std::size_t>(arr.shape(0)));
    for (std::size_t i = 0; i < out.size(); ++i) {
      out[i] = check_nonneg(static_cast<long long>(arr.data()[i]));
    }
    return out;
  } catch (const nb::cast_error &) {
    PyErr_Clear();
  }
  try {
    const I32 arr = nb::cast<I32>(obj, false);
    if (arr.ndim() != 1) {
      throw nb::value_error(
          (std::string(name) + ": expected a 1D integer array").c_str());
    }
    std::vector<std::size_t> out(static_cast<std::size_t>(arr.shape(0)));
    for (std::size_t i = 0; i < out.size(); ++i) {
      out[i] = check_nonneg(static_cast<long long>(arr.data()[i]));
    }
    return out;
  } catch (const nb::cast_error &) {
    PyErr_Clear();
  }
  throw nb::type_error((std::string(name) +
                        ": expected a list/tuple of ints or a C-contiguous "
                        "int32/int64 1D array")
                           .c_str());
}

inline std::uint8_t mask_item_to_u8(nb::handle item, const char *name) {
  if (nb::isinstance<nb::bool_>(item)) {
    return nb::cast<bool>(item) ? 1 : 0;
  }
  if (nb::isinstance<nb::int_>(item)) {
    return nb::cast<long long>(item) != 0 ? 1 : 0;
  }
  throw nb::type_error(
      (std::string(name) + ": mask entries must be bool or int").c_str());
}

template <typename Arr>
bool try_read_site_mask_arr(nb::handle obj, std::size_t n_atoms,
                            const char *name,
                            std::vector<std::array<std::uint8_t, 3>> &out) {
  try {
    const Arr arr = nb::cast<Arr>(obj, false);
    if (arr.ndim() == 1) {
      if (static_cast<std::size_t>(arr.shape(0)) != n_atoms) {
        throw nb::value_error((std::string(name) + ": expected shape (" +
                               std::to_string(n_atoms) + ",) or (" +
                               std::to_string(n_atoms) + ", 3)")
                                  .c_str());
      }
      out.resize(n_atoms);
      for (std::size_t i = 0; i < n_atoms; ++i) {
        const std::uint8_t v = arr.data()[i] != 0 ? 1 : 0;
        out[i] = {v, v, v};
      }
      return true;
    }
    if (arr.ndim() == 2) {
      if (static_cast<std::size_t>(arr.shape(0)) != n_atoms ||
          arr.shape(1) != 3) {
        throw nb::value_error((std::string(name) + ": expected shape (" +
                               std::to_string(n_atoms) + ",) or (" +
                               std::to_string(n_atoms) + ", 3)")
                                  .c_str());
      }
      out.resize(n_atoms);
      for (std::size_t i = 0; i < n_atoms; ++i) {
        out[i][0] = arr.data()[3 * i + 0] != 0 ? 1 : 0;
        out[i][1] = arr.data()[3 * i + 1] != 0 ? 1 : 0;
        out[i][2] = arr.data()[3 * i + 2] != 0 ? 1 : 0;
      }
      return true;
    }
    throw nb::value_error((std::string(name) + ": expected 1D or 2D mask")
                              .c_str());
  } catch (const nb::cast_error &) {
    PyErr_Clear();
    return false;
  }
}

/// Parse a per-atom (N,) or per-atom-per-axis (N, 3) freeze mask.
inline std::vector<std::array<std::uint8_t, 3>>
read_site_mask(nb::handle obj, std::size_t n_atoms, const char *name) {
  std::vector<std::array<std::uint8_t, 3>> out;
  if (try_read_site_mask_arr<BoolArr>(obj, n_atoms, name, out) ||
      try_read_site_mask_arr<U8Arr>(obj, n_atoms, name, out) ||
      try_read_site_mask_arr<I32>(obj, n_atoms, name, out) ||
      try_read_site_mask_arr<I64>(obj, n_atoms, name, out)) {
    return out;
  }
  if (nb::isinstance<nb::list>(obj) || nb::isinstance<nb::tuple>(obj)) {
    const std::size_t len = static_cast<std::size_t>(nb::len(obj));
    if (len != n_atoms) {
      throw nb::value_error((std::string(name) + ": expected length " +
                             std::to_string(n_atoms) + ", got " +
                             std::to_string(len))
                                .c_str());
    }
    out.resize(n_atoms);
    for (std::size_t i = 0; i < n_atoms; ++i) {
      nb::handle row = obj[i];
      if (nb::isinstance<nb::list>(row) || nb::isinstance<nb::tuple>(row)) {
        if (static_cast<std::size_t>(nb::len(row)) != 3) {
          throw nb::value_error(
              (std::string(name) + ": each row must have 3 entries").c_str());
        }
        out[i][0] = mask_item_to_u8(row[0], name);
        out[i][1] = mask_item_to_u8(row[1], name);
        out[i][2] = mask_item_to_u8(row[2], name);
      } else {
        const std::uint8_t v = mask_item_to_u8(row, name);
        out[i] = {v, v, v};
      }
    }
    return out;
  }
  throw nb::type_error(
      (std::string(name) +
       ": expected a bool/uint8/int32/int64 array or sequence of shape (N,) "
       "or (N, 3)")
          .c_str());
}

template <typename Arr>
bool try_read_cell_mask_arr(nb::handle obj, const char *name,
                            std::array<std::uint8_t, 9> &out) {
  try {
    const Arr arr = nb::cast<Arr>(obj, false);
    if ((arr.ndim() == 1 && arr.shape(0) == 9) ||
        (arr.ndim() == 2 && arr.shape(0) == 3 && arr.shape(1) == 3)) {
      for (std::size_t k = 0; k < 9; ++k) {
        out[k] = arr.data()[k] != 0 ? 1 : 0;
      }
      return true;
    }
    throw nb::value_error(
        (std::string(name) + ": expected shape (3, 3) or (9,)").c_str());
  } catch (const nb::cast_error &) {
    PyErr_Clear();
    return false;
  }
}

inline std::array<std::uint8_t, 9> read_cell_mask(nb::handle obj,
                                                  const char *name) {
  std::array<std::uint8_t, 9> out{};
  if (obj.is_none()) {
    return out;
  }
  if (try_read_cell_mask_arr<BoolArr>(obj, name, out) ||
      try_read_cell_mask_arr<U8Arr>(obj, name, out) ||
      try_read_cell_mask_arr<I32>(obj, name, out) ||
      try_read_cell_mask_arr<I64>(obj, name, out)) {
    return out;
  }
  if (nb::isinstance<nb::list>(obj) || nb::isinstance<nb::tuple>(obj)) {
    const std::size_t len = static_cast<std::size_t>(nb::len(obj));
    if (len == 9) {
      for (std::size_t k = 0; k < 9; ++k) {
        out[k] = mask_item_to_u8(obj[k], name);
      }
      return out;
    }
    if (len == 3) {
      for (std::size_t i = 0; i < 3; ++i) {
        nb::handle row = obj[i];
        if ((!nb::isinstance<nb::list>(row) &&
             !nb::isinstance<nb::tuple>(row)) ||
            static_cast<std::size_t>(nb::len(row)) != 3) {
          throw nb::value_error(
              (std::string(name) + ": expected shape (3, 3) or (9,)").c_str());
        }
        for (std::size_t j = 0; j < 3; ++j) {
          out[3 * i + j] = mask_item_to_u8(row[j], name);
        }
      }
      return out;
    }
    throw nb::value_error(
        (std::string(name) + ": expected shape (3, 3) or (9,)").c_str());
  }
  throw nb::type_error(
      (std::string(name) +
       ": expected None, a bool/uint8/int32/int64 array, or sequence of shape "
       "(3, 3) or (9,)")
          .c_str());
}

struct PySiteEval {
  double energy = 0.0;
  double variance = 0.0;
  AtomMatrix forces;
  bool has_stress = false;
  std::array<double, 9> stress{};
};

/// Call any rgpot potential (via .evaluate(...) when available) or Python
/// callable (returning (energy, forces[, variance])).
inline PySiteEval eval_py_potential(
    nb::handle potential, const AtomMatrix &positions, nb::handle atom_types,
    const std::array<std::array<double, 3>, 3> &box, bool compute_stress) {
  auto pos_arr = matrix_to_numpy(positions);
  auto box_arr = box_to_numpy(box);
  const std::size_t n_atoms = positions.rows();

  PySiteEval out;
  if (nb::hasattr(potential, "evaluate")) {
    nb::object res = potential.attr("evaluate")(
        pos_arr, atom_types, box_arr, nb::arg("compute_stress") = compute_stress);
    if (!nb::isinstance<nb::dict>(res)) {
      throw nb::type_error(
          "potential.evaluate must return a dict with 'energy' and 'forces'");
    }
    nb::dict d = nb::cast<nb::dict>(res);
    out.energy = nb::cast<double>(d["energy"]);
    if (d.contains("variance") && !d["variance"].is_none()) {
      out.variance = nb::cast<double>(d["variance"]);
    }
    const F64 f_arr = nb::cast<F64>(d["forces"], false);
    out.forces = read_atom_matrix(f_arr, "forces");
    if (out.forces.rows() != n_atoms) {
      throw nb::value_error("forces: row count does not match atom count");
    }
    if (d.contains("stress") && !d["stress"].is_none()) {
      const F64 s_arr = nb::cast<F64>(d["stress"], false);
      out.stress = read_mat3x3_flat(s_arr, "stress");
      out.has_stress = true;
    }
    return out;
  }

  nb::object res = potential(pos_arr, atom_types, box_arr);
  if (!nb::isinstance<nb::tuple>(res)) {
    throw nb::type_error(
        "potential callable must return (energy, forces[, variance])");
  }
  nb::tuple tup = nb::cast<nb::tuple>(res);
  if (tup.size() < 2 || tup.size() > 3) {
    throw nb::value_error(
        "potential callable must return a 2-tuple or 3-tuple");
  }
  out.energy = nb::cast<double>(tup[0]);
  const F64 f_arr = nb::cast<F64>(tup[1], false);
  out.forces = read_atom_matrix(f_arr, "forces");
  if (out.forces.rows() != n_atoms) {
    throw nb::value_error("forces: row count does not match atom count");
  }
  if (tup.size() == 3 && !tup[2].is_none()) {
    out.variance = nb::cast<double>(tup[2]);
  }
  return out;
}

inline nb::dict make_eval_dict(
    const PySiteEval &site, const AtomMatrix &positions,
    const std::array<std::array<double, 3>, 3> &box,
    nb::ndarray<nb::numpy, double, nb::c_contig> gradient) {
  nb::dict out;
  out["energy"] = site.energy;
  out["gradient"] = std::move(gradient);
  out["variance"] = site.variance;
  out["positions"] = matrix_to_numpy(positions);
  out["forces"] = matrix_to_numpy(site.forces);
  out["box"] = box_to_numpy(box);
  if (site.has_stress) {
    out["stress"] = mat3x3_to_numpy(site.stress);
  } else {
    out["stress"] = nb::none();
  }
  return out;
}

} // namespace dof_detail

inline void bind_dof(nb::module_ &m) {
  using namespace rgpot::dof;
  using namespace dof_detail;

  nb::class_<FreeAtomsMap>(m, "FreeAtomsMap")
      .def(nb::init<std::size_t>(), nb::arg("n_atoms"),
           "Identity degrees-of-freedom map on 3*n_atoms Cartesian site "
           "coordinates.")
      .def_prop_ro("n_atoms", &FreeAtomsMap::nAtoms,
                   "Number of atoms in the system.")
      .def_prop_ro("n_dof", &FreeAtomsMap::nDof,
                   "Number of active degrees of freedom (3 * n_atoms).")
      .def(
          "pack",
          [](const FreeAtomsMap &self, const F64 &positions) {
            const auto pos = read_atom_matrix(positions, "positions");
            const auto q = self.pack(pos);
            return vector_to_numpy(q, {q.size()});
          },
          nb::arg("positions").noconvert(),
          "Flatten (n_atoms, 3) Cartesian positions into a 1D coordinate "
          "vector of length n_dof.")
      .def(
          "forward",
          [](const FreeAtomsMap &self, const F64 &q) {
            return matrix_to_numpy(self.forward(read_vec1d(q, "q")));
          },
          nb::arg("q").noconvert(),
          "Unpack a 1D coordinate vector of length n_dof into (n_atoms, 3) "
          "Cartesian positions.")
      .def(
          "pullback",
          [](const FreeAtomsMap &self, const F64 &forces) {
            const auto grad = self.pullback(read_atom_matrix(forces, "forces"));
            return vector_to_numpy(grad, {grad.size()});
          },
          nb::arg("forces").noconvert(),
          "Pull back (n_atoms, 3) Cartesian forces into dE/dq = -forces "
          "flattened to length n_dof.")
      .def(
          "evaluate",
          [](const FreeAtomsMap &self, nb::handle potential, const F64 &q,
             nb::handle atom_types, const F64 &box, bool compute_stress) {
            const auto pos = self.forward(read_vec1d(q, "q"));
            const auto cell = read_box3x3(box, "box");
            const auto site = eval_py_potential(potential, pos, atom_types,
                                                cell, compute_stress);
            const auto grad = self.pullback(site.forces);
            return make_eval_dict(site, pos, cell,
                                  vector_to_numpy(grad, {grad.size()}));
          },
          nb::arg("potential"), nb::arg("q").noconvert(),
          nb::arg("atom_types"), nb::arg("box").noconvert(),
          nb::arg("compute_stress") = false,
          "Evaluate a potential through the identity map and return energy, "
          "gradient, variance, site positions, site forces, box and stress.");

  nb::class_<FrozenAtomsMap>(m, "FrozenAtomsMap")
      .def(
          "__init__",
          [](FrozenAtomsMap *self, const F64 &reference_positions,
             nb::handle fixed) {
            const auto ref =
                read_atom_matrix(reference_positions, "reference_positions");
            const auto mask = read_site_mask(fixed, ref.rows(), "fixed");
            new (self) FrozenAtomsMap(ref, mask);
          },
          nb::arg("reference_positions").noconvert(), nb::arg("fixed"),
          "Frozen-atom coordinate map. fixed has shape (n_atoms,) for "
          "per-atom masks or (n_atoms, 3) for per-atom per-axis masks "
          "(matching readcon's fixed[3]).")
      .def_prop_ro("n_atoms", &FrozenAtomsMap::nAtoms,
                   "Number of atoms in the system.")
      .def_prop_ro("n_dof", &FrozenAtomsMap::nDof,
                   "Number of free Cartesian coordinate components.")
      .def_prop_ro(
          "reference_positions",
          [](const FrozenAtomsMap &self) {
            return matrix_to_numpy(self.referencePositions());
          },
          nb::rv_policy::move,
          "Reference (n_atoms, 3) Cartesian positions for frozen directions.")
      .def_prop_ro(
          "fixed_mask",
          [](const FrozenAtomsMap &self) {
            return bool_matrix_to_numpy(self.fixedMask(), self.nAtoms(), 3);
          },
          nb::rv_policy::move,
          "Boolean (n_atoms, 3) mask where True marks a frozen direction.")
      .def(
          "pack",
          [](const FrozenAtomsMap &self, const F64 &positions) {
            const auto q =
                self.pack(read_atom_matrix(positions, "positions"));
            return vector_to_numpy(q, {q.size()});
          },
          nb::arg("positions").noconvert(),
          "Extract the n_dof free Cartesian coordinates from (n_atoms, 3) "
          "positions.")
      .def(
          "forward",
          [](const FrozenAtomsMap &self, const F64 &q) {
            return matrix_to_numpy(self.forward(read_vec1d(q, "q")));
          },
          nb::arg("q").noconvert(),
          "Scatter n_dof free coordinates onto reference_positions, keeping "
          "frozen directions fixed.")
      .def(
          "pullback",
          [](const FrozenAtomsMap &self, const F64 &forces) {
            const auto grad = self.pullback(read_atom_matrix(forces, "forces"));
            return vector_to_numpy(grad, {grad.size()});
          },
          nb::arg("forces").noconvert(),
          "Pull back (n_atoms, 3) Cartesian forces into the reduced dE/dq "
          "gradient of length n_dof.")
      .def(
          "project_forces",
          [](const FrozenAtomsMap &self, const F64 &forces) {
            return matrix_to_numpy(
                self.projectForces(read_atom_matrix(forces, "forces")));
          },
          nb::arg("forces").noconvert(),
          "Return a copy of (n_atoms, 3) forces with exact 0.0 on every "
          "frozen direction.")
      .def(
          "project_gradient",
          [](const FrozenAtomsMap &self, const F64 &gradient) {
            return matrix_to_numpy(
                self.projectGradient(read_atom_matrix(gradient, "gradient")));
          },
          nb::arg("gradient").noconvert(),
          "Return a copy of an (n_atoms, 3) gradient with exact 0.0 on every "
          "frozen direction.")
      .def(
          "evaluate",
          [](const FrozenAtomsMap &self, nb::handle potential, const F64 &q,
             nb::handle atom_types, const F64 &box, bool compute_stress) {
            const auto pos = self.forward(read_vec1d(q, "q"));
            const auto cell = read_box3x3(box, "box");
            const auto site = eval_py_potential(potential, pos, atom_types,
                                                cell, compute_stress);
            const auto grad = self.pullback(site.forces);
            return make_eval_dict(site, pos, cell,
                                  vector_to_numpy(grad, {grad.size()}));
          },
          nb::arg("potential"), nb::arg("q").noconvert(),
          nb::arg("atom_types"), nb::arg("box").noconvert(),
          nb::arg("compute_stress") = false,
          "Evaluate a potential at reduced free coordinates q and return the "
          "unconstrained energy with reduced gradient of length n_dof.")
      .def(
          "evaluate_projected",
          [](const FrozenAtomsMap &self, nb::handle potential,
             const F64 &positions, nb::handle atom_types, const F64 &box,
             bool compute_stress) {
            const auto pos = read_atom_matrix(positions, "positions");
            if (pos.rows() != self.nAtoms()) {
              throw nb::value_error(
                  "positions: row count does not match n_atoms");
            }
            const auto cell = read_box3x3(box, "box");
            const auto site = eval_py_potential(potential, pos, atom_types,
                                                cell, compute_stress);
            const AtomMatrix proj_f = self.projectForces(site.forces);
            AtomMatrix proj_g(self.nAtoms(), 3);
            const double *pf = proj_f.data();
            double *pg = proj_g.data();
            const auto &mask = self.fixedMask();
            for (std::size_t k = 0; k < mask.size(); ++k) {
              pg[k] = mask[k] != 0 ? 0.0 : -pf[k];
            }
            return make_eval_dict(site, pos, cell, matrix_to_numpy(proj_g));
          },
          nb::arg("potential"), nb::arg("positions").noconvert(),
          nb::arg("atom_types"), nb::arg("box").noconvert(),
          nb::arg("compute_stress") = false,
          "Evaluate a potential at full (n_atoms, 3) positions and return the "
          "same energy with an (n_atoms, 3) gradient that is exact 0.0 on "
          "every frozen direction.");

  nb::class_<RigidBody>(m, "RigidBody")
      .def(
          "__init__",
          [](RigidBody *self, nb::handle atom_indices,
             const F64 &local_positions) {
            auto idx = read_index_list(atom_indices, "atom_indices");
            auto loc = read_vec3_list(local_positions, "local_positions");
            if (idx.empty()) {
              throw std::invalid_argument(
                  "RigidBody: atom_indices must not be empty");
            }
            if (idx.size() != loc.size()) {
              throw std::invalid_argument(
                  "RigidBody: atom_indices and local_positions lengths differ");
            }
            new (self) RigidBody{std::move(idx), std::move(loc)};
          },
          nb::arg("atom_indices"), nb::arg("local_positions").noconvert(),
          "Definition of one rigid body from system atom indices and "
          "(k, 3) body-frame offsets in Angstrom.")
      .def_static(
          "from_positions",
          [](nb::handle atom_indices, const F64 &positions, nb::handle masses) {
            const auto idx = read_index_list(atom_indices, "atom_indices");
            const auto pos = read_atom_matrix(positions, "positions");
            std::vector<double> mass_vec;
            if (!masses.is_none()) {
              const F64 m_arr = nb::cast<F64>(masses, false);
              mass_vec = read_vec1d(m_arr, "masses");
            }
            auto [body, centre] =
                RigidBody::fromPositions(idx, pos, mass_vec);
            return nb::make_tuple(std::move(body), vec3_to_numpy(centre));
          },
          nb::arg("atom_indices"), nb::arg("positions").noconvert(),
          nb::arg("masses") = nb::none(),
          "Construct a RigidBody and its initial pivot centre (mass-weighted "
          "centre of mass when masses is given, geometric centroid otherwise).")
      .def_prop_ro(
          "atom_indices",
          [](const RigidBody &self) { return self.atom_indices; },
          "System atom indices belonging to this rigid body.")
      .def_prop_ro(
          "local_positions",
          [](const RigidBody &self) {
            return vec3_list_to_numpy(self.local_positions);
          },
          nb::rv_policy::move,
          "Body-frame offsets d_a with shape (k, 3) in Angstrom.");

  nb::class_<RigidBodiesMap>(m, "RigidBodiesMap")
      .def(
          "__init__",
          [](RigidBodiesMap *self, const F64 &reference_positions,
             const std::vector<RigidBody> &bodies, nb::handle fixed_ungrouped) {
            const auto ref =
                read_atom_matrix(reference_positions, "reference_positions");
            std::vector<std::array<std::uint8_t, 3>> mask;
            if (!fixed_ungrouped.is_none()) {
              mask = read_site_mask(fixed_ungrouped, ref.rows(),
                                    "fixed_ungrouped");
            }
            new (self) RigidBodiesMap(ref, bodies, mask);
          },
          nb::arg("reference_positions").noconvert(), nb::arg("bodies"),
          nb::arg("fixed_ungrouped") = nb::none(),
          "Rigid-body degrees-of-freedom map: 6 coordinates (centre, rotvec) "
          "per rigid body plus any free ungrouped site coordinates.")
      .def_static(
          "rotation_matrix",
          [](const F64 &rotvec) {
            return mat3x3_to_numpy(
                RigidBodiesMap::rotationMatrix(read_vec3(rotvec, "rotvec")));
          },
          nb::arg("rotvec").noconvert(),
          "SO(3) exponential map R(theta) = exp([theta]_x), shape (3, 3).")
      .def_static(
          "left_jacobian",
          [](const F64 &rotvec) {
            return mat3x3_to_numpy(
                RigidBodiesMap::leftJacobian(read_vec3(rotvec, "rotvec")));
          },
          nb::arg("rotvec").noconvert(),
          "SO(3) left Jacobian J_L(theta), shape (3, 3).")
      .def_prop_ro("n_atoms", &RigidBodiesMap::nAtoms,
                   "Total number of atoms in the system.")
      .def_prop_ro("n_bodies", &RigidBodiesMap::nBodies,
                   "Number of rigid bodies.")
      .def_prop_ro("n_free_ungrouped", &RigidBodiesMap::nFreeUngrouped,
                   "Number of free ungrouped Cartesian coordinate components.")
      .def_prop_ro("n_dof", &RigidBodiesMap::nDof,
                   "Total degrees of freedom (6 * n_bodies + n_free_ungrouped).")
      .def(
          "pack",
          [](const RigidBodiesMap &self, const F64 &centres, const F64 &rotvecs,
             nb::handle positions) {
            const auto c = read_vec3_list(centres, "centres");
            const auto r = read_vec3_list(rotvecs, "rotvecs");
            AtomMatrix pos_storage;
            const AtomMatrix *pos_ptr = nullptr;
            if (!positions.is_none()) {
              const F64 p_arr = nb::cast<F64>(positions, false);
              pos_storage = read_atom_matrix(p_arr, "positions");
              pos_ptr = &pos_storage;
            }
            const auto q = self.pack(c, r, pos_ptr);
            return vector_to_numpy(q, {q.size()});
          },
          nb::arg("centres").noconvert(), nb::arg("rotvecs").noconvert(),
          nb::arg("positions") = nb::none(),
          "Pack body centres (n_bodies, 3), rotation vectors (n_bodies, 3) "
          "and optional (n_atoms, 3) ungrouped positions into a flat vector.")
      .def(
          "forward",
          [](const RigidBodiesMap &self, const F64 &q) {
            return matrix_to_numpy(self.forward(read_vec1d(q, "q")));
          },
          nb::arg("q").noconvert(),
          "Place all rigid-body and ungrouped atoms at Cartesian sites "
          "(n_atoms, 3).")
      .def(
          "pullback_body_forces",
          [](const RigidBodiesMap &self, const F64 &q, const F64 &forces) {
            const auto bf = self.pullbackBodyForces(
                read_vec1d(q, "q"), read_atom_matrix(forces, "forces"));
            nb::dict out;
            out["forces"] = vec3_list_to_numpy(bf.forces);
            out["torques"] = vec3_list_to_numpy(bf.torques);
            out["rotvec_gradients"] = vec3_list_to_numpy(bf.rotvec_gradients);
            out["free_gradients"] =
                vector_to_numpy(bf.free_gradients, {bf.free_gradients.size()});
            return out;
          },
          nb::arg("q").noconvert(), nb::arg("forces").noconvert(),
          "Pull back site forces into per-body net forces, spatial torques, "
          "exact dE/dtheta rotation-vector gradients and free ungrouped "
          "gradients.")
      .def(
          "pullback",
          [](const RigidBodiesMap &self, const F64 &q, const F64 &forces) {
            const auto grad = self.pullback(
                read_vec1d(q, "q"), read_atom_matrix(forces, "forces"));
            return vector_to_numpy(grad, {grad.size()});
          },
          nb::arg("q").noconvert(), nb::arg("forces").noconvert(),
          "Pull back site forces into the flat gradient dE/dq of length n_dof.")
      .def(
          "evaluate",
          [](const RigidBodiesMap &self, nb::handle potential, const F64 &q,
             nb::handle atom_types, const F64 &box, bool compute_stress) {
            const auto q_vec = read_vec1d(q, "q");
            const auto pos = self.forward(q_vec);
            const auto cell = read_box3x3(box, "box");
            const auto site = eval_py_potential(potential, pos, atom_types,
                                                cell, compute_stress);
            const auto bf = self.pullbackBodyForces(q_vec, site.forces);
            const auto grad = self.pullback(q_vec, site.forces);
            nb::dict out = make_eval_dict(
                site, pos, cell, vector_to_numpy(grad, {grad.size()}));
            out["body_forces"] = vec3_list_to_numpy(bf.forces);
            out["body_torques"] = vec3_list_to_numpy(bf.torques);
            out["body_rotvec_gradients"] =
                vec3_list_to_numpy(bf.rotvec_gradients);
            return out;
          },
          nb::arg("potential"), nb::arg("q").noconvert(),
          nb::arg("atom_types"), nb::arg("box").noconvert(),
          nb::arg("compute_stress") = false,
          "Evaluate a potential at rigid-body coordinates q and return energy, "
          "flat gradient dE/dq, body_forces, body_torques, "
          "body_rotvec_gradients, site positions, site forces, box and stress.");

  nb::class_<VariableCellMap>(m, "VariableCellMap")
      .def(
          "__init__",
          [](VariableCellMap *self, const F64 &reference_positions,
             const F64 &reference_box, nb::handle fixed_sites,
             nb::handle fixed_cell) {
            const auto ref =
                read_atom_matrix(reference_positions, "reference_positions");
            const auto box = read_box3x3(reference_box, "reference_box");
            std::vector<std::array<std::uint8_t, 3>> site_mask;
            if (!fixed_sites.is_none()) {
              site_mask =
                  read_site_mask(fixed_sites, ref.rows(), "fixed_sites");
            }
            const auto cell_mask = read_cell_mask(fixed_cell, "fixed_cell");
            new (self) VariableCellMap(ref, box, site_mask, cell_mask);
          },
          nb::arg("reference_positions").noconvert(),
          nb::arg("reference_box").noconvert(),
          nb::arg("fixed_sites") = nb::none(),
          nb::arg("fixed_cell") = nb::none(),
          "Variable-cell degrees-of-freedom map over fractional site "
          "coordinates s (r_i = s_i H) and row-major 3x3 cell H.")
      .def_prop_ro("n_atoms", &VariableCellMap::nAtoms,
                   "Number of atoms in the system.")
      .def_prop_ro("n_free_site_dof", &VariableCellMap::nFreeSiteDof,
                   "Number of active fractional site coordinate components.")
      .def_prop_ro("n_free_cell_dof", &VariableCellMap::nFreeCellDof,
                   "Number of active cell matrix components.")
      .def_prop_ro("n_dof", &VariableCellMap::nDof,
                   "Total degrees of freedom (n_free_site_dof + "
                   "n_free_cell_dof).")
      .def(
          "pack",
          [](const VariableCellMap &self, const F64 &positions,
             const F64 &box) {
            const auto q = self.pack(read_atom_matrix(positions, "positions"),
                                     read_box3x3(box, "box"));
            return vector_to_numpy(q, {q.size()});
          },
          nb::arg("positions").noconvert(), nb::arg("box").noconvert(),
          "Pack Cartesian (n_atoms, 3) positions and (3, 3) cell matrix into "
          "active fractional-site and cell variables.")
      .def(
          "forward",
          [](const VariableCellMap &self, const F64 &q) {
            const SiteGeometry geom = self.forward(read_vec1d(q, "q"));
            return nb::make_tuple(matrix_to_numpy(geom.positions),
                                  box_to_numpy(geom.box));
          },
          nb::arg("q").noconvert(),
          "Map active (s, H) variables to Cartesian (positions, box).")
      .def(
          "pullback",
          [](const VariableCellMap &self, const F64 &q, const F64 &forces,
             const F64 &stress) {
            const auto grad = self.pullback(
                read_vec1d(q, "q"), read_atom_matrix(forces, "forces"),
                read_mat3x3_flat(stress, "stress"));
            return vector_to_numpy(grad, {grad.size()});
          },
          nb::arg("q").noconvert(), nb::arg("forces").noconvert(),
          nb::arg("stress").noconvert(),
          "Pull back (n_atoms, 3) forces and (3, 3) Cauchy stress into "
          "(dE/ds, dE/dH).")
      .def(
          "evaluate",
          [](const VariableCellMap &self, nb::handle potential, const F64 &q,
             nb::handle atom_types) {
            const auto q_vec = read_vec1d(q, "q");
            const SiteGeometry geom = self.forward(q_vec);
            const bool need_stress = self.nFreeCellDof() > 0;
            const auto site = eval_py_potential(potential, geom.positions,
                                                atom_types, geom.box,
                                                need_stress);
            if (need_stress && !site.has_stress) {
              throw std::runtime_error(
                  "VariableCellMap::evaluate: potential did not return Cauchy "
                  "stress");
            }
            const auto grad = self.pullback(q_vec, site.forces, site.stress);
            return make_eval_dict(site, geom.positions, geom.box,
                                  vector_to_numpy(grad, {grad.size()}));
          },
          nb::arg("potential"), nb::arg("q").noconvert(), nb::arg("atom_types"),
          "Evaluate a potential with stress enabled and pull back forces and "
          "Cauchy stress into exact (dE/ds, dE/dH).");
}

} // namespace rgpot::pybind
