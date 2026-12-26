// MIT License
// Copyright 2023--present rgpot developers
//
// GromacsPot and OpenMMPot take a zero cell vector as an open direction
// and reject a non-finite cell before the
// orthorhombic branch. A singular skew cell is rejected after that
// branch, before the neighbour list and before a native engine.

#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <limits>
#include <string>
#include <system_error>
#include <vector>

#include <catch2/catch_all.hpp>

#include "rgpot/ExternalPot/ExternalPot.hpp"
#include "rgpot/LennardJones/LJPot.hpp"
#include "rgpot/nlist/MinimumImage.hpp"
#include "rgpot/nlist/Neighbours.hpp"

namespace {

constexpr const char *kRefused = "rgpot_md_native_force failed: native "
                                 "Lennard-Jones rejected the geometry";

std::array<double, 9> diagonal(double x, double y, double z) {
  return {x, 0.0, 0.0, 0.0, y, 0.0, 0.0, 0.0, z};
}

double stored_det(const std::array<double, 9> &box) {
  const double *b = box.data();
  return b[0] * (b[4] * b[8] - b[5] * b[7]) -
         b[1] * (b[3] * b[8] - b[5] * b[6]) +
         b[2] * (b[3] * b[7] - b[4] * b[6]);
}

double roundoff_limit(const std::array<double, 9> &box) {
  const double *b = box.data();
  const double n0 = std::hypot(b[0], b[1], b[2]);
  const double n1 = std::hypot(b[3], b[4], b[5]);
  const double n2 = std::hypot(b[6], b[7], b[8]);
  constexpr double k_roundoff = 32.0;
  const double eps = std::numeric_limits<double>::epsilon();
  return (k_roundoff * eps) * ((n0 * n1) * n2);
}

std::array<double, 9> scaled_unit_tri(double scale) {
  const double unit[9] = {4.0, 0.2, 0.1, 0.3, 5.0, -0.2, 0.1, -0.3, 6.0};
  std::array<double, 9> out{};
  for (int k = 0; k < 9; ++k) {
    out[static_cast<std::size_t>(k)] = scale * unit[k];
  }
  return out;
}

double normalized_det(const std::array<double, 9> &box) {
  double rows[9];
  const double *b = box.data();
  for (int row = 0; row < 3; ++row) {
    const int i = 3 * row;
    const double maxabs = std::max(
        std::abs(b[i]), std::max(std::abs(b[i + 1]), std::abs(b[i + 2])));
    if (!(maxabs > 0.0) || !std::isfinite(maxabs)) {
      return std::numeric_limits<double>::quiet_NaN();
    }
    const double x = b[i] / maxabs;
    const double y = b[i + 1] / maxabs;
    const double z = b[i + 2] / maxabs;
    const double norm = std::hypot(x, y, z);
    if (!(norm > 0.0) || !std::isfinite(norm)) {
      return std::numeric_limits<double>::quiet_NaN();
    }
    rows[i] = x / norm;
    rows[i + 1] = y / norm;
    rows[i + 2] = z / norm;
  }
  return rows[0] * (rows[4] * rows[8] - rows[5] * rows[7]) -
         rows[1] * (rows[3] * rows[8] - rows[5] * rows[6]) +
         rows[2] * (rows[3] * rows[7] - rows[4] * rows[6]);
}

double inf_norm(const std::array<double, 9> &box) {
  const double *b = box.data();
  double norm = 0.0;
  for (int row = 0; row < 3; ++row) {
    const int i = 3 * row;
    const double sum =
        (std::abs(b[i]) + std::abs(b[i + 1])) + std::abs(b[i + 2]);
    if (sum > norm) {
      norm = sum;
    }
  }
  return norm;
}

bool row_is_zero(const std::array<double, 9> &box) {
  const double *b = box.data();
  for (int row = 0; row < 3; ++row) {
    const int i = 3 * row;
    if (std::hypot(b[i], b[i + 1], b[i + 2]) == 0.0) {
      return true;
    }
  }
  return false;
}

template <typename Pot>
rgpot::ForceOut evaluate(Pot &pot, std::size_t n,
                         const std::array<double, 9> &box,
                         std::vector<double> &forces,
                         bool compute_stress = false) {
  const double pos[] = {0.0, 0.0, 0.0, 2.7, 0.0, 0.0};
  const int types[] = {18, 18};
  forces.assign(3 * n, 0.0);
  rgpot::ForceInput in{n, pos, types, box.data(), compute_stress};
  rgpot::ForceOut out{};
  out.F = forces.data();
  pot.forceImpl(in, &out);
  return out;
}

template <typename Pot> void require_rejection(Pot &pot) {
  std::vector<double> forces;
  const double inf = std::numeric_limits<double>::infinity();
  const double nan = std::numeric_limits<double>::quiet_NaN();
  const std::array<std::array<double, 9>, 9> nonfinite = {{
      diagonal(inf, 5.0, 5.0),
      diagonal(5.0, inf, 5.0),
      diagonal(5.0, 5.0, inf),
      diagonal(inf, inf, inf),
      diagonal(inf, 0.0, 0.0),
      diagonal(-inf, 5.0, 5.0),
      diagonal(nan, 5.0, 5.0),
      diagonal(5.0, nan, 5.0),
      diagonal(5.0, 5.0, nan),
  }};
  for (const auto &box : nonfinite) {
    REQUIRE_THROWS_WITH(evaluate(pot, 2, box, forces),
                        "periodic cell must be finite");
  }
  std::array<double, 9> skew_nan = diagonal(10.0, 10.0, 10.0);
  skew_nan[1] = nan;
  REQUIRE_THROWS_WITH(evaluate(pot, 2, skew_nan, forces),
                      "periodic cell must be finite");

  const auto alone = evaluate(pot, 1, diagonal(inf, 5.0, 5.0), forces);
  REQUIRE(alone.has_stress == 0);

  const std::array<double, 9> zero_row = {
      1e200, 1e200, 1e200, 1e200, -1e200, 1e200, 0.0, 0.0, 0.0};
  // A zero row is an open direction, so the other two are the cell. Their
  // squared lengths overflow, and the call is refused for them before the
  // gate and before a native engine.
  REQUIRE(row_is_zero(zero_row));
  REQUIRE(std::isfinite(stored_det(zero_row)));
  REQUIRE(stored_det(zero_row) == 0.0);
  REQUIRE(!std::isfinite(roundoff_limit(zero_row)));
  REQUIRE(!(std::abs(stored_det(zero_row)) <= roundoff_limit(zero_row)));
  REQUIRE(!std::isfinite(normalized_det(zero_row)));
  REQUIRE(std::isfinite(inf_norm(zero_row)));
  REQUIRE_THROWS_WITH(evaluate(pot, 2, zero_row, forces),
                      "a periodic cell vector is zero or not finite");
  const std::array<double, 9> scaled_zero = {1e200, 0.0, 0.0, 2e200, 0.0,
                                             0.0,   0.0, 0.0, 0.0};
  REQUIRE(row_is_zero(scaled_zero));
  REQUIRE(std::isfinite(stored_det(scaled_zero)));
  REQUIRE(stored_det(scaled_zero) == 0.0);
  REQUIRE(!std::isfinite(roundoff_limit(scaled_zero)));
  REQUIRE(!(std::abs(stored_det(scaled_zero)) <= roundoff_limit(scaled_zero)));
  REQUIRE(!std::isfinite(normalized_det(scaled_zero)));
  REQUIRE(std::isfinite(inf_norm(scaled_zero)));
  REQUIRE_THROWS_WITH(evaluate(pot, 2, scaled_zero, forces),
                      "a periodic cell vector is zero or not finite");
  // No row is zero. The stored determinant is infinite and the roundoff
  // limit is finite. The row-normalized determinant is finite and larger
  // than the bound, and the infinity norm is finite, so the gate accepts
  // the cell. The MinimumImage constructor rejects it with periodic cell
  // must be nonsingular. The neighbour list is not what raises that
  // message.
  const std::array<double, 9> nonfinite_det = {
      1e-200, 0.0, 0.0, 0.0, 0.0, 1e200, 0.0, 1e200, 0.0};
  const double bound = 32.0 * std::numeric_limits<double>::epsilon();
  REQUIRE(!row_is_zero(nonfinite_det));
  REQUIRE(std::isinf(stored_det(nonfinite_det)));
  REQUIRE(std::isfinite(roundoff_limit(nonfinite_det)));
  REQUIRE(!(std::abs(stored_det(nonfinite_det)) <=
            roundoff_limit(nonfinite_det)));
  REQUIRE(std::isfinite(normalized_det(nonfinite_det)));
  REQUIRE(std::abs(normalized_det(nonfinite_det)) > bound);
  REQUIRE(std::isfinite(inf_norm(nonfinite_det)));
  REQUIRE_THROWS_WITH(evaluate(pot, 2, nonfinite_det, forces),
                      "periodic cell must be nonsingular");
  const auto alone_det = evaluate(pot, 1, nonfinite_det, forces);
  REQUIRE(alone_det.has_stress == 0);
  const std::array<double, 9> rank1 = {1.0, 2.0, 3.0, 2.0, 4.0,
                                       6.0, 3.0, 6.0, 9.0};
  REQUIRE_THROWS_WITH(evaluate(pot, 2, rank1, forces),
                      "periodic cell must be nonsingular");
  std::array<double, 9> huge{};
  huge.fill(1e200);
  // The stored determinant is not a number and the row-normalized
  // determinant is zero. No row is zero and the infinity norm is finite.
  // The comparison rejects the cell. Without it the cell raises
  // linkcell: singular or non-positive cell and LJPot, GromacsPot and
  // OpenMMPot return no energy. LJPot does not apply the comparison.
  REQUIRE(!row_is_zero(huge));
  REQUIRE(std::isnan(stored_det(huge)));
  REQUIRE(normalized_det(huge) == 0.0);
  REQUIRE(std::isfinite(inf_norm(huge)));
  REQUIRE(!std::isfinite(roundoff_limit(huge)));
  REQUIRE(!(std::abs(stored_det(huge)) <= roundoff_limit(huge)));
  REQUIRE_THROWS_WITH(evaluate(pot, 2, huge, forces),
                      "periodic cell must be nonsingular");
  const auto turned = evaluate(pot, 2, diagonal(-5.0, 0.0, 5.0), forces);
  const auto turned_wide =
      evaluate(pot, 2, diagonal(-5.0, 60.0, 5.0), forces);
  REQUIRE_THAT(turned.energy,
               Catch::Matchers::WithinAbs(turned_wide.energy, 1e-13));
  REQUIRE(turned.has_stress == 0);

  const auto zero = evaluate(pot, 2, diagonal(0.0, 0.0, 0.0), forces);
  REQUIRE(zero.has_stress == 0);
  const auto edge = evaluate(pot, 2, diagonal(0.0, 5.0, 5.0), forces);
  // Twice the cutoff of 8 is 16. A 10 Angstrom cell also contains the
  // image at 7.3 Angstrom, so this comparison uses a cell wider than that.
  const auto good = evaluate(pot, 2, diagonal(20.0, 22.0, 24.0), forces, true);
  // An orthorhombic zero row is not singular. It is an open direction, so
  // the energy is that of a cell too long there for an image, and the
  // volume is not positive so there is no stress.
  const auto open = evaluate(pot, 2, diagonal(60.0, 5.0, 5.0), forces);
  REQUIRE_THAT(edge.energy, Catch::Matchers::WithinAbs(open.energy, 1e-13));
  REQUIRE(edge.energy < good.energy);
  REQUIRE(edge.has_stress == 0);
  REQUIRE(good.has_stress == 1);
  REQUIRE(std::isfinite(good.energy));

  // With cutoff 8 and skin 1, atoms at 0 and 2.7, linkcell returns
  // linked-cell mesh is too fine and the ordinary energy is the
  // all-pairs walk. The unit triangle still bins at 470 and the mesh
  // is too fine at 471. It still bins at 100 and is too fine at 500,
  // and through 1e20. The row-shear cell still bins at 2313 and the
  // mesh is too fine at 2314. It still bins at 2000 and is too fine at
  // 3000, and through 1e20. The volume is finite, so a call that
  // sets compute_stress reports stress.
  const auto tri_large = scaled_unit_tri(1e20);
  REQUIRE(std::isfinite(stored_det(tri_large)));
  REQUIRE(std::abs(normalized_det(tri_large)) > bound);
  REQUIRE(std::isfinite(inf_norm(tri_large)));
  const auto large_scale = evaluate(pot, 2, tri_large, forces, true);
  REQUIRE(large_scale.energy == good.energy);
  REQUIRE(std::isfinite(large_scale.energy));
  REQUIRE(large_scale.has_stress == 1);
  const double row_unit[9] = {1.0, 0.1, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0};
  std::array<double, 9> row_large{};
  for (int k = 0; k < 9; ++k) {
    row_large[static_cast<std::size_t>(k)] = row_unit[k] * 1e20;
  }
  const auto row_out = evaluate(pot, 2, row_large, forces, true);
  REQUIRE(row_out.energy == good.energy);
  REQUIRE(row_out.has_stress == 1);
  const auto wide = diagonal(1e8, 1e8, 1e8);
  const auto wide_out = evaluate(pot, 2, wide, forces, true);
  REQUIRE(wide_out.energy == good.energy);
  REQUIRE(std::isfinite(wide_out.energy));
  REQUIRE(wide_out.has_stress == 1);

  // The gate accepts a scale of 1e200. The neighbour list does not.
  const auto tri_huge = scaled_unit_tri(1e200);
  REQUIRE(std::isnan(stored_det(tri_huge)));
  REQUIRE(std::abs(normalized_det(tri_huge)) > bound);
  REQUIRE(std::isfinite(inf_norm(tri_huge)));
  REQUIRE_THROWS_WITH(evaluate(pot, 2, tri_huge, forces),
                      "linkcell: singular or non-positive cell");

  // The same cell scaled by 1e-110 is not singular. Atoms at 0 and 2.7
  // sit many images away, so the list reports the image index. Atoms
  // inside the cell run, and the energy is not finite.
  const auto tri_tiny = scaled_unit_tri(1e-110);
  REQUIRE(stored_det(tri_tiny) == 0.0);
  REQUIRE(std::abs(normalized_det(tri_tiny)) > bound);
  REQUIRE(std::isfinite(inf_norm(tri_tiny)));
  REQUIRE_THROWS_WITH(evaluate(pot, 2, tri_tiny, forces),
                      "periodic image index is out of range");
  const double inside[] = {0.0,
                           0.0,
                           0.0,
                           0.3 * tri_tiny[0],
                           0.3 * tri_tiny[1],
                           0.3 * tri_tiny[2]};
  const int types[] = {18, 18};
  forces.assign(6, 0.0);
  rgpot::ForceInput tiny_in{2, inside, types, tri_tiny.data()};
  rgpot::ForceOut tiny_out{};
  tiny_out.F = forces.data();
  REQUIRE_NOTHROW(pot.forceImpl(tiny_in, &tiny_out));
  REQUIRE(!std::isfinite(tiny_out.energy));
  REQUIRE(tiny_out.has_stress == 0);

  // No zero row, stored determinant 0, roundoff limit NaN, and the
  // infinity norm is not finite. The call rejects before the list.
  const std::array<double, 9> mild = {1e-170, 0.0, 0.0, 0.0,   1e-170,
                                      0.0,    1.3e308, 1.3e308, 0.0};
  REQUIRE(!row_is_zero(mild));
  REQUIRE(stored_det(mild) == 0.0);
  REQUIRE(!std::isfinite(roundoff_limit(mild)));
  REQUIRE(!std::isfinite(inf_norm(mild)));
  REQUIRE_THROWS_WITH(evaluate(pot, 2, mild, forces),
                      "periodic cell must be nonsingular");

  // The roundoff limit is finite and the row-normalized determinant is
  // larger than the bound. The infinity-norm check rejects it. The
  // message is periodic cell must be nonsingular. MinimumImage
  // constructs this cell and invertCell throws that message, so the
  // in-process call still throws it when the check is absent. The
  // native assertion is the one that discriminates the check.
  const std::array<double, 9> extreme = {1e-170, 0.0,    0.0,   0.0, 1e-170,
                                         0.0,    1e308, 1e308, 1e308};
  REQUIRE(!row_is_zero(extreme));
  REQUIRE(std::isfinite(stored_det(extreme)));
  REQUIRE(std::isfinite(roundoff_limit(extreme)));
  REQUIRE(std::abs(normalized_det(extreme)) > bound);
  REQUIRE(!std::isfinite(inf_norm(extreme)));
  REQUIRE_THROWS_WITH(evaluate(pot, 2, extreme, forces),
                      "periodic cell must be nonsingular");

  // Finite entries whose absolute row sum overflows. The normalized
  // determinant stays above the bound. The infinity-norm check rejects
  // the cell. The MinimumImage constructor throws the same message, so
  // the in-process call still throws it when the check is absent. The
  // native assertion is the one that discriminates the check.
  const double row_shape[9] = {1.0, 0.1, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0};
  const double off_shape[9] = {1.0, 1.0, 0.0, 0.0, 1.0, 1.0, 0.0, 0.0, 1.0};
  std::array<double, 9> row_overflow{};
  std::array<double, 9> off_overflow{};
  for (int k = 0; k < 9; ++k) {
    row_overflow[static_cast<std::size_t>(k)] = row_shape[k] * 1.7e308;
    off_overflow[static_cast<std::size_t>(k)] = off_shape[k] * 1e308;
  }
  for (const auto &box : {row_overflow, off_overflow}) {
    for (const double entry : box) {
      REQUIRE(std::isfinite(entry));
    }
    REQUIRE(!std::isfinite(inf_norm(box)));
    REQUIRE(std::isfinite(normalized_det(box)));
    REQUIRE(std::abs(normalized_det(box)) > bound);
    REQUIRE_THROWS_WITH(evaluate(pot, 2, box, forces),
                        "periodic cell must be nonsingular");
  }

  // Positive volume, and the normalized determinant is above the bound,
  // so the gate accepts the cell. The call raises periodic cell is too
  // ill conditioned to bin.
  const std::array<double, 9> ill = {1.0, 0.0, 0.0, 1.0, 1e-10,
                                     0.0, 0.0, 0.0, 1.0};
  REQUIRE(stored_det(ill) > 0.0);
  REQUIRE(std::abs(normalized_det(ill)) > bound);
  REQUIRE_THROWS_WITH(evaluate(pot, 2, ill, forces),
                      "periodic cell is too ill conditioned to bin");
}

std::array<double, 9> scale_shape(const double shape[9], double scale) {
  std::array<double, 9> out{};
  for (int k = 0; k < 9; ++k) {
    out[static_cast<std::size_t>(k)] = shape[k] * scale;
  }
  return out;
}

std::string native_engine_path() {
  std::error_code ec;
  const std::filesystem::path exe =
      std::filesystem::read_symlink("/proc/self/exe", ec);
  if (ec) {
    return {};
  }
  const std::filesystem::path name = "libnative_lj_engine.so";
  const std::filesystem::path dir = exe.parent_path();
  const std::filesystem::path candidates[] = {
      dir / name,
      dir / ".." / "engines" / name,
      dir / "engines" / name,
  };
  for (const std::filesystem::path &candidate : candidates) {
    if (std::filesystem::is_regular_file(candidate)) {
      const std::filesystem::path canonical =
          std::filesystem::canonical(candidate, ec);
      if (!ec) {
        return canonical.string();
      }
    }
  }
  return {};
}

template <typename Pot>
void require_overflow_scale(Pot &pot, const std::array<double, 9> &box,
                            const char *message) {
  const double bound = 32.0 * std::numeric_limits<double>::epsilon();
  REQUIRE(std::isfinite(normalized_det(box)));
  REQUIRE(std::abs(normalized_det(box)) > bound);
  REQUIRE(std::isfinite(inf_norm(box)));
  REQUIRE(!std::isfinite(stored_det(box)));
  std::vector<double> forces;
  REQUIRE_THROWS_WITH(evaluate(pot, 2, box, forces), message);
}

template <typename Pot>
void require_overflowing_scales(Pot &pot, const char *message) {
  const double row_shear[9] = {1.0, 0.1, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0};
  const double shear[9] = {1.0, 1e-6, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0};
  const double shear_tiny[9] = {1.0, 1e-12, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0};
  const double percent[9] = {1.0, 0.01, 0.0, 0.01, 1.0, 0.01, 0.0, 0.01, 1.0};
  const double lower[9] = {1.0, 0.0, 0.0, 0.1, 1.0, 0.0, 0.0, 0.1, 1.0};
  const double tri[9] = {2.0, 0.1, 0.05, 0.0, 3.0, 0.2, 0.0, 0.0, 4.0};
  const double off[9] = {1.0, 1.0, 0.0, 0.0, 1.0, 1.0, 0.0, 0.0, 1.0};
  const double tiny_scales[] = {1e103, 1e104, 1e105, 1e106,
                                1e107, 1e108, 1e109, 1e110};
  require_overflow_scale(pot, scale_shape(row_shear, 1e103), message);
  require_overflow_scale(pot, scale_shape(row_shear, 1e200), message);
  REQUIRE(normalized_det(scale_shape(row_shear, 1e103)) ==
          normalized_det(scale_shape(row_shear, 1e200)));
  require_overflow_scale(pot, scale_shape(shear, 1e103), message);
  require_overflow_scale(pot, scale_shape(shear, 1e106), message);
  require_overflow_scale(pot, scale_shape(shear, 1e200), message);
  for (const double scale : tiny_scales) {
    require_overflow_scale(pot, scale_shape(shear_tiny, scale), message);
  }
  require_overflow_scale(pot, scale_shape(percent, 1e103), message);
  require_overflow_scale(pot, scale_shape(lower, 1e103), message);
  require_overflow_scale(pot, scale_shape(tri, 1e120), message);
  require_overflow_scale(pot, scale_shape(off, 1e200), message);
}

template <typename Pot>
void require_native_clauses(Pot &pot, double reference, const char *message) {
  std::vector<double> forces;
  const double bound = 32.0 * std::numeric_limits<double>::epsilon();
  const std::array<double, 9> zero_row = {
      1e200, 1e200, 1e200, 1e200, -1e200, 1e200, 0.0, 0.0, 0.0};
  const std::array<double, 9> scaled_zero = {1e200, 0.0, 0.0, 2e200, 0.0,
                                             0.0,   0.0, 0.0, 0.0};
  const std::array<double, 9> finite_zero = {0.0, 0.0, 0.0, 1.0, 0.0,
                                             0.0, 0.0, 1.0, 0.0};
  const std::array<double, 9> extreme = {1e-170, 0.0,    0.0,   0.0, 1e-170,
                                         0.0,    1e308, 1e308, 1e308};
  const std::array<double, 9> mixed = {1e-200, 0.0, 0.0, 0.0, 0.0,
                                      1e200,  0.0, 1e200, 0.0};
  REQUIRE_THROWS_WITH(evaluate(pot, 2, zero_row, forces),
                      "a periodic cell vector is zero or not finite");
  REQUIRE_THROWS_WITH(evaluate(pot, 2, scaled_zero, forces),
                      "a periodic cell vector is zero or not finite");
  const std::array<double, 9> finite_wide = {0.0, 0.0, 60.0, 1.0, 0.0,
                                             0.0, 0.0, 1.0,  0.0};
  const auto slab = evaluate(pot, 2, finite_zero, forces);
  const auto slab_wide = evaluate(pot, 2, finite_wide, forces);
  REQUIRE_THAT(slab.energy, Catch::Matchers::WithinRel(slab_wide.energy, 1e-13));
  REQUIRE(slab.has_stress == 0);
  REQUIRE(std::abs(normalized_det(extreme)) > bound);
  REQUIRE(!std::isfinite(inf_norm(extreme)));
  REQUIRE_THROWS_WITH(evaluate(pot, 2, extreme, forces),
                      "periodic cell must be nonsingular");
  REQUIRE(std::isinf(stored_det(mixed)));
  REQUIRE(std::abs(normalized_det(mixed)) > bound);
  REQUIRE(std::isfinite(inf_norm(mixed)));
  REQUIRE_THROWS_WITH(evaluate(pot, 2, mixed, forces),
                      kRefused);
  REQUIRE_THROWS_AS(evaluate(pot, 2, mixed, forces), std::runtime_error);
  const double row_shape[9] = {1.0, 0.1, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0};
  const double off_shape[9] = {1.0, 1.0, 0.0, 0.0, 1.0, 1.0, 0.0, 0.0, 1.0};
  for (const auto &box : {scale_shape(row_shape, 1.7e308),
                          scale_shape(off_shape, 1e308)}) {
    for (const double entry : box) {
      REQUIRE(std::isfinite(entry));
    }
    REQUIRE(!std::isfinite(inf_norm(box)));
    REQUIRE(std::abs(normalized_det(box)) > bound);
    REQUIRE_THROWS_WITH(evaluate(pot, 2, box, forces),
                        "periodic cell must be nonsingular");
  }
  // Ordinary positions in the 1e-110 cell. The gate accepts it. A native
  // engine reports that the force call failed.
  const auto tiny = scaled_unit_tri(1e-110);
  REQUIRE(stored_det(tiny) == 0.0);
  REQUIRE(std::isfinite(inf_norm(tiny)));
  REQUIRE(std::abs(normalized_det(tiny)) > bound);
  REQUIRE_THROWS_WITH(evaluate(pot, 2, tiny, forces),
                      kRefused);
  const auto alone = evaluate(pot, 1, zero_row, forces);
  REQUIRE(alone.has_stress == 0);
  const auto tri_large = scaled_unit_tri(1e20);
  std::vector<double> large_forces;
  const auto large_scale = evaluate(pot, 2, tri_large, large_forces);
  REQUIRE(large_scale.energy == reference);
  REQUIRE(large_scale.has_stress == 0);
  const auto ortho_zero = diagonal(0.0, 5.0, 5.0);
  const auto native_zero = evaluate(pot, 2, ortho_zero, forces);
  const auto native_open = evaluate(pot, 2, diagonal(60.0, 5.0, 5.0), forces);
  REQUIRE_THAT(native_zero.energy,
               Catch::Matchers::WithinAbs(native_open.energy, 1e-13));
  REQUIRE(native_zero.has_stress == 0);
  const auto wide = diagonal(1e8, 1e8, 1e8);
  const auto native_wide = evaluate(pot, 2, wide, forces);
  REQUIRE(native_wide.energy == reference);
  REQUIRE(native_wide.has_stress == 0);
  require_overflowing_scales(pot, message);
}

} // namespace

TEST_CASE("Gromacs and OpenMM reject a non-finite or singular skew cell",
          "[external][cell]") {
  rgpot::ExternalLjConfig config;
  rgpot::GromacsPot gromacs(config);
  rgpot::OpenMMPot openmm(config);
  require_rejection(gromacs);
  require_rejection(openmm);

  std::vector<double> forces;
  const auto reference =
      evaluate(gromacs, 2, diagonal(10.0, 11.0, 12.0), forces, true);
  REQUIRE(std::isfinite(reference.energy));
  REQUIRE(reference.has_stress == 1);
  const auto openmm_reference =
      evaluate(openmm, 2, diagonal(10.0, 11.0, 12.0), forces);
  REQUIRE(openmm_reference.energy == reference.energy);
  // The native clauses compare cells wider than twice the cutoff.
  // That energy is one image, so the reference is a cell of that width.
  const auto wide_reference =
      evaluate(gromacs, 2, diagonal(20.0, 22.0, 24.0), forces, true);

  require_overflowing_scales(gromacs,
                             "linkcell: singular or non-positive cell");
  require_overflowing_scales(openmm,
                             "linkcell: singular or non-positive cell");

  // The neighbour update with cutoff 8 and skin 1, atoms at 0 and
  // 2.7. tookEveryPair is the all-pairs walk: linkcell returned
  // linked-cell mesh is too fine and the grid was not read. The unit
  // triangle still bins at 470 and walks every pair at 471. It still
  // bins at 100 and walks every pair at 500 and at 1e20. The
  // row-shear cell still bins at 2313 and walks every pair at 2314.
  // It still bins at 2000 and walks every pair at 3000 and at 1e20.
  // An orthorhombic edge of 1e8 walks every pair as well.
  {
    const double pos[] = {0.0, 0.0, 0.0, 2.7, 0.0, 0.0};
    const double row[9] = {1.0, 0.1, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0};
    auto walk = [&](const std::array<double, 9> &box, bool every) {
      rgpot::nlist::Neighbours list;
      rgpot::nlist::Spec spec;
      spec.cutoff = 8.0;
      spec.skin = 1.0;
      list.update(pos, 2, box.data(), spec);
      REQUIRE(list.tookEveryPair() == every);
    };
    walk(scaled_unit_tri(100.0), false);
    walk(scaled_unit_tri(470.0), false);
    walk(scaled_unit_tri(471.0), true);
    walk(scaled_unit_tri(500.0), true);
    walk(scaled_unit_tri(1e20), true);
    walk(scale_shape(row, 2000.0), false);
    walk(scale_shape(row, 2313.0), false);
    walk(scale_shape(row, 2314.0), true);
    walk(scale_shape(row, 3000.0), true);
    walk(scale_shape(row, 1e20), true);
    walk(diagonal(1e8, 1e8, 1e8), true);
  }

  rgpot::LJPot lj;
  std::array<double, 9> equal_rows{};
  equal_rows.fill(1e200);
  REQUIRE_THROWS_WITH(
      evaluate(lj, 2, equal_rows, forces),
      Catch::Matchers::ContainsSubstring("the periodic cell has no volume"));
  const double rank_row0[3] = {1.0, -0.4, 0.2};
  const double rank_row1[3] = {0.3, 1.1, -0.7};
  std::array<double, 9> rank2{};
  for (int k = 0; k < 3; ++k) {
    rank2[static_cast<std::size_t>(k)] = rank_row0[k];
    rank2[static_cast<std::size_t>(3 + k)] = rank_row1[k];
    rank2[static_cast<std::size_t>(6 + k)] =
        0.5 * rank_row0[k] - 1.25 * rank_row1[k];
  }
  REQUIRE_THROWS_WITH(evaluate(lj, 2, rank2, forces),
                      "periodic cell is too ill conditioned to bin");

  const std::array<bool, 3> periodic{{true, true, true}};
  const std::array<double, 9> mixed = {1e-200, 0.0, 0.0, 0.0, 0.0,
                                       1e200,  0.0, 1e200, 0.0};
  const double row_shape[9] = {1.0, 0.1, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0};
  std::array<double, 9> row_overflow{};
  for (int k = 0; k < 9; ++k) {
    row_overflow[static_cast<std::size_t>(k)] = row_shape[k] * 1.7e308;
  }
  const std::array<double, 9> zero_row = {
      1e200, 1e200, 1e200, 1e200, -1e200, 1e200, 0.0, 0.0, 0.0};
  auto construct = [&](const std::array<double, 9> &box) {
    rgpot::nlist::MinimumImage image(box.data(), periodic);
    (void)image;
  };
  REQUIRE_THROWS_WITH(construct(mixed), "periodic cell must be nonsingular");
  REQUIRE_THROWS_WITH(construct(row_overflow),
                      "periodic cell must be nonsingular");
  REQUIRE_THROWS_WITH(construct(zero_row), "periodic cell must be nonsingular");

  const std::string engine = native_engine_path();
  // The native clauses need libnative_lj_engine.so beside this
  // executable. CMake does not build the engine plugins, and this
  // lookup reads /proc/self/exe, which macOS and Windows do not
  // provide. Those clauses are not run in that case. The assertions
  // above have already run.
  if (engine.empty()) {
    WARN("libnative_lj_engine.so was not found beside this executable. "
         "CMake does not build the engine plugins, and this lookup reads "
         "/proc/self/exe, which macOS and Windows do not provide.");
  } else {
    rgpot::ExternalLjConfig native_config;
    native_config.engine_path = engine;
    rgpot::GromacsPot native_gromacs(native_config);
    rgpot::OpenMMPot native_openmm(native_config);
    REQUIRE(native_gromacs.caps().stress == false);
    REQUIRE(native_openmm.caps().stress == false);
    require_native_clauses(native_gromacs, wide_reference.energy,
                           kRefused);
    require_native_clauses(native_openmm, wide_reference.energy,
                           kRefused);
  }
}

TEST_CASE("Gromacs and OpenMM key their results by the LJ parameters",
          "[external][cache]") {
  const rgpot::ExternalLjConfig base;
  auto deep = base;
  deep.u0 = 2.0;
  auto wide = base;
  wide.cutoff = 9.0;
  auto large = base;
  large.psi = 1.1;
  const rgpot::GromacsPot gromacs(base);
  const rgpot::OpenMMPot openmm(base);
  CHECK(gromacs.paramsKey() != 0);
  CHECK(openmm.paramsKey() != 0);
  CHECK(gromacs.paramsKey() == rgpot::GromacsPot(base).paramsKey());
  CHECK(openmm.paramsKey() == rgpot::OpenMMPot(base).paramsKey());
  for (const auto &other : {deep, wide, large}) {
    CHECK(gromacs.paramsKey() != rgpot::GromacsPot(other).paramsKey());
    CHECK(openmm.paramsKey() != rgpot::OpenMMPot(other).paramsKey());
  }
}
