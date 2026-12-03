#pragma once
// MIT License
// Copyright 2023--present rgpot developers

// The general-cell fold is optional. This tree's orthorhombic scan does
// not use it, and a later header with the same fold method is picked up
// when it is present.
#if defined(__has_include)
#if __has_include("rgpot/nlist/MinimumImage.hpp")
#include "rgpot/nlist/MinimumImage.hpp"
#define RGPOT_SIMD_HAS_MINIMAGE 1
#endif
#endif
#if defined(__MINGW32__)
#include "rgpot/ThreadLocal.hpp"
#endif
#include "rgpot/simd/exp.hpp"
#include "rgpot/simd/pods.hpp"
#include "rgpot/simd/reduce.hpp"

#include <cmath>
#include <cstddef>
#include <vector>

namespace rgpot::simd {
namespace {

inline double visit_round(double t) {
  // Same truncation as vesin::cpu::visit_round for finite in-range t.
  // Non-finite inputs return 0 so the cast is not undefined.
  if (!std::isfinite(t)) {
    return 0.0;
  }
  const double shifted = t + std::copysign(0.5, t);
  if (!std::isfinite(shifted) || shifted >= 9223372036854775808.0 ||
      shifted <= -9223372036854775808.0) {
    return 0.0;
  }
  return static_cast<double>(static_cast<long long>(shifted));
}

inline void fold_one(const PairView &v, std::size_t i, std::size_t j,
                     std::size_t p, double &dx, double &dy, double &dz) {
  dx = v.R[3 * i] - v.R[3 * j];
  dy = v.R[3 * i + 1] - v.R[3 * j + 1];
  dz = v.R[3 * i + 2] - v.R[3 * j + 2];
  if (v.fold == 1) {
    dx = dx - v.w[0] * visit_round(dx * v.inv[0]);
    dy = dy - v.w[1] * visit_round(dy * v.inv[1]);
    dz = dz - v.w[2] * visit_round(dz * v.inv[2]);
  } else if (v.fold == 2) {
    const double *sh = v.shift + 3 * static_cast<std::size_t>(v.code[p]);
    dx = dx - sh[0];
    dy = dy - sh[1];
    dz = dz - sh[2];
  } else if (v.fold == 3 && v.general != nullptr) {
#if defined(RGPOT_SIMD_HAS_MINIMAGE)
    const auto *image = static_cast<const nlist::MinimumImage *>(v.general);
    image->fold(dx, dy, dz);
#else
    (void)v;
#endif
  }
}

template <bool Hw>
inline void lj_term(double r2, const LjParams &p, double &energy,
                    double &fscale) {
  const double inv_r2 = 1.0 / r2;
  const double sr2 = p.psi2 * inv_r2;
  const double sr4 = sr2 * sr2;
  const double a = sr4 * sr2;
  const double b = p.four_u0 * a;
  const double a_m1 = a - 1.0;
  const double v = b * a_m1;
  const double two_a = 2.0 * a;
  const double two_a_m1 = two_a - 1.0;
  const double six_b = 6.0 * b;
  const double t1 = six_b * inv_r2;
  const double f_un = t1 * two_a_m1;
  if (p.use_switch == 0) {
    energy = v - p.shift;
    fscale = f_un;
    return;
  }
  const double r = std::sqrt(r2);
  const double t_raw = (r - p.r_on) * p.inv_width;
  const double t = t_raw < 0.0 ? 0.0 : (t_raw > 1.0 ? 1.0 : t_raw);
  const double t2 = t * t;
  const double t3 = t2 * t;
  const double six_t = 6.0 * t;
  const double inner = 15.0 - six_t;
  const double poly = fad<Hw>(t, inner, -10.0);
  const double s = fad<Hw>(t3, poly, 1.0);
  const double omt = 1.0 - t;
  const double m30 = -30.0 * t2;
  const double ds1 = m30 * omt;
  const double ds2 = ds1 * omt;
  const double dsdr = ds2 * p.inv_width;
  energy = v * s;
  const double switched = f_un * s;
  const double slope = (v * dsdr) / r;
  fscale = switched - slope;
}

template <bool Hw>
inline void morse_term(double r2, const MorseParams &p, double &energy,
                       double &fscale) {
  const double r = std::sqrt(r2);
  const double dr = r - p.r_eq;
  const double arg = -p.range * dr;
  const double ex = exp_fast<Hw>(arg);
  const double d = 1.0 - ex;
  const double dd = p.depth * d;
  const double v = fad<Hw>(dd, d, -p.depth);
  const double d_m1 = d - 1.0;
  const double num = (p.two_de_a * d) * d_m1;
  if (p.use_switch == 0) {
    energy = v - p.shift;
    fscale = num / r;
    return;
  }
  const double t_raw = (r - p.r_on) * p.inv_width;
  const double t = t_raw < 0.0 ? 0.0 : (t_raw > 1.0 ? 1.0 : t_raw);
  const double t2 = t * t;
  const double t3 = t2 * t;
  const double six_t = 6.0 * t;
  const double inner = 15.0 - six_t;
  const double poly = fad<Hw>(t, inner, -10.0);
  const double s = fad<Hw>(t3, poly, 1.0);
  const double omt = 1.0 - t;
  const double m30 = -30.0 * t2;
  const double ds1 = m30 * omt;
  const double ds2 = ds1 * omt;
  const double dsdr = ds2 * p.inv_width;
  energy = v * s;
  const double switched = num * s;
  const double slope = v * dsdr;
  fscale = (switched - slope) / r;
}

template <bool Hw> inline double embed_horner(const double *coeff, double rho) {
  double result = coeff[8];
  for (int i = 7; i >= 0; --i) {
    result = fad<Hw>(result, rho, coeff[i]);
  }
  return result;
}

template <bool Hw> inline double embed_force(const double *coeff, double rho) {
  double result = coeff[8] * 8.0;
  for (int i = 7; i >= 1; --i) {
    const double term = static_cast<double>(i) * coeff[i];
    result = fad<Hw>(result, rho, term);
  }
  return -result;
}

inline void half_box(double &dx, double &dy, double &dz, double b0, double b1,
                     double b2, double h0, double h1, double h2) {
  if (dx > h0) {
    dx = dx - b0;
  } else if (dx < -h0) {
    dx = dx + b0;
  }
  if (dy > h1) {
    dy = dy - b1;
  } else if (dy < -h1) {
    dy = dy + b1;
  }
  if (dz > h2) {
    dz = dz - b2;
  } else if (dz < -h2) {
    dz = dz + b2;
  }
}

template <bool Hw, int Fold, typename Term>
double accumulate_folded(const PairView &v, double *F, double strain[6],
                         Term &&term, std::size_t atom_begin = 0,
                         std::size_t atom_end = static_cast<std::size_t>(-1)) {
  double energy = 0.0;
  if (atom_end > v.n) {
    atom_end = v.n;
  }
  for (std::size_t i = atom_begin; i < atom_end; ++i) {
    Part8 part{};
    int nacc = 0;
    const std::int32_t p0 = v.rows[i];
    const std::int32_t p1 = v.rows[i + 1];
    const double xi = v.R[3 * i];
    const double yi = v.R[3 * i + 1];
    const double zi = v.R[3 * i + 2];
    for (std::int32_t p = p0; p < p1; ++p) {
      const auto up = static_cast<std::size_t>(p);
      const auto j = static_cast<std::size_t>(v.nbr[up]);
      double dx = xi - v.R[3 * j];
      double dy = yi - v.R[3 * j + 1];
      double dz = zi - v.R[3 * j + 2];
      if constexpr (Fold == 1) {
        dx = dx - v.w[0] * visit_round(dx * v.inv[0]);
        dy = dy - v.w[1] * visit_round(dy * v.inv[1]);
        dz = dz - v.w[2] * visit_round(dz * v.inv[2]);
      } else if constexpr (Fold == 2) {
        const double *sh = v.shift + 3 * static_cast<std::size_t>(v.code[up]);
        dx = dx - sh[0];
        dy = dy - sh[1];
        dz = dz - sh[2];
      } else if constexpr (Fold == 3) {
#if defined(RGPOT_SIMD_HAS_MINIMAGE)
        if (v.general != nullptr) {
          const auto *image =
              static_cast<const nlist::MinimumImage *>(v.general);
          image->fold(dx, dy, dz);
        }
#else
        (void)v;
#endif
      }
      const double r2 = r2_fast<Hw>(dx, dy, dz);
      if (!(r2 <= v.cutoff2)) {
        continue;
      }
      double e = 0, fs = 0;
      term(r2, e, fs);
      const double fx = fs * dx;
      const double fy = fs * dy;
      const double fz = fs * dz;
      double sxx, syy, szz, syz, sxz, sxy;
      strain_of(fs, dx, dy, dz, sxx, syy, szz, syz, sxz, sxy);
      deposit(part, nacc, e, fx, fy, fz, sxx, syy, szz, syz, sxz, sxy);
      F[3 * j] -= fx;
      F[3 * j + 1] -= fy;
      F[3 * j + 2] -= fz;
      ++nacc;
    }
    energy += combine8(part.e);
    F[3 * i] += combine8(part.fx);
    F[3 * i + 1] += combine8(part.fy);
    F[3 * i + 2] += combine8(part.fz);
    for (int c = 0; c < 6; ++c) {
      strain[c] += combine8(part.s[c]);
    }
  }
  return energy;
}

template <bool Hw, typename Term>
double accumulate_pairs(const PairView &v, double *F, double strain[6],
                        Term &&term, std::size_t atom_begin = 0,
                        std::size_t atom_end = static_cast<std::size_t>(-1)) {
  switch (v.fold) {
  case 0:
    return accumulate_folded<Hw, 0>(v, F, strain, term, atom_begin, atom_end);
  case 1:
    return accumulate_folded<Hw, 1>(v, F, strain, term, atom_begin, atom_end);
  case 2:
    return accumulate_folded<Hw, 2>(v, F, strain, term, atom_begin, atom_end);
  default:
    return accumulate_folded<Hw, 3>(v, F, strain, term, atom_begin, atom_end);
  }
}

template <bool Hw>
inline double lj_scalar(const PairView &v, const LjParams &p, double *F,
                        double strain[6], std::size_t atom_begin = 0,
                        std::size_t atom_end = static_cast<std::size_t>(-1)) {
  return accumulate_pairs<Hw>(
      v, F, strain,
      [&](double r2, double &e, double &fs) { lj_term<Hw>(r2, p, e, fs); },
      atom_begin, atom_end);
}

template <bool Hw>
inline double morse_scalar(const PairView &v, const MorseParams &p, double *F,
                           double strain[6]) {
  return accumulate_pairs<Hw>(v, F, strain, [&](double r2, double &e, double &fs) {
    morse_term<Hw>(r2, p, e, fs);
  });
}

template <bool Hw>
inline void eam_scalar(long n, const double *R, const EamAtom *atoms,
                       const double *box, double *F, double *U) {
  const double b0 = box[0];
  const double b1 = box[1];
  const double b2 = box[2];
  const double h0 = b0 * 0.5;
  const double h1 = b1 * 0.5;
  const double h2 = b2 * 0.5;
  struct Scratch {
    std::vector<double> drho;
    std::vector<long> js;
  };
#if defined(__MINGW32__)
  struct Tag {};
  Scratch &scratch = rgpot::thread_local_value<Tag, Scratch>();
#else
  thread_local Scratch scratch;
#endif
  const auto nn = static_cast<std::size_t>(n);
  if (scratch.drho.size() != nn * 3) {
    scratch.drho.assign(nn * 3, 0.0);
  }
  if (scratch.js.size() != nn) {
    scratch.js.resize(nn);
  }
  std::vector<double> &drho = scratch.drho;
  std::vector<long> &js = scratch.js;
  for (long i = 0; i < n; ++i) {
    const EamAtom &a = atoms[i];
    Part8 dens_part{};
    long ns = 0;
    int nd = 0;
    Part8 pair_part{};
    int npair = 0;
    const double xi = R[3 * i];
    const double yi = R[3 * i + 1];
    const double zi = R[3 * i + 2];
    for (long j = 0; j < n; ++j) {
      if (j == i) {
        continue;
      }
      double dx = xi - R[3 * j];
      double dy = yi - R[3 * j + 1];
      double dz = zi - R[3 * j + 2];
      half_box(dx, dy, dz, b0, b1, b2, h0, h1, h2);
      const double r2 = r2_fast<Hw>(dx, dy, dz);
      if (!(r2 <= a.cutoff2)) {
        continue;
      }
      const double r = std::sqrt(r2);
      const double r2sq = r2 * r2;
      const double r6 = r2sq * r2;
      const double r4 = r2sq;
      const double r5 = r4 * r;
      const double eb1 = exp_fast<Hw>(-a.beta1 * r);
      const double two_b2 = -2.0 * a.beta2;
      const double eb2 = exp_fast<Hw>(two_b2 * r);
      const double rho_pair = fad<Hw>(512.0, eb2, eb1);
      const double dens_term = r6 * rho_pair;
      const double t_a = (6.0 * r5) * rho_pair;
      const double neg_b1 = -a.beta1 * eb1;
      const double b2_term = (1024.0 * a.beta2) * eb2;
      const double inner = neg_b1 - b2_term;
      const double mag = fad<Hw>(r6, inner, t_a);
      const double inv_r = 1.0 / r;
      const double fscale = -mag * inv_r;
      const double fx = fscale * dx;
      const double fy = fscale * dy;
      const double fz = fscale * dz;
      const int kd = nd & 7;
      dens_part.e[kd] += dens_term;
      dens_part.fx[kd] += fx;
      dens_part.fy[kd] += fy;
      dens_part.fz[kd] += fz;
      ++nd;
      drho[static_cast<std::size_t>(3 * j)] -= fx;
      drho[static_cast<std::size_t>(3 * j + 1)] -= fy;
      drho[static_cast<std::size_t>(3 * j + 2)] -= fz;
      js[static_cast<std::size_t>(ns)] = j;
      ++ns;
      if (j > i) {
        const double arg = -a.alpha_m * (r - a.r_m);
        const double ex = exp_fast<Hw>(arg);
        const double d = 1.0 - ex;
        const double dd = a.d_m * d;
        const double phi = fad<Hw>(dd, d, -a.d_m);
        const double mag_f = ((2.0 * a.alpha_m) * a.d_m) * d * (d - 1.0);
        const double fcomp = mag_f * inv_r;
        const double pfx = fcomp * dx;
        const double pfy = fcomp * dy;
        const double pfz = fcomp * dz;
        const int kp = npair & 7;
        pair_part.e[kp] += phi;
        pair_part.fx[kp] += pfx;
        pair_part.fy[kp] += pfy;
        pair_part.fz[kp] += pfz;
        ++npair;
        F[3 * j] += pfx;
        F[3 * j + 1] += pfy;
        F[3 * j + 2] += pfz;
      }
    }
    const double dens = combine8(dens_part.e);
    drho[static_cast<std::size_t>(3 * i)] += combine8(dens_part.fx);
    drho[static_cast<std::size_t>(3 * i + 1)] += combine8(dens_part.fy);
    drho[static_cast<std::size_t>(3 * i + 2)] += combine8(dens_part.fz);
    *U += combine8(pair_part.e);
    *U += embed_horner<Hw>(a.coeff, dens);
    F[3 * i] -= combine8(pair_part.fx);
    F[3 * i + 1] -= combine8(pair_part.fy);
    F[3 * i + 2] -= combine8(pair_part.fz);
    const double dF = embed_force<Hw>(a.coeff, dens);
    // Same atoms as the vector kernel: i and each neighbour, then those
    // slots are cleared so the next atom sees a zero density derivative.
    auto apply_rho = [&](long atom) {
      const std::size_t base = static_cast<std::size_t>(3 * atom);
      F[base] -= dF * drho[base];
      F[base + 1] -= dF * drho[base + 1];
      F[base + 2] -= dF * drho[base + 2];
      drho[base] = 0.0;
      drho[base + 1] = 0.0;
      drho[base + 2] = 0.0;
    };
    apply_rho(i);
    for (long t = 0; t < ns; ++t) {
      apply_rho(js[static_cast<std::size_t>(t)]);
    }
  }
}

} // namespace

inline double lj_reference(const PairView &v, const LjParams &p, double *F,
                           double strain[6], std::size_t atom_begin = 0,
                           std::size_t atom_end = static_cast<std::size_t>(-1)) {
  return lj_scalar<false>(v, p, F, strain, atom_begin, atom_end);
}

inline double morse_reference(const PairView &v, const MorseParams &p,
                              double *F, double strain[6]) {
  return morse_scalar<false>(v, p, F, strain);
}

inline void eam_reference(long n, const double *R, const EamAtom *atoms,
                          const double *box, double *F, double *U) {
  eam_scalar<false>(n, R, atoms, box, F, U);
}

inline double round_reference(double t) { return visit_round(t); }

#if defined(__x86_64__)
double lj_hw(const PairView &v, const LjParams &p, double *F, double strain[6]);
double lj_hw_span(const PairView &v, const LjParams &p, double *F,
                  double strain[6], std::size_t atom_begin, std::size_t atom_end);
double morse_hw(const PairView &v, const MorseParams &p, double *F,
                double strain[6]);
void eam_hw(long n, const double *R, const EamAtom *atoms, const double *box,
            double *F, double *U);
#endif

} // namespace rgpot::simd
