/*
** This file is part of eOn.
**
** SPDX-License-Identifier: BSD-3-Clause
**
** Copyright (c) 2010--present, eOn Development Team
** All rights reserved.
**
** Repo:
** https://github.com/TheochemUI/eOn
*/
#include "EAM.h"
#include "arm_exp.hpp"
#include "rgpot/nlist/Coincident.hpp"
#include "rgpot/nlist/MultiImage.hpp"
#include "rgpot/nlist/NeighbourList.hpp"
#include "rgpot/stress.hpp"
#include "Parameters.h"
#include "StreamSpline.hpp"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

constexpr const char *kCoincident =
    "EAM: two atoms at one position have no defined force";

inline void evalDensityAndMorse(double beta1, double beta2, double alphaM,
                                double Rm, double Dm, double r2, bool do_pair,
                                double &dens_term, double &fscale,
                                double &phi_r, double &fcomp_scale) {
  const double r = std::sqrt(r2);
  const double invR = 1.0 / r;
  const double r6 = r2 * r2 * r2;
  // Arm table exp with exact_fma: same bits on Linux and MinGW.
  const double exp_b1 = rgpot::eam::exp(-beta1 * r);
  const double exp_b2 = rgpot::eam::exp(-2.0 * beta2 * r);
  const double rho_pair = exp_b1 + 512.0 * exp_b2;
  dens_term = r6 * rho_pair;
  const double r5 = r2 * r2 * r;
  const double mag =
      6.0 * r5 * rho_pair +
      r6 * (-beta1 * exp_b1 - 1024.0 * beta2 * exp_b2);
  fscale = -mag * invR;
  if (do_pair) {
    const double expArg = rgpot::eam::exp(-alphaM * (r - Rm));
    const double d = 1.0 - expArg;
    phi_r = Dm * d * d - Dm;
    // d(phi)/dr = -mag_force, so the force on i is
    // -(d phi/dr) (r_i - r_j) / r = mag_force (r_i - r_j) / r.
    fcomp_scale = 2.0 * alphaM * Dm * d * (d - 1.0) * invR;
  }
}

} // namespace

void EAM::cleanMemory() {
  std::vector<double>().swap(wrapped_);
  std::vector<Delta>().swap(deltas_);
  std::vector<std::int32_t>().swap(js_);
  std::vector<double>().swap(rho_);
  std::vector<double>().swap(dF_);
  std::vector<double>().swap(fscale_);
  std::vector<double>().swap(morse_);
  std::vector<double>().swap(gdx_);
  std::vector<double>().swap(gdy_);
  std::vector<double>().swap(gdz_);
  std::vector<double>().swap(ginv_);
  std::vector<std::int32_t>().swap(rev_);
  std::vector<double>().swap(row_energy_);
  std::vector<double>().swap(row_pull_);
  std::vector<double>().swap(stream_rho_);
  std::vector<double>().swap(stream_force_);
  parts_.clear();
  part_n_ = -1;
  part_nt_ = -1;
  rev_stamp_ = 0;
  n_atoms_ = 0;
}

const EAM::element_parameters &
EAM::get_element_parameters(int atomic_number) const {
  for (int i = 0; i < NPARAMS; i++) {
    if (el_params[i].Z == atomic_number) {
      return el_params[i];
    }
  }
  throw std::invalid_argument("EAM: no parameters for atomic number " +
                              std::to_string(atomic_number));
}

double EAM::widestCutoff() {
  double widest = 0.0;
  for (int i = 0; i < NPARAMS; i++) {
    widest = std::max(widest, el_params[i].r_cut);
  }
  return widest;
}

bool EAM::oneImage(const double *fullbox) {
  for (int k = 0; k < 9; ++k) {
    if (k % 4 != 0 && fullbox[k] != 0.0) {
      return false;
    }
  }
  const double reach = 2.0 * widestCutoff();
  return fullbox[0] > reach && fullbox[4] > reach && fullbox[8] > reach;
}

void EAM::prepare(long N, const double *R, const double *box) {
  wrapped_.resize(static_cast<std::size_t>(3 * N));
  double xmin = std::numeric_limits<double>::max();
  double ymin = xmin;
  double zmin = xmin;
  for (long i = 0; i < 3 * N; i += 3) {
    wrapped_[static_cast<std::size_t>(i)] = R[i];
    wrapped_[static_cast<std::size_t>(i + 1)] = R[i + 1];
    wrapped_[static_cast<std::size_t>(i + 2)] = R[i + 2];
    xmin = std::min(xmin, R[i]);
    ymin = std::min(ymin, R[i + 1]);
    zmin = std::min(zmin, R[i + 2]);
  }
  if (xmin > 0) {
    xmin = 0;
  }
  if (ymin > 0) {
    ymin = 0;
  }
  if (zmin > 0) {
    zmin = 0;
  }
  for (long i = 0; i < 3 * N; i += 3) {
    wrapped_[static_cast<std::size_t>(i)] += std::abs(xmin);
    wrapped_[static_cast<std::size_t>(i + 1)] += std::abs(ymin);
    wrapped_[static_cast<std::size_t>(i + 2)] += std::abs(zmin);
  }
  for (long i = 0; i < 3 * N; i++) {
    while (wrapped_[static_cast<std::size_t>(i)] > box[i % 3]) {
      wrapped_[static_cast<std::size_t>(i)] -= box[i % 3];
    }
  }
  box_len_[0] = box[0];
  box_len_[1] = box[1];
  box_len_[2] = box[2];
}

void EAM::buildList(long N) {
  const double widest = widestCutoff();
  double box9[9] = {box_len_[0], 0, 0, 0, box_len_[1], 0, 0, 0, box_len_[2]};
  // A stream does not reuse bins unless the coordinates match, so the
  // skin only adds pairs the kernel then rejects.
  const double skin = mode_ == rgpot::nlist::Mode::Stream ? 0.0 : kEamSkinOverCutoff * widest;
  rgpot::nlist::updateCells(neighbours_, wrapped_.data(), static_cast<std::size_t>(N), box9,
                            widest, skin, rgpot::nlist::Image::Half, mode_, {true, true, true});
  n_atoms_ = N;
  if (neighbours_.streaming()) {
    rev_.clear();
    rev_stamp_ = 0;
    return;
  }
  if (rev_stamp_ != neighbours_.builds()) {
    ensureRev();
    rev_stamp_ = neighbours_.builds();
  }
}

void EAM::ensureRev() {
  const auto &off = neighbours_.offsets();
  const auto &nbr = neighbours_.neighbours();
  rev_.assign(nbr.size(), 0);
  for (std::size_t i = 0; i + 1 < off.size(); ++i) {
    for (std::int32_t p = off[i]; p < off[i + 1]; ++p) {
      const auto j = static_cast<std::size_t>(nbr[static_cast<std::size_t>(p)]);
      const auto jlo = off[j];
      const auto jhi = off[j + 1];
      const auto *row = nbr.data();
      const auto *found =
          std::lower_bound(row + jlo, row + jhi, static_cast<std::int32_t>(i));
      if (found == row + jhi || *found != static_cast<std::int32_t>(i)) {
        rev_[static_cast<std::size_t>(p)] = -1;
      } else {
        rev_[static_cast<std::size_t>(p)] =
            static_cast<std::int32_t>(found - row);
      }
    }
  }
}

void EAM::ensureParts(long N, int nt) {
  if (part_n_ == N && part_nt_ == nt &&
      static_cast<int>(parts_.size()) == nt) {
    return;
  }
  parts_.resize(static_cast<std::size_t>(nt));
  for (int t = 0; t < nt; ++t) {
    parts_[static_cast<std::size_t>(t)] = rgpot::nlist::partition(N, t, nt);
  }
  part_n_ = N;
  part_nt_ = nt;
}

void EAM::accumulate(long i, const int *atomicNrs, double *F, double &U,
                     std::vector<Delta> &deltas, const std::int32_t *stream_ids,
                     long stream_n) const {
  deltas.clear();
  const element_parameters epar = get_element_parameters(atomicNrs[i]);
  const double cutoff2 = epar.r_cut * epar.r_cut;
  double dens = 0.0;
  double dix = 0.0;
  double diy = 0.0;
  double diz = 0.0;
  const auto &off = neighbours_.offsets();
  const auto &nbr = neighbours_.neighbours();
  const bool stream = neighbours_.streaming();
  const long begin = stream ? 0 : static_cast<long>(off[static_cast<std::size_t>(i)]);
  const long end =
      stream ? stream_n
             : static_cast<long>(off[static_cast<std::size_t>(i) + 1]);
  for (long p = begin; p < end; ++p) {
    const long j =
        stream ? stream_ids[static_cast<std::size_t>(p)]
               : nbr[static_cast<std::size_t>(p)];
    double dx = 0.0;
    double dy = 0.0;
    double dz = 0.0;
    double r2 = 0.0;
    geometry(i, j, dx, dy, dz, r2);
    if (r2 > cutoff2) {
      continue;
    }
    if (rgpot::nlist::onePoint(r2)) {
      rgpot::nlist::throwCoincident(kCoincident, i, j);
    }
    double dens_term = 0.0;
    double fscale = 0.0;
    double phi_r = 0.0;
    double fcomp_scale = 0.0;
    evalDensityAndMorse(epar.beta1, epar.beta2, epar.alphaM, epar.Rm, epar.Dm,
                        r2, j > i, dens_term, fscale, phi_r, fcomp_scale);
    dens += dens_term;
    dix += fscale * dx;
    diy += fscale * dy;
    diz += fscale * dz;
    deltas.push_back(
        Delta{j, -fscale * dx, -fscale * dy, -fscale * dz});
    if (j > i) {
      F[3 * i] += fcomp_scale * dx;
      F[3 * i + 1] += fcomp_scale * dy;
      F[3 * i + 2] += fcomp_scale * dz;
      F[3 * j] -= fcomp_scale * dx;
      F[3 * j + 1] -= fcomp_scale * dy;
      F[3 * j + 2] -= fcomp_scale * dz;
      U += phi_r;
    }
  }
  U += embedding_function(epar.func_coeff, dens);
  const double dF = embedding_force(epar.func_coeff, dens);
  std::size_t slot = 0;
  for (; slot < deltas.size() && deltas[slot].atom < i; ++slot) {
    const Delta &d = deltas[slot];
    F[3 * d.atom] -= dF * d.x;
    F[3 * d.atom + 1] -= dF * d.y;
    F[3 * d.atom + 2] -= dF * d.z;
  }
  F[3 * i] -= dF * dix;
  F[3 * i + 1] -= dF * diy;
  F[3 * i + 2] -= dF * diz;
  for (; slot < deltas.size(); ++slot) {
    const Delta &d = deltas[slot];
    F[3 * d.atom] -= dF * d.x;
    F[3 * d.atom + 1] -= dF * d.y;
    F[3 * d.atom + 2] -= dF * d.z;
  }
}

void EAM::geometry(long i, long j, double &dx, double &dy, double &dz,
                   double &r2) const {
  const double half0 = box_len_[0] * 0.5;
  const double half1 = box_len_[1] * 0.5;
  const double half2 = box_len_[2] * 0.5;
  const double xi = wrapped_[static_cast<std::size_t>(3 * i)];
  const double yi = wrapped_[static_cast<std::size_t>(3 * i + 1)];
  const double zi = wrapped_[static_cast<std::size_t>(3 * i + 2)];
  dx = xi - wrapped_[static_cast<std::size_t>(3 * j)];
  dy = yi - wrapped_[static_cast<std::size_t>(3 * j + 1)];
  dz = zi - wrapped_[static_cast<std::size_t>(3 * j + 2)];
  if (dx > half0) {
    dx -= box_len_[0];
  } else if (dx < -half0) {
    dx += box_len_[0];
  }
  if (dy > half1) {
    dy -= box_len_[1];
  } else if (dy < -half1) {
    dy += box_len_[1];
  }
  if (dz > half2) {
    dz -= box_len_[2];
  } else if (dz < -half2) {
    dz += box_len_[2];
  }
  r2 = dx * dx + dy * dy + dz * dz;
}

// The terms of accumulate, by atom. A first pass walks each row as
// accumulate does and keeps each slot's terms. A second pass adds up the
// force on each atom in the order accumulate reaches it: per partner
// below, that partner's pair force and then its density term; then the
// atom's own pair forces, its own density term, and the density terms of
// its partners above. A partner's slot holds its view of the pair, d_ji =
// -d_ij, so each term is the one accumulate adds, negated exactly.
void EAM::evaluateStoredParallel(long N, const int *atomicNrs, double *F,
                                  double *U) {
  const int nt = threads_used_;
  rho_.resize(static_cast<std::size_t>(N));
  dF_.resize(static_cast<std::size_t>(N));
  row_pull_.resize(static_cast<std::size_t>(3 * N));
  row_energy_.resize(static_cast<std::size_t>(N));
  ensureParts(N, nt);
  const auto nslot = neighbours_.slots();
  if (fscale_.size() != nslot) {
    fscale_.assign(nslot, 0.0);
    morse_.assign(nslot, 0.0);
    gdx_.assign(nslot, 0.0);
    gdy_.assign(nslot, 0.0);
    gdz_.assign(nslot, 0.0);
  }
  const auto &off = neighbours_.offsets();
  const auto &nbr = neighbours_.neighbours();
  rgpot::nlist::Coincident coincident;
  rgpot::nlist::forEachSlice(nt, [&](int t) {
    const long begin = static_cast<long>(parts_[static_cast<std::size_t>(t)].begin);
    const long end = static_cast<long>(parts_[static_cast<std::size_t>(t)].end);
    for (long i = begin; i < end; ++i) {
      const element_parameters epar = get_element_parameters(atomicNrs[i]);
      const double cutoff2 = epar.r_cut * epar.r_cut;
      double dens = 0.0;
      double dix = 0.0;
      double diy = 0.0;
      double diz = 0.0;
      double energy = 0.0;
      const auto lo = off[static_cast<std::size_t>(i)];
      const auto hi = off[static_cast<std::size_t>(i) + 1];
      for (std::int32_t p = lo; p < hi; ++p) {
        const auto s = static_cast<std::size_t>(p);
        const long j = nbr[s];
        double dx = 0.0;
        double dy = 0.0;
        double dz = 0.0;
        double r2 = 0.0;
        geometry(i, j, dx, dy, dz, r2);
        gdx_[s] = dx;
        gdy_[s] = dy;
        gdz_[s] = dz;
        fscale_[s] = 0.0;
        morse_[s] = 0.0;
        if (r2 > cutoff2) {
          continue;
        }
        if (rgpot::nlist::onePoint(r2)) {
          coincident.pair(static_cast<std::int32_t>(i), static_cast<std::int32_t>(j), r2);
          continue;
        }
        double dens_term = 0.0;
        double fscale = 0.0;
        double phi_r = 0.0;
        double fcomp = 0.0;
        evalDensityAndMorse(epar.beta1, epar.beta2, epar.alphaM, epar.Rm,
                            epar.Dm, r2, j > i, dens_term, fscale, phi_r,
                            fcomp);
        dens += dens_term;
        dix += fscale * dx;
        diy += fscale * dy;
        diz += fscale * dz;
        fscale_[s] = fscale;
        if (j > i) {
          morse_[s] = fcomp;
          energy += phi_r;
        }
      }
      energy += embedding_function(epar.func_coeff, dens);
      rho_[static_cast<std::size_t>(i)] = dens;
      dF_[static_cast<std::size_t>(i)] = embedding_force(epar.func_coeff, dens);
      row_pull_[static_cast<std::size_t>(3 * i)] = dix;
      row_pull_[static_cast<std::size_t>(3 * i + 1)] = diy;
      row_pull_[static_cast<std::size_t>(3 * i + 2)] = diz;
      row_energy_[static_cast<std::size_t>(i)] = energy;
    }
  });
  coincident.require(kCoincident);
  // The second pass reads the dF and pair terms of every slice.
  rgpot::nlist::forEachSlice(nt, [&](int t) {
    const long begin = static_cast<long>(parts_[static_cast<std::size_t>(t)].begin);
    const long end = static_cast<long>(parts_[static_cast<std::size_t>(t)].end);
    for (long i = begin; i < end; ++i) {
      double fx = 0.0;
      double fy = 0.0;
      double fz = 0.0;
      const auto lo = off[static_cast<std::size_t>(i)];
      const auto hi = off[static_cast<std::size_t>(i) + 1];
      const auto mid = static_cast<std::int32_t>(
          std::upper_bound(nbr.data() + lo, nbr.data() + hi, static_cast<std::int32_t>(i)) -
          nbr.data());
      // A term of zero leaves a sum that starts at +0 unchanged, so a
      // partner outside its own cutoff is skipped.
      auto partner = [&](std::size_t s, bool pair) {
        const auto back = static_cast<std::size_t>(rev_[s]);
        const double fs = fscale_[back];
        const double mo = pair ? morse_[back] : 0.0;
        if (fs == 0.0 && mo == 0.0) {
          return;
        }
        const double dx = -gdx_[s];
        const double dy = -gdy_[s];
        const double dz = -gdz_[s];
        if (pair) {
          fx -= mo * dx;
          fy -= mo * dy;
          fz -= mo * dz;
        }
        const double dFj = dF_[static_cast<std::size_t>(nbr[s])];
        fx -= dFj * (-fs * dx);
        fy -= dFj * (-fs * dy);
        fz -= dFj * (-fs * dz);
      };
      for (std::int32_t p = lo; p < mid; ++p) {
        partner(static_cast<std::size_t>(p), true);
      }
      for (std::int32_t p = mid; p < hi; ++p) {
        const auto s = static_cast<std::size_t>(p);
        const double mo = morse_[s];
        if (mo != 0.0) {
          fx += mo * gdx_[s];
          fy += mo * gdy_[s];
          fz += mo * gdz_[s];
        }
      }
      const double dFi = dF_[static_cast<std::size_t>(i)];
      fx -= dFi * row_pull_[static_cast<std::size_t>(3 * i)];
      fy -= dFi * row_pull_[static_cast<std::size_t>(3 * i + 1)];
      fz -= dFi * row_pull_[static_cast<std::size_t>(3 * i + 2)];
      for (std::int32_t p = mid; p < hi; ++p) {
        partner(static_cast<std::size_t>(p), false);
      }
      F[3 * i] = fx;
      F[3 * i + 1] = fy;
      F[3 * i + 2] = fz;
    }
  });
  double energy = 0.0;
  for (long i = 0; i < N; ++i) {
    energy += row_energy_[static_cast<std::size_t>(i)];
  }
  *U = energy;
}

const rgpot::eam::ElementSpline &EAM::splineFor(int Z) {
  for (const auto &table : splines_) {
    if (table.Z == Z) {
      return table;
    }
  }
  const element_parameters *raw = nullptr;
  for (int i = 0; i < NPARAMS; ++i) {
    if (el_params[i].Z == Z) {
      raw = &el_params[i];
      break;
    }
  }
  if (raw == nullptr) {
    throw std::invalid_argument("EAM: no parameters for atomic number " +
                                std::to_string(Z));
  }
  splines_.push_back(rgpot::eam::makeElementSpline(raw->Z, raw->Dm, raw->alphaM, raw->Rm,
                                                   raw->beta1, raw->beta2, raw->r_cut,
                                                   raw->func_coeff));
  return splines_.back();
}

void EAM::evaluateDensityStream(long N, const int *atomicNrs, double *F,
                                 double *U) {
  // One half pair, tabulated. The density walk and the force walk
  // share the cell bins. Each slice keeps its own rows, so the
  // partner atom needs no lock and no pair index.
  js_.clear();
  const int nt = threads_used_;
  std::vector<const rgpot::eam::ElementSpline *> kind(
      static_cast<std::size_t>(N));
  for (long i = 0; i < N; ++i) {
    kind[static_cast<std::size_t>(i)] = &splineFor(atomicNrs[i]);
  }
  const rgpot::eam::ElementSpline *only = kind.empty() ? nullptr : kind[0];
  bool uniform = true;
  for (const auto *k : kind) {
    if (k != only) {
      uniform = false;
      break;
    }
  }
  const auto rows = static_cast<std::size_t>(nt) * static_cast<std::size_t>(N);
  stream_rho_.assign(rows, 0.0);
  std::vector<double> pair_energy(static_cast<std::size_t>(nt), 0.0);
  auto density_row = [&](int t) {
    return stream_rho_.data() + static_cast<std::size_t>(t) * static_cast<std::size_t>(N);
  };
  rho_.assign(static_cast<std::size_t>(N), 0.0);
  dF_.resize(static_cast<std::size_t>(N));
  stream_force_.assign(rows * 3, 0.0);
  double embedded = 0.0;
  auto absorb = [&] {
    for (long i = 0; i < N; ++i) {
      double dens = 0.0;
      for (int t = 0; t < nt; ++t) {
        dens += stream_rho_[static_cast<std::size_t>(t) * static_cast<std::size_t>(N) +
                            static_cast<std::size_t>(i)];
      }
      rho_[static_cast<std::size_t>(i)] = dens;
      const auto *s = kind[static_cast<std::size_t>(i)];
      dF_[static_cast<std::size_t>(i)] = embedding_force(s->embed, dens);
      embedded += embedding_function(s->embed, dens);
    }
  };
  auto force_row = [&](int t) {
    return stream_force_.data() +
           static_cast<std::size_t>(t) * static_cast<std::size_t>(N) * 3;
  };
  auto add_pair = [&](double *row, std::int32_t i, std::int32_t j, double scale, double dx,
                      double dy, double dz) {
    row[3 * i] += scale * dx;
    row[3 * i + 1] += scale * dy;
    row[3 * i + 2] += scale * dz;
    row[3 * j] -= scale * dx;
    row[3 * j + 1] -= scale * dy;
    row[3 * j + 2] -= scale * dz;
  };
  rgpot::nlist::Coincident coincident;
  auto density_of = [&](int t, std::int32_t i, std::int32_t j, double, double, double, double r2) {
        if (coincident.pair(i, j, r2)) {
          return;
        }
        if (uniform && only != nullptr) {
          if (r2 > only->cutoff2) {
            return;
          }
          const double r = std::sqrt(r2);
          const double rho = only->density(r);
          double *row = density_row(t);
          row[i] += rho;
          row[j] += rho;
          pair_energy[static_cast<std::size_t>(t)] += only->pairEnergy(r);
          return;
        }
        const auto *si = kind[static_cast<std::size_t>(i)];
        const auto *sj = kind[static_cast<std::size_t>(j)];
        const double r = std::sqrt(r2);
        double *row = density_row(t);
        // j > i on a half walk, so the pair term belongs to i.
        if (r2 <= si->cutoff2) {
          row[i] += si->density(r);
          pair_energy[static_cast<std::size_t>(t)] += si->pairEnergy(r);
        }
        if (r2 <= sj->cutoff2) {
          row[j] += sj->density(r);
        }
  };
  auto force_of = [&](int t, std::int32_t i, std::int32_t j, double dx, double dy, double dz,
                      double r2) {
        if (!(r2 > 0.0)) {
          return;
        }
        const double r = std::sqrt(r2);
        double scale = 0.0;
        if (uniform && only != nullptr) {
          if (r2 > only->cutoff2) {
            return;
          }
          const double fs = only->densityForce(r);
          scale = only->pairForce(r) -
                  (dF_[static_cast<std::size_t>(i)] + dF_[static_cast<std::size_t>(j)]) * fs;
        } else {
          const auto *si = kind[static_cast<std::size_t>(i)];
          const auto *sj = kind[static_cast<std::size_t>(j)];
          if (r2 <= si->cutoff2) {
            scale += si->pairForce(r);
            scale -= dF_[static_cast<std::size_t>(i)] * si->densityForce(r);
          }
          if (r2 <= sj->cutoff2) {
            scale -= dF_[static_cast<std::size_t>(j)] * sj->densityForce(r);
          }
        }
        if (scale != 0.0) {
          add_pair(force_row(t), i, j, scale, dx, dy, dz);
        }
  };
  neighbours_.forCellTeam(true, nt, density_of);
  coincident.require(kCoincident);
  absorb();
  neighbours_.forCellTeam(true, nt, force_of);
  for (long i = 0; i < N; ++i) {
    double fx = 0.0;
    double fy = 0.0;
    double fz = 0.0;
    for (int t = 0; t < nt; ++t) {
      const double *row = stream_force_.data() +
                          static_cast<std::size_t>(t) * static_cast<std::size_t>(N) * 3;
      fx += row[3 * i];
      fy += row[3 * i + 1];
      fz += row[3 * i + 2];
    }
    F[3 * i] = fx;
    F[3 * i + 1] = fy;
    F[3 * i + 2] = fz;
  }
  double energy = embedded;
  for (double part : pair_energy) {
    energy += part;
  }
  *U = energy;
}

void EAM::evaluateStreamRows(long N, const int *atomicNrs, double *F, double *U) {
  js_.clear();
  const int nt = threads_used_;
  std::vector<const rgpot::eam::ElementSpline *> kind(static_cast<std::size_t>(N));
  for (long i = 0; i < N; ++i) {
    kind[static_cast<std::size_t>(i)] = &splineFor(atomicNrs[i]);
  }
  const rgpot::eam::ElementSpline *only = kind.empty() ? nullptr : kind[0];
  bool uniform = true;
  for (const auto *k : kind) {
    if (k != only) {
      uniform = false;
      break;
    }
  }
  rho_.assign(static_cast<std::size_t>(N), 0.0);
  dF_.resize(static_cast<std::size_t>(N));
  row_energy_.assign(static_cast<std::size_t>(N), 0.0);
  // The density of an atom takes its own table, and the pair term of a
  // pair belongs to its lower atom, as on the half walk. One thread walks
  // the pairs of forRowHalf, which reach each atom's partners in the order
  // of its row, and adds to both atoms; a team adds to the atom of the row.
  rgpot::nlist::Coincident coincident;
  const auto density = [&](std::int32_t i, std::int32_t j, double r2) {
    const auto a = static_cast<std::size_t>(i);
    const auto *si = kind[a];
    if (r2 > si->cutoff2 || coincident.pair(i, j, r2)) {
      return;
    }
    const double r = std::sqrt(r2);
    rho_[a] += si->density(r);
    if (j > i) {
      row_energy_[a] += si->pairEnergy(r);
    }
  };
  if (nt == 1) {
    neighbours_.forRowHalf([&](std::int32_t i, std::int32_t j, double, double, double,
                               double r2) {
      if (uniform && only != nullptr) {
        if (r2 > only->cutoff2 || coincident.pair(i, j, r2)) {
          return;
        }
        const double r = std::sqrt(r2);
        const double rho = only->density(r);
        rho_[static_cast<std::size_t>(i)] += rho;
        rho_[static_cast<std::size_t>(j)] += rho;
        row_energy_[static_cast<std::size_t>(i)] += only->pairEnergy(r);
        return;
      }
      density(i, j, r2);
      density(j, i, r2);
    });
  } else {
    neighbours_.forRowTeam(nt, [&](int, std::int32_t i, std::int32_t j, double, double, double,
                                   double r2) { density(i, j, r2); });
  }
  coincident.require(kCoincident);
  double energy = 0.0;
  for (long i = 0; i < N; ++i) {
    const auto a = static_cast<std::size_t>(i);
    const auto *s = kind[a];
    dF_[a] = embedding_force(s->embed, rho_[a]);
    energy += embedding_function(s->embed, rho_[a]);
  }
  // The scale of a pair is taken from its lower atom first, so both
  // atoms of the pair see the same bits.
  const auto scale_of = [&](std::int32_t i, std::int32_t j, double r2) {
    if (!(r2 > 0.0)) {
      return 0.0;
    }
    const double r = std::sqrt(r2);
    double scale = 0.0;
    if (uniform && only != nullptr) {
      if (r2 > only->cutoff2) {
        return 0.0;
      }
      const double fs = only->densityForce(r);
      scale = only->pairForce(r) -
              (dF_[static_cast<std::size_t>(i)] + dF_[static_cast<std::size_t>(j)]) * fs;
    } else {
      const auto lo = static_cast<std::size_t>(std::min(i, j));
      const auto hi = static_cast<std::size_t>(std::max(i, j));
      const auto *slo = kind[lo];
      const auto *shi = kind[hi];
      if (r2 <= slo->cutoff2) {
        scale += slo->pairForce(r);
        scale -= dF_[lo] * slo->densityForce(r);
      }
      if (r2 <= shi->cutoff2) {
        scale -= dF_[hi] * shi->densityForce(r);
      }
    }
    return scale;
  };
  if (nt == 1) {
    neighbours_.forRowHalf([&](std::int32_t i, std::int32_t j, double dx, double dy,
                               double dz, double r2) {
      const double scale = scale_of(i, j, r2);
      if (scale != 0.0) {
        F[3 * i] += scale * dx;
        F[3 * i + 1] += scale * dy;
        F[3 * i + 2] += scale * dz;
        F[3 * j] -= scale * dx;
        F[3 * j + 1] -= scale * dy;
        F[3 * j + 2] -= scale * dz;
      }
    });
  } else {
    neighbours_.forRowTeam(nt, [&](int, std::int32_t i, std::int32_t j, double dx, double dy,
                                   double dz, double r2) {
      const double scale = scale_of(i, j, r2);
      if (scale != 0.0) {
        F[3 * i] += scale * dx;
        F[3 * i + 1] += scale * dy;
        F[3 * i + 2] += scale * dz;
      }
    });
  }
  for (long i = 0; i < N; ++i) {
    energy += row_energy_[static_cast<std::size_t>(i)];
  }
  *U = energy;
}

void EAM::evaluate(long N, const int *atomicNrs, double *F, double *U) {
  const auto n = static_cast<std::size_t>(N);
  const std::size_t from = rgpot::teamThreshold(kTeamMinAtoms);
  const int nt = rgpot::teamSize(n, from, kTeamFrom);
  threads_used_ = nt;
  const bool rows = n >= from;
  if (neighbours_.streaming()) {
    if (rows) {
      evaluateStreamRows(N, atomicNrs, F, U);
    } else {
      evaluateDensityStream(N, atomicNrs, F, U);
    }
    return;
  }
  if (nt == 1) {
    // From kTeamMinAtoms up each row's energy is summed on its own and the
    // rows are added in order, the sum evaluateStoredParallel takes.
    double energy = 0.0;
    for (long i = 0; i < N; ++i) {
      if (rows) {
        double row = 0.0;
        accumulate(i, atomicNrs, F, row, deltas_, nullptr, 0);
        energy += row;
      } else {
        accumulate(i, atomicNrs, F, energy, deltas_, nullptr, 0);
      }
    }
    *U = energy;
    return;
  }
  evaluateStoredParallel(N, atomicNrs, F, U);
}
void EAM::virial(long N, const int *atomicNrs, double strain[6]) {
  if (!neighbours_.streaming() && threads_used_ == 1) {
    dF_.resize(static_cast<std::size_t>(N));
    const auto &off = neighbours_.offsets();
    const auto &nbr = neighbours_.neighbours();
    for (long i = 0; i < N; ++i) {
      const element_parameters epar = get_element_parameters(atomicNrs[i]);
      const double cutoff2 = epar.r_cut * epar.r_cut;
      double density = 0.0;
      for (std::int32_t p = off[static_cast<std::size_t>(i)];
           p < off[static_cast<std::size_t>(i) + 1]; ++p) {
        double dx = 0.0;
        double dy = 0.0;
        double dz = 0.0;
        double r2 = 0.0;
        geometry(i, nbr[static_cast<std::size_t>(p)], dx, dy, dz, r2);
        if (!(r2 > 0.0) || r2 > cutoff2) {
          continue;
        }
        const double r = std::sqrt(r2);
        const double r6 = r2 * r2 * r2;
        density +=
            r6 * (rgpot::eam::exp(-epar.beta1 * r) +
                  512.0 * rgpot::eam::exp(-2.0 * epar.beta2 * r));
      }
      dF_[static_cast<std::size_t>(i)] =
          embedding_force(epar.func_coeff, density);
    }
  }
  std::vector<const rgpot::eam::ElementSpline *> kind(
      static_cast<std::size_t>(N));
  for (long i = 0; i < N; ++i) {
    kind[static_cast<std::size_t>(i)] = &splineFor(atomicNrs[i]);
  }
  neighbours_.forHalf(
      0, N,
      [&](std::int32_t i, std::int32_t j, double dx, double dy, double dz,
          double r2) {
        if (!(r2 > 0.0)) {
          return;
        }
        const auto ui = static_cast<std::size_t>(i);
        const auto uj = static_cast<std::size_t>(j);
        const auto *si = kind[ui];
        const auto *sj = kind[uj];
        const double r = std::sqrt(r2);
        double scale = 0.0;
        if (r2 <= si->cutoff2) {
          scale += si->pairForce(r);
          scale -= dF_[ui] * si->densityForce(r);
        }
        if (r2 <= sj->cutoff2) {
          scale -= dF_[uj] * sj->densityForce(r);
        }
        if (scale != 0.0) {
          rgpot::accumulatePairStrain(strain, scale, dx, dy, dz);
        }
      });
}

void EAM::imageSum(long N, const double *R, const int *atomicNrs, double *F,
                   double *U, const double *fullbox, double *strain) {
  threads_used_ = 1;
  const auto n = static_cast<std::size_t>(N);
  std::vector<const element_parameters *> kind(n);
  for (std::size_t i = 0; i < n; ++i) {
    kind[i] = &get_element_parameters(atomicNrs[i]);
  }
  const auto visit = [&](auto &&pair) {
    rgpot::nlist::visitInclusiveHalfImages(
        R, n, fullbox, widestCutoff(), "EAM", kCoincident, pair);
  };
  // The terms of the atom `owner` at one distance. False past its cutoff.
  double dens = 0.0;
  double fscale = 0.0;
  double phi = 0.0;
  double fcomp = 0.0;
  const auto terms = [&](std::int32_t owner, double r2, bool pair) {
    const element_parameters &e = *kind[static_cast<std::size_t>(owner)];
    if (r2 > e.r_cut * e.r_cut) {
      return false;
    }
    evalDensityAndMorse(e.beta1, e.beta2, e.alphaM, e.Rm, e.Dm, r2, pair, dens,
                        fscale, phi, fcomp);
    return true;
  };

  // The walk meets one of the two opposite images an atom has of itself. Both
  // add to the density of that atom, and with i == j the loop below adds two.
  rho_.assign(n, 0.0);
  visit([&](std::int32_t i, std::int32_t j, double, double, double, double r2) {
    for (const std::int32_t atom : {i, j}) {
      if (terms(atom, r2, false)) {
        rho_[static_cast<std::size_t>(atom)] += dens;
      }
    }
  });
  double energy = 0.0;
  dF_.resize(n);
  for (std::size_t i = 0; i < n; ++i) {
    energy += embedding_function(kind[i]->func_coeff, rho_[i]);
    dF_[i] = embedding_force(kind[i]->func_coeff, rho_[i]);
  }
  // j >= i, and the pair term belongs to the lower atom.
  visit([&](std::int32_t i, std::int32_t j, double dx, double dy, double dz,
            double r2) {
    double scale = 0.0;
    if (terms(i, r2, true)) {
      energy += phi;
      scale += fcomp - dF_[static_cast<std::size_t>(i)] * fscale;
    }
    if (terms(j, r2, false)) {
      scale -= dF_[static_cast<std::size_t>(j)] * fscale;
    }
    F[3 * i] += scale * dx;
    F[3 * i + 1] += scale * dy;
    F[3 * i + 2] += scale * dz;
    F[3 * j] -= scale * dx;
    F[3 * j + 1] -= scale * dy;
    F[3 * j + 2] -= scale * dz;
    if (strain != nullptr) {
      rgpot::accumulatePairStrain(strain, scale, dx, dy, dz);
    }
  });
  *U = energy;
}

void EAM::force(long N, const double *R, const int *atomicNrs, double *F,
                double *U, double *variance, const double *fullbox,
                double *strain) {
  (void)variance;
  *U = 0;
  for (long k = 0; k < 3 * N; k++) {
    F[k] = 0.0;
  }
  if (N < 1) {
    return;
  }
  for (long i = 0; i < N; ++i) {
    (void)get_element_parameters(atomicNrs[i]);
  }
  listed_ = oneImage(fullbox);
  if (!listed_) {
    imageSum(N, R, atomicNrs, F, U, fullbox, strain);
    return;
  }
  const double box[3] = {fullbox[0], fullbox[4], fullbox[8]};
  prepare(N, R, box);
  buildList(N);
  evaluate(N, atomicNrs, F, U);
  if (strain != nullptr) {
    virial(N, atomicNrs, strain);
  }
}

double EAM::embedding_function(const double *func_coeff, double rho) {
  double result = func_coeff[8];
  for (int i = 7; i >= 0; i--) {
    result = result * rho + func_coeff[i];
  }
  return result;
}

double EAM::embedding_force(const double *func_coeff, double rho) {
  double result = func_coeff[8] * 8;
  for (int i = 7; i >= 1; i--) {
    result = result * rho + i * func_coeff[i];
  }
  return -result;
}
