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
/** @file
SPC/E potential for water.
@author Jean-Claude C. Berthet
@date 2006-2007
University of Iceland
*/
#include "rgpot/Water/spce_ccl.hpp"
#include <algorithm>
#include <cassert>
#include <cmath>
#include <vector>

namespace forcefields {

#if defined(FORCEFIELDS_UNIT_SYSTEM_HPP) &&                                    \
    (FORCEFIELDS_UNIT_SYSTEM_HPP !=                                            \
     FORCEFIELDS_UNIT_SYSTEM_ELECTRONVOLT_ANGSTROM_FEMTOSECOND_ECHARGE)
const double SpceCcl::roh_ = 1.0 * unit_system::ANGSTROM;
const double SpceCcl::theta_ =
    std::acos(-1.0 / 3.0); // tetrahedron about 109.47*DEGREE
const double SpceCcl::rhh_ = isoscelesBase(roh_, theta_);
const double SpceCcl::charge_ = 0.4238 * unit_system::ECHARGE;
const double SpceCcl::charge2_ = charge_ * charge_;
// Definition of A and B are inverted compared to original publication by
// Berendsen
const double SpceCcl::A_ = []() {
  const double x = 0.3428 * unit_system::NM;
  const double x3 = x * x * x;
  const double x6 = x3 * x3;
  return x6 * x6 * unit_system::KJ_PER_MOL;
}();
const double SpceCcl::B_ = []() {
  const double x = 0.37122 * unit_system::NM;
  const double x3 = x * x * x;
  return x3 * x3 * unit_system::KJ_PER_MOL;
}();
const double SpceCcl::sigma_ = sigma(A_, B_);
const double SpceCcl::epsilon_ = epsilon(A_, B_);
const double SpceCcl::polarisationEnergy_ = 5.22 * unit_system::KJ_PER_MOL;
#else
const double SpceCcl::roh_ = 1.0;                      // Angstrom
const double SpceCcl::theta_ = 1.91063;                // radians
const double SpceCcl::rhh_ = 1.63299;                  // Angstrom
const double SpceCcl::charge_ = 0.4238;                // e
const double SpceCcl::charge2_ = 0.179606;             // e
const double SpceCcl::A_ = 27291.6;                    // Angstrom^-1
const double SpceCcl::B_ = 27.1223;                    // Angstrom^-1
const double SpceCcl::sigma_ = 3.16556;                // Angstrom
const double SpceCcl::epsilon_ = 0.00673853;           // eV
const double SpceCcl::polarisationEnergy_ = 0.0541015; // eV
#endif

SpceCcl::SpceCcl()
    : Ccl() {}

SpceCcl::SpceCcl(double cutoff, double switchingWidth)
    : Ccl(cutoff, switchingWidth) {}

void SpceCcl::computeHH_O_(const int nAtoms, const double R[], double F[],
                           double &U, const Cell &cell, const bool fixed[]) {
  int const n = nAtoms / 3;
  std::fill_n(F, 9 * n, 0.0);
  U = 0.0;
  setPeriodicity(kOpen);
  std::vector<Molecule> const molecules = wholeMolecules(n, R, cell, 0.0);
  auto const water = [&](int i, Molecule const &m) {
    return Water(m.h1, m.h2, m.o, m.c, F + 6 * i, F + 6 * i + 3,
                 F + 6 * n + 3 * i);
  };
  for (int i = 0; i < n; ++i) {
    Water w = water(i, molecules[i]);
    intramolecular(w, U);
    U += polarisationEnergy_;
  }
  walkMolecules(
      molecules, cell, cutoff_, "SPC/E", "SPC/E: two oxygens coincide",
      [&](int i, int j, Molecule const &partner) {
        if (i != j and allFixed(fixed, n, i) and allFixed(fixed, n, j)) {
          return;
        }
        Water w1 = water(i, molecules[i]);
        Water w2 = water(j, partner);
        lennardJonesWithCutoff(w1, w2, U);
        coulombWithCutoff(w1, w2, U);
      });
  assert(not std::isnan(U) and not std::isinf(U));
}

char const *SpceCcl::getName() const { return "SpceCcl"; }

void SpceCcl::lennardJonesWithCutoff(Water &w1, Water &w2, double &U) {
  double z[3], z1;
  distance(w1.ro_, w2.ro_, z, z1);
  if (z1 <= cutoff_ - switchingWidth_) {
    lennardJones(w1.ro_, w2.ro_, w1.fo_, w2.fo_, U, epsilon_, sigma_);
  } else if (z1 < cutoff_) {
    double f1[3] = {0}, f2[3] = {0};
    double energy = 0.0;
    lennardJones(w1.ro_, w2.ro_, f1, f2, energy, epsilon_, sigma_);
    switching(w1.ro_, w2.ro_, f1, f2, energy);
    U += energy;
    for (int i = 0; i < 3; i++) {
      w1.fo_[i] += f1[i];
      w2.fo_[i] += f2[i];
    };
  };
}

void SpceCcl::coulombWithCutoff(Water &w1, Water &w2, double &U) {
  double z[3], z1, z2;
  distance(w1.rc_, w2.rc_, z, z1, z2);
  if (z1 <= cutoff_ - switchingWidth_) {
    coulombFull(w1, w2, U);
  } else if (z1 < cutoff_) {
    // store forces and energy of the full interaction in temporaries
    double f1[3][3] = {{0}}, f2[3][3] = {{0}};
    Water v1(w1.rh1_, w1.rh2_, w1.ro_, w1.rc_, f1[0], f1[1], f1[2]);
    Water v2(w2.rh1_, w2.rh2_, w2.ro_, w2.rc_, f2[0], f2[1], f2[2]);
    double energy = 0.0;
    coulombFull(v1, v2, energy);
    ChargeGroup<3> g1 = {v1.rc_, 0, f1};
    ChargeGroup<3> g2 = {v2.rc_, 0, f2};
    // Calculate the weakened forces and energy.
    switching(g1, g2, energy, cutoff_, switchingWidth_);
    // add weakened force and energy to those of other interactions.
    U += energy;
    for (int i = 0; i < 3; ++i) {
      w1.fh1_[i] += v1.fh1_[i];
      w1.fh2_[i] += v1.fh2_[i];
      w1.fo_[i] += v1.fo_[i];
      w2.fh1_[i] += v2.fh1_[i];
      w2.fh2_[i] += v2.fh2_[i];
      w2.fo_[i] += v2.fo_[i];
    };
  };
}

void SpceCcl::coulombFull(Water &w1, Water &w2, double &U) {
  // Coulomb interactions between hydrogens
  coulomb(w1.rh1_, w2.rh1_, w1.fh1_, w2.fh1_, U, charge2_);
  coulomb(w1.rh1_, w2.rh2_, w1.fh1_, w2.fh2_, U, charge2_);
  coulomb(w1.rh2_, w2.rh1_, w1.fh2_, w2.fh1_, U, charge2_);
  coulomb(w1.rh2_, w2.rh2_, w1.fh2_, w2.fh2_, U, charge2_);
  // interactions between H and O.
  coulomb(w1.ro_, w2.rh1_, w1.fo_, w2.fh1_, U, -2.0 * charge2_);
  coulomb(w1.ro_, w2.rh2_, w1.fo_, w2.fh2_, U, -2.0 * charge2_);
  coulomb(w1.rh1_, w2.ro_, w1.fh1_, w2.fo_, U, -2.0 * charge2_);
  coulomb(w1.rh2_, w2.ro_, w1.fh2_, w2.fo_, U, -2.0 * charge2_);
  // interactions between O1, O2
  coulomb(w1.ro_, w2.ro_, w1.fo_, w2.fo_, U, 4.0 * charge2_);
}

void SpceCcl::initialiseRho(Vector3 const &v, Rho &ro) {
  // re_ = r_CCL and roh_ = r_SPC
  ro._1 = (v._1 - roh_) / (v._1 - roh_ + re_);
  ro._2 = ro._1 * ro._1;
  ro._3 = ro._2 * ro._1;
  double const a = v._1 - roh_ + re_;
  double const d = re_ / a / a / v._1;
  for (int i = 0; i < 3; ++i)
    ro.n[i] = v.v[i] * d;
}

void SpceCcl::intramolecular(Water &w, double &energy) {
  Vector3 v1, v2;
  distance(w.rh1_, w.ro_, v1);
  distance(w.rh2_, w.ro_, v2);
  // ------ prepare --------------------
  Rho ro1, ro2;
  initialiseRho(v1, ro1);
  initialiseRho(v2, ro2);

  // ------- prepare Delta theta
  Dtheta dth;
  initialiseDtheta(v1, v2, dth, theta_); // theta_ SPC equilibrium angle.
  Ccl::intramolecular(ro1, ro2, dth, energy, w.fh1_, w.fh2_, w.fo_);
}
} // namespace forcefields
