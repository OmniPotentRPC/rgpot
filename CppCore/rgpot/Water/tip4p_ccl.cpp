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
TIP4P potential for water
@author Jean-Claude C. Berthet
@date 2006-2007
University of Iceland
*/
#include "rgpot/Water/tip4p_ccl.hpp"
#include <algorithm>
#include <cassert>
#include <cmath>
#include <vector>
// If unit_system.hpp is removed the system of unit will be  (Energy: eV,
// distance: Angstrom, time: fs, charge: e).
#include "rgpot/Water/tip4p_unit_system.hpp"

namespace forcefields {
/* defined(FORCEFIELDS_UNIT_SYSTEM_HPP) && \
( FORCEFIELDS_UNIT_SYSTEM_HPP !=
FORCEFIELDS_UNIT_SYSTEM_ELECTRONVOLT_ANGSTROM_FEMTOSECOND_ECHARGE) //*/
namespace {
double const re_ = 0.9572 * unit_system::ANGSTROM;
double const thetae_ = 104.52 * unit_system::DEGREE;
double const charge_ = 0.520 * unit_system::ECHARGE; ///< Charge on one hydrogen
double const charge2_ = charge_ * charge_;           ///< Square of # charge_
double const sigma_ =
    3.154 *
    unit_system::ANGSTROM; ///< Lennard-Jones sigma between oxygen atoms.
double const epsilon_ =
    78.0 * unit_system::KELVIN; ///< Lennard-Jones epsilon between oxygen atoms.
double const ron_ = 0.150 * unit_system::ANGSTROM; ///< Distance between oxygen
                                                   ///< and the middle charge N.
double const rok_ =
    re_ * std::cos(thetae_ / 2.0); ///< Distance between oxygen and the centre
                                   ///< of the two hydrogen atoms (point K).
double const wh_ = ron_ / rok_ * 0.5;
double const wo_ = (1.0 - wh_ * 2.0);
} // namespace

/** @class forcefields::Tip4p
@brief TIP4P forcefield with fexible molecules and group based cutoff.
The function computing the forces and energy is compute(). Parameters for the
forcefield were taken from @ref abascal2005 "Abascal et al.". The parameters are
those of TIP4P (original version). TIP4P is a potential for constrained
molecules of water. In this implementation quadratic restraints were added to
bonds OH and HH inside molecules of water. So the potential can be used without
constraints. The potential has a cutoff for long range interaction. The cutoff
can be changed by setCutoff(). There is also and switching zone at the edge of
the cutoff to cut off the interactions smoothly. The width of this switching
zone is controlled by setSwitchingWidth().\n The unit system for this potential
is eV (electron volt), Angstrom, e (e charge).
@section tip4p_references References
@anchor abascal2005
A general purpose model for the condensed phases of water: TIP4P/2005, J.L.F.
Abascal and C. Vega, J. Chem. Phys. (2005) vol. 123, p. 234505.*/

/// Pointers for one molecule of water.
struct Tip4p::Water {
  const double *const rh1_;
  const double *const rh2_;
  const double *const ro_;
  const double *const rn_;
  const double *const rc_;
  double *const fh1_;
  double *const fh2_;
  double *const fo_;
  double *const fn_;
};

Tip4p::Tip4p() : Ccl() {}

Tip4p::Tip4p(double cutoff, double switchingWidth)
    : Ccl(cutoff, switchingWidth) {}

/** Compute the forces and the energy.
The order of the atoms is very important. For this function the order is H1, H1,
H2, H2, etc ... , O1, O2, etc ... The numbers are for the molecules. The suffix
HH_O_ is to reminds the ordering of the atoms. It indicates the position of the
atoms of the first molecule, while the underscore marks the locations of other
atoms.
Two molecules interact at every periodic image within the cutoff, and a molecule
with its own images. A cell face may cut a molecule.
In a simulation, some atoms may be fixed (not allowed to move). The interaction
of two different molecules whose atoms are all fixed is left out.
@param[in]  nAtoms Number of Atoms.
@param[in]  R      coordinates.
@param[out] F     Forces.
@param[out] U     Potential energy.
@param[in]  cell   Cell vectors.
@param[in] fixed One flag for each atom, in the order of the atoms. True when
the atom is fixed. Null when all atoms move.
@throws std::invalid_argument for a singular cell and for a coordinate that is
not finite.
@throws std::domain_error when two oxygens coincide.
@warning Be careful with the order of the atoms.*/
void Tip4p::computeHH_O_(const int nAtoms, const double R[], double F[],
                         double &U, const Cell &cell, const bool fixed[]) {
  int const n = nAtoms / 3;
  std::fill_n(F, 9 * n, 0.0);
  U = 0.0;
  setPeriodicity(kOpen);
  std::vector<Molecule> const molecules = wholeMolecules(n, R, cell, wh_);
  auto const water = [&](int i, Molecule const &m, double fn[]) {
    double *const fh = F + 6 * i;
    double *const fo = F + 6 * n + 3 * i;
    return Water{m.h1, m.h2, m.o, m.n, m.c, fh, fh + 3, fo, fn};
  };
  for (int i = 0; i < n; ++i) {
    Water const w = water(i, molecules[i], nullptr);
    intramolecular(w.rh1_, w.rh2_, w.ro_, w.fh1_, w.fh2_, w.fo_, U);
  }
  walkMolecules(
      molecules, cell, cutoff_, "TIP4P", "TIP4P: two oxygens coincide",
      [&](int i, int j, Molecule const &partner) {
        if (i != j and allFixed(fixed, n, i) and allFixed(fixed, n, j)) {
          return;
        }
        double fn1[3] = {0}, fn2[3] = {0};
        Water w1 = water(i, molecules[i], fn1);
        Water w2 = water(j, partner, fn2);
        coulombWithCutoff(w1, w2, U);
        spreadWeightedForce(wo_, wh_, wh_, w1.fo_, w1.fh1_, w1.fh2_, w1.fn_);
        spreadWeightedForce(wo_, wh_, wh_, w2.fo_, w2.fh1_, w2.fh2_, w2.fn_);
        lennardJonesWithCutoff(w1, w2, U);
      });
  assert(not std::isnan(U) and not std::isinf(U));
}

/// Name of the potential.
char const *Tip4p::getName() { return "Tip4p"; }

// -----------------------------------------------------private----------------------------------------

/** Interactions between two molecules.
Coulomb interaction between two molecules of water with molecules-based cutoff
@param[in, out] w1 Molecule 1.
@param[in, out] w2 Molecule 2.
@param[in, out] U Add the potential energy to @a U.
*/
void Tip4p::coulombWithCutoff(Water &w1, Water &w2, double &U) {
  double z[3], z1, z2;
  distance(w1.rc_, w2.rc_, z, z1, z2);
  if (z1 <= cutoff_ - switchingWidth_) {
    coulombFull(w1, w2, U);
  } else if (z1 < cutoff_) {
    double f1[3][3] = {{0}}, f2[3][3] = {{0}};
    // f1[0], f1[1], 0, f1[2] are respectively, H1, H2, O, N. There is no charge
    // on O.
    Water v1 = {w1.rh1_, w1.rh2_, w1.ro_, w1.rn_, w1.rc_,
                f1[0],   f1[1],   0,      f1[2]};
    Water v2 = {w2.rh1_, w2.rh2_, w2.ro_, w2.rn_, w2.rc_,
                f2[0],   f2[1],   0,      f2[2]};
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
      w1.fn_[i] += v1.fn_[i];
      w2.fh1_[i] += v2.fh1_[i];
      w2.fh2_[i] += v2.fh2_[i];
      w2.fn_[i] += v2.fn_[i];
    };
  }
}

/** Interactions between two molecules.
Coulomb interaction between two molecules. Full interaction (i.e. no cutoff).
@param[in, out] w1 Molecule 1.
@param[in, out] w2 Molecule 2.
@param[in, out] U Add the potential energy to @a U.
@see intermolecularFull() and intermolecularSwitching().
@note The function add the force on charge N to Water::fn_ but does not spread
it to Water::fh1_, etc ...
@see spreadN().
*/
void Tip4p::coulombFull(Water &w1, Water &w2, double &U) {
  // Coulomb interactions between hydrogens
  coulomb(w1.rh1_, w2.rh1_, w1.fh1_, w2.fh1_, U, charge2_);
  coulomb(w1.rh1_, w2.rh2_, w1.fh1_, w2.fh2_, U, charge2_);
  coulomb(w1.rh2_, w2.rh1_, w1.fh2_, w2.fh1_, U, charge2_);
  coulomb(w1.rh2_, w2.rh2_, w1.fh2_, w2.fh2_, U, charge2_);
  // interactions between H and N.
  coulomb(w1.rn_, w2.rh1_, w1.fn_, w2.fh1_, U, -2.0 * charge2_);
  coulomb(w1.rn_, w2.rh2_, w1.fn_, w2.fh2_, U, -2.0 * charge2_);
  coulomb(w1.rh1_, w2.rn_, w1.fh1_, w2.fn_, U, -2.0 * charge2_);
  coulomb(w1.rh2_, w2.rn_, w1.fh2_, w2.fn_, U, -2.0 * charge2_);
  // interactions between N1, N2
  coulomb(w1.rn_, w2.rn_, w1.fn_, w2.fn_, U, 4.0 * charge2_);
}

/** Interactions between two molecules.
Lennard Jones between oxygen only with cutoff
@param[in, out] w1 Molecule of water 1.
@param[in, out] w2 Molecule of water 2.
@param[in, out] U Add the potential energy to @a U.
@see intermolecularFull() and intermolecularSwitching().
*/
void Tip4p::lennardJonesWithCutoff(Water &w1, Water &w2, double &U) {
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
} // namespace forcefields
