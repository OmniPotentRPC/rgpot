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
#pragma once
#include "ccl.hpp"
#include "rgpot/Water/water_images.hpp"
/** @file
SPC/E potential for water.
@author Jean-Claude C. Berthet
@date 2006-2007
University of Iceland
*/

namespace forcefields {
/** SPC/E+CCl water potential.
This potential combines potential SPC/E (for intermolecular interactions) with
potential CCL (for intramolecular interactions). The functions and parameters
for the SPC/E are from @ref berendsen1987 "Berendsen, et al.". References for
potential CCL can be found in in class Ccl 's documentation. The rules used to
merge these two potentials were taken from @ref amira2004 "Amira, et al".
@section spce_ccl_references References
@anchor berendsen1987
The Missing Term in Effective Pair Potentials. HJC Berendsen, JR Grigera et al.
J. Phys. Chem. @b 1987, vol. 91, p. 6269-6271 \n
@anchor amira2004
Derivation and evaluation of a flexible SPC model for liquid water. S Amira, D
Spangberg, K Hermansson, Chemical Physics, @b 2004, vol. 303, p. 327-334
*/
class SpceCcl : public Ccl {
public:
  SpceCcl();
  SpceCcl(double cutoff, double switchingWidth);

  /** Compute the forces and the energy.
      The order of the atoms is very important. For this function the order is
     H1, H1, H2, H2, etc ... , O1, O2, etc ... The numbers are for the
     molecules. The suffix HH_O_ is to reminds the ordering of the atoms. It
     indicates the position of the atoms of the first molecule, while the
     underscore marks the locations of other atoms.
      Two molecules interact at every periodic image within the cutoff, and a
     molecule with its own images. A cell face may cut a molecule.
      In a simulation, some atoms may be fixed (not allowed to move). The
     interaction of two different molecules whose atoms are all fixed is left
     out.
      @param[in]  nAtoms Number of Atoms.
      @param[in]  R      coordinates.
      @param[out] F     Forces.
      @param[out] U     Potential energy.
      @param[in]  cell   Cell vectors.
      @param[in] fixed One flag for each atom, in the order of the atoms. True
     when the atom is fixed. Null when all atoms move.
      @throws std::invalid_argument for a singular cell and for a coordinate
     that is not finite.
      @throws std::domain_error when two oxygens coincide.
      @warning Be careful with the order of the atoms.*/
  void computeHH_O_(const int nAtoms, const double R[], double F[], double &U,
                    const Cell &cell, const bool fixed[] = nullptr);

  char const *getName() const; ///< Name of the potential.

protected:
  /** Pointers to molecule of water.
  Pointers to coordinates and forces of a molecule of water.
  */
  struct Water {
    Water(double const rh1[], double const rh2[], double const ro[],
          double const rc[], double fh1[], double fh2[], double fo[])
        : rh1_(rh1), rh2_(rh2), ro_(ro), rc_(rc), fh1_(fh1), fh2_(fh2),
          fo_(fo) {}
    Water(Water const &w, double fh1[], double fh2[], double fo[])
        : rh1_(w.rh1_), rh2_(w.rh2_), ro_(w.ro_), rc_(w.rc_), fh1_(fh1),
          fh2_(fh2), fo_(fo) {}
    void addForces(Water const &w) {
      for (int a = 0; a < 3; ++a) {
        fh1_[a] += w.fh1_[a];
        fh2_[a] += w.fh2_[a];
        fo_[a] += w.fo_[a];
      };
    }
    const double *const rh1_;
    const double *const rh2_;
    const double *const ro_;
    const double *const rc_;
    double *const fh1_;
    double *const fh2_;
    double *const fo_;
  };

  /** Interactions within a molecules.
      CCL interaction with @ref amira2004 "Amira's grafting rules".
      @param[in, out] water   Add forces.
      @param[in, out] U Add energy to @a U.
      */
  void intramolecular(Water &water, double &U);

  /** Interactions between two molecules.
      Lennard Jones between oxygen only with cutoff
      @param[in, out] w1 Molecule of water 1.
      @param[in, out] w2 Molecule of water 2.
      @param[in, out] U Add the potential energy to @a U.
      @see intermolecularFull() and intermolecularSwitching().
      */
  void lennardJonesWithCutoff(Water &w1, Water &w2, double &U);

  /** Interactions between two molecules.
      Coulomb interaction between two molecules of water with molecules-based
     cutoff
      @param[in, out] w1 Molecule 1.
      @param[in, out] w2 Molecule 2.
      @param[in, out] U Add the potential energy to @a U.
      @see intermolecularFull() and intermolecularSwitching().
      */
  void coulombWithCutoff(Water &w1, Water &w2, double &U);

  /** Interactions between two molecules.
      Coulomb interaction between two molecules. Full interaction (i.e. no
     cutoff).
      @param[in, out] w1 Molecule 1.
      @param[in, out] w2 Molecule 2.
      @param[in, out] U Add the potential energy to @a U.
      @see intermolecularFull() and intermolecularSwitching().
      */
  void coulombFull(Water &w1, Water &w2, double &U);

  /// Distance OH
  static const double roh_;
  /// Angle HOH
  static const double theta_;
  /// Distance HH
  static const double rhh_;
  /// Charge on one hydrogen
  static const double charge_;
  /// Square of # charge_
  static const double charge2_;
  /// Lennard-Jones. See PotentialBase::sigma() and PotentialBase::epsilon() for
  /// definition
  static const double A_;
  /// Lennard-Jones. See PotentialBase::sigma() and PotentialBase::epsilon() for
  /// definition
  static const double B_;
  /// Lennard-Jones. See PotentialBase::lennardJones() for definition.
  static const double sigma_;
  /// Lennard-Jones. See PotentialBase::lennardJones() for definition.
  static const double epsilon_;
  /// Polarisation correction. Energy added per molecule (see @ref berendsen1987
  /// "original publication" for definition).
  static double const polarisationEnergy_;

private:
  /** Initialise Rho.
  Compute Rho coordinates according to @ref amira2004 "Amira's grafting rules":
  @f[
      \rho^{SPC+CCL}=\frac{r-r^{SPC}_e}{r-r^{SPC}_e+r^{CCL}_e}
      @f]
  @f[
      \frac{d\rho}{d\mathbf
  r}=\frac{-r_e^{CCL}}{\left(r-r^{SPC}_e+r^{CCL}_e\right)^2}\frac{\mathbf r}{r}
      @f]
  */
  void initialiseRho(Vector3 const &v, Rho &r);
};
} // namespace forcefields
