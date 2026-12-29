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
Potential for water and Platinum
@author Jean-Claude C. Berthet
@date 2007
University of Iceland
*/
#include "rgpot/Water/zhu_philpott.hpp"
#include <algorithm>
#include <cassert>
#include <cmath>
#include <stdexcept>
#include <vector>

/** @class forcefields::ZhuPhilpott
@brief Forcefield for water and platinum interactions.
This forcefield is the A2 water-platinum potential invented by @ref zhu1994 "Zhu
and Philpott". It includes the SPC/E+CCL potential for interaction between the
molecules of water. The SPC/E is a potential for constrained water. This
implementation includes restraints so it may be used without constraint (see
class SpceCcl).\n The potential uses Kong's rules to combine the Lennard-Jones
parameters of platinum with oxygen and hydrogen. A @ref combinationReview
"review of combination rules" including Kong's rule can be find on the web.\n
The system of unit used by the class is (eV, Angstrom, fs, e).
@section zhu_philpott_references References
@anchor zhu1994
Interaction of water with metal surfaces, S.-B. Zhu and M.R. Philpott J. Chem.
Phys. (1994) vol. 100, No 9,  p. 6961.\n
@anchor kimura2003
A Molecular Dynamics Simulation of Water Droplet in Contact with a Platinum
Surface, T. Kimura and S. Maruyama, University of Tokyo.\n
@anchor combinationReview
Unlike Lennard-Jones Parameters for Vapor-Liquid Equilibria, Thorsten Schnabel,
Jadran Vrabec , Hans Hasse, Institut fur Technische Thermodynamik und Thermische
Verfahrenstechnik, Universitat Stuttgart, D-70550 Stuttgart, Germany,
http://www.itt.uni-stuttgart.de/~schnabel/CR.pdf.
@internal The class contains many functions with some of them calculating only
one type of interaction. Those functions often have a parameter called @a force
and one @a energy . Some of those functions simply return the force and energy
into the variables provided while others add the force and energy to the values
already stored in the variables. Look at the documentation of the function to
know how it operates. The parameter is marked as both input and ouput then it
adds the values, otherwise it is simply marked as output.
*/

namespace forcefields {
namespace {
/** The mirror of the metal must map the lattice onto itself.
Otherwise the mirror images of the periodic images are not the periodic images
of the mirror images, and the sum over them has no meaning.
*/
void requireMirrorLattice(Cell const &cell) {
  rgpot::nlist::MinimumImage const nearest(cell.data(), {true, true, true});
  for (int v = 0; v < 3; ++v) {
    double const *const h = cell.data() + 3 * v;
    double rest[3] = {h[0], h[1], -h[2]};
    nearest.fold(rest[0], rest[1], rest[2]);
    if (std::hypot(rest[0], rest[1], rest[2]) >
        1e-8 * std::hypot(h[0], h[1], h[2])) {
      throw std::invalid_argument(
          "TIP4P-Pt: the mirror plane z = 0 does not map the periodic cell "
          "onto itself; put the first two cell vectors into that plane and "
          "the third at right angles to it");
    }
  }
}
} // namespace

template <class P>
ZhuPhilpott<P>::ZhuPhilpott()
    : SpceCcl() {
  nPlatinum_ = 0;
  positions_.clear();
  forces_.clear();
}

template <class P>
ZhuPhilpott<P>::ZhuPhilpott(double cutoff, double switchingWidth)
    : SpceCcl(cutoff, switchingWidth) {
  nPlatinum_ = 0;
  positions_.clear();
  forces_.clear();
}

template <class P>
ZhuPhilpott<P>::ZhuPhilpott(ZhuPhilpott const &zhuPhilpott)
    : SpceCcl(zhuPhilpott) {
  setPlatinum(zhuPhilpott.nPlatinum_, zhuPhilpott.positions_.data());
}

template <class P>
void ZhuPhilpott<P>::operator=(ZhuPhilpott const &zhuPhilpott) {
  if (this == &zhuPhilpott) {
    return;
  }
  SpceCcl::operator=(zhuPhilpott);
  setPlatinum(zhuPhilpott.nPlatinum_, zhuPhilpott.positions_.data());
}

template <class P> ZhuPhilpott<P>::~ZhuPhilpott() = default;

/** Compute water-platinum forcefield.
@param[in] nWater Number of molecules of water.
@param[in] nPt    Number of platinum atoms.
@param[in] r      Positions of the atoms.
@param[out] f     Forces on the atoms.
@param[out] energy Potential energy.
@param[in]  cell  Cell vectors.
@param[in]  fixed True for fixed atoms, false otherwise.
The order of the atoms is all hydrogens (hydrogens belonging to the same
molecule are next to each others), all oxygen, all platinum. The length of
arrays @a r and @a f is @f$ 3\times(3 \times nWater+nPt) @f$. The length of
array @a fixed is @f$ 3 \times nWater+nPt @f$. When @a fixed is provided the
interaction of two different molecules whose atoms are all fixed is left out.
The parameter is optional.
@throws std::invalid_argument for a singular cell, for a cell that the mirror
does not map onto itself and for a coordinate that is not finite.
@throws std::domain_error when two atoms coincide, and when an oxygen lies in
the mirror plane.
@warning  The conductivity is simulated by interaction a mirror images of
charges. The mirror surface is set at z=0, which should correspond to the
location of the highest layer of platinum atoms.
*/
template <class P>
void ZhuPhilpott<P>::computeHH_O_Pt_(const int nWater, const int nPt,
                                     const double r[], double f[],
                                     double &energy, const Cell &cell,
                                     bool const fixed[]) {
  compute(nWater, r, f, nPt, r + 9 * nWater, f + 9 * nWater, energy, cell,
          fixed);
}

/** Compute water-platinum interactions, call with water's positions only.
This function is called with the coordinates of the atoms of water only.
The positions of the platinum atoms must have been previously provided through
function setPlatinum().
@param[in] nWater Number of molecules of water.
@param[in] r      Positions of atoms in water.
@param[out] f     Forces on the atoms in water.
@param[out] energy Potential energy.
@param[in]  cell  Cell vectors.
@param[in]  fixed True for fixed atoms, false otherwise.
The length of arrays @a r and @a f is @f$ 9\times nWater @f$.
The length of array @a fixed is @f$ 3 \times nWater @f$.
@note The function does not return the forces on platinum atoms as they as
assumed to be fixed.
@see setPlatinum() and computeHH_O_Pt_().
*/
template <class P>
void ZhuPhilpott<P>::computeHH_O_(const int nWater, const double r[],
                                  double f[], double &energy, const Cell &cell,
                                  bool const fixed[]) {
  compute(nWater, r, f, nPlatinum_, positions_.data(), forces_.data(), energy,
          cell, fixed);
}

/// Number of platinum atoms.
/// @see setPlatinum().
template <class P> int ZhuPhilpott<P>::nPlatinum() const { return nPlatinum_; }

/** Initialises the positions of the atoms of platinum.
Use before calling computeHH_O_().
*/
template <class P>
void ZhuPhilpott<P>::setPlatinum(int nPlatinum, double const positions[]) {
  assert(nPlatinum >= 0);
  nPlatinum_ = nPlatinum;
  int const n = nPlatinum * 3;
  positions_.assign(positions, positions + n);
  forces_.assign(n, 0.0);
}

/// Name of the potential.
template <class P> char const *ZhuPhilpott<P>::getName() {
  return "ZhuPhilpott";
}

/** Compute forces and energy.
@param[in] "nWater, r"  Number of molecules, positions of their atoms.
@param[out] f     Forces on the atoms of water.
@param[in] "nPt, rPt"  Number of platinum atoms and their positions.
@param[out] fPt   Forces on the platinum.
@param[out] energy Potential energy.
@param[in] cell   Cell vectors.
@param[in] fixed  True for the fixed atoms of water, or null.
*/
template <class P>
void ZhuPhilpott<P>::compute(int nWater, double const r[], double f[], int nPt,
                             double const rPt[], double fPt[], double &energy,
                             Cell const &cell, bool const fixed[]) {
  int const nAtoms = 3 * nWater;
  std::fill_n(f, 3 * nAtoms, 0.0);
  std::fill_n(fPt, 3 * nPt, 0.0);
  energy = 0.0;
  if (nAtoms + nPt == 0) {
    return;
  }
  std::vector<double> points(r, r + 3 * nAtoms);
  points.insert(points.end(), rPt, rPt + 3 * nPt);
  requireMirrorLattice(rgpot::nlist::closedCell(
      points.data(), points.size() / 3, cell.data(), 1.0));
  setPeriodicity(kOpen);

  std::vector<Molecule> molecules = wholeMolecules(nWater, r, cell, 0.0);
  auto const water = [&](int i, Molecule const &m) {
    return Water(m.h1, m.h2, m.o, m.c, f + 6 * i, f + 6 * i + 3,
                 f + 6 * nWater + 3 * i);
  };
  for (int i = 0; i < nWater; ++i) {
    Water w = water(i, molecules[i]);
    intramolecular(w, energy);
  }

  // Called Vw-core in Zhu and Philpott.
  walkImages(points.data(), nAtoms + nPt, cell, cutoff_, "TIP4P-Pt",
             "TIP4P-Pt: two atoms coincide",
             [&](int i, int j, double const d[3]) {
               if (i < nAtoms and j >= nAtoms) {
                 interactWithPt(d, i >= 2 * nWater, f + 3 * i,
                                fPt + 3 * (j - nAtoms), energy);
               }
             });

  // Molecule nWater + i is the mirror image of molecule i. Called Vw-cond in
  // Zhu and Philpott.
  for (int i = 0; i < nWater; ++i) {
    molecules.push_back(molecules[i].mirrored());
  }
  const auto waterPair = [&](int i, int j, Molecule const &partner) {
    int const k = j % nWater;
    if (i >= nWater or (i != k and allFixed(fixed, nWater, i) and
                        allFixed(fixed, nWater, k))) {
      return;
    }
    Water w1 = water(i, molecules[i]);
    if (j < nWater) {
      Water w2 = water(j, partner);
      lennardJonesWithCutoff(w1, w2, energy);
      coulombWithCutoff(w1, w2, energy, 1.0);
      return;
    }
    double fm[3][3] = {{0}};
    Water w2(partner.h1, partner.h2, partner.o, partner.c, fm[0], fm[1],
             fm[2]);
    // -2 is given as the relative permittivity. This value is not the
    // permittivity of the metal which is infinite in the case of a perfect
    // metal. It is the value (1+epsilon_r)/(1-epsilon_r) which is equal to
    // -1 for a perfect metal. This value is the 'effective' permittivity
    // for the interaction of a charge with a mirror image.
    coulombWithCutoff(w1, w2, energy, -2.0);
    // The image moves with molecule k, in the opposite direction along z.
    Water source = water(k, molecules[k]);
    double *const fk[3] = {source.fh1_, source.fh2_, source.fo_};
    for (int site = 0; site < 3; ++site) {
      fk[site][0] += fm[site][0];
      fk[site][1] += fm[site][1];
      fk[site][2] -= fm[site][2];
    }
  };
  try {
    walkMolecules(molecules, cell, cutoff_, "TIP4P-Pt",
                  "TIP4P-Pt: two oxygens coincide", waterPair);
  } catch (const std::domain_error &) {
    // The walk counts molecules and mirror images, and no two atoms coincide.
    throw std::domain_error("TIP4P-Pt: an oxygen lies in the mirror plane or "
                            "on the mirror image of another one");
  }
  assert(not std::isnan(energy) and not std::isinf(energy));
}

/** Interaction of an atom of water with an atom of platinum. Includes cutoff.
@param[in]  d   Position of the atom of water less that of the platinum.
@param[in]  isOxygen   True for an oxygen, false for a hydrogen.
@param[in, out] "fWater, fPt"   Add the forces on both atoms.
@param[in, out] energy Add the energy.
*/
template <class P>
void ZhuPhilpott<P>::interactWithPt(double const d[], bool isOxygen,
                                    double fWater[], double fPt[],
                                    double &energy) {
  double const r = norm(d);
  if (r >= cutoff_) {
    return;
  }
  double const epsilon = isOxygen ? P::epsilonOPt_ : P::epsilonHPt_;
  double const sigma = isOxygen ? P::sigmaOPt_ : P::sigmaHPt_;
  double const C10 = isOxygen ? P::C10_O_ : P::C10_H_;
  double force[3] = {0}, radial = 0.0, en = 0.0;
  anisotropic(d, force, en, epsilon, sigma, P::alpha_);
  isotropic10(r, radial, en, epsilon, sigma, C10);
  for (int k = 0; k < 3; ++k) {
    force[k] += radial * d[k] / r;
  }
  if (r > cutoff_ - switchingWidth_) {
    double const platinum[3] = {0};
    double opposite[3] = {-force[0], -force[1], -force[2]};
    switching(d, platinum, force, opposite, en);
  }
  for (int k = 0; k < 3; ++k) {
    fWater[k] += force[k];
    fPt[k] -= force[k];
  }
  energy += en;
}

/** Anisotropic interaction between water and platinum.
The isotropic iteraction between a atom Pt and an atom O or H of a molecule of
water has the function form:
@f[
    E=4\epsilon\left[
        \left(\frac{\sigma^2}{\alpha^2\rho^2+z^2}\right)^6-\left(\frac{\sigma^2}{\rho^2/\alpha^2+z^2}\right)^3
        \right]
    @f]
@param[in]      distance   Vector distance between to atom.
@param[in, out]      force         Vector force created by the interaction
between the two atoms.
@param[in, out]      energy      Energy created by the interaction.
@param[in] epsilon See equation.
@param[in] sigma See equation.
@param[in] alpha See equation.
@internal The subroutine has not been optimised.*/
template <class P>
void ZhuPhilpott<P>::anisotropic(const double distance[], double force[],
                                 double &energy, double const epsilon,
                                 double const sigma, double const alpha) {
  double z2, z, a, b, A, B, dE_da, dE_db, rho, rho2, alpha2;
  // WARNING: F1 and F2 are incremented.
  alpha2 = alpha * alpha;
  double f;
  rho2 = distance[0] * distance[0] + distance[1] * distance[1];
  rho = std::sqrt(rho2);
  z = distance[2];
  z2 = z * z;
  double sigma2 = sigma * sigma;
  a = sigma2 / (rho2 * alpha2 + z2);
  b = sigma2 / (rho2 / alpha2 + z2);
  double a2 = a * a, a3 = a2 * a;
  double b2 = b * b;
  A = a3 * a3; // a^6
  B = b * b2;  // b^3
  energy += 4.0 * epsilon * (A - B);
  dE_da = 24.0 * epsilon * a2 * a3; // a^5
  dE_db = -12.0 * epsilon * b2;     // b^2
  double invSigma2 = 1.0 / sigma2;
  f = 2.0 * (dE_da * a2 * alpha2 + dE_db * b2 / alpha2) * invSigma2;
  force[0] += f * distance[0];
  force[1] += f * distance[1];
  f = 2.0 * (dE_da * a2 + dE_db * b2) * invSigma2;
  force[2] += f * distance[2];
}

/** Isotropic interaction between water and platinum.
The isotropic iteraction between a atom Pt and an atom O or H of a molecule of
water has the functional form:
@f[ E=-4\epsilon\ C_{10}\left(\frac{\sigma}{r}\right)^{10} @f]
@param[in]      distance    Distance between two atoms.
@param[in,out]     force   Force create by the interaction between the two
atoms.
@param[in,out]      energy    Energy created by the interaction.
@param[in] epsilon See equation.
@param[in] sigma See equation.
@param[in] C10 See equation.
@internal The subroutine has not been optimised.*/
template <class P>
void ZhuPhilpott<P>::isotropic10(double const distance, double &force,
                                 double &energy, double const epsilon,
                                 double const sigma, double const C10) {
  double const s = sigma / distance;
  double s10 = s * s * s * s * s;
  s10 *= s10;
  energy += -4.0 * epsilon * C10 * s10;
  force -= 40.0 * epsilon * C10 * s10 / distance;
}

/** Coulomb interaction between two molecules within the swithcing zone.
The precondition for using the function is that the distance between @a w1 and
@a w2 defined as @f$ |\mathbf r_{n1}-\mathbf r_{n2}| @f$ verifies the equation:
@f[
    C_{utoff}-S_{witchingWidth} < |\mathbf r_{n1}-\mathbf r_{n2}| < C_{utoff}
    @f]
@param[in, out] w1 Molecule 1.
@param[in, out] w2 Molecule 2.
@param[in, out] U Add the potential energy to @a U.
@param[in] relativePermittivity Relative permittivity.
@see getCutOff() and getSwitchingWidth().
*/
template <class P>
void ZhuPhilpott<P>::coulombWithCutoff(Water &w1, Water &w2, double &U,
                                       double const relativePermittivity) {
  double z[3], z1, z2;
  distance(w1.rc_, w2.rc_, z, z1, z2);
  if (z1 <= cutoff_ - switchingWidth_) {
    coulombFull(w1, w2, U, relativePermittivity);
  } else if (z1 < cutoff_) {
    double f1[3][3] = {{0}}, f2[3][3] = {{0}};
    Water v1(w1, f1[0], f1[1], f1[2]);
    Water v2(w2, f2[0], f2[1], f2[2]);
    double energy = 0.0;
    coulombFull(v1, v2, energy, relativePermittivity);
    ChargeGroup<3> g1 = {v1.rc_, 0, f1};
    ChargeGroup<3> g2 = {v2.rc_, 0, f2};
    switching(g1, g2, energy, cutoff_, switchingWidth_);
    U += energy;
    w1.addForces(v1);
    w2.addForces(v2);
  };
}

/** Coulomb interaction between two molecules with cutoff.
Coulomb interaction between two molecules of water.
@param[in, out] "w1, w2" Water molecules.
@param[in, out] U Add the potential energy to @a U.
@param[in] relativePermittivity
@see getCutOff() and getSwitchingWidth().
*/
template <class P>
void ZhuPhilpott<P>::coulombFull(Water &w1, Water &w2, double &U,
                                 double const relativePermittivity) {
  // q^2/relativePermittivity;
  const double qq2overEr = charge2_ / relativePermittivity;
  // Coulomb interactions between hydrogens
  coulomb(w1.rh1_, w2.rh1_, w1.fh1_, w2.fh1_, U, qq2overEr);
  coulomb(w1.rh1_, w2.rh2_, w1.fh1_, w2.fh2_, U, qq2overEr);
  coulomb(w1.rh2_, w2.rh1_, w1.fh2_, w2.fh1_, U, qq2overEr);
  coulomb(w1.rh2_, w2.rh2_, w1.fh2_, w2.fh2_, U, qq2overEr);
  // interactions between H and O.
  coulomb(w1.ro_, w2.rh1_, w1.fo_, w2.fh1_, U, -2.0 * qq2overEr);
  coulomb(w1.ro_, w2.rh2_, w1.fo_, w2.fh2_, U, -2.0 * qq2overEr);
  coulomb(w1.rh1_, w2.ro_, w1.fh1_, w2.fo_, U, -2.0 * qq2overEr);
  coulomb(w1.rh2_, w2.ro_, w1.fh2_, w2.fo_, U, -2.0 * qq2overEr);
  // interactions between O1, O2
  coulomb(w1.ro_, w2.ro_, w1.fo_, w2.fo_, U, 4.0 * qq2overEr);
}

template class ZhuPhilpott<zhu_philpott_parameters::Standard>;
template class ZhuPhilpott<zhu_philpott_parameters::Iceland>;
} // namespace forcefields
