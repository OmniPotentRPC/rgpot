/**
 * @brief Definitions for supported potential energy surface types.
 *
 * This file defines the central @c PotType enumeration used throughout  the
 * library to identify and instantiate specific potentials.
 *
 * @note The implementations here are intentionally limited for demonstration
 * only. [eOn](https://eondocs.org) has a server component with a much larger
 * set of supported potentials.
 */

#pragma once
// MIT License
// Copyright 2023--present rgpot developers

#include "rgpot/base_types.hpp"

namespace rgpot {

/**
 * @brief Supported potential energy surface types.
 *
 * This enumeration is used by the factory and registry systems to dispatch
 * calculation requests to the appropriate implementation.
 */
enum class PotType {
  UNKNOWN = 0,  //!<  The type is not defined or is invalid.
  CuH2,         //!<  Copper-Hydrogen EAM potential.
  LJ,           //!<  Standard 12-6 Lennard-Jones pairwise potential.
  XTB,          //!<  GFN tight-binding via xtb (GFNFF/GFN0/GFN1/GFN2).
  TBLite,       //!<  GFN tight-binding via tblite (GFN1/GFN2/IPEA1).
  Metatomic,    //!<  ML atomistic models via metatomic/PyTorch.
  NWChem,       //!<  QM via runtime-loaded NWChem C ABI engine.
  CPMD,         //!<  PW-DFT via runtime-loaded CPMD C ABI engine.
  Morse,        //!<  Pairwise Morse potential (platinum parameters).
  LJCluster,    //!<  Free-boundary 12-6 Lennard-Jones for clusters.
  ZBL,          //!<  Screened nuclear repulsion (Ziegler-Biersack-Littmark).
  SWSi,         //!<  Stillinger-Weber silicon. eOn epsilon, 2.3149945 eV.
  EDIP,         //!<  Environment-dependent interatomic potential (silicon).
  LenoskySi,    //!<  Lenosky cubic-spline MEAM silicon, force-matched to LDA.
  TersoffSi,    //!<  Tersoff silicon; 1989 Si-C when any Z is not 14.
  EAMAl,        //!<  Double-exponential EAM aluminium.
  FeHe,         //!<  Fe-He embedded atom with species-dependent terms.
  WaterH,       //!<  Andersson potH-H2O surface for one H atom in water.
  D3,           //!<  Grimme DFT-D3 via s-dftd3 (in-process Potential summand).
  D4,           //!<  Grimme DFT-D4 via dftd4 (in-process Potential summand).
  Expr,         //!<  Lepton expression over named Potential children.
  Uma,          //!<  UMA / OMol from an AOTInductor .pt2.
  Skala,        //!<  Skala XC on NWChem DFT (libnwchemc).
  MOPAC,        //!<  OpenMOPAC via runtime-loaded mopacc C ABI engine.
  EMT,          //!<  Effective medium theory (Asap). Copper unless rasmussen.
  EAMCell,      //!<  Cell-list embedded-atom potential.
  TIP4P,        //!<  Flexible TIP4P water. Built with -Dwith_water=true.
  SPCE,         //!<  Flexible SPC/E water. Built with -Dwith_water=true.
  TIP4PPt,      //!<  TIP4P water on platinum. Built with -Dwith_water=true.
  IPI,          //!<  i-PI socket server. Built with -Dwith_ipi (POSIX).
  SuttonChen,   //!<  Sutton-Chen 10-8. Reduced units by default.
  SWSi1985,     //!<  Stillinger-Weber silicon, 1985 parameters.
  EAMTable,     //!<  EAM / Finnis-Sinclair tables. -Dwith_eam_table=true.
  Lammps,       //!<  Shifted Lennard-Jones via the engine plugin.
  Gromacs,      //!<  Shifted Lennard-Jones; nm and kJ/mol stored once.
  OpenMM,       //!<  Shifted Lennard-Jones; nm and kJ/mol stored once.
  CP2K,         //!<  CP2K Quickstep via the libcp2k shim. -Dwith_cp2k.
  LrCoulomb,    //!<  Ewald, smooth PME, or damped shifted force.
  LrDispersion, //!<  D3(BJ), D4, MBD, or SO3LR QDO dispersion.
  LrNlh,        //!<  SO3LR NLH short-range repulsion.
  LrSum,        //!<  Weighted sum of child potentials (rgpot::SumPot).
  Eckart,
  MullerBrown,
  ModifiedMullerBrown,
  LepsHH2,
  LepsHCl2,
  LepsFH2,
  DoubleWell,
  CoupledProtonWell,
  CBE,    //!< CH5 2008 surface of the linked potlibc.
  D2,     //!<  Grimme DFT-D2 lattice sum (rgpot::D2Pot).
  D2Cpmd, //!<  CPMD's minimum-image empirical D2 (rgpot::D2CpmdPot).
  MEAM,   //!< Modified embedded-atom method (LAMMPS meam files).
  ORCA,   //!< ORCA energy and gradient through a child process.
  Engine, //!< An engine library over the generic engine C ABI (EnginePot).
  ORCAC,  //!< ORCA through the split liborcac shim (ORCACPot).
  LepsCollinear, //!< Collinear LEPS with one parameter set per bond.
  QMC,           //!< QMCPACK energy with an error bar through libqmcpackc.
  Buckingham,    //!< Exp-6 pair. Uniform coefficients, or one set per species
                 //!< pair.
  Born, //!< Born-Mayer-Huggins pair. Uniform coefficients, or one set per
        //!< species pair.
  Mie,  //!< Mie pair. Uniform coefficients, or one set per species pair.
  StillingerWeber, //!< Stillinger-Weber pair and angle terms from a triplet
                   //!< table.
  GPR,             //!< Gaussian-process model through libgpridge (GPRPot).
  QSC,             //!< Quantum Sutton-Chen multi-element alloy.
  KIM              //!< OpenKIM portable models through libkim-api (KIMPot).
};

/**
 * @brief Whether a potential of this type has no charge or spin setting.
 *
 * True only for the fixed functions of the positions, for which charge 0 and
 * multiplicity 1 are the only state. False for every type that reads a charge
 * or a multiplicity, and for the types that hold another potential or program
 * (sums, engines, sockets), whose state this library cannot see. A type that
 * is not listed is false.
 */
[[nodiscard]] constexpr bool hasNoChargeSetting(PotType type) noexcept {
  switch (type) {
  case PotType::CuH2:
  case PotType::LJ:
  case PotType::Morse:
  case PotType::LJCluster:
  case PotType::ZBL:
  case PotType::SWSi:
  case PotType::EDIP:
  case PotType::LenoskySi:
  case PotType::TersoffSi:
  case PotType::EAMAl:
  case PotType::FeHe:
  case PotType::WaterH:
  case PotType::D3:
  case PotType::EMT:
  case PotType::EAMCell:
  case PotType::TIP4P:
  case PotType::SPCE:
  case PotType::TIP4PPt:
  case PotType::SuttonChen:
  case PotType::SWSi1985:
  case PotType::EAMTable:
  case PotType::Lammps:
  case PotType::Gromacs:
  case PotType::OpenMM:
  case PotType::LrNlh:
  case PotType::Eckart:
  case PotType::MullerBrown:
  case PotType::ModifiedMullerBrown:
  case PotType::LepsHH2:
  case PotType::LepsHCl2:
  case PotType::LepsFH2:
  case PotType::LepsCollinear:
  case PotType::DoubleWell:
  case PotType::CoupledProtonWell:
  case PotType::CBE:
  case PotType::D2:
  case PotType::D2Cpmd:
  case PotType::MEAM:
  case PotType::Buckingham:
  case PotType::Born:
  case PotType::Mie:
  case PotType::StillingerWeber:
    return true;
  default:
    return false;
  }
}

} // namespace rgpot
