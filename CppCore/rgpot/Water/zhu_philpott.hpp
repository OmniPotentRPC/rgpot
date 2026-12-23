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
#include <vector>
/** @file
Potential for water and Platinum
@author Jean-Claude C. Berthet
@date 2007
University of Iceland
*/
#include "rgpot/Water/spce_ccl.hpp"
#include "zhu_philpott_parameters.hpp"

namespace forcefields {
template <class P = zhu_philpott_parameters::Standard>
class ZhuPhilpott : public SpceCcl, private P {
public:
  ZhuPhilpott();
  ZhuPhilpott(double cutoff, double switchingWidth);
  ZhuPhilpott(ZhuPhilpott const &);
  void operator=(ZhuPhilpott const &);
  ~ZhuPhilpott();
  void computeHH_O_Pt_(const int nWater, const int nPt, const double r[],
                       double f[], double &energy, const Cell &cell,
                       bool const fixed[] = nullptr);
  void computeHH_O_(const int nWater, const double r[], double f[],
                    double &energy, const Cell &cell,
                    bool const fixed[] = nullptr);
  int nPlatinum() const;
  void setPlatinum(int nPlatinum, double const positions[]);
  static char const *getName();

private:
  void compute(int nWater, double const r[], double f[], int nPt,
               double const rPt[], double fPt[], double &energy,
               Cell const &cell, bool const fixed[]);
  void interactWithPt(double const d[], bool isOxygen, double fWater[],
                      double fPt[], double &energy);
  void anisotropic(const double distance[], double force[], double &energy,
                   double const epsilon, double const sigma,
                   double const alpha);
  void isotropic10(double const distance, double &force, double &energy,
                   double const epsilon, double const sigma, double const C10);
  void coulombWithCutoff(Water &w1, Water &w2, double &u,
                         double const relativePermittivity);
  void coulombFull(Water &w1, Water &w2, double &U,
                   double const relativePermittivity);
  int nPlatinum_{0};
  std::vector<double> positions_;
  std::vector<double> forces_;
};
extern template class ZhuPhilpott<zhu_philpott_parameters::Standard>;
extern template class ZhuPhilpott<zhu_philpott_parameters::Iceland>;
} // namespace forcefields
