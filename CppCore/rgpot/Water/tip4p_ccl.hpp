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
TIP4P potential for water
@author Jean-Claude C. Berthet
@date 2006-2007
University of Iceland
*/

namespace forcefields {
class Tip4p : public Ccl {
public:
  Tip4p();
  Tip4p(double cutoff, double switchingWidth);
  ~Tip4p() {}
  void computeHH_O_(const int nAtoms, const double R[], double F[], double &U,
                    const Cell &cell, const bool fixed[] = nullptr);
  static char const *getName();

private:
  struct Water;
  void coulombWithCutoff(Water &w1, Water &w2, double &U);
  void coulombFull(Water &w1, Water &w2, double &U);
  void lennardJonesWithCutoff(Water &w1, Water &w2, double &U);
};
} // namespace forcefields
