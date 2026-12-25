// MIT License
// Copyright 2023--present rgpot developers
// Links librgpot alone, as an installed consumer does. The other frontend
// tests link the archives, so on Windows they do not see a class that the
// DLL fails to export.
#include "rgpot/CPMDPot/CPMDPot.hpp"
#include "rgpot/NWChemPot/NWChemPot.hpp"

#include <cstdio>

int main() {
  rgpot::NWChemPot nwchem;
  rgpot::CPMDPot cpmd;
  const bool nwchem_ok = nwchem.available();
  const bool cpmd_ok = cpmd.available();
  std::printf("NWChemPot engine loaded: %d\nCPMDPot engine loaded: %d\n",
              nwchem_ok, cpmd_ok);
  return nwchem_ok && cpmd_ok ? 0 : 1;
}
