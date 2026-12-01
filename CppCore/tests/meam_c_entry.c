/* MIT License
 * Copyright 2023--present rgpot developers
 *
 * The MEAM C entry is declared in a header a C compiler can include.
 * A null config is rejected, which is enough to link the symbol.
 */
#include "rgpot/MEAM/rgpot_meam.h"

int main(void) {
  const int status =
      rgpot_meam_energy_forces(0, 0, 0, 0, 0, 0, 0, 0, 0);
  return status == 1 ? 0 : 1;
}
