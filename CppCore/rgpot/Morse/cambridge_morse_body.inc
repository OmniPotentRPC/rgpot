/*
 * Pair walk shared by the generic and AVX2 copies. Included inside a
 * function whose arguments are x, n, rho, energy and gradient, with
 * RGPOT_MORSE_FMA naming the fma of that copy. Products are not contracted:
 * each fma is the one rounding the force update does.
 *
 * The pairs of one atom are taken RGPOT_MORSE_BLOCK at a time. Everything
 * that depends on one pair alone is computed for the whole block, and the
 * sums then run pair by pair, so the block size does not change a bit.
 */
{
  double d0[RGPOT_MORSE_BLOCK];
  double d1[RGPOT_MORSE_BLOCK];
  double d2[RGPOT_MORSE_BLOCK];
  double r2[RGPOT_MORSE_BLOCK];
  double r[RGPOT_MORSE_BLOCK];
  double a[RGPOT_MORSE_BLOCK];
  double coef[RGPOT_MORSE_BLOCK];
  size_t k;
  size_t i;
  size_t j;
  double e = 0.0;
  for (k = 0; k < 3 * n; k++) {
    gradient[k] = 0.0;
  }
  for (i = 0; i < n; i++) {
    double *const gi = gradient + 3 * i;
    const double x0 = x[3 * i];
    const double x1 = x[3 * i + 1];
    const double x2 = x[3 * i + 2];
    size_t m;
    for (j = i + 1; j < n; j += m) {
      const double *const xj = x + 3 * j;
      double *const gj = gradient + 3 * j;
      m = n - j < RGPOT_MORSE_BLOCK ? n - j : RGPOT_MORSE_BLOCK;
      for (k = 0; k < m; k++) {
        d0[k] = x0 - xj[3 * k];
        d1[k] = x1 - xj[3 * k + 1];
        d2[k] = x2 - xj[3 * k + 2];
      }
      for (k = 0; k < m; k++) {
        r2[k] = d0[k] * d0[k] + d1[k] * d1[k] + d2[k] * d2[k];
        /* The sums skip a coincident pair. Any distance above zero keeps
         * the division below defined. */
        r[k] = sqrt(r2[k] <= 0.0 ? 1.0 : r2[k]);
        a[k] = rho * (1.0 - r[k]);
      }
      rgpot_pair_morse_exp(a, m);
      for (k = 0; k < m; k++) {
        coef[k] = 2.0 * rho * (a[k] - a[k] * a[k]) / r[k];
      }
      for (k = 0; k < m; k++) {
        /* A coincidence has no direction. NaN is not <= 0, so it falls
         * through and the energy and the forces become NaN. */
        if (r2[k] <= 0.0) {
          continue;
        }
        e += a[k] * (a[k] - 2.0);
        gi[0] = RGPOT_MORSE_FMA(coef[k], d0[k], gi[0]);
        gi[1] = RGPOT_MORSE_FMA(coef[k], d1[k], gi[1]);
        gi[2] = RGPOT_MORSE_FMA(coef[k], d2[k], gi[2]);
        gj[3 * k] = RGPOT_MORSE_FMA(-coef[k], d0[k], gj[3 * k]);
        gj[3 * k + 1] = RGPOT_MORSE_FMA(-coef[k], d1[k], gj[3 * k + 1]);
        gj[3 * k + 2] = RGPOT_MORSE_FMA(-coef[k], d2[k], gj[3 * k + 2]);
      }
    }
  }
  *energy = e;
}
