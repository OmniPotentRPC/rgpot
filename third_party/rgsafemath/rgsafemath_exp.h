/* SPDX-License-Identifier: MIT
 * Copyright (c) 2026 Rohit Goswami
 *
 * Header-only counterpart of rgsafemath-core's elem::exp_inline.
 * Requires IEEE binary64, round-to-nearest-even, gradual underflow and
 * ordinary expression ordering, and no x87 arithmetic. No link to the Rust
 * library is needed.
 */
#ifndef RGSAFEMATH_EXP_H
#define RGSAFEMATH_EXP_H

#include <float.h>
#include <math.h>
#include <stddef.h>
#include <stdint.h>
#include <string.h>

/* RGSM_FMA_ALWAYS: every CPU that runs this build has the instruction.
 * RGSM_FMA_X86: the CPU decides at run time. The kernels then exist twice,
 * compiled with the instruction and with rgsm_fma_soft.
 * Neither: rgsm_fma_soft everywhere. */
#if defined(__FMA__) || defined(__FP_FAST_FMA) || defined(__aarch64__) || \
    defined(_M_ARM64) || (defined(_MSC_VER) && defined(__AVX2__))
#define RGSM_FMA_ALWAYS 1
#endif
#if (defined(__GNUC__) && defined(__SSE2_MATH__)) || \
    (defined(_MSC_VER) && defined(_M_X64) && !defined(_M_ARM64EC))
#define RGSM_FMA_X86 1
#include <immintrin.h>
#if defined(_MSC_VER)
#include <intrin.h>
#endif
#endif

#if defined(__GNUC__)
#define RGSM_INLINE static inline __attribute__((always_inline))
#define RGSM_COLD static __attribute__((noinline, cold, unused))
#elif defined(_MSC_VER)
#define RGSM_INLINE static __forceinline
#define RGSM_COLD static __declspec(noinline)
#else
#define RGSM_INLINE static inline
#define RGSM_COLD static
#endif
#if defined(__GNUC__)
#define RGSM_TARGET(isa) __attribute__((target(isa)))
#else
#define RGSM_TARGET(isa)
#endif

static inline double rgsm_exp_value(uint64_t word) {
    double value;
    memcpy(&value, &word, sizeof(value));
    return value;
}

static inline uint64_t rgsm_exp_bits(double value) {
    uint64_t word;
    memcpy(&word, &value, sizeof(word));
    return word;
}

/* Separate the high product from its residual even with contraction on. */
RGSM_INLINE double rgsm_exp_product(double a, double b) {
#if defined(__GNUC__) && defined(__SSE2_MATH__)
    double hi = a * b;
    __asm__("" : "+x"(hi));
    return hi;
#elif defined(__GNUC__) && defined(__aarch64__)
    double hi = a * b;
    __asm__("" : "+w"(hi));
    return hi;
#else
    volatile double hi = a * b;
    return hi;
#endif
}

/* Significand below 2^53 with its top bit set, and exponent, of a finite
 * nonzero number. */
static inline uint64_t rgsm_fma_split(uint64_t word, int *exponent) {
    uint64_t m = word & UINT64_C(0xfffffffffffff);
    int e = (int)((word >> 52) & 0x7ff);
    if (e != 0) {
        m |= UINT64_C(1) << 52;
    } else {
        for (e = 1; !(m >> 52); --e) m <<= 1;
    }
    *exponent = e - 1075;
    return m;
}

/* fma(a, b, c) in integers, for every input. */
RGSM_COLD double rgsm_fma_integer(double a, double b, double c) {
    const uint64_t top = UINT64_C(1) << 63, inf = UINT64_C(0x7ff) << 52;
    const uint64_t wa = rgsm_exp_bits(a), wb = rgsm_exp_bits(b), wc = rgsm_exp_bits(c);
    const uint64_t sp = (wa ^ wb) & top, sc = wc & top;
    /* c alone cannot change an infinite or invalid product, and a finite
     * product cannot change an infinite or invalid c. */
    if ((wa & inf) == inf || (wb & inf) == inf) return a * b + c;
    if ((wc & inf) == inf) return c + c;
    if ((wa & ~top) == 0 || (wb & ~top) == 0) return a * b + c;

    int ea, eb, ec = 0;
    const uint64_t ma = rgsm_fma_split(wa, &ea), mb = rgsm_fma_split(wb, &eb);
    /* The product has 105 or 106 bits in ph:pl. */
    const uint64_t a0 = ma & 0xffffffffu, a1 = ma >> 32;
    const uint64_t b0 = mb & 0xffffffffu, b1 = mb >> 32;
    const uint64_t mid = a1 * b0 + ((a0 * b0) >> 32);
    const uint64_t low = a0 * b1 + (mid & 0xffffffffu);
    uint64_t ph = a1 * b1 + (mid >> 32) + (low >> 32);
    uint64_t pl = (low << 32) | ((a0 * b0) & 0xffffffffu);
    int ep = ea + eb;
    uint64_t sign = sp;
    if ((wc & ~top) != 0) {
        /* Shift both terms up to bit 125, so that a sum still fits. */
        const int up = (ph >> 41) ? 20 : 21;
        ph = (ph << up) | (pl >> (64 - up));
        pl <<= up;
        ep -= up;
        uint64_t ch = rgsm_fma_split(wc, &ec) << 9, cl = 0;
        ec -= 73;
        /* xh:xl is the larger term and yh:yl the smaller one. */
        const int c_larger = ec > ep || (ec == ep && (ch > ph || (ch == ph && pl == 0)));
        uint64_t xh = c_larger ? ch : ph, xl = c_larger ? cl : pl;
        uint64_t yh = c_larger ? ph : ch, yl = c_larger ? pl : cl;
        int d = c_larger ? ec - ep : ep - ec;
        ep = c_larger ? ec : ep;
        sign = c_larger ? sc : sp;
        /* Align, and keep in the last bit whether a lost bit was set. */
        if (d > 127) {
            yh = 0;
            yl = 1;
        } else {
            uint64_t lost = 0;
            if (d >= 64) {
                lost = yl;
                yl = yh;
                yh = 0;
                d -= 64;
            }
            if (d > 0) {
                lost |= yl << (64 - d);
                yl = (yl >> d) | (yh << (64 - d));
                yh >>= d;
            }
            yl |= lost != 0;
        }
        if (sp == sc) {
            pl = xl + yl;
            ph = xh + yh + (pl < xl);
        } else {
            pl = xl - yl;
            ph = xh - yh - (xl < yl);
            if ((ph | pl) == 0) return 0.0;
        }
    }
    /* Normalize to bit 127. The leading bit then has exponent ep + 127. */
    if (ph == 0) {
        ph = pl;
        pl = 0;
        ep -= 64;
    }
    while (!(ph >> 63)) {
        ph = (ph << 1) | (pl >> 63);
        pl <<= 1;
        --ep;
    }
    int biased = ep + 127 + 1023;
    if (biased >= 2047) return rgsm_exp_value(sign | inf);
    /* Keep 53 bits, or fewer where the result is subnormal. */
    int drop = 11;
    if (biased <= 0) {
        drop += 1 - biased;
        biased = 1;
        if (drop > 64) return rgsm_exp_value(sign);
    }
    const uint64_t whole = drop < 64 ? ph >> drop : 0;
    const uint64_t rest = drop < 64 ? ph << (64 - drop) : ph;
    const int above = rest > top || (rest == top && (pl != 0 || (whole & 1)));
    /* The hidden bit and a carry add to the exponent field. */
    return rgsm_exp_value(sign | ((((uint64_t)biased - 1) << 52) + whole + (uint64_t)above));
}

/* Zero, or a biased exponent from lo to hi. */
RGSM_INLINE int rgsm_fma_in_band(double value, uint64_t lo, uint64_t hi) {
    const uint64_t word = rgsm_exp_bits(value);
    return (word << 1) == 0 || ((word >> 52) & 0x7ff) - lo <= hi - lo;
}

/* fma(a, b, c) without the instruction. Boldo and Melquiond, IEEE Trans.
 * Comput. 57, 462 (2008), Algorithm 5.4: the low part of the exact sum is
 * rounded to odd, so that the last addition rounds once. The error terms are
 * exact while the exponents stay in the bands below. */
RGSM_INLINE double rgsm_fma_soft(double a, double b, double c) {
#if defined(FLT_EVAL_METHOD) && (FLT_EVAL_METHOD == 0 || FLT_EVAL_METHOD == 16)
    if (rgsm_fma_in_band(a, 1023 - 479, 1023 + 479) &&
        rgsm_fma_in_band(b, 1023 - 479, 1023 + 479) &&
        rgsm_fma_in_band(c, 1023 - 899, 1023 + 899)) {
        const double split = 134217729.0; /* 2^27 + 1 */
        const double p = rgsm_exp_product(a, b);
        const double sa = rgsm_exp_product(split, a), sb = rgsm_exp_product(split, b);
        const double ah = sa - (sa - a), bh = sb - (sb - b);
        const double al = a - ah, bl = b - bh;
        const double pe = ((rgsm_exp_product(ah, bh) - p) + rgsm_exp_product(ah, bl) +
                           rgsm_exp_product(al, bh)) + rgsm_exp_product(al, bl);
        const double s = c + p, sc = s - c;
        const double t = (c - (s - sc)) + (p - sc);
        const double v = t + pe, vt = v - t;
        const double ve = (t - (v - vt)) + (pe - vt);
        uint64_t odd = rgsm_exp_bits(v);
        if (ve != 0.0 && !(odd & 1)) {
            if ((odd ^ rgsm_exp_bits(ve)) >> 63) --odd;
            else ++odd;
        }
        const double y = s + rgsm_exp_value(odd);
        if (y == 0.0) return p + c;
        if (((rgsm_exp_bits(y) >> 52) & 0x7ff) != 0) return y;
    }
#endif
    return rgsm_fma_integer(a, b, c);
}

/* The instruction. Only code that such a CPU runs may call this. */
RGSM_INLINE double rgsm_fma_hard(double a, double b, double c) {
#if defined(_MSC_VER) && defined(RGSM_FMA_X86)
    return _mm_cvtsd_f64(_mm_fmadd_sd(_mm_set_sd(a), _mm_set_sd(b), _mm_set_sd(c)));
#elif defined(__GNUC__)
    return __builtin_fma(a, b, c);
#else
    return fma(a, b, c);
#endif
}

RGSM_INLINE double rgsm_fma(double a, double b, double c, int hard) {
    return hard ? rgsm_fma_hard(a, b, c) : rgsm_fma_soft(a, b, c);
}

#if defined(RGSM_FMA_X86)
/* Bit 0: FMA. Bit 1: AVX2 and FMA. The operating system must save the
 * registers as well. */
RGSM_INLINE int rgsm_cpu(void) {
#if defined(__AVX2__) && (defined(__FMA__) || defined(_MSC_VER))
    return 3;
#elif defined(_MSC_VER)
    static volatile int known;
    int found = known;
    if (found == 0) {
        int id[4];
        found = 4;
        __cpuid(id, 0);
        const int leaves = id[0];
        __cpuid(id, 1);
        const int wanted = (1 << 12) | (1 << 27) | (1 << 28);
        if ((id[2] & wanted) == wanted && (_xgetbv(0) & 6) == 6) {
            found |= 1;
            if (leaves >= 7) {
                __cpuidex(id, 7, 0);
                if (id[1] & (1 << 5)) found |= 2;
            }
        }
        known = found;
    }
    return found & 3;
#else
    if (!__builtin_cpu_supports("fma")) return 0;
    return __builtin_cpu_supports("avx2") ? 3 : 1;
#endif
}

RGSM_TARGET("fma")
static inline double rgsm_fma_x86(double a, double b, double c) {
    return rgsm_fma_hard(a, b, c);
}
#endif

/** a * b + c, rounded once, for every input and on every CPU.
 *
 * Uses the instruction where the CPU has it and rgsm_fma_soft elsewhere. The
 * sign and the payload of a NaN are unspecified. */
static inline double rgsafemath_fma_scalar(double a, double b, double c) {
#if defined(RGSM_FMA_ALWAYS)
    return rgsm_fma_hard(a, b, c);
#else
#if defined(RGSM_FMA_X86)
    if (rgsm_cpu() & 1) return rgsm_fma_x86(a, b, c);
#endif
    return rgsm_fma_soft(a, b, c);
#endif
}

/* At the bottom of the exponent range, carry the residual into the
 * final rounding. See elem::scale_pow2_exact_or_ro. */
static inline double rgsm_exp_scale(double hi, double lo, int m) {
    const double sum = hi + lo;
    const uint64_t word = rgsm_exp_bits(sum);
    const int exponent = (int)(word >> 52) + m;
    if (exponent > 0) {
        if (exponent >= 2047) return INFINITY;
        return rgsm_exp_value((word & UINT64_C(0xfffffffffffff)) |
                              ((uint64_t)exponent << 52));
    }
    /* Each unit of the result is 2^-1074. The high sum is within
     * half a significand bit of the pair, so only an exact midpoint
     * of the shifted integer needs the sign of the residual. */
    const int shift = 1 - exponent;
    if (shift > 53) return 0.0;
    const uint64_t significand = (word & UINT64_C(0xfffffffffffff)) |
                                 (UINT64_C(1) << 52);
    const uint64_t whole = significand >> shift;
    const uint64_t fraction = significand - (whole << shift);
    const uint64_t half = UINT64_C(1) << (shift - 1);
    const double error = lo - (sum - hi);
    const int above = fraction > half ||
                      (fraction == half &&
                       (error > 0 || (error == 0 && (whole & 1))));
    /* A carry into bit 52 encodes the smallest normal number. */
    return rgsm_exp_value(whole + (uint64_t)above);
}

/* Accumulate 1 + r(1 + r(1 + ...)/2) as a pair. Including the
 * twelfth term leaves less than 6e-36 of the series for |r| < 0.011. */
RGSM_INLINE double rgsm_exp_close(double r, double dr, double th,
                                  double tl, int m, int hard) {
    double hi = 1.0, lo = 0.0;
    for (int j = 12; j > 0; --j) {
        const double p = rgsm_exp_product(hi, r);
        const double e = rgsm_fma(hi, r, -p, hard) + rgsm_fma(hi, dr, lo * r, hard);
        const double h = p + e;
        const double l = e - (h - p);
        const double inv = 1.0 / j;
        const double q = rgsm_exp_product(h, inv);
        const double dq = rgsm_exp_product(rgsm_fma(-q, (double)j, h, hard) + l, inv);
        const double a = 1.0 + q;
        const double b = (q - (a - 1.0)) + dq;
        hi = a + b;
        lo = b - (hi - a);
    }
    const double p = rgsm_exp_product(th, hi);
    const double e = rgsm_fma(th, hi, -p, hard) + rgsm_fma(th, lo, tl * hi, hard);
    return rgsm_exp_scale(p, e, m);
}

/* Refine a possible midpoint before scaling to the result grid. */
RGSM_INLINE double rgsm_exp_refine(double r, double dr, double th,
                                   double tl, int m, int tiny, int hard) {
    double q = rgsm_exp_value(UINT64_C(0x3f2a0197cad13036));
    q = rgsm_fma(q, r, rgsm_exp_value(UINT64_C(0x3f56c170c64fd0a9)), hard);
    q = rgsm_fma(q, r, rgsm_exp_value(UINT64_C(0x3f81111111130864)), hard);
    q = rgsm_fma(q, r, rgsm_exp_value(UINT64_C(0x3fa555555554f078)), hard);
    q = rgsm_fma(q, r, rgsm_exp_value(UINT64_C(0x3fc5555555555555)), hard);
    const double h = rgsm_exp_product(0.5 * r, r);
    const double h_lo = rgsm_fma(0.5 * r, r, -h, hard);
    const double p = r + h;
    const double p_err = h - (p - r);
    const double p_lo = p_err + ((h_lo + rgsm_exp_product(r * r, r * q)) +
                                  (dr + rgsm_exp_product(dr, r)));
    const double t = rgsm_exp_product(th, p);
    const double t_lo = rgsm_fma(th, p, -t, hard) +
                        (rgsm_exp_product(th, p_lo) + rgsm_exp_product(tl, p));
    const double hi = th + t;
    const double lo = (t - (hi - th)) + (t_lo + tl);
    const double sum = hi + lo;
    const double err = lo - (sum - hi);
    const double eps = rgsm_exp_value(UINT64_C(0x3bb0000000000000));
    if (tiny ? fabs(err) <= eps : sum + (err - eps) != sum + (err + eps))
        return rgsm_exp_close(r, dr, th, tl, m, hard);
    return rgsm_exp_scale(sum, err, m);
}

/* 2^(j/32) as a high and a low part. */
static inline const uint64_t *rgsm_exp_pair(int j) {
    /* Constants from crates/rgsafemath-core/src/elem.rs. */
    static const uint64_t table[32][2] = {
        {UINT64_C(0x3ff0000000000000), UINT64_C(0x0000000000000000)},
        {UINT64_C(0x3ff059b0d3158574), UINT64_C(0x3c8d73e2a475b465)},
        {UINT64_C(0x3ff0b5586cf9890f), UINT64_C(0x3c98a62e4adc610b)},
        {UINT64_C(0x3ff11301d0125b51), UINT64_C(0xbc96c51039449b3a)},
        {UINT64_C(0x3ff172b83c7d517b), UINT64_C(0xbc819041b9d78a76)},
        {UINT64_C(0x3ff1d4873168b9aa), UINT64_C(0x3c9e016e00a2643c)},
        {UINT64_C(0x3ff2387a6e756238), UINT64_C(0x3c99b07eb6c70573)},
        {UINT64_C(0x3ff29e9df51fdee1), UINT64_C(0x3c8612e8afad1255)},
        {UINT64_C(0x3ff306fe0a31b715), UINT64_C(0x3c86f46ad23182e4)},
        {UINT64_C(0x3ff371a7373aa9cb), UINT64_C(0xbc963aeabf42eae2)},
        {UINT64_C(0x3ff3dea64c123422), UINT64_C(0x3c8ada0911f09ebc)},
        {UINT64_C(0x3ff44e086061892d), UINT64_C(0x3c489b7a04ef80d0)},
        {UINT64_C(0x3ff4bfdad5362a27), UINT64_C(0x3c7d4397afec42e2)},
        {UINT64_C(0x3ff5342b569d4f82), UINT64_C(0xbc807abe1db13cad)},
        {UINT64_C(0x3ff5ab07dd485429), UINT64_C(0x3c96324c054647ad)},
        {UINT64_C(0x3ff6247eb03a5585), UINT64_C(0xbc9383c17e40b497)},
        {UINT64_C(0x3ff6a09e667f3bcd), UINT64_C(0xbc9bdd3413b26456)},
        {UINT64_C(0x3ff71f75e8ec5f74), UINT64_C(0xbc816e4786887a99)},
        {UINT64_C(0x3ff7a11473eb0187), UINT64_C(0xbc841577ee04992f)},
        {UINT64_C(0x3ff82589994cce13), UINT64_C(0xbc9d4c1dd41532d8)},
        {UINT64_C(0x3ff8ace5422aa0db), UINT64_C(0x3c96e9f156864b27)},
        {UINT64_C(0x3ff93737b0cdc5e5), UINT64_C(0xbc675fc781b57ebc)},
        {UINT64_C(0x3ff9c49182a3f090), UINT64_C(0x3c7c7c46b071f2be)},
        {UINT64_C(0x3ffa5503b23e255d), UINT64_C(0xbc9d2f6edb8d41e1)},
        {UINT64_C(0x3ffae89f995ad3ad), UINT64_C(0x3c97a1cd345dcc81)},
        {UINT64_C(0x3ffb7f76f2fb5e47), UINT64_C(0xbc75584f7e54ac3b)},
        {UINT64_C(0x3ffc199bdd85529c), UINT64_C(0x3c811065895048dd)},
        {UINT64_C(0x3ffcb720dcef9069), UINT64_C(0x3c7503cbd1e949db)},
        {UINT64_C(0x3ffd5818dcfba487), UINT64_C(0x3c82ed02d75b3707)},
        {UINT64_C(0x3ffdfc97337b9b5f), UINT64_C(0xbc91a5cd4f184b5c)},
        {UINT64_C(0x3ffea4afa2a490da), UINT64_C(0xbc9e9c23179c2893)},
        {UINT64_C(0x3fff50765b6e4540), UINT64_C(0x3c99d3e12dd8a18b)},
    };
    return table[j];
}

RGSM_INLINE double rgsm_exp_kernel(double x, int hard) {
    if (x != x) return x;
    if (x > rgsm_exp_value(UINT64_C(0x40862e42fefa39ef))) return INFINITY;
    if (x < rgsm_exp_value(UINT64_C(0xc0874910d52d3052))) return 0.0;

    /* t holds the nearest integer to x * 32 / ln(2) in its low bits.
     * The subtraction by the positive table index below is exact. */
    const double shift = 6755399441055744.0;
    const double t = rgsm_fma(x, rgsm_exp_value(UINT64_C(0x40471547652b82fe)), shift, hard);
    const double k = t - shift;
    const int j = (int)(rgsm_exp_bits(t) & 31);
    const int m = ((int)k - j) / 32;
    const double l = rgsm_exp_value(UINT64_C(0xbd7718432a1b0e26));
    const double rh = rgsm_fma(-k, rgsm_exp_value(UINT64_C(0x3f962e42ff000000)), x, hard);
    const double r = rgsm_fma(-k, l, rh, hard);
    const double tail = rgsm_exp_value(UINT64_C(0xba09ff0342542fc3));
    const double dr = rgsm_fma(-k, tail, rgsm_fma(-k, l, rh - r, hard), hard);
    const uint64_t *const pair = rgsm_exp_pair(j);
    const double th = rgsm_exp_value(pair[0]);
    const double tl = rgsm_exp_value(pair[1]);
    if (x < rgsm_exp_value(UINT64_C(0xc086232bdd7abcd2))) {
        return rgsm_exp_refine(r, dr, th, tl, m, 1, hard);
    }

    const double rr = r * r;
    const double q76 = rgsm_fma(r, rgsm_exp_value(UINT64_C(0x3f2a0197cad13036)),
                                rgsm_exp_value(UINT64_C(0x3f56c170c64fd0a9)), hard);
    const double q54 = rgsm_fma(r, rgsm_exp_value(UINT64_C(0x3f81111111130864)),
                                rgsm_exp_value(UINT64_C(0x3fa555555554f078)), hard);
    const double q = rgsm_fma(r, rgsm_fma(q76, rr, q54, hard),
                              rgsm_exp_value(UINT64_C(0x3fc5555555555555)), hard);
    const double poly = rgsm_fma(rr, rgsm_fma(q, r, 0.5, hard), dr, hard);
    const double hi = rgsm_fma(th, r, th, hard);
    const double s_lo = rgsm_fma(th, r, th - hi, hard);
    const double lo = s_lo + rgsm_fma(th, poly, rgsm_fma(tl, r, tl, hard), hard);
    /* Accept a rounded value only if both endpoints give it. */
    const double eps = rgsm_exp_value(UINT64_C(0x3c00000000000000));
    const double left = hi + (lo - eps);
    const double right = hi + (lo + eps);
    if (left != right) return rgsm_exp_refine(r, dr, th, tl, m, 0, hard);
    return rgsm_exp_value(rgsm_exp_bits(left) + ((rgsm_exp_bits(t) >> 5) << 52));
}

RGSM_COLD double rgsm_exp_soft(double x) {
    return rgsm_exp_kernel(x, 0);
}

#if defined(RGSM_FMA_X86)
RGSM_TARGET("fma")
static inline double rgsm_exp_fma(double x) {
    return rgsm_exp_kernel(x, 1);
}

RGSM_TARGET("avx2,fma")
RGSM_INLINE __m256d rgsm_exp_splat(uint64_t word) {
    return _mm256_set1_pd(rgsm_exp_value(word));
}

/* The operations of rgsm_exp_kernel on four numbers. */
RGSM_TARGET("avx2,fma")
static inline __m256d rgsm_exp_x4(__m256d x) {
    /* A result that rounds to zero passes through as exp(0). */
    const __m256d under = _mm256_cmp_pd(x, rgsm_exp_splat(UINT64_C(0xc0874910d52d3052)),
                                        _CMP_LT_OQ);
    const __m256d z = _mm256_andnot_pd(under, x);
    /* Beyond these ends a result can be subnormal, infinite or NaN. */
    const __m256d normal = _mm256_and_pd(
        _mm256_cmp_pd(z, _mm256_set1_pd(-706.0), _CMP_GE_OQ),
        _mm256_cmp_pd(z, _mm256_set1_pd(709.0), _CMP_LE_OQ));
    if (_mm256_movemask_pd(normal) != 15) {
        double lane[4];
        _mm256_storeu_pd(lane, x);
        for (int i = 0; i < 4; ++i) lane[i] = rgsm_exp_fma(lane[i]);
        return _mm256_loadu_pd(lane);
    }
    const __m256d shift = _mm256_set1_pd(6755399441055744.0);
    const __m256d t =
        _mm256_fmadd_pd(z, rgsm_exp_splat(UINT64_C(0x40471547652b82fe)), shift);
    const __m256d k = _mm256_sub_pd(t, shift);
    const __m256i word = _mm256_castpd_si256(t);
    const __m256d l = rgsm_exp_splat(UINT64_C(0xbd7718432a1b0e26));
    const __m256d rh =
        _mm256_fnmadd_pd(k, rgsm_exp_splat(UINT64_C(0x3f962e42ff000000)), z);
    const __m256d r = _mm256_fnmadd_pd(k, l, rh);
    const __m256d tail = rgsm_exp_splat(UINT64_C(0xba09ff0342542fc3));
    const __m256d dr =
        _mm256_fnmadd_pd(k, tail, _mm256_fnmadd_pd(k, l, _mm256_sub_pd(rh, r)));

    const __m256d rr = _mm256_mul_pd(r, r);
    const __m256d q76 = _mm256_fmadd_pd(
        r, rgsm_exp_splat(UINT64_C(0x3f2a0197cad13036)),
        rgsm_exp_splat(UINT64_C(0x3f56c170c64fd0a9)));
    const __m256d q54 = _mm256_fmadd_pd(
        r, rgsm_exp_splat(UINT64_C(0x3f81111111130864)),
        rgsm_exp_splat(UINT64_C(0x3fa555555554f078)));
    const __m256d q = _mm256_fmadd_pd(
        r, _mm256_fmadd_pd(q76, rr, q54),
        rgsm_exp_splat(UINT64_C(0x3fc5555555555555)));
    const __m256d poly = _mm256_fmadd_pd(
        rr, _mm256_fmadd_pd(q, r, _mm256_set1_pd(0.5)), dr);

    uint64_t bits[4];
    _mm256_storeu_si256((__m256i *)(void *)bits, word);
    const double *const p0 = (const double *)(const void *)rgsm_exp_pair((int)(bits[0] & 31));
    const double *const p1 = (const double *)(const void *)rgsm_exp_pair((int)(bits[1] & 31));
    const double *const p2 = (const double *)(const void *)rgsm_exp_pair((int)(bits[2] & 31));
    const double *const p3 = (const double *)(const void *)rgsm_exp_pair((int)(bits[3] & 31));
    const __m256d even = _mm256_insertf128_pd(_mm256_castpd128_pd256(_mm_loadu_pd(p0)),
                                              _mm_loadu_pd(p2), 1);
    const __m256d odd = _mm256_insertf128_pd(_mm256_castpd128_pd256(_mm_loadu_pd(p1)),
                                             _mm_loadu_pd(p3), 1);
    const __m256d th = _mm256_unpacklo_pd(even, odd);
    const __m256d tl = _mm256_unpackhi_pd(even, odd);
    const __m256d hi = _mm256_fmadd_pd(th, r, th);
    const __m256d s_lo = _mm256_fmadd_pd(th, r, _mm256_sub_pd(th, hi));
    const __m256d lo = _mm256_add_pd(
        s_lo, _mm256_fmadd_pd(th, poly, _mm256_fmadd_pd(tl, r, tl)));
    const __m256d eps = rgsm_exp_splat(UINT64_C(0x3c00000000000000));
    const __m256d left = _mm256_add_pd(hi, _mm256_sub_pd(lo, eps));
    const __m256d right = _mm256_add_pd(hi, _mm256_add_pd(lo, eps));
    if (_mm256_movemask_pd(_mm256_cmp_pd(left, right, _CMP_EQ_OQ)) != 15) {
        double lane[4];
        _mm256_storeu_pd(lane, x);
        for (int i = 0; i < 4; ++i) lane[i] = rgsm_exp_fma(lane[i]);
        return _mm256_loadu_pd(lane);
    }
    /* Bits 5 and up of t count the powers of two. */
    const __m256i power = _mm256_slli_epi64(_mm256_srli_epi64(word, 5), 52);
    const __m256i y = _mm256_add_epi64(_mm256_castpd_si256(left), power);
    return _mm256_andnot_pd(under, _mm256_castsi256_pd(y));
}

RGSM_TARGET("avx2,fma")
static inline void rgsm_exp_array_avx2(const double *x, double *out, size_t n) {
    size_t i = 0;
    for (; n - i >= 4; i += 4) {
        _mm256_storeu_pd(out + i, rgsm_exp_x4(_mm256_loadu_pd(x + i)));
    }
    if (i < n) {
        double lane[4] = {0.0, 0.0, 0.0, 0.0};
        memcpy(lane, x + i, (n - i) * sizeof(*x));
        _mm256_storeu_pd(lane, rgsm_exp_x4(_mm256_loadu_pd(lane)));
        memcpy(out + i, lane, (n - i) * sizeof(*x));
    }
}
#endif

/** Binary64 exponential with the reduction and rounding of exp_certified. */
static inline double rgsafemath_exp_scalar(double x) {
#if defined(RGSM_FMA_ALWAYS)
    return rgsm_exp_kernel(x, 1);
#else
#if defined(RGSM_FMA_X86)
    if (rgsm_cpu() & 1) return rgsm_exp_fma(x);
#endif
    return rgsm_exp_soft(x);
#endif
}

/** out[i] = rgsafemath_exp_scalar(x[i]) for i < n, with the same bits.
 *
 * Takes four numbers at a time on a CPU with AVX2 and FMA. out may be x
 * itself and must not overlap it in another way. */
static inline void rgsafemath_exp_array(const double *x, double *out, size_t n) {
#if defined(RGSM_FMA_X86)
    if (rgsm_cpu() & 2) {
        rgsm_exp_array_avx2(x, out, n);
        return;
    }
#endif
    for (size_t i = 0; i < n; ++i) out[i] = rgsafemath_exp_scalar(x[i]);
}

#undef RGSM_FMA_ALWAYS
#undef RGSM_FMA_X86
#undef RGSM_INLINE
#undef RGSM_COLD
#undef RGSM_TARGET

#endif
