// SPDX-License-Identifier: MIT
// Copyright (c) 2026 Rohit Goswami
// Copyright 2023--present rgpot developers
// Copyright (c) 2018-2026, Arm Limited.
//
// The exponential and its table adapt math/scalar/ha/exp.c and exp_data.c
// from Arm Optimized Routines at 18338174d3812d660564e7660a3dc4537252262b.
// EXP_TABLE_BITS=7, EXP_POLY_ORDER=5, TOINT_INTRINSICS=0,
// EXP_POLY_WIDE=0, EXP_USE_TOINT_NARROW=0. The scale step is always fused.
// The following MIT license covers the Arm sources.
//
// Copyright (c) 1999-2022, Arm Limited.
//
// Permission is hereby granted, free of charge, to any person obtaining a copy
// of this software and associated documentation files (the "Software"), to deal
// in the Software without restriction, including without limitation the rights
// to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
// copies of the Software, and to permit persons to whom the Software is
// furnished to do so, subject to the following conditions:
//
// The above copyright notice and this permission notice shall be included in all
// copies or substantial portions of the Software.
//
// THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
// IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
// FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
// AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
// LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
// OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
// SOFTWARE.

#ifndef RGSAFEMATH_SCALAR_HPP
#define RGSAFEMATH_SCALAR_HPP

#include <math.h>

#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>
#if defined(__SSE2__)
#include <emmintrin.h>
#endif

// Clang defines no macro for -fassociative-math or -freciprocal-math, so
// functions that rely on their operations as written start with this. It ends
// with the function.
#if defined(__clang__) && __clang_major__ >= 17
#define RGSAFEMATH_KEEP_ORDER \
    _Pragma("clang fp reassociate(off)") _Pragma("clang fp reciprocal(off)")
#elif defined(__clang__)
#define RGSAFEMATH_KEEP_ORDER _Pragma("clang fp reassociate(off)")
#else
#define RGSAFEMATH_KEEP_ORDER
#endif

// Prevent implicit FP contraction in inline scalar helpers without leaking a
// file-scope pragma into consumer translation units and without attaching
// GCC's optimize("fp-contract=off") attribute (which blocks inlining into -O3
// callers). GCC and Clang both honor a zero-instruction SIMD register barrier.
// On Clang 18, `#pragma clang fp contract(off)` does not override
// -ffp-contract=fast, so the barrier is used on Clang as well.
namespace rgsafemath {

namespace detail {
// Clang in the MSVC driver mode defines __clang__ and not __GNUC__.
static inline double round_barrier(double x) noexcept {
#if (defined(__GNUC__) || defined(__clang__)) && (defined(__x86_64__) || defined(__i386__)) && \
    defined(__SSE2__)
    __asm__ volatile("" : "+x"(x));
    return x;
#elif (defined(__GNUC__) || defined(__clang__)) && defined(__aarch64__)
    __asm__ volatile("" : "+w"(x));
    return x;
#elif defined(__GNUC__) || defined(__clang__)
    volatile double v = x;
    return v;
#else
    return x;
#endif
}

#if defined(__SSE2__)
// Two numbers that no later operation fuses with.
#if defined(__GNUC__) || defined(__clang__)
__attribute__((always_inline))
#endif
static inline __m128d round_barrier(__m128d x) noexcept {
#if defined(__GNUC__) || defined(__clang__)
    __asm__("" : "+x"(x));
#endif
    return x;
}
#endif

// A product that rounds before any later sum. An x86 target without fused
// instructions cannot contract, so there the value passes through and loops
// still vectorize. AVX-512 has the instructions even under -mno-fma. The
// macros are those of the file, so in a function with target("fma") the value
// can still fuse. Code that has a barrier anyway takes round_barrier instead.
template <class T>
#if defined(__GNUC__) || defined(__clang__)
__attribute__((always_inline))
#endif
static inline T unfused(T x) noexcept {
#if defined(__SSE2__) && !defined(__FMA__) && !defined(__FMA4__) && !defined(__AVX512F__)
    return x;
#else
    return round_barrier(x);
#endif
}

// Keep a rounded intermediate in place when -ffast-math lets the compiler
// treat floating-point addition and multiplication as associative. In a
// strict build this is the plain value, and loops still vectorize.
static inline double ordered(double x) noexcept {
// The CUDA front end sees the host preprocessor's builtin probes but
// cannot parse this GCC expression. Use the host register barrier there.
#if defined(__has_builtin) && !defined(__NVCC__)
#if __has_builtin(__builtin_assoc_barrier)
#define RGSAFEMATH_ASSOC_BARRIER
#endif
#endif
#if defined(RGSAFEMATH_ASSOC_BARRIER)
#undef RGSAFEMATH_ASSOC_BARRIER
    return __builtin_assoc_barrier(x);
#elif defined(__NVCC__) || defined(__FAST_MATH__) || defined(__ASSOCIATIVE_MATH__)
    return round_barrier(x);
#else
    return x;
#endif
}

// Round a*b+c once. With -funsafe-math-optimizations, which -ffast-math
// implies, Clang splits std::fma into a product and a sum when the target has
// no such instruction. No macro tells, so always hide the library call there.
static inline double fused(double a, double b, double c) noexcept {
#if defined(__clang__) && defined(__x86_64__) && !defined(__FMA__)
    double (*library)(double, double, double) = ::fma;
    __asm__("" : "+r"(library));
    return library(a, b, c);
#else
    return std::fma(a, b, c);
#endif
}

// IEEE 754 binary64 division immune to -freciprocal-math hoisting (x / b -> x * (1/b)).
static inline double div_ieee(double a, double b) noexcept {
#if defined(__GNUC__) && (defined(__x86_64__) || defined(__i386__)) && defined(__AVX__)
    double dst;
    __asm__("vdivsd %2, %1, %0" : "=x"(dst) : "x"(a), "x"(b));
    return dst;
#elif defined(__GNUC__) && (defined(__x86_64__) || defined(__i386__)) && defined(__SSE2__)
    double dst = a;
    __asm__("divsd %1, %0" : "+x"(dst) : "x"(b));
    return dst;
#elif defined(__GNUC__) && defined(__aarch64__)
    double dst;
    __asm__("fdiv %d0, %d1, %d2" : "=w"(dst) : "w"(a), "w"(b));
    return dst;
#else
    return round_barrier(round_barrier(a) / round_barrier(b));
#endif
}

// IEEE 754 binary64 square root immune to -funsafe-math-optimizations reciprocal approximation.
static inline double sqrt_ieee(double x) noexcept {
#if defined(__GNUC__) && (defined(__x86_64__) || defined(__i386__)) && defined(__AVX__)
    double dst;
    __asm__("vsqrtsd %1, %1, %0" : "=x"(dst) : "x"(x));
    return dst;
#elif defined(__GNUC__) && (defined(__x86_64__) || defined(__i386__)) && defined(__SSE2__)
    double dst;
    __asm__("sqrtsd %1, %0" : "=x"(dst) : "x"(x));
    return dst;
#elif defined(__GNUC__) && defined(__aarch64__)
    double dst;
    __asm__("fsqrt %d0, %d1" : "=w"(dst) : "w"(x));
    return dst;
#else
    return round_barrier(std::sqrt(round_barrier(x)));
#endif
}

// Add from left to right.
template <class... Rest>
static inline double ordered_sum(double a, double b, Rest... rest) noexcept {
    RGSAFEMATH_KEEP_ORDER
    const double s = ordered(a + b);
    if constexpr (sizeof...(rest) == 0)
        return s;
    else
        return ordered_sum(s, rest...);
}

// At -O0 the compiler can emit the inline table and its helpers as weak
// symbols. Keep them local to each consumer, including the FMA templates.
#if defined(__GNUC__) && !defined(_WIN32)
#pragma GCC visibility push(hidden)
#endif
namespace table_exp {
inline constexpr std::uint64_t kInfinityBits = std::uint64_t{0x7ff} << 52;

static_assert(std::numeric_limits<double>::is_iec559 && sizeof(double) == sizeof(std::uint64_t),
              "table exponential requires IEEE binary64");

inline constexpr int kExpTableBits = 7;
inline constexpr int kExpN = 1 << kExpTableBits;
inline constexpr double kInvLn2N = 0x1.71547652b82fep0 * static_cast<double>(kExpN);
inline constexpr double kNegLn2hiN = -0x1.62e42fefa0000p-8;
inline constexpr double kNegLn2loN = -0x1.cf79abc9e3b3ap-47;
inline constexpr double kShift = 0x1.8p52;
// Last four coefficients for EXP_POLY_ORDER == 5, N == 128, !EXP_POLY_WIDE.
inline constexpr double kC2 = 0x1.ffffffffffdbdp-2;
inline constexpr double kC3 = 0x1.555555555543cp-3;
inline constexpr double kC4 = 0x1.55555cf172b91p-5;
inline constexpr double kC5 = 0x1.1111167a4d017p-7;

// 2^(k/N) ~= H[k]*(1 + T[k]); tab[2*k] = asuint64(T[k]),
// tab[2*k+1] = asuint64(H[k]) - (k << 52)/N.
// Value lookups need no cross-library symbol. Keep the coefficients local
// so a shared consumer never needs to resolve a hidden inline variable.
alignas(16) static constexpr std::uint64_t kExpTab[2 * kExpN] = {
    0x0ull,
    0x3ff0000000000000ull,
    0x3c9b3b4f1a88bf6eull,
    0x3feff63da9fb3335ull,
    0xbc7160139cd8dc5dull,
    0x3fefec9a3e778061ull,
    0xbc905e7a108766d1ull,
    0x3fefe315e86e7f85ull,
    0x3c8cd2523567f613ull,
    0x3fefd9b0d3158574ull,
    0xbc8bce8023f98efaull,
    0x3fefd06b29ddf6deull,
    0x3c60f74e61e6c861ull,
    0x3fefc74518759bc8ull,
    0x3c90a3e45b33d399ull,
    0x3fefbe3ecac6f383ull,
    0x3c979aa65d837b6dull,
    0x3fefb5586cf9890full,
    0x3c8eb51a92fdeffcull,
    0x3fefac922b7247f7ull,
    0x3c3ebe3d702f9cd1ull,
    0x3fefa3ec32d3d1a2ull,
    0xbc6a033489906e0bull,
    0x3fef9b66affed31bull,
    0xbc9556522a2fbd0eull,
    0x3fef9301d0125b51ull,
    0xbc5080ef8c4eea55ull,
    0x3fef8abdc06c31ccull,
    0xbc91c923b9d5f416ull,
    0x3fef829aaea92de0ull,
    0x3c80d3e3e95c55afull,
    0x3fef7a98c8a58e51ull,
    0xbc801b15eaa59348ull,
    0x3fef72b83c7d517bull,
    0xbc8f1ff055de323dull,
    0x3fef6af9388c8deaull,
    0x3c8b898c3f1353bfull,
    0x3fef635beb6fcb75ull,
    0xbc96d99c7611eb26ull,
    0x3fef5be084045cd4ull,
    0x3c9aecf73e3a2f60ull,
    0x3fef54873168b9aaull,
    0xbc8fe782cb86389dull,
    0x3fef4d5022fcd91dull,
    0x3c8a6f4144a6c38dull,
    0x3fef463b88628cd6ull,
    0x3c807a05b0e4047dull,
    0x3fef3f49917ddc96ull,
    0x3c968efde3a8a894ull,
    0x3fef387a6e756238ull,
    0x3c875e18f274487dull,
    0x3fef31ce4fb2a63full,
    0x3c80472b981fe7f2ull,
    0x3fef2b4565e27cddull,
    0xbc96b87b3f71085eull,
    0x3fef24dfe1f56381ull,
    0x3c82f7e16d09ab31ull,
    0x3fef1e9df51fdee1ull,
    0xbc3d219b1a6fbffaull,
    0x3fef187fd0dad990ull,
    0x3c8b3782720c0ab4ull,
    0x3fef1285a6e4030bull,
    0x3c6e149289cecb8full,
    0x3fef0cafa93e2f56ull,
    0x3c834d754db0abb6ull,
    0x3fef06fe0a31b715ull,
    0x3c864201e2ac744cull,
    0x3fef0170fc4cd831ull,
    0x3c8fdd395dd3f84aull,
    0x3feefc08b26416ffull,
    0xbc86a3803b8e5b04ull,
    0x3feef6c55f929ff1ull,
    0xbc924aedcc4b5068ull,
    0x3feef1a7373aa9cbull,
    0xbc9907f81b512d8eull,
    0x3feeecae6d05d866ull,
    0xbc71d1e83e9436d2ull,
    0x3feee7db34e59ff7ull,
    0xbc991919b3ce1b15ull,
    0x3feee32dc313a8e5ull,
    0x3c859f48a72a4c6dull,
    0x3feedea64c123422ull,
    0xbc9312607a28698aull,
    0x3feeda4504ac801cull,
    0xbc58a78f4817895bull,
    0x3feed60a21f72e2aull,
    0xbc7c2c9b67499a1bull,
    0x3feed1f5d950a897ull,
    0x3c4363ed60c2ac11ull,
    0x3feece086061892dull,
    0x3c9666093b0664efull,
    0x3feeca41ed1d0057ull,
    0x3c6ecce1daa10379ull,
    0x3feec6a2b5c13cd0ull,
    0x3c93ff8e3f0f1230ull,
    0x3feec32af0d7d3deull,
    0x3c7690cebb7aafb0ull,
    0x3feebfdad5362a27ull,
    0x3c931dbdeb54e077ull,
    0x3feebcb299fddd0dull,
    0xbc8f94340071a38eull,
    0x3feeb9b2769d2ca7ull,
    0xbc87deccdc93a349ull,
    0x3feeb6daa2cf6642ull,
    0xbc78dec6bd0f385full,
    0x3feeb42b569d4f82ull,
    0xbc861246ec7b5cf6ull,
    0x3feeb1a4ca5d920full,
    0x3c93350518fdd78eull,
    0x3feeaf4736b527daull,
    0x3c7b98b72f8a9b05ull,
    0x3feead12d497c7fdull,
    0x3c9063e1e21c5409ull,
    0x3feeab07dd485429ull,
    0x3c34c7855019c6eaull,
    0x3feea9268a5946b7ull,
    0x3c9432e62b64c035ull,
    0x3feea76f15ad2148ull,
    0xbc8ce44a6199769full,
    0x3feea5e1b976dc09ull,
    0xbc8c33c53bef4da8ull,
    0x3feea47eb03a5585ull,
    0xbc845378892be9aeull,
    0x3feea34634ccc320ull,
    0xbc93cedd78565858ull,
    0x3feea23882552225ull,
    0x3c5710aa807e1964ull,
    0x3feea155d44ca973ull,
    0xbc93b3efbf5e2228ull,
    0x3feea09e667f3bcdull,
    0xbc6a12ad8734b982ull,
    0x3feea012750bdabfull,
    0xbc6367efb86da9eeull,
    0x3fee9fb23c651a2full,
    0xbc80dc3d54e08851ull,
    0x3fee9f7df9519484ull,
    0xbc781f647e5a3ecfull,
    0x3fee9f75e8ec5f74ull,
    0xbc86ee4ac08b7db0ull,
    0x3fee9f9a48a58174ull,
    0xbc8619321e55e68aull,
    0x3fee9feb564267c9ull,
    0x3c909ccb5e09d4d3ull,
    0x3feea0694fde5d3full,
    0xbc7b32dcb94da51dull,
    0x3feea11473eb0187ull,
    0x3c94ecfd5467c06bull,
    0x3feea1ed0130c132ull,
    0x3c65ebe1abd66c55ull,
    0x3feea2f336cf4e62ull,
    0xbc88a1c52fb3cf42ull,
    0x3feea427543e1a12ull,
    0xbc9369b6f13b3734ull,
    0x3feea589994cce13ull,
    0xbc805e843a19ff1eull,
    0x3feea71a4623c7adull,
    0xbc94d450d872576eull,
    0x3feea8d99b4492edull,
    0x3c90ad675b0e8a00ull,
    0x3feeaac7d98a6699ull,
    0x3c8db72fc1f0eab4ull,
    0x3feeace5422aa0dbull,
    0xbc65b6609cc5e7ffull,
    0x3feeaf3216b5448cull,
    0x3c7bf68359f35f44ull,
    0x3feeb1ae99157736ull,
    0xbc93091fa71e3d83ull,
    0x3feeb45b0b91ffc6ull,
    0xbc5da9b88b6c1e29ull,
    0x3feeb737b0cdc5e5ull,
    0xbc6c23f97c90b959ull,
    0x3feeba44cbc8520full,
    0xbc92434322f4f9aaull,
    0x3feebd829fde4e50ull,
    0xbc85ca6cd7668e4bull,
    0x3feec0f170ca07baull,
    0x3c71affc2b91ce27ull,
    0x3feec49182a3f090ull,
    0x3c6dd235e10a73bbull,
    0x3feec86319e32323ull,
    0xbc87c50422622263ull,
    0x3feecc667b5de565ull,
    0x3c8b1c86e3e231d5ull,
    0x3feed09bec4a2d33ull,
    0xbc91bbd1d3bcbb15ull,
    0x3feed503b23e255dull,
    0x3c90cc319cee31d2ull,
    0x3feed99e1330b358ull,
    0x3c8469846e735ab3ull,
    0x3feede6b5579fdbfull,
    0xbc82dfcd978e9db4ull,
    0x3feee36bbfd3f37aull,
    0x3c8c1a7792cb3387ull,
    0x3feee89f995ad3adull,
    0xbc907b8f4ad1d9faull,
    0x3feeee07298db666ull,
    0xbc55c3d956dcaebaull,
    0x3feef3a2b84f15fbull,
    0xbc90a40e3da6f640ull,
    0x3feef9728de5593aull,
    0xbc68d6f438ad9334ull,
    0x3feeff76f2fb5e47ull,
    0xbc91eee26b588a35ull,
    0x3fef05b030a1064aull,
    0x3c74ffd70a5fddcdull,
    0x3fef0c1e904bc1d2ull,
    0xbc91bdfbfa9298acull,
    0x3fef12c25bd71e09ull,
    0x3c736eae30af0cb3ull,
    0x3fef199bdd85529cull,
    0x3c8ee3325c9ffd94ull,
    0x3fef20ab5fffd07aull,
    0x3c84e08fd10959acull,
    0x3fef27f12e57d14bull,
    0x3c63cdaf384e1a67ull,
    0x3fef2f6d9406e7b5ull,
    0x3c676b2c6c921968ull,
    0x3fef3720dcef9069ull,
    0xbc808a1883ccb5d2ull,
    0x3fef3f0b555dc3faull,
    0xbc8fad5d3ffffa6full,
    0x3fef472d4a07897cull,
    0xbc900dae3875a949ull,
    0x3fef4f87080d89f2ull,
    0x3c74a385a63d07a7ull,
    0x3fef5818dcfba487ull,
    0xbc82919e2040220full,
    0x3fef60e316c98398ull,
    0x3c8e5a50d5c192acull,
    0x3fef69e603db3285ull,
    0x3c843a59ac016b4bull,
    0x3fef7321f301b460ull,
    0xbc82d52107b43e1full,
    0x3fef7c97337b9b5full,
    0xbc892ab93b470dc9ull,
    0x3fef864614f5a129ull,
    0x3c74b604603a88d3ull,
    0x3fef902ee78b3ff6ull,
    0x3c83c5ec519d7271ull,
    0x3fef9a51fbc74c83ull,
    0xbc8ff7128fd391f0ull,
    0x3fefa4afa2a490daull,
    0xbc8dae98e223747dull,
    0x3fefaf482d8e67f1ull,
    0x3c8ec3bc41aa2008ull,
    0x3fefba1bee615a27ull,
    0x3c842b94c3a9eb32ull,
    0x3fefc52b376bba97ull,
    0x3c8a64a931d185eeull,
    0x3fefd0765b6e4540ull,
    0xbc8e37bae43be3edull,
    0x3fefdbfdad9cbe14ull,
    0x3c77893b4d91cd9dull,
    0x3fefe7c1819e90d8ull,
    0x3c5305c14160cc89ull,
    0x3feff3c22b8f71f1ull
};

// Under -ffinite-math-only Clang treats an infinite or NaN argument or result
// of a function as undefined. Hide the bits so that it cannot drop one.
inline std::uint64_t opaque(std::uint64_t u) noexcept {
#if defined(__GNUC__) && defined(__FINITE_MATH_ONLY__) && __FINITE_MATH_ONLY__
  __asm__("" : "+r"(u));
#endif
  return u;
}

inline std::uint64_t as_u64(double x) noexcept {
  std::uint64_t u = 0;
  std::memcpy(&u, &x, sizeof(u));
  return opaque(u);
}

inline double as_f64(std::uint64_t u) noexcept {
  u = opaque(u);
  double x = 0;
  std::memcpy(&x, &u, sizeof(x));
  return x;
}

// The biased exponent cannot represent the scale directly. Move the scale
// into the normal range, then compensate before rounding to a subnormal.
template <class Fma>
inline double rescale(double tmp, std::uint64_t sbits, std::uint64_t ki, Fma fma) noexcept {
    RGSAFEMATH_KEEP_ORDER
    if ((ki & 0x80000000ull) == 0) {
        const double scale = as_f64(sbits - (1009ull << 52));
        return 0x1p1009 * fma(scale, tmp, scale);
    }
    const double scale = as_f64(sbits + (1022ull << 52));
    double y = fma(scale, tmp, scale);
    if (y < 1.0) {
        double lo = ordered(ordered(scale - y) + round_barrier(scale * tmp));
        const double hi = ordered(1.0 + y);
        lo = ordered_sum(ordered(1.0 - hi), y, lo);
        y = ordered(ordered(hi + lo) - 1.0);
        if (y == 0.0) return 0.0;
    }
    return 0x1p-1022 * y;
}
}  // namespace table_exp
}  // namespace detail

/// Table-based binary64 exponential for reproducible trajectories. Requires
/// round-to-nearest and gradual underflow. The supplied function must
/// round a*b+c once. Use exp_certified for the certified path.
template <class Fma>
inline double exp_table(double x, Fma fma) noexcept {
    RGSAFEMATH_KEEP_ORDER
    using namespace detail::table_exp;
    using detail::ordered;
    using detail::ordered_sum;
    using detail::round_barrier;
    constexpr std::uint64_t overflow = 0x40862e42fefa39ef;  // 709.782712893384
    constexpr double underflow = -7.45133219101941108420e+02;
    const double ax = std::abs(x);
    if (ax < 0x1p-54) return 1.0 + x;
    // Compare integers. Fast-math flags assume that x is finite.
    if (as_u64(ax) > overflow) {
        if (as_u64(ax) > kInfinityBits) return as_f64(as_u64(x)) + x;
        if (as_u64(x) == as_u64(ax)) return as_f64(kInfinityBits);
        if (as_u64(ax) == kInfinityBits || x < underflow) return 0.0;
    }

    // x = k log(2)/128 + r. Only the final scale operation may fuse.
    const double shifted = ordered(round_barrier(kInvLn2N * x) + kShift);
    const std::uint64_t ki = as_u64(shifted);
    const double kd = ordered(shifted - kShift);
    const double r = ordered_sum(x, round_barrier(kd * kNegLn2hiN), round_barrier(kd * kNegLn2loN));
    const std::uint64_t idx = 2 * (ki % kExpN);
    const std::uint64_t sbits = kExpTab[idx + 1] + (ki << (52 - kExpTableBits));
    const double tail = as_f64(kExpTab[idx]);
    const double r2 = ordered(r * r);
    const double p = round_barrier(r2 * ordered(kC2 + round_barrier(r * kC3)));
    const double q = round_barrier(ordered(r2 * r2) * ordered(kC4 + round_barrier(r * kC5)));
    const double tmp = ordered_sum(tail, r, p, q);
    if (ax >= 512.0) return rescale(tmp, sbits, ki, fma);
    const double scale = as_f64(sbits);
    return fma(scale, tmp, scale);
}

/// Use the platform's single-rounding multiply-add for the scale step.
inline double exp_table(double x) noexcept {
    return exp_table(x, [](double a, double b, double c) { return detail::fused(a, b, c); });
}

#if defined(__GNUC__) && !defined(_WIN32)
#pragma GCC visibility pop
#endif

/// @brief Evaluate x squared divided by weight without losing the square to range.
/// Keep the ordinary product and division whenever the square is normal.
/// For large x the quotient cannot underflow. For small x it cannot overflow.
/// In either case, a quotient outside binary64 range implies a result outside
/// that range as well. Each operation rounds separately.
inline double square_over(double x, double weight) noexcept {
    RGSAFEMATH_KEEP_ORDER
    const double magnitude = std::abs(x);
    if (magnitude < 0x1p-511 || magnitude >= 0x1p512)
        return detail::ordered(x / weight) * x;
    return detail::ordered(x * x) / weight;
}
}  // namespace rgsafemath

#endif
