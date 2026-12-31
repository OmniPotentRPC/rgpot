// SPDX-License-Identifier: MIT
// Copyright (c) gpridge developers
// Copyright (c) 2026 Rohit Goswami
// See LICENSE for details.

/**
 * @file rgsafemath_exact.hpp
 * @brief Header-only exact sums and products, with additive reduction words.
 *
 * Binary64 numbers are multiples of 2^-1074. The digits below represent
 * a multiple of 2^-1074, 2^-2148 or 2^-3222 for sums of one, two or
 * three factors per term. Only value() rounds. A rank can unpack a
 * reduction and keep accumulating.
 */
#ifndef RGSAFEMATH_EXACT_HPP
#define RGSAFEMATH_EXACT_HPP

#include <rgsafemath_scalar.hpp>

#include <algorithm>
#include <array>
#include <cfenv>
#include <cfloat>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <limits>

namespace rgsafemath {

/// @brief Fixed-size Kulisch accumulator for sums and products.
template <int Factors>
class ExactAccumulator {
    static_assert(Factors >= 1 && Factors <= 3, "use one, two or three factors");
    static_assert(sizeof(double) == sizeof(std::uint64_t) &&
                  std::numeric_limits<double>::is_iec559 &&
                  std::numeric_limits<double>::digits == 53,
                  "an IEEE 754 binary64 double is required");

public:
    // Each factor spans at most 1024 + 1074 bits in units of its
    // smallest subnormal. Reserve 64 more for the count and one for sign.
    static constexpr int kLimbs = (2098 * Factors + 64 + 1 + 31) / 32;
    static constexpr int kOrigin = 1074 * Factors;
    static constexpr int kDoubleShift = kOrigin - 1074;
    static constexpr int kReductionWords = kLimbs + 1;

    /// @brief Add one binary64 value without rounding.
    void add(double x) noexcept {
        const Factor f(x);
        if (f.special()) return addSpecial(f.negative, f);
        deposit<1>({f.significand}, f.lsb + kDoubleShift, f.negative);
    }

    /// @brief Accumulate a product even when the rounded product would
    /// overflow or underflow.
    void addProduct(double a, double b) noexcept {
        static_assert(Factors >= 2, "products require at least two factors");
        const Factor x(a), y(b);
        if (x.special() || y.special())
            return addSpecial(x.negative != y.negative, x, y);
        deposit(multiply(x.significand, y.significand),
                x.lsb + y.lsb + kOrigin - 2148, x.negative != y.negative);
    }

    /// @brief Add or subtract a square, unpacking the input once.
    void addSquare(double a, bool negative = false) noexcept {
        static_assert(Factors >= 2, "squares require at least two factors");
        const Factor x(a);
        if (x.special()) return addSpecial(negative, x);
        deposit(multiply(x.significand, x.significand),
                2 * x.lsb + kOrigin - 2148, negative);
    }

    /// @brief Add the exact product of three binary64 values.
    void addTripleProduct(double a, double b, double c) noexcept {
        static_assert(Factors == 3, "triple products require three factors");
        const Factor x(a), y(b), z(c);
        if (x.special() || y.special() || z.special())
            return addSpecial((x.negative != y.negative) != z.negative, x, y, z);
        const auto p = multiply(x.significand, y.significand);
        const auto lo = multiply(p[0], z.significand);
        const auto hi = multiply(p[1], z.significand);
        const std::uint64_t mid = hi[0] + lo[1];
        deposit<3>({lo[0], mid, hi[1] + (mid < hi[0])},
                   x.lsb + y.lsb + z.lsb + kOrigin - 3222,
                   (x.negative != y.negative) != z.negative);
    }

    /// @brief Merge two partial sums without intermediate rounding.
    void merge(const ExactAccumulator& other) noexcept {
        // A digit receives at most 2^28 updates of magnitude below 2^32
        // between carries. Two such pending sums fit in a signed word.
        for (int k = 0; k < kLimbs; ++k) limb_[k] += other.limb_[k];
        special_ |= other.special_;
        normalize();
    }

    /// @brief Put every digit except the signed top digit in [0, 2^32).
    void normalize() noexcept {
        carryTo(limb_, limb_);
        pending_ = 0;
    }

    /// @brief Raw digits. Call normalize before using them in a reduction.
    std::int64_t* limbs() noexcept { return limb_; }
    const std::int64_t* limbs() const noexcept { return limb_; }

    /// @brief Replace the finite digits by the sum of canonical partials.
    void assignLimbs(const std::int64_t* digits) noexcept {
        carryTo(digits, limb_);
        pending_ = 0;
    }

    /// @brief The infinity or NaN among the terms, zero when all are finite.
    double nonfinite() const noexcept {
        return special_ ? fromBits(specialBits()) : 0.0;
    }
    void setNonfinite(double x) noexcept {
        const Factor f(x);
        special_ = 0;
        if (f.special()) addSpecial(f.negative, f);
    }

    /// @brief Write kReductionWords signed integers for componentwise sum
    /// across at most 2^31 - 1 ranks. This includes exceptional values.
    void packReduction(std::int64_t* out) const noexcept {
        carryTo(limb_, out);
        // Low and high halves count positive and negative infinities.
        // A NaN raises both flags. Neither counter can carry into the next.
        out[kLimbs] = (special_ & kPositive ? 1 : 0) +
                      (special_ & kNegative ? radix : 0);
    }

    /// @brief Restore a sum of packed words, replacing the entire state.
    void assignReduction(const std::int64_t* in) noexcept {
        assignLimbs(in);
        special_ = (static_cast<std::uint32_t>(in[kLimbs]) ? kPositive : 0) |
                   (in[kLimbs] >= radix ? kNegative : 0);
    }

    /// @brief Round once to binary64, nearest with ties to even.
    [[nodiscard]] double value() const noexcept {
        if (special_) return fromBits(specialBits());
        ExactAccumulator work;
        carryTo(limb_, work.limb_);
        const bool negative = work.limb_[kLimbs - 1] < 0;
        if (negative) {
            for (auto& digit : work.limb_) digit = -digit;
            work.normalize();
        }
        int top = kLimbs - 1;
        while (top >= 0 && work.limb_[top] == 0) --top;
        if (top < 0) return 0.0;
        int msb = 32 * top;
        for (auto v = work.limb_[top]; v > 1; v >>= 1) ++msb;
        if (msb >= kOrigin + 1024) return fromBits(kInfinityBits | signBit(negative));

        // The subnormal quantum is fixed. Selecting it here avoids a
        // second rounding when a product lands near the normal boundary.
        const int cut = std::max(kDoubleShift, msb - 52);
        const int k = cut / 32;
        const int shift = cut % 32;
        const auto word = [&](int i) { return static_cast<std::uint64_t>(work.limb_[i]); };
        std::uint64_t mantissa = (word(k) | (word(k + 1) << 32)) >> shift;
        if (shift) mantissa |= word(k + 2) << (64 - shift);
        // A sum of single factors can already lie on the output lattice.
        if (cut > 0) {
            const int guard = (cut - 1) / 32;
            const auto mask = std::uint64_t{1} << ((cut - 1) % 32);
            if (word(guard) & mask) {
                bool up = (mantissa & 1) || (word(guard) & (mask - 1));
                for (int i = guard - 1; !up && i >= 0; --i) up = work.limb_[i] != 0;
                if (up) ++mantissa;
            }
        }
        // The leading bit supplies one exponent unit, including the
        // subnormal-to-normal carry. A second carry rounds up to infinity.
        std::uint64_t bits = (static_cast<std::uint64_t>(cut - kDoubleShift) << 52)
                             + mantissa;
        return fromBits(bits | signBit(negative));
    }

private:
    static constexpr std::int64_t radix = std::int64_t{1} << 32;
    static constexpr std::uint64_t mask32 = 0xffffffffu;
    static constexpr std::uint64_t kInfinityBits = std::uint64_t{0x7ff} << 52;

    // Two sign flags record the infinities, and both together a NaN.
    // Under -ffast-math the compiler assumes that no double is special and
    // folds floating-point tests for it, so only integers decide here.
    static constexpr int kPositive = 1;
    static constexpr int kNegative = 2;

    // Under -ffinite-math-only Clang treats an infinite or NaN argument or
    // result of a function as undefined. Hide the bits so that it cannot drop one.
    static std::uint64_t opaque(std::uint64_t bits) noexcept {
#if defined(__GNUC__) && defined(__FINITE_MATH_ONLY__) && __FINITE_MATH_ONLY__
        __asm__("" : "+r"(bits));
#endif
        return bits;
    }

    static double fromBits(std::uint64_t bits) noexcept {
        bits = opaque(bits);
        double x;
        std::memcpy(&x, &bits, sizeof(x));
        return x;
    }

    static std::uint64_t signBit(bool negative) noexcept {
        return static_cast<std::uint64_t>(negative) << 63;
    }

    std::uint64_t specialBits() const noexcept {
        if (special_ == (kPositive | kNegative))
            return kInfinityBits | (std::uint64_t{1} << 51);
        return kInfinityBits | signBit(special_ == kNegative);
    }

    // Read and write each digit once. The source and destination may
    // coincide. A negative carry rounds toward minus infinity.
    static void carryTo(const std::int64_t* src, std::int64_t* dst) noexcept {
        std::int64_t carry = 0;
        for (int k = 0; k + 1 < kLimbs; ++k) {
            const std::int64_t v = src[k] + carry;
            const auto low = static_cast<std::uint32_t>(v);
            if constexpr ((-std::int64_t{1} >> 32) == -1)
                carry = v >> 32;
            else
                carry = (v - low) / radix;
            dst[k] = low;
        }
        dst[kLimbs - 1] = src[kLimbs - 1] + carry;
    }

    struct Factor {
        std::uint64_t significand;
        int lsb;
        bool negative;

        explicit Factor(double x) noexcept {
            std::uint64_t bits;
            std::memcpy(&bits, &x, sizeof(bits));
            bits = opaque(bits);
            negative = (bits >> 63) != 0;
            const int exponent = static_cast<int>((bits >> 52) & 0x7ffu);
            lsb = exponent ? exponent - 1 : 0;
            const auto hidden = std::uint64_t{1} << 52;
            significand = (bits & (hidden - 1)) | (exponent ? hidden : 0);
        }

        bool special() const noexcept { return lsb == 2046; }
        bool nan() const noexcept {
            return special() && (significand << 12) != 0;
        }
    };

    // A NaN factor, or zero times infinity, makes the term a NaN.
    template <class... F>
    void addSpecial(bool negative, const F&... f) noexcept {
        if (((f.nan() || f.significand == 0) || ...))
            special_ = kPositive | kNegative;
        else
            special_ |= negative ? kNegative : kPositive;
    }

    static std::array<std::uint64_t, 2> multiply(std::uint64_t a, std::uint64_t b) noexcept {
#if defined(__SIZEOF_INT128__)
        __extension__ typedef unsigned __int128 Wide;
        const auto p = static_cast<Wide>(a) * b;
        return {static_cast<std::uint64_t>(p), static_cast<std::uint64_t>(p >> 64)};
#else
        const auto low = (a & mask32) * (b & mask32);
        const auto cross = (a >> 32) * (b & mask32) + (low >> 32);
        const auto mid = (a & mask32) * (b >> 32) + (cross & mask32);
        const auto high = (a >> 32) * (b >> 32) + (cross >> 32) + (mid >> 32);
        return {(low & mask32) | (mid << 32), high};
#endif
    }

    template <std::size_t N>
    void deposit(const std::array<std::uint64_t, N>& words, int bit, bool negative) noexcept {
        const auto shift = static_cast<unsigned>(bit) & 31u;
        int k = (bit - static_cast<int>(shift)) / 32;
        std::uint64_t spill = 0;
        const auto put = [&](std::uint32_t d) {
            limb_[k++] += negative ? -static_cast<std::int64_t>(d) : d;
        };
        for (const auto w : words) {
            const auto low = (w << shift) | spill;
            put(static_cast<std::uint32_t>(low));
            put(static_cast<std::uint32_t>(low >> 32));
            spill = shift ? w >> (64 - shift) : 0;
        }
        if (spill) put(static_cast<std::uint32_t>(spill));
        if (++pending_ >= (1 << 28)) normalize();
    }

    std::int64_t limb_[kLimbs]{};
    int special_ = 0;
    int pending_ = 0;
};

/// @brief The general accumulator accepts all three operations.
using ExactSum = ExactAccumulator<3>;
using ExactTripleSum = ExactSum;

/// Header-only entry points with the same operations as ReproAcc.
namespace portable {
class ReproAcc {
public:
    void add(double x) noexcept { sum_.add(x); }
    void add_prod(double a, double b) noexcept { sum_.addProduct(a, b); }
    void add_slice(const double* xs, std::size_t n) noexcept {
        if (xs)
            for (std::size_t i = 0; i < n; ++i) add(xs[i]);
    }
    void merge(const ReproAcc& other) noexcept { sum_.merge(other.sum_); }
    [[nodiscard]] double finalize() const noexcept { return sum_.value(); }

private:
    ExactAccumulator<2> sum_;
};

[[nodiscard]] inline double repro_sum(const double* xs, std::size_t n) noexcept {
    ExactAccumulator<1> sum;
    if (xs)
        for (std::size_t i = 0; i < n; ++i) sum.add(xs[i]);
    return sum.value();
}

namespace detail {

/// @brief Recover the exact residual of a correctly rounded binary64 sum.
inline double dot_sum_error(double x, double y, double sum) noexcept {
    RGSAFEMATH_KEEP_ORDER
    const double part = sum - x;
    return (x - (sum - part)) + (y - part);
}

struct DotLane {
    double sum = 0.0;
    double correction = 0.0;
    double magnitude = 0.0;

    void add(double value, double error) noexcept {
        RGSAFEMATH_KEEP_ORDER
        const double next = sum + value;
        const double residual = dot_sum_error(sum, value, next);
        correction += error;
        correction += residual;
        magnitude += std::abs(error);
        magnitude += std::abs(residual);
        sum = next;
    }
};

// In this range each nonzero product is an integer multiple of 2^-904.
// No product or partial sum overflows and the residuals stay normal.
// Test the encoding so a subnormal cannot be mistaken for zero.
inline bool dot_operand(double x) noexcept {
    std::uint64_t bits;
    std::memcpy(&bits, &x, sizeof(bits));
    bits &= UINT64_C(0x7fffffffffffffff);
    constexpr auto low = std::uint64_t{1023 - 400} << 52;
    constexpr auto high = std::uint64_t{1023 + 400} << 52;
    return bits == 0 || (bits >= low && bits <= high);
}

}  // namespace detail

/// @brief Certify a dot product inside one binary64 rounding cell.
/// On refusal, leave result untouched. Use repro_dot for the exact fallback.
[[nodiscard]] inline bool try_certified_dot(const double* a, const double* b,
                                            std::size_t n, double& result) noexcept {
    RGSAFEMATH_KEEP_ORDER
#if defined(__FAST_MATH__) || defined(__ASSOCIATIVE_MATH__) || defined(_M_FP_FAST) || \
    FLT_EVAL_METHOD != 0
    (void)a;
    (void)b;
    (void)n;
    (void)result;
    return false;
#else
    if ((n && (!a || !b)) || n > 0x7fffffffU || std::fegetround() != FE_TONEAREST)
        return false;
    std::array<detail::DotLane, 4> lanes{};
    for (std::size_t i = 0; i < n; ++i) {
        const double x = a[i], y = b[i];
        if (!detail::dot_operand(x) || !detail::dot_operand(y)) return false;
        const double product = rgsafemath::detail::fused(x, y, 0.0);
        lanes[i % lanes.size()].add(product, rgsafemath::detail::fused(x, y, -product));
    }
    auto& first = lanes[0];
    for (std::size_t i = 1; i < lanes.size(); ++i) {
        first.magnitude += lanes[i].magnitude;
        first.add(lanes[i].sum, lanes[i].correction);
    }
    if (first.magnitude == 0.0) {
        result = first.sum;
        return true;
    }

    // At most m = 2n + 9 additions feed the correction or its absolute
    // bound. For u = 2^-53 and n < 2^31, m*u/(1-2*m*u) is less than
    // 4*(n+5)*u even if the final multiplication rounds down by u.
    const double bound = (static_cast<double>(n + 5) * 0x1p-51) * first.magnitude;
    const double rounded = first.sum + first.correction;
    if (rounded == 0.0) return false;
    const double error = detail::dot_sum_error(first.sum, first.correction, rounded);

    // The nonzero candidates are normal multiples of 2^-904, so the
    // half-spacings are normal too. At a power of two the spacing toward
    // zero halves. Strict comparisons with these representable bounds
    // cannot accept a midpoint, even when error +/- bound rounds.
    std::uint64_t bits;
    std::memcpy(&bits, &rounded, sizeof(bits));
    constexpr auto unit = UINT64_C(1) << 52;
    const auto exponent = bits & (UINT64_C(0x7ff) << 52);
    const auto radius_bits = exponent - 53 * unit;
    double radius;
    std::memcpy(&radius, &radius_bits, sizeof(radius));
    const double inner = (bits & (unit - 1)) == 0 ? 0.5 * radius : radius;
    const double down = rounded > 0.0 ? inner : radius;
    const double up = rounded > 0.0 ? radius : inner;
    if (error - bound > -down && error + bound < up) {
        result = rounded;
        return true;
    }
    return false;
#endif
}

[[nodiscard]] inline double repro_dot(const double* a, const double* b, std::size_t n) noexcept {
    double rounded;
    if (try_certified_dot(a, b, n, rounded)) return rounded;
    ReproAcc sum;
    if (a && b)
        for (std::size_t i = 0; i < n; ++i) sum.add_prod(a[i], b[i]);
    return sum.finalize();
}
}  // namespace portable

}  // namespace rgsafemath

#endif  // RGSAFEMATH_EXACT_HPP
