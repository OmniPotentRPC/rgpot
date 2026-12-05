#!/usr/bin/env bash
# MIT License
# Copyright 2023--present rgpot developers
#
# Fetch Arm optimized-routines at the PIN commit and regenerate
# CppCore/rgpot/EAM/arm_exp.hpp and arm_exp_tab.cpp (and refresh
# third_party/optimized-routines NOTICE metadata). Deterministic given
# the PIN and this script.
set -euo pipefail
root="$(cd "$(dirname "$0")/../.." && pwd)"
pin_file="$root/third_party/optimized-routines/PIN"
commit=$(awk '/^optimized-routines /{print $2; exit}' "$pin_file")
want_exp=$(awk '/sha256 math\/scalar\/ha\/exp\.c/{print $3; exit}' "$pin_file")
want_data=$(awk '/sha256 math\/scalar\/exp_data\.c/{print $3; exit}' "$pin_file")
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT

git clone --quiet --filter=blob:none --no-checkout \
  https://github.com/ARM-software/optimized-routines.git "$tmp/src"
git -C "$tmp/src" fetch --quiet --depth 1 origin "$commit"
git -C "$tmp/src" checkout --quiet "$commit"

exp_c="$tmp/src/math/scalar/ha/exp.c"
data_c="$tmp/src/math/scalar/exp_data.c"
got_exp=$(sha256sum "$exp_c" | awk '{print $1}')
got_data=$(sha256sum "$data_c" | awk '{print $1}')
if [[ "$got_exp" != "$want_exp" || "$got_data" != "$want_data" ]]; then
  echo "hash mismatch for pin $commit" >&2
  echo "  exp.c  want $want_exp got $got_exp" >&2
  echo "  data.c want $want_data got $got_data" >&2
  exit 1
fi

cp "$tmp/src/LICENSE" "$root/third_party/optimized-routines/LICENSE"

python3 - "$data_c" "$root/CppCore/rgpot/EAM/arm_exp.hpp" \
  "$root/CppCore/rgpot/EAM/arm_exp_tab.cpp" <<'PY'
import re, sys
from pathlib import Path
data_c, out_path, tab_path = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3])
src = data_c.read_text()
m = re.search(
    r"\.tab = \{\n#if N == 64\n.*?\#elif N == 128\n(.*?)\n#elif N == 256",
    src,
    re.S,
)
if not m:
    raise SystemExit("N=128 table not found in exp_data.c")
vals = [x.strip() for x in m.group(1).strip().rstrip(",").split(",") if x.strip()]
if len(vals) != 256:
    raise SystemExit(f"expected 256 table words, got {len(vals)}")
rows = ",\n".join(f"    {v}ull" for v in vals)
hdr = f'''#pragma once
// MIT License
// Copyright 2023--present rgpot developers
//
// Double-precision exp for the cell-list EAM kernel.
// Algorithm and table: Arm Optimized Routines (optimized-routines)
// commit 18338174d3812d660564e7660a3dc4537252262b,
// math/scalar/ha/exp.c and math/scalar/exp_data.c, configured with
// EXP_TABLE_BITS=7 (N=128), EXP_POLY_ORDER=5, TOINT_INTRINSICS=0,
// EXP_POLY_WIDE=0, EXP_USE_TOINT_NARROW=0.
// Copyright (c) 2018-2026, Arm Limited.
// SPDX-License-Identifier: MIT
//
// rgpot modifications (see third_party/optimized-routines/NOTICE):
// - rename the entry point to rgpot::eam::exp (no libc interpose);
// - domain edges match simd::exp / exp_fast (overflow, underflow, NaN);
// - every scale + scale * tmp uses rgpot::simd::exact_fma;
// - the exponential table is one private definition, not exported.
// Reproduced by scripts/vendor/fetch_arm_eam_exp.sh.

#include "rgpot/simd/exact_fma.hpp"
#include "rgpot/simd/exp.hpp"

#include <cstdint>
#include <cstring>
#include <limits>

namespace rgpot::eam {{
namespace detail {{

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
// One definition, in arm_exp_tab.cpp. GCC emits an inline array as a
// GNU unique symbol (nm type u), and the detail check reports that
// name. This object is not inline, so it is not unique. Hidden
// visibility keeps the strong definition out of the dynamic table.
// exp_aor still indexes it.
#if (defined(__GNUC__) || defined(__clang__)) && !defined(_WIN32) && !defined(__CYGWIN__)
__attribute__((visibility("hidden")))
#endif
alignas(16) extern const std::uint64_t kExpTab[2 * kExpN];

inline std::uint64_t as_u64(double x) {{
  std::uint64_t u = 0;
  std::memcpy(&u, &x, sizeof(u));
  return u;
}}

inline double as_f64(std::uint64_t u) {{
  double x = 0;
  std::memcpy(&x, &u, sizeof(x));
  return x;
}}

inline std::uint32_t top12(double x) {{ return static_cast<std::uint32_t>(as_u64(x) >> 52); }}

// Arm specialcase, with exact_fma on every scale + scale * tmp and the
// overflow / underflow edges of simd::exp (huge*huge / tiny*tiny).
inline double specialcase(double tmp, std::uint64_t sbits, std::uint64_t ki) {{
  if ((ki & 0x80000000ull) == 0) {{
    sbits -= 1009ull << 52;
    const double scale = as_f64(sbits);
    const double y = 0x1p1009 * simd::exact_fma(scale, tmp, scale);
    return y;
  }}
  sbits += 1022ull << 52;
  const double scale = as_f64(sbits);
  double y = simd::exact_fma(scale, tmp, scale);
  if (y < 1.0) {{
    double lo = scale - y + scale * tmp;
    double hi = 1.0 + y;
    lo = 1.0 - hi + y + lo;
    y = (hi + lo) - 1.0;
    if (y == 0.0) {{
      y = 0.0;
    }}
  }}
  y = 0x1p-1022 * y;
  return y;
}}

inline double exp_aor(double x) {{
  // Domain edges: same predicates and results as simd::exp_fast.
  std::uint64_t ux = as_u64(x);
  std::uint32_t hx = static_cast<std::uint32_t>(ux >> 32);
  const int xsb = static_cast<int>((hx >> 31) & 1u);
  hx &= 0x7fffffffu;
  const std::uint32_t lx = static_cast<std::uint32_t>(ux);
  if (hx >= 0x40862e42u) {{
    if (hx >= 0x7ff00000u) {{
      if (((hx & 0xfffffu) | lx) != 0u) {{
        return x + x;
      }}
      return xsb == 0 ? x : 0.0;
    }}
    if (x > simd::kOverflow) {{
      const double huge = 1.0e300;
      return huge * huge;
    }}
    if (x < simd::kUnderflow) {{
      const double tiny = 9.33263618503218878990e-302;
      return tiny * tiny;
    }}
  }}

  std::uint32_t abstop = top12(x) & 0x7ffu;
  if (abstop - top12(0x1p-54) >= top12(512.0) - top12(0x1p-54)) {{
    if (abstop - top12(0x1p-54) >= 0x80000000u) {{
      return 1.0 + x;
    }}
    if (abstop >= top12(1024.0)) {{
      if (as_u64(x) == as_u64(-std::numeric_limits<double>::infinity())) {{
        return 0.0;
      }}
      if (abstop >= top12(std::numeric_limits<double>::infinity())) {{
        return 1.0 + x;
      }}
      if ((as_u64(x) >> 63) != 0) {{
        const double tiny = 9.33263618503218878990e-302;
        return tiny * tiny;
      }}
      const double huge = 1.0e300;
      return huge * huge;
    }}
    abstop = 0;
  }}

  // exp(x) = 2^(k/N) * exp(r), with TOINT_INTRINSICS disabled: shift method.
  double z = kInvLn2N * x;
  double kd = z + kShift;
  const std::uint64_t ki = as_u64(kd);
  kd -= kShift;
  double r = x + kd * kNegLn2hiN + kd * kNegLn2loN;
  const std::uint64_t idx = 2u * (ki % static_cast<std::uint64_t>(kExpN));
  const std::uint64_t top = ki << (52 - kExpTableBits);
  const double tail = as_f64(kExpTab[idx]);
  std::uint64_t sbits = kExpTab[idx + 1] + top;
  const double r2 = r * r;
  const double tmp =
      tail + r + r2 * (kC2 + r * kC3) + r2 * r2 * (kC4 + r * kC5);
  if (abstop == 0) {{
    return specialcase(tmp, sbits, ki);
  }}
  const double scale = as_f64(sbits);
  return simd::exact_fma(scale, tmp, scale);
}}

}} // namespace detail

/// e^x with the Arm N=128 order-5 table, fused scale step, and the
/// domain edges of simd::exp. Used only by the cell-list EAM kernel.
inline double exp(double x) {{ return detail::exp_aor(x); }}

}} // namespace rgpot::eam
'''
out_path.write_text(hdr)
tab = f'''// MIT License
// Copyright 2023--present rgpot developers
//
// The N=128 exponential table for rgpot::eam::exp. One definition
// for the library. See arm_exp.hpp.
// Reproduced by scripts/vendor/fetch_arm_eam_exp.sh.
//
// Algorithm and table: Arm Optimized Routines (optimized-routines)
// commit 18338174d3812d660564e7660a3dc4537252262b,
// math/scalar/exp_data.c, configured with EXP_TABLE_BITS=7 (N=128).
// Copyright (c) 2018-2026, Arm Limited.
// SPDX-License-Identifier: MIT

#include "arm_exp.hpp"

namespace rgpot::eam::detail {{

alignas(16) const std::uint64_t kExpTab[2 * kExpN] = {{
{rows}
}};

}} // namespace rgpot::eam::detail
'''
tab_path.write_text(tab)
print(f"wrote {out_path} ({out_path.stat().st_size} bytes)")
print(f"wrote {tab_path} ({tab_path.stat().st_size} bytes)")
PY

echo "ok pin=$commit"
