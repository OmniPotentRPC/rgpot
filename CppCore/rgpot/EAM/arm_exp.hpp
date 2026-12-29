#pragma once
// MIT License
// Copyright 2023--present rgpot developers

#include "rgpot/simd/exact_fma.hpp"
#include <rgsafemath_scalar.hpp>

namespace rgpot::eam {

/// Evaluate the shared table polynomial with the EAM kernel's fused scale.
inline double exp(double x) {
  return rgsafemath::exp_table(x, simd::exact_fma);
}

} // namespace rgpot::eam
