// MIT License
// Copyright 2023--present rgpot developers

#include "rgpot/Models/ModelPots.hpp"
#include "rgpot/ParamHash.hpp"
#include "rgpot/stress.hpp"
#include "rgpot/units.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <rgsafemath_exp.h>
#include <functional>
#include <initializer_list>
#include <numbers>
#include <stdexcept>
#include <string>
#include <utility>

namespace rgpot {
namespace {

using Kernel = std::function<ModelEvaluation(std::span<const double>,
                                             std::span<const double>)>;

void requireSize(std::span<const double> x, std::span<const double> v,
                 std::size_t dimensions) {
  if (x.size() != dimensions || v.size() != dimensions)
    throw std::invalid_argument("analytic model coordinate dimension");
}

ModelEvaluation muller(std::span<const double> x, std::span<const double> v,
                       const MullerBrownConfig &config, double ripple,
                       double wave) {
  requireSize(x, v, 2);
  ModelEvaluation out{0.0, std::vector<double>(2), std::vector<double>(2)};
  for (std::size_t i = 0; i < config.amplitude.size(); ++i) {
    const double dx = x[0] - config.x0[i];
    const double dy = x[1] - config.y0[i];
    const double sx = 2.0 * config.a[i] * dx + config.b[i] * dy;
    const double sy = config.b[i] * dx + 2.0 * config.c[i] * dy;
    const double term = config.amplitude[i] *
                        rgsafemath_exp_scalar(config.a[i] * dx * dx + config.b[i] * dx * dy +
                                              config.c[i] * dy * dy);
    const double ds = sx * v[0] + sy * v[1];
    out.energy += term;
    out.gradient[0] += term * sx;
    out.gradient[1] += term * sy;
    out.product[0] +=
        term * (sx * ds + 2.0 * config.a[i] * v[0] + config.b[i] * v[1]);
    out.product[1] +=
        term * (sy * ds + config.b[i] * v[0] + 2.0 * config.c[i] * v[1]);
  }
  const double frequency = 2.0 * std::numbers::pi * wave;
  const double sx = std::sin(frequency * x[0]);
  const double cx = std::cos(frequency * x[0]);
  const double sy = std::sin(frequency * x[1]);
  const double cy = std::cos(frequency * x[1]);
  const double diagonal = -ripple * frequency * frequency * sx * sy;
  const double mixed = ripple * frequency * frequency * cx * cy;
  out.energy += ripple * sx * sy;
  out.gradient[0] += ripple * frequency * cx * sy;
  out.gradient[1] += ripple * frequency * sx * cy;
  out.product[0] += diagonal * v[0] + mixed * v[1];
  out.product[1] += mixed * v[0] + diagonal * v[1];
  return out;
}

struct Curve {
  double de;
  double re;
  double exponent;
  double sato;
};

struct Radial {
  double q, j, dq, dj, d2q, d2j;
};

Radial radial(const Curve &curve, double r) {
  const double t = rgsafemath_exp_scalar(-curve.exponent * (r - curve.re));
  const double dt = -curve.exponent * t;
  const double d2t = curve.exponent * curve.exponent * t;
  const double cs = curve.de;
  const double ct = 0.5 * curve.de * (1.0 - curve.sato) / (1.0 + curve.sato);
  const double es = cs * (t * t - 2.0 * t);
  const double et = ct * (t * t + 2.0 * t);
  const double des = cs * (2.0 * t - 2.0) * dt;
  const double det = ct * (2.0 * t + 2.0) * dt;
  const double d2es = cs * (2.0 * dt * dt + (2.0 * t - 2.0) * d2t);
  const double d2et = ct * (2.0 * dt * dt + (2.0 * t + 2.0) * d2t);
  return {0.5 * (es + et), 0.5 * (es - et), 0.5 * (des + det),
          0.5 * (des - det), 0.5 * (d2es + d2et),
          0.5 * (d2es - d2et)};
}

ModelEvaluation leps(std::span<const double> x, std::span<const double> v,
                     const std::array<Curve, 3> &curves) {
  requireSize(x, v, 9);
  constexpr std::array<std::array<std::size_t, 2>, 3> pairs{
      {{0, 1}, {1, 2}, {0, 2}}};
  std::array<std::array<double, 3>, 3> unit{}, dunit{};
  std::array<double, 3> dr{};
  std::array<Radial, 3> terms{};
  for (std::size_t p = 0; p < 3; ++p) {
    const auto [a, b] = pairs[p];
    std::array<double, 3> delta{}, ddelta{};
    double r2 = 0.0;
    for (std::size_t k = 0; k < 3; ++k) {
      delta[k] = x[3 * b + k] - x[3 * a + k];
      ddelta[k] = v[3 * b + k] - v[3 * a + k];
      r2 += delta[k] * delta[k];
    }
    const double r = std::sqrt(r2);
    if (!(r > 0.0))
      throw std::domain_error("LEPS zero bond length");
    for (std::size_t k = 0; k < 3; ++k) {
      unit[p][k] = delta[k] / r;
      dr[p] += unit[p][k] * ddelta[k];
    }
    for (std::size_t k = 0; k < 3; ++k)
      dunit[p][k] = (ddelta[k] - unit[p][k] * dr[p]) / r;
    terms[p] = radial(curves[p], r);
  }
  const std::array<double, 3> j{terms[0].j, terms[1].j, terms[2].j};
  const double exchange = j[0] * j[0] + j[1] * j[1] + j[2] * j[2] -
                          j[0] * j[1] - j[1] * j[2] - j[2] * j[0];
  if (!(exchange > 0.0))
    throw std::domain_error("LEPS exchange root is not differentiable");
  const double root = std::sqrt(exchange);
  const std::array<double, 3> u{2.0 * j[0] - j[1] - j[2],
                                2.0 * j[1] - j[0] - j[2],
                                2.0 * j[2] - j[0] - j[1]};
  std::array<double, 3> djdir{}, slope{}, dslope{};
  for (std::size_t p = 0; p < 3; ++p)
    djdir[p] = terms[p].dj * dr[p];
  const double droot =
      (u[0] * djdir[0] + u[1] * djdir[1] + u[2] * djdir[2]) / (2.0 * root);
  for (std::size_t p = 0; p < 3; ++p) {
    const double du =
        2.0 * djdir[p] - djdir[(p + 1) % 3] - djdir[(p + 2) % 3];
    const double rs = u[p] / (2.0 * root);
    const double drs = du / (2.0 * root) - rs * droot / root;
    slope[p] = terms[p].dq - rs * terms[p].dj;
    dslope[p] = terms[p].d2q * dr[p] - drs * terms[p].dj -
                rs * terms[p].d2j * dr[p];
  }
  ModelEvaluation out{terms[0].q + terms[1].q + terms[2].q - root,
                      std::vector<double>(9), std::vector<double>(9)};
  for (std::size_t p = 0; p < 3; ++p) {
    const auto [a, b] = pairs[p];
    for (std::size_t k = 0; k < 3; ++k) {
      const double g = slope[p] * unit[p][k];
      const double h = dslope[p] * unit[p][k] + slope[p] * dunit[p][k];
      out.gradient[3 * a + k] -= g;
      out.gradient[3 * b + k] += g;
      out.product[3 * a + k] -= h;
      out.product[3 * b + k] += h;
    }
  }
  return out;
}

std::array<Curve, 3> curves(LepsSystem system) {
  if (system == LepsSystem::HH2) {
    // Whitlock, Muckerman and Roberts, J. Chem. Phys. 60, 3658-3673
    // (1974), doi:10.1063/1.1681586.
    const Curve hh{0.17446, 1.40083, 1.027, 0.132};
    return {hh, hh, hh};
  }
  if (system == LepsSystem::FH2) {
    // Whitlock and Muckerman, J. Chem. Phys. 61, 4618-4629 (1974),
    // doi:10.1063/1.1681780.
    const Curve fh{0.225138, 1.732879, 1.1742, 0.167};
    const Curve hh{0.17451914, 1.4019877, 1.0277, 0.106};
    return {fh, hh, fh};
  }
  // Hartree and Bohr. Spectroscopic Morse curves and Sato parameters from
  // Connor, Jakubetz, Manz and Whitehead, J. Chem. Phys. 72, 6209 (1980).
  const Curve hcl{0.16963487116282344, 2.4085504321417757,
                  0.9886770766652772, 0.067};
  const Curve cl2{0.09238779594959665, 3.7565865631435686,
                  1.0591804130726892, -0.113};
  return {hcl, cl2, hcl};
}

// Collinear LEPS in eV and Angstrom. Per bond, v = alpha (r - re) and
// t = exp(-v). Q and J follow Appendix A.1 of Jonsson, Mills and Jacobsen,
// Nudged elastic band method for finding minimum energy paths of
// transitions, in Classical and Quantum Dynamics in Condensed Phase
// Simulations (World Scientific, 1998):
//   Q = 0.5 D (1.5 t^2 - t) / (1 + S)
//   J = 0.25 D (t^2 - 6 t) / (1 + S)
// Those are (1E + 3E) / (2 (1 + S)) and (1E - 3E) / (2 (1 + S)), with the
// Morse singlet 1E = D (t^2 - 2 t) and the anti-Morse triplet
// 3E = (D / 2) (t^2 + 2 t). The shared (1 + S) divisor is that appendix
// equation. Sato, J. Chem. Phys. 23, 592-593 (1955),
// doi:10.1063/1.1742043, names the method. That letter scales the
// singlet and the triplet by opposite overlap weights. radial() does
// not: the singlet stays De (t^2 - 2 t) and only the triplet is
// multiplied by (1 - S) / (1 + S). The shared divisor is not that
// weight. With the shared divisor an isolated diatom sits at -D/(1+S)
// when D is positive and at 1.5 D/(1+S) when D is negative, not at -D.
// For the AB constants D = 4.746 and S = 0.05 the positive value is
// -4.52 eV. D = -4.746 on that bond sits at -6.78 eV. The historical
// constants are the Model I set chosen in that appendix, stored here
// in eV and Angstrom.
// Polanyi and Wong, J. Chem. Phys. 51, 1439-1450 (1969),
// doi:10.1063/1.1672194, are cited there only for the LEPS form.
// Henkelman, Johannesson and Jonsson, Methods for finding saddle points
// and minimum energy paths, in Theoretical Methods in Condensed Phase
// Chemistry (2002), doi:10.1007/0-306-46949-9_10, is a related test
// surface with b = 0.80, A and C fixed, a harmonic term and a Gaussian.
// It is not the source of these constants.
Radial satoRadial(const LepsCollinearParams::Bond &bond, double r) {
  const double v = bond.alpha * (r - bond.re);
  const double ev = rgsafemath_exp_scalar(-v);
  const double e2 = rgsafemath_exp_scalar(-2.0 * v);
  const double denom = 1.0 + bond.s;
  const double dev = -bond.alpha * ev;
  const double de2 = -2.0 * bond.alpha * e2;
  const double d2ev = bond.alpha * bond.alpha * ev;
  const double d2e2 = 4.0 * bond.alpha * bond.alpha * e2;
  const double q = 0.5 * bond.d * (1.5 * e2 - ev) / denom;
  const double j = 0.25 * bond.d * (e2 - 6.0 * ev) / denom;
  const double dq = 0.5 * bond.d * (1.5 * de2 - dev) / denom;
  const double dj = 0.25 * bond.d * (de2 - 6.0 * dev) / denom;
  const double d2q = 0.5 * bond.d * (1.5 * d2e2 - d2ev) / denom;
  const double d2j = 0.25 * bond.d * (d2e2 - 6.0 * d2ev) / denom;
  return {q, j, dq, dj, d2q, d2j};
}

ModelEvaluation satoLeps(std::span<const double> x, std::span<const double> v,
                         const LepsCollinearParams &params) {
  requireSize(x, v, 9);
  constexpr std::array<std::array<std::size_t, 2>, 3> pairs{
      {{0, 1}, {1, 2}, {0, 2}}};
  const std::array<LepsCollinearParams::Bond, 3> bonds{params.ab, params.bc,
                                                        params.ac};
  std::array<std::array<double, 3>, 3> unit{}, dunit{};
  std::array<double, 3> dr{};
  std::array<Radial, 3> terms{};
  for (std::size_t p = 0; p < 3; ++p) {
    const auto [a, b] = pairs[p];
    std::array<double, 3> delta{}, ddelta{};
    double r2 = 0.0;
    for (std::size_t k = 0; k < 3; ++k) {
      delta[k] = x[3 * b + k] - x[3 * a + k];
      ddelta[k] = v[3 * b + k] - v[3 * a + k];
      r2 += delta[k] * delta[k];
    }
    const double r = std::sqrt(r2);
    if (!(r > 0.0))
      throw std::domain_error("LEPS zero bond length");
    for (std::size_t k = 0; k < 3; ++k) {
      unit[p][k] = delta[k] / r;
      dr[p] += unit[p][k] * ddelta[k];
    }
    for (std::size_t k = 0; k < 3; ++k)
      dunit[p][k] = (ddelta[k] - unit[p][k] * dr[p]) / r;
    terms[p] = satoRadial(bonds[p], r);
  }
  const std::array<double, 3> j{terms[0].j, terms[1].j, terms[2].j};
  const double exchange = j[0] * j[0] + j[1] * j[1] + j[2] * j[2] -
                          j[0] * j[1] - j[1] * j[2] - j[2] * j[0];
  if (!(exchange > 0.0))
    throw std::domain_error("LEPS exchange root is not differentiable");
  const double root = std::sqrt(exchange);
  const std::array<double, 3> u{2.0 * j[0] - j[1] - j[2],
                                2.0 * j[1] - j[0] - j[2],
                                2.0 * j[2] - j[0] - j[1]};
  std::array<double, 3> djdir{}, slope{}, dslope{};
  for (std::size_t p = 0; p < 3; ++p)
    djdir[p] = terms[p].dj * dr[p];
  const double droot =
      (u[0] * djdir[0] + u[1] * djdir[1] + u[2] * djdir[2]) / (2.0 * root);
  for (std::size_t p = 0; p < 3; ++p) {
    const double du =
        2.0 * djdir[p] - djdir[(p + 1) % 3] - djdir[(p + 2) % 3];
    const double rs = u[p] / (2.0 * root);
    const double drs = du / (2.0 * root) - rs * droot / root;
    // u * dJ / (2 root), left to right, is the rounding of the published
    // collinear gradients. Dividing u by the root first misses a component
    // by more than 1e-12 relative.
    slope[p] = terms[p].dq - u[p] * terms[p].dj / (2.0 * root);
    dslope[p] = terms[p].d2q * dr[p] - drs * terms[p].dj -
                rs * terms[p].d2j * dr[p];
  }
  ModelEvaluation out{terms[0].q + terms[1].q + terms[2].q - root,
                      std::vector<double>(9), std::vector<double>(9)};
  for (std::size_t p = 0; p < 3; ++p) {
    const auto [a, b] = pairs[p];
    for (std::size_t k = 0; k < 3; ++k) {
      const double g = slope[p] * unit[p][k];
      const double h = dslope[p] * unit[p][k] + slope[p] * dunit[p][k];
      out.gradient[3 * a + k] -= g;
      out.gradient[3 * b + k] += g;
      out.product[3 * a + k] -= h;
      out.product[3 * b + k] += h;
    }
  }
  return out;
}

void requireSatoBond(const LepsCollinearParams::Bond &bond, const char *which) {
  if (!std::isfinite(bond.d) || !std::isfinite(bond.alpha) ||
      !std::isfinite(bond.re) || !std::isfinite(bond.s))
    throw std::invalid_argument(std::string("LEPS ") + which +
                                " parameters must be finite");
  if (!(bond.alpha > 0.0))
    throw std::invalid_argument(std::string("LEPS ") + which +
                                " alpha must be positive");
  if (!(bond.re > 0.0))
    throw std::invalid_argument(std::string("LEPS ") + which +
                                " equilibrium distance must be positive");
  if (!(1.0 + bond.s > 0.0))
    throw std::invalid_argument(std::string("LEPS ") + which +
                                " Sato parameter must satisfy 1 + S > 0");
}

void requireCollinear(const LepsCollinearParams &params) {
  requireSatoBond(params.ab, "AB");
  requireSatoBond(params.bc, "BC");
  requireSatoBond(params.ac, "AC");
}

uint64_t collinearKey(const LepsCollinearParams &params) {
  Fnv1a fp;
  const LepsCollinearParams::Bond bonds[]{params.ab, params.bc, params.ac};
  for (const LepsCollinearParams::Bond &bond : bonds) {
    fp.f64(bond.d);
    fp.f64(bond.alpha);
    fp.f64(bond.re);
    fp.f64(bond.s);
  }
  return fp.h;
}

uint64_t parameterKey(std::initializer_list<double> values) {
  Fnv1a fp;
  for (double value : values)
    fp.f64(value);
  return fp.h;
}

} // namespace

struct AnalyticModelPot::Impl {
  std::size_t dimensions;
  Kernel kernel;
  MullerBrownConfig mullerConfig{};
  uint64_t paramsKey = 0;
};

AnalyticModelPot::AnalyticModelPot(PotType type, std::unique_ptr<Impl> impl)
    : Potential<AnalyticModelPot>(type), impl_(std::move(impl)) {}
AnalyticModelPot::~AnalyticModelPot() = default;
AnalyticModelPot::AnalyticModelPot(AnalyticModelPot &&) noexcept = default;
AnalyticModelPot &
AnalyticModelPot::operator=(AnalyticModelPot &&) noexcept = default;

std::size_t AnalyticModelPot::dimensions() const noexcept {
  return impl_->dimensions;
}

ModelEvaluation AnalyticModelPot::evaluateCoordinates(
    std::span<const double> x, std::span<const double> v) const {
  return impl_->kernel(x, v);
}

void AnalyticModelPot::forceImpl(const ForceInput &in, ForceOut *out) const {
  const std::size_t carrier = 3 * in.nAtoms;
  if (carrier < dimensions())
    throw std::invalid_argument("atom carrier is shorter than model coordinates");
  std::vector<double> zero(dimensions());
  const auto got = evaluateCoordinates({in.pos, dimensions()}, zero);
  out->energy = got.energy;
  std::fill_n(out->F, carrier, 0.0);
  for (std::size_t i = 0; i < dimensions(); ++i)
    out->F[i] = -got.gradient[i];
  clearStress(out);
}

void AnalyticModelPot::hessianVectorImpl(const ForceInput &in, const double *v,
                                         double *hv) const {
  const std::size_t carrier = 3 * in.nAtoms;
  if (carrier < dimensions())
    throw std::invalid_argument("atom carrier is shorter than model coordinates");
  const auto got =
      evaluateCoordinates({in.pos, dimensions()}, {v, dimensions()});
  std::fill_n(hv, carrier, 0.0);
  std::copy(got.product.begin(), got.product.end(), hv);
}

PotCaps AnalyticModelPot::caps() const noexcept {
  // The coordinates go through fixed closures, which keep nothing.
  return {.reentrancy = Reentrancy::SharedInstance,
          .periodic = false,
          .analyticHvp = true};
}

uint64_t AnalyticModelPot::paramsKey() const noexcept {
  return impl_->paramsKey;
}

EckartPot::EckartPot(double v0, double width)
    : AnalyticModelPot(
          PotType::Eckart,
          std::make_unique<Impl>(Impl{
              1, [v0, width](std::span<const double> x,
                             std::span<const double> v) {
                requireSize(x, v, 1);
                if (!(std::abs(width) > 0.0))
                  throw std::invalid_argument("Eckart width is zero");
                const double z = x[0] / width;
                const double ch = std::cosh(z);
                const double sech2 = 1.0 / (ch * ch);
                const double tanh = std::tanh(z);
                return ModelEvaluation{
                    v0 * sech2,
                    {-2.0 * v0 * sech2 * tanh / width},
                    {2.0 * v0 * sech2 * (3.0 * tanh * tanh - 1.0) /
                     (width * width) * v[0]}};
              }})) {
  impl_->paramsKey = parameterKey({v0, width});
}

MullerBrownPot::MullerBrownPot() : MullerBrownPot(MullerBrownConfig{}) {}

MullerBrownPot::MullerBrownPot(MullerBrownConfig config)
    : AnalyticModelPot(PotType::MullerBrown,
                       std::make_unique<Impl>(Impl{2,
                                                   [config](auto x, auto v) {
                                                     return muller(x, v, config,
                                                                   0.0, 0.0);
                                                   },
                                                   config})) {
  const auto finite = [](const auto &values) {
    return std::all_of(values.begin(), values.end(),
                       [](double value) { return std::isfinite(value); });
  };
  if (!finite(config.amplitude) || !finite(config.a) || !finite(config.b) ||
      !finite(config.c) || !finite(config.x0) || !finite(config.y0))
    throw std::invalid_argument("Muller-Brown parameters must be finite");
}

const MullerBrownConfig &MullerBrownPot::config() const noexcept {
  return impl_->mullerConfig;
}

uint64_t MullerBrownPot::paramsKey() const noexcept {
  Fnv1a fp;
  const MullerBrownConfig &config = impl_->mullerConfig;
  const auto mix = [&](const std::array<double, 4> &values) {
    for (double value : values)
      fp.f64(value);
  };
  mix(config.amplitude);
  mix(config.a);
  mix(config.b);
  mix(config.c);
  mix(config.x0);
  mix(config.y0);
  return fp.h;
}

ModifiedMullerBrownPot::ModifiedMullerBrownPot(double amplitude, double wave)
    : AnalyticModelPot(
          PotType::ModifiedMullerBrown,
          std::make_unique<Impl>(Impl{2, [amplitude, wave](auto x, auto v) {
                                        return muller(x, v, MullerBrownConfig{},
                                                      amplitude, wave);
                                      }})) {
  impl_->paramsKey = parameterKey({amplitude, wave});
}

LepsPot::LepsPot(LepsSystem system)
    : AnalyticModelPot(
          system == LepsSystem::HH2
              ? PotType::LepsHH2
              : (system == LepsSystem::HCl2 ? PotType::LepsHCl2
                                             : PotType::LepsFH2),
          std::make_unique<Impl>(Impl{
              9, [parameters = curves(system)](auto x, auto v) {
                std::array<double, 9> xBohr{}, vBohr{};
                for (std::size_t i = 0; i < xBohr.size(); ++i) {
                  xBohr[i] = x[i] / units::BOHR_TO_ANGSTROM;
                  vBohr[i] = v[i] / units::BOHR_TO_ANGSTROM;
                }
                auto result = leps(xBohr, vBohr, parameters);
                result.energy *= units::HARTREE_TO_EV;
                const double derivativeScale =
                    units::HARTREE_TO_EV / units::BOHR_TO_ANGSTROM;
                for (std::size_t i = 0; i < xBohr.size(); ++i) {
                  result.gradient[i] *= derivativeScale;
                  result.product[i] *= derivativeScale;
                }
                return result;
              }})) {}

LepsCollinearParams LepsCollinearParams::preset(LepsCollinearPreset which) {
  if (which != LepsCollinearPreset::Historical)
    throw std::invalid_argument("unknown LEPS collinear preset");
  // eV and Angstrom. Not Hartree or Bohr.
  return LepsCollinearParams{
      {4.746, 1.942, 0.742, 0.05},
      {4.746, 1.942, 0.742, 0.30},
      {3.445, 1.942, 0.742, 0.05},
  };
}

LepsPot::LepsPot(const LepsCollinearParams &params)
    : AnalyticModelPot(
          PotType::LepsCollinear,
          (requireCollinear(params),
           std::make_unique<Impl>(Impl{
               9,
               [params](auto x, auto v) { return satoLeps(x, v, params); },
               {},
               collinearKey(params)}))) {}

LepsPot::LepsPot(LepsCollinearPreset preset)
    : LepsPot(LepsCollinearParams::preset(preset)) {}

LepsPot::CollinearValue LepsPot::evaluateCollinear(double rAB,
                                                   double rBC) const {
  if (!std::isfinite(rAB) || !std::isfinite(rBC))
    throw std::invalid_argument("LEPS collinear distances must be finite");
  if (!(rAB > 0.0) || !(rBC > 0.0))
    throw std::domain_error("LEPS non-positive bond length");
  if (dimensions() != 9)
    throw std::invalid_argument(
        "LEPS collinear evaluation needs nine coordinates");
  const std::array<double, 9> coordinates{0.0, 0.0, 0.0, rAB,  0.0,
                                           0.0, rAB + rBC, 0.0, 0.0};
  const std::array<double, 9> direction{};
  const ModelEvaluation got = evaluateCoordinates(coordinates, direction);
  return {got.energy, got.gradient[3] + got.gradient[6], got.gradient[6]};
}

uint64_t LepsPot::paramsKey() const noexcept { return impl_->paramsKey; }

DoubleWellPot::DoubleWellPot(std::size_t dimensions, double v0, double x0,
                             double omega, double coupling)
    : AnalyticModelPot(
          PotType::DoubleWell,
          std::make_unique<Impl>(Impl{
              dimensions,
              [dimensions, v0, x0, omega, coupling](auto x, auto v) {
                requireSize(x, v, dimensions);
                if (dimensions == 0 || !(std::abs(x0) > 0.0))
                  throw std::invalid_argument("double-well parameters");
                const double u = x[0] / x0;
                const double k = omega * omega;
                const double w = u * u - 1.0;
                ModelEvaluation out{v0 * w * w,
                                    std::vector<double>(dimensions),
                                    std::vector<double>(dimensions)};
                out.gradient[0] = 4.0 * v0 * u * (u * u - 1.0) / x0;
                out.product[0] =
                    4.0 * v0 * (3.0 * u * u - 1.0) / (x0 * x0) * v[0];
                for (std::size_t i = 1; i < dimensions; ++i) {
                  const double q = x[i] - coupling * x[0];
                  const double dq = v[i] - coupling * v[0];
                  out.energy += 0.5 * k * q * q;
                  out.gradient[0] -= k * coupling * q;
                  out.gradient[i] = k * q;
                  out.product[0] -= k * coupling * dq;
                  out.product[i] = k * dq;
                }
                return out;
              }})) {
  impl_->paramsKey =
      parameterKey({static_cast<double>(dimensions), v0, x0, omega, coupling});
}

CoupledProtonWellPot::CoupledProtonWellPot(double v0, double x0, double spring)
    : AnalyticModelPot(
          PotType::CoupledProtonWell,
          std::make_unique<Impl>(Impl{
              2, [v0, x0, spring](auto x, auto v) {
                requireSize(x, v, 2);
                if (!(std::abs(x0) > 0.0))
                  throw std::invalid_argument("coupled-well width is zero");
                const double u = x[0] / x0;
                const double alpha = 1.0 / x0;
                const double transverse = x[1] - alpha * x[0] * x[0];
                const double slope = -2.0 * alpha * x[0];
                const double quartic =
                    4.0 * v0 * u * (u * u - 1.0) / x0;
                const double curvature =
                    4.0 * v0 * (3.0 * u * u - 1.0) / (x0 * x0);
                const double hxx =
                    curvature +
                    spring * (slope * slope - 2.0 * alpha * transverse);
                const double hxy = spring * slope;
                const double w = u * u - 1.0;
                return ModelEvaluation{
                    v0 * w * w +
                        0.5 * spring * transverse * transverse,
                    {quartic + spring * transverse * slope,
                     spring * transverse},
                    {hxx * v[0] + hxy * v[1],
                     hxy * v[0] + spring * v[1]}};
              }})) {
  impl_->paramsKey = parameterKey({v0, x0, spring});
}

} // namespace rgpot
