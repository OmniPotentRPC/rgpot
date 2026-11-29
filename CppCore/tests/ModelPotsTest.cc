// MIT License
// Copyright 2023--present rgpot developers

#include <catch2/catch_all.hpp>

#include "rgpot/Models/ModelCapi.h"
#include "rgpot/Models/ModelPots.hpp"
#include "rgpot/units.hpp"
#ifdef RGPOT_HAS_CBE
#include "rgpot/CBEPot/CBEPot.hpp"
#endif

#include <array>
#include <cerrno>
#include <cmath>
#include <cstdint>
#include <limits>
#include <numbers>
#include <random>
#include <string>
#include <vector>

namespace {
void close(double got, double expected, double scale) {
  const double bar = 256.0 * std::numeric_limits<double>::epsilon() * scale;
  REQUIRE(std::abs(got - expected) <= bar);
}

std::array<double, 2> mullerOracle(const std::array<double, 2> &x,
                                   const std::array<double, 2> &direction) {
  constexpr std::array<double, 4> amplitude{-200.0, -100.0, -170.0, 15.0};
  constexpr std::array<double, 4> a{-1.0, -1.0, -6.5, 0.7};
  constexpr std::array<double, 4> b{0.0, 0.0, 11.0, 0.6};
  constexpr std::array<double, 4> c{-10.0, -10.0, -6.5, 0.7};
  constexpr std::array<double, 4> xCentre{1.0, 0.0, -0.5, -1.0};
  constexpr std::array<double, 4> yCentre{0.0, 0.5, 1.5, 1.0};
  std::array<double, 3> hessian{};
  for (std::size_t i = 0; i < amplitude.size(); ++i) {
    const double dx = x[0] - xCentre[i];
    const double dy = x[1] - yCentre[i];
    const double sx = 2.0 * a[i] * dx + b[i] * dy;
    const double sy = b[i] * dx + 2.0 * c[i] * dy;
    const double term = amplitude[i] *
                        std::exp(a[i] * dx * dx + b[i] * dx * dy +
                                 c[i] * dy * dy);
    hessian[0] += term * (sx * sx + 2.0 * a[i]);
    hessian[1] += term * (sx * sy + b[i]);
    hessian[2] += term * (sy * sy + 2.0 * c[i]);
  }
  return {hessian[0] * direction[0] + hessian[1] * direction[1],
          hessian[1] * direction[0] + hessian[2] * direction[1]};
}

struct LepsCurve {
  double de, re, exponent, sato;
};

struct LepsRadial {
  double q, j, dq, dj, d2q, d2j;
};

LepsRadial lepsRadial(const LepsCurve &curve, double distance) {
  const double t = std::exp(-curve.exponent * (distance - curve.re));
  const double dt = -curve.exponent * t;
  const double d2t = curve.exponent * curve.exponent * t;
  const double cs = curve.de;
  const double ct = 0.5 * curve.de * (1.0 - curve.sato) / (1.0 + curve.sato);
  const double es = cs * (t * t - 2.0 * t);
  const double et = ct * (t * t + 2.0 * t);
  const double des = cs * (2.0 * t - 2.0) * dt;
  const double det = ct * (2.0 * t + 2.0) * dt;
  const double d2es =
      cs * (2.0 * dt * dt + (2.0 * t - 2.0) * d2t);
  const double d2et =
      ct * (2.0 * dt * dt + (2.0 * t + 2.0) * d2t);
  return {0.5 * (es + et), 0.5 * (es - et), 0.5 * (des + det),
          0.5 * (des - det), 0.5 * (d2es + d2et),
          0.5 * (d2es - d2et)};
}

std::array<LepsCurve, 3> lepsCurves(rgpot::LepsSystem system) {
  if (system == rgpot::LepsSystem::HH2) {
    const LepsCurve hh{0.17446, 1.40083, 1.027, 0.132};
    return {hh, hh, hh};
  }
  if (system == rgpot::LepsSystem::FH2) {
    const LepsCurve fh{0.225138, 1.732879, 1.1742, 0.167};
    const LepsCurve hh{0.17451914, 1.4019877, 1.0277, 0.106};
    return {fh, hh, fh};
  }
  const LepsCurve hcl{0.16963487116282344, 2.4085504321417757,
                      0.9886770766652772, 0.067};
  const LepsCurve cl2{0.09238779594959665, 3.7565865631435686,
                      1.0591804130726892, -0.113};
  return {hcl, cl2, hcl};
}

std::array<double, 3>
collinearLepsOracle(rgpot::LepsSystem system,
                    const std::array<double, 3> &positions,
                    const std::array<double, 3> &direction) {
  const std::array<double, 3> distance{
      (positions[1] - positions[0]) / rgpot::units::BOHR_TO_ANGSTROM,
      (positions[2] - positions[1]) / rgpot::units::BOHR_TO_ANGSTROM,
      (positions[2] - positions[0]) / rgpot::units::BOHR_TO_ANGSTROM};
  const auto curves = lepsCurves(system);
  std::array<LepsRadial, 3> radial{};
  std::array<double, 3> j{};
  for (std::size_t i = 0; i < radial.size(); ++i) {
    radial[i] = lepsRadial(curves[i], distance[i]);
    j[i] = radial[i].j;
  }
  constexpr std::array<std::array<double, 3>, 3> exchangeMatrix{
      {{{2.0, -1.0, -1.0}}, {{-1.0, 2.0, -1.0}},
       {{-1.0, -1.0, 2.0}}}};
  std::array<double, 3> u{};
  double exchange = 0.0;
  for (std::size_t i = 0; i < 3; ++i) {
    for (std::size_t k = 0; k < 3; ++k)
      u[i] += exchangeMatrix[i][k] * j[k];
    exchange += 0.5 * j[i] * u[i];
  }
  const double root = std::sqrt(exchange);
  std::array<std::array<double, 3>, 3> radialHessian{};
  for (std::size_t i = 0; i < 3; ++i) {
    for (std::size_t k = 0; k < 3; ++k) {
      const double first = u[i] * radial[i].dj;
      const double second = u[k] * radial[k].dj;
      const double rootHessian =
          (exchangeMatrix[i][k] * radial[i].dj * radial[k].dj +
           (i == k ? u[i] * radial[i].d2j : 0.0)) /
              (2.0 * root) -
          first * second / (4.0 * root * root * root);
      radialHessian[i][k] =
          (i == k ? radial[i].d2q : 0.0) - rootHessian;
    }
  }
  constexpr std::array<std::array<double, 3>, 3> bondMap{
      {{{-1.0, 1.0, 0.0}}, {{0.0, -1.0, 1.0}},
       {{-1.0, 0.0, 1.0}}}};
  std::array<double, 3> radialDirection{}, product{};
  for (std::size_t i = 0; i < 3; ++i)
    for (std::size_t atom = 0; atom < 3; ++atom)
      radialDirection[i] +=
          bondMap[i][atom] * direction[atom] /
          rgpot::units::BOHR_TO_ANGSTROM;
  for (std::size_t atom = 0; atom < 3; ++atom)
    for (std::size_t i = 0; i < 3; ++i)
      for (std::size_t k = 0; k < 3; ++k)
        product[atom] +=
            bondMap[i][atom] * radialHessian[i][k] * radialDirection[k];
  for (double &value : product)
    value *=
        rgpot::units::HARTREE_TO_EV / rgpot::units::BOHR_TO_ANGSTROM;
  return product;
}
} // namespace

TEST_CASE("Eckart analytic product has the barrier curvature") {
  rgpot::EckartPot pot(2.0, 1.5);
  const std::array<double, 1> x{0.0};
  const std::array<double, 1> v{0.7};
  const auto got = pot.evaluateCoordinates(x, v);
  close(got.energy, 2.0, 2.0);
  close(got.gradient[0], 0.0, 2.0);
  close(got.product[0], -4.0 * v[0] / (1.5 * 1.5), 2.0);
}

TEST_CASE("ND double well product matches a tiny dense oracle") {
  rgpot::DoubleWellPot pot(3, 2.0, 3.0, 1.5, 0.4);
  const std::array<double, 3> x{0.7, -0.2, 0.8};
  const std::array<double, 3> v{0.3, -0.5, 0.2};
  const auto got = pot.evaluateCoordinates(x, v);
  const double u = x[0] / 3.0;
  const double k = 1.5 * 1.5;
  const double h00 =
      8.0 * (3.0 * u * u - 1.0) / 9.0 + 2.0 * k * 0.4 * 0.4;
  const double h01 = -k * 0.4;
  const std::array<double, 3> oracle{
      h00 * v[0] + h01 * v[1] + h01 * v[2],
      h01 * v[0] + k * v[1], h01 * v[0] + k * v[2]};
  for (std::size_t i = 0; i < oracle.size(); ++i)
    close(got.product[i], oracle[i], 4.0);
}

TEST_CASE("LEPS analytic product is symmetric and translation invariant") {
  const std::array<double, 9> x{0.1, 0.2, -0.1, 1.8, -0.3,
                                 0.2, 3.2, 0.4, -0.2};
  const std::array<double, 9> a{0.2, -0.1, 0.3, -0.4, 0.5,
                                 0.1, 0.3, -0.2, -0.5};
  const std::array<double, 9> b{-0.3, 0.4, 0.2, 0.1, -0.5,
                                 0.3, 0.2, 0.1, -0.4};
  for (const auto system : {rgpot::LepsSystem::HH2, rgpot::LepsSystem::HCl2,
                            rgpot::LepsSystem::FH2}) {
    rgpot::LepsPot pot(system);
    const auto ha = pot.evaluateCoordinates(x, a).product;
    const auto hb = pot.evaluateCoordinates(x, b).product;
    double ahb = 0.0, bha = 0.0, scale = 1.0;
    for (std::size_t i = 0; i < 9; ++i) {
      ahb += a[i] * hb[i];
      bha += b[i] * ha[i];
      scale += std::abs(ha[i]) + std::abs(hb[i]);
    }
    close(ahb, bha, scale);
    for (std::size_t axis = 0; axis < 3; ++axis)
      close(ha[axis] + ha[3 + axis] + ha[6 + axis], 0.0, scale);
  }
}

TEST_CASE("LEPS presets match a collinear dense analytic oracle") {
  const std::array<double, 3> positions{0.1, 1.0, 2.3};
  const std::array<double, 3> direction{0.2, -0.4, 0.3};
  const std::array<double, 9> x{positions[0], 0.0, 0.0, positions[1], 0.0,
                                 0.0, positions[2], 0.0, 0.0};
  const std::array<double, 9> v{direction[0], 0.0, 0.0, direction[1], 0.0,
                                 0.0, direction[2], 0.0, 0.0};
  for (const auto system : {rgpot::LepsSystem::HH2, rgpot::LepsSystem::HCl2,
                            rgpot::LepsSystem::FH2}) {
    rgpot::LepsPot pot(system);
    const auto got = pot.evaluateCoordinates(x, v).product;
    const auto oracle = collinearLepsOracle(system, positions, direction);
    double scale = 1.0;
    for (double value : oracle)
      scale += std::abs(value);
    for (std::size_t atom = 0; atom < 3; ++atom)
      close(got[3 * atom], oracle[atom], scale);
  }
}

TEST_CASE("LEPS gradients match central energy differences") {
  constexpr double kStepAngstrom = 1e-6;
  constexpr double kGradientToleranceEvPerAngstrom = 2e-7;
  const std::array<double, 9> x{0.1, 0.2, -0.1, 1.8, -0.3,
                                 0.2, 3.2, 0.4, -0.2};
  const std::array<double, 9> zeroDirection{};
  for (const auto system : {rgpot::LepsSystem::HH2, rgpot::LepsSystem::HCl2,
                            rgpot::LepsSystem::FH2}) {
    rgpot::LepsPot pot(system);
    const auto gradient = pot.evaluateCoordinates(x, zeroDirection).gradient;
    for (std::size_t i = 0; i < x.size(); ++i) {
      auto plus = x;
      auto minus = x;
      plus[i] += kStepAngstrom;
      minus[i] -= kStepAngstrom;
      const double central =
          (pot.evaluateCoordinates(plus, zeroDirection).energy -
           pot.evaluateCoordinates(minus, zeroDirection).energy) /
          (2.0 * kStepAngstrom);
      REQUIRE(std::abs(gradient[i] - central) <=
              kGradientToleranceEvPerAngstrom *
                  (1.0 + std::abs(central)));
    }
  }
}

TEST_CASE("LEPS presets reproduce published collinear saddle positions and barriers") {
  struct SaddleCase {
    rgpot::LepsSystem system;
    double rAbBohr;
    double rBcBohr;
    double rEqBcBohr;
    double deBcHartree;
    double expectedBarrierEv;
  };
  constexpr double kAsymptoticSeparationBohr = 200.0;
  constexpr double kPublishedBarrierToleranceEv = 0.002;
  constexpr std::array<SaddleCase, 3> cases{{
      {rgpot::LepsSystem::HH2, 1.761167421479969, 1.761167421479969,
       1.40083, 0.17446, 0.434181570445937},
      {rgpot::LepsSystem::HCl2, 4.249704311427898, 3.782504018033288,
       3.7565865631435686, 0.09238779594959665, 0.065180935874998},
      {rgpot::LepsSystem::FH2, 2.912665520731471, 1.439595744501899,
       1.4019877, 0.17451914, 0.046150511500620},
  }};
  const std::array<double, 9> zeroDirection{};
  for (const auto &tc : cases) {
    rgpot::LepsPot pot(tc.system);
    const double rAb = tc.rAbBohr * rgpot::units::BOHR_TO_ANGSTROM;
    const double rBc = tc.rBcBohr * rgpot::units::BOHR_TO_ANGSTROM;
    const double rAsy =
        kAsymptoticSeparationBohr * rgpot::units::BOHR_TO_ANGSTROM;
    const double rEqBc = tc.rEqBcBohr * rgpot::units::BOHR_TO_ANGSTROM;
    const std::array<double, 9> saddle{0.0, 0.0, 0.0, rAb,       0.0,
                                       0.0, rAb + rBc, 0.0, 0.0};
    const std::array<double, 9> reactant{0.0, 0.0, 0.0, rAsy,         0.0,
                                         0.0, rAsy + rEqBc, 0.0, 0.0};
    const auto atSaddle = pot.evaluateCoordinates(saddle, zeroDirection);
    const auto atReactant = pot.evaluateCoordinates(reactant, zeroDirection);
    for (double g : atSaddle.gradient)
      close(g, 0.0, 1.0);
    close(atReactant.energy,
          -tc.deBcHartree * rgpot::units::HARTREE_TO_EV,
          tc.deBcHartree * rgpot::units::HARTREE_TO_EV);
    const double barrier = atSaddle.energy - atReactant.energy;
    REQUIRE(std::abs(barrier - tc.expectedBarrierEv) <=
            kPublishedBarrierToleranceEv);
  }
}

TEST_CASE("Muller variants match analytic dense products") {
  const std::array<double, 2> x{0.23, -0.17};
  const std::array<double, 2> v{0.31, -0.27};
  rgpot::MullerBrownPot published;
  rgpot::ModifiedMullerBrownPot modified(9.0, 5.0);
  const auto base = published.evaluateCoordinates(x, v);
  const auto got = modified.evaluateCoordinates(x, v);
  const auto dense = mullerOracle(x, v);
  close(base.product[0], dense[0], 4000.0);
  close(base.product[1], dense[1], 4000.0);
  const double f = 10.0 * std::numbers::pi;
  const double sx = std::sin(f * x[0]);
  const double sy = std::sin(f * x[1]);
  const double cx = std::cos(f * x[0]);
  const double cy = std::cos(f * x[1]);
  const double diagonal = -9.0 * f * f * sx * sy;
  const double mixed = 9.0 * f * f * cx * cy;
  close(got.product[0], dense[0] + diagonal * v[0] + mixed * v[1], 4000.0);
  close(got.product[1], dense[1] + mixed * v[0] + diagonal * v[1], 4000.0);
}

TEST_CASE("Muller-Brown matches the published stationary-point energies") {
  const rgpot::MullerBrownPot pot;
  struct Point {
    double x, y, energy;
  };
  // Müller and Brown, Theoret. Chim. Acta 53, 75-93 (1979), Table 1.
  constexpr std::array<Point, 5> points{{
      {-0.558, 1.442, -146.70},
      {0.623, 0.028, -108.17},
      {-0.050, 0.467, -80.77},
      {-0.822, 0.624, -40.66},
      {0.212, 0.293, -72.25},
  }};
  const std::array<double, 2> zero{};
  for (const Point &point : points) {
    const std::array<double, 2> coordinates{point.x, point.y};
    const auto got = pot.evaluateCoordinates(coordinates, zero);
    REQUIRE(got.energy == Catch::Approx(point.energy).margin(0.01));
  }
}

TEST_CASE("Muller-Brown analytic force matches finite differences") {
  rgpot::MullerBrownConfig config;
  config.amplitude[3] = 12.5;
  const rgpot::MullerBrownPot pot(config);
  const std::array<double, 3> position{0.23, -0.17, 4.0};
  const std::array<int, 1> atomicNumbers{1};
  const std::array<double, 9> box{};
  std::array<double, 3> force{};
  rgpot::ForceInput input{1, position.data(), atomicNumbers.data(), box.data()};
  rgpot::ForceOut output{force.data(), 0.0, 0.0, {}, 0};
  pot.forceImpl(input, &output);
  constexpr double step = 1.0e-6;
  for (std::size_t axis = 0; axis < 2; ++axis) {
    auto plus = position;
    auto minus = position;
    plus[axis] += step;
    minus[axis] -= step;
    const std::array<double, 2> plusCoordinates{plus[0], plus[1]};
    const std::array<double, 2> minusCoordinates{minus[0], minus[1]};
    const std::array<double, 2> zero{};
    const double derivative =
        (pot.evaluateCoordinates(plusCoordinates, zero).energy -
         pot.evaluateCoordinates(minusCoordinates, zero).energy) /
        (2.0 * step);
    REQUIRE(force[axis] == Catch::Approx(-derivative).epsilon(2.0e-8));
  }
  REQUIRE(force[2] == 0.0);
  REQUIRE(pot.config().amplitude[3] == 12.5);
}

TEST_CASE("coupled proton well matches its two-by-two Hessian") {
  rgpot::CoupledProtonWellPot pot(2.0, 3.0, 1.7);
  const std::array<double, 2> x{0.7, -0.2};
  const std::array<double, 2> v{0.3, -0.5};
  const double u = x[0] / 3.0;
  const double alpha = 1.0 / 3.0;
  const double transverse = x[1] - alpha * x[0] * x[0];
  const double slope = -2.0 * alpha * x[0];
  const double hxx =
      8.0 * (3.0 * u * u - 1.0) / 9.0 +
      1.7 * (slope * slope - 2.0 * alpha * transverse);
  const double hxy = 1.7 * slope;
  const auto got = pot.evaluateCoordinates(x, v);
  close(got.product[0], hxx * v[0] + hxy * v[1], 4.0);
  close(got.product[1], hxy * v[0] + 1.7 * v[1], 4.0);
}

TEST_CASE("model capabilities report exact products") {
  const rgpot::MullerBrownPot pot;
  REQUIRE(pot.caps().analyticHvp);
  REQUIRE_FALSE(pot.caps().periodic);
}

TEST_CASE("built-in C handle dispatches the analytic product hook") {
  rgpot_builtin_model *model =
      rgpot_builtin_double_well_new(2, 2.0, 3.0, 1.5, 0.4);
  REQUIRE(model != nullptr);
  REQUIRE(rgpot_builtin_model_dimensions(model) == 2);
  const std::array<double, 2> x{0.7, -0.2};
  const std::array<double, 2> v{0.3, -0.5};
  std::array<double, 2> force{}, product{};
  double energy = 0.0;
  REQUIRE(rgpot_builtin_model_calculate(model, 1, x.data(), &energy,
                                    force.data()) == 0);
  REQUIRE(rgpot_builtin_model_hvp(model, 1, x.data(), v.data(),
                                  product.data()) == 0);
  rgpot::DoubleWellPot direct(2, 2.0, 3.0, 1.5, 0.4);
  const auto expected = direct.evaluateCoordinates(x, v);
  close(energy, expected.energy, 8.0);
  for (std::size_t i = 0; i < x.size(); ++i) {
    close(force[i], -expected.gradient[i], 8.0);
    close(product[i], expected.product[i], 8.0);
  }
  rgpot_builtin_model_free(model);
}

TEST_CASE("Muller-Brown C constructor accepts overridden parameters") {
  rgpot_muller_brown_config config{};
  rgpot_muller_brown_config_default(&config);
  config.amplitude[0] *= 0.5;
  rgpot_builtin_model *model = rgpot_builtin_muller_brown_new(&config);
  REQUIRE(model != nullptr);
  REQUIRE(rgpot_builtin_model_dimensions(model) == 2);
  const std::array<double, 2> coordinates{0.23, -0.17};
  std::array<double, 2> force{};
  double energy = 0.0;
  REQUIRE(rgpot_builtin_model_calculate(model, 1, coordinates.data(), &energy,
                                        force.data()) == 0);
  rgpot::MullerBrownConfig directConfig;
  directConfig.amplitude[0] *= 0.5;
  rgpot::MullerBrownPot direct(directConfig);
  const std::array<double, 2> zero{};
  const auto expected = direct.evaluateCoordinates(coordinates, zero);
  close(energy, expected.energy, 200.0);
  close(force[0], -expected.gradient[0], 200.0);
  close(force[1], -expected.gradient[1], 200.0);
  rgpot_builtin_model_free(model);
}

TEST_CASE("Muller-Brown C constructor with a NULL config uses the defaults") {
  rgpot_builtin_model *model = rgpot_builtin_muller_brown_new(nullptr);
  REQUIRE(model != nullptr);
  const std::array<double, 2> coordinates{0.23, -0.17};
  std::array<double, 2> force{};
  double energy = 0.0;
  REQUIRE(rgpot_builtin_model_calculate(model, 1, coordinates.data(), &energy,
                                        force.data()) == 0);
  const rgpot::MullerBrownPot direct;
  const std::array<double, 2> zero{};
  const auto expected = direct.evaluateCoordinates(coordinates, zero);
  close(energy, expected.energy, 200.0);
  close(force[0], -expected.gradient[0], 200.0);
  close(force[1], -expected.gradient[1], 200.0);
  rgpot_builtin_model_free(model);
}

TEST_CASE("atom carrier preserves force sign and analytic product") {
  rgpot::EckartPot pot(2.0, 1.5);
  const std::array<double, 3> x{0.4, 0.0, 0.0};
  const std::array<double, 3> direction{0.7, 0.0, 0.0};
  const std::array<int, 1> z{1};
  const std::array<double, 9> box{};
  std::array<double, 3> force{}, product{};
  rgpot::ForceInput in{1, x.data(), z.data(), box.data()};
  rgpot::ForceOut out{force.data(), 0.0, 0.0, {}, 0};
  pot.forceImpl(in, &out);
  pot.hessianVectorImpl(in, direction.data(), product.data());
  const auto natural =
      pot.evaluateCoordinates({x.data(), 1}, {direction.data(), 1});
  close(out.energy, natural.energy, 2.0);
  close(force[0], -natural.gradient[0], 2.0);
  close(product[0], natural.product[0], 2.0);
  close(force[1], 0.0, 2.0);
  close(product[2], 0.0, 2.0);
}

#ifdef RGPOT_HAS_CBE
namespace {
// For binary64 forces, central differencing H v ~ -(F(x + h v) - F(x - h v)) /
// (2 h) balances O(h^2) third-derivative truncation against O(eps / h) force
// cancellation near h ~ cbrt(eps) ~ 6e-6 A. At kCbeFdStep = 1e-5 A, truncation
// (~h^2 / 6) and roundoff (~eps / h) are both below 1e-8 eV/A, so
// kCbeFdTolerance = 1e-6 eV/A accommodates the finite-difference error while
// rejecting a kCbePerturbation = 1e-3 eV/A perturbation of the analytic HVP.
constexpr double kCbeFdStep = 1e-5;
constexpr double kCbeFdTolerance = 1e-6;
constexpr double kCbePerturbation = 1e-3;
constexpr std::size_t kCbeDirections = 5;
constexpr std::uint64_t kCbeRngSeed = 0xCBE0214ULL;

bool matchesCentralDifference(const std::array<double, 18> &analytic,
                              const std::array<double, 18> &central) {
  for (std::size_t i = 0; i < analytic.size(); ++i) {
    if (!std::isfinite(analytic[i]) || !std::isfinite(central[i]))
      return false;
    const double scale = 1.0 + std::abs(central[i]);
    if (std::abs(analytic[i] - central[i]) > kCbeFdTolerance * scale)
      return false;
  }
  return true;
}
} // namespace

TEST_CASE("external CBE frontend evaluates force and analytic product") {
  rgpot::CBEPot pot;
  const std::array<double, 18> x{
      0.0, 0.0, 0.0, 0.629, 0.629, 0.629, -0.629, -0.629, 0.629,
      -0.629, 0.629, -0.629, 0.629, -0.629, -0.629, 2.5, 0.0, 0.0};
  const std::array<int, 6> z{6, 1, 1, 1, 1, 1};
  const std::array<double, 9> box{};
  std::array<double, 18> force{};
  const rgpot::ForceInput in{6, x.data(), z.data(), box.data()};
  rgpot::ForceOut out{force.data(), 0.0, 0.0, {}, 0};
  pot.forceImpl(in, &out);
  REQUIRE(std::isfinite(out.energy));
  for (double component : force)
    REQUIRE(std::isfinite(component));

  std::mt19937_64 rng(kCbeRngSeed);
  std::uniform_real_distribution<double> dist(-1.0, 1.0);
  for (std::size_t dir = 0; dir < kCbeDirections; ++dir) {
    std::array<double, 18> direction{}, product{}, central{};
    std::array<double, 18> xPlus{}, xMinus{}, forcePlus{}, forceMinus{};
    for (std::size_t i = 0; i < direction.size(); ++i) {
      direction[i] = dist(rng);
      xPlus[i] = x[i] + kCbeFdStep * direction[i];
      xMinus[i] = x[i] - kCbeFdStep * direction[i];
    }
    pot.hessianVectorImpl(in, direction.data(), product.data());

    const rgpot::ForceInput inPlus{6, xPlus.data(), z.data(), box.data()};
    const rgpot::ForceInput inMinus{6, xMinus.data(), z.data(), box.data()};
    rgpot::ForceOut outPlus{forcePlus.data(), 0.0, 0.0, {}, 0};
    rgpot::ForceOut outMinus{forceMinus.data(), 0.0, 0.0, {}, 0};
    pot.forceImpl(inPlus, &outPlus);
    pot.forceImpl(inMinus, &outMinus);

    for (std::size_t i = 0; i < central.size(); ++i) {
      central[i] = -(forcePlus[i] - forceMinus[i]) / (2.0 * kCbeFdStep);
      REQUIRE(std::isfinite(product[i]));
      REQUIRE(std::abs(product[i] - central[i]) <=
              kCbeFdTolerance * (1.0 + std::abs(central[i])));
    }
    REQUIRE(matchesCentralDifference(product, central));

    std::array<double, 18> perturbed = product;
    perturbed[dir % perturbed.size()] +=
        kCbePerturbation * (1.0 + std::abs(central[dir % central.size()]));
    REQUIRE_FALSE(matchesCentralDifference(perturbed, central));
  }
}
#endif

TEST_CASE("Muller-Brown paramsKey follows the parameter lists") {
  const rgpot::MullerBrownPot published;
  const rgpot::MullerBrownPot same(rgpot::MullerBrownConfig{});
  rgpot::MullerBrownConfig scaled;
  for (double &value : scaled.amplitude)
    value *= 2.0;
  const rgpot::MullerBrownPot other(scaled);
  REQUIRE(published.paramsKey() != 0);
  REQUIRE(published.paramsKey() == same.paramsKey());
  REQUIRE(published.paramsKey() != other.paramsKey());
  REQUIRE(published.config().amplitude == same.config().amplitude);
  REQUIRE(other.config().amplitude[0] == -400.0);
}

void expectRegression(double got, double expected) {
  if (got == expected)
    return;
  REQUIRE(std::abs(expected) > 0.0);
  REQUIRE(std::abs(got - expected) <= 1e-12 * std::abs(expected));
}

std::array<double, 9> collinearCarrier(double rAB, double rBC) {
  return {0.0, 0.0, 0.0, rAB, 0.0, 0.0, rAB + rBC, 0.0, 0.0};
}

struct RegressionRow {
  const char *name;
  double rAB;
  double rBC;
  double energy;
  double dEdrAB;
  double dEdrBC;
};

void expectRows(const rgpot::LepsPot &pot,
                const std::array<RegressionRow, 4> &rows) {
  const std::array<double, 9> direction{};
  for (const RegressionRow &row : rows) {
    INFO(row.name);
    const auto got = pot.evaluateCollinear(row.rAB, row.rBC);
    expectRegression(got.energy, row.energy);
    expectRegression(got.dEdrAB, row.dEdrAB);
    expectRegression(got.dEdrBC, row.dEdrBC);
    const auto nine =
        pot.evaluateCoordinates(collinearCarrier(row.rAB, row.rBC), direction);
    REQUIRE(got.energy == nine.energy);
    REQUIRE(got.dEdrAB == nine.gradient[3] + nine.gradient[6]);
    REQUIRE(got.dEdrBC == nine.gradient[6]);
  }
}

TEST_CASE("HH2 collinear reduction matches regression values of this implementation") {
  const rgpot::LepsPot pot(rgpot::LepsSystem::HH2);
  REQUIRE(pot.paramsKey() == 0);
  REQUIRE(rgpot::LepsPot(rgpot::LepsSystem::HCl2).paramsKey() == 0);
  REQUIRE(rgpot::LepsPot(rgpot::LepsSystem::FH2).paramsKey() == 0);
  const std::array<RegressionRow, 4> rows{{
      {"reactant", 0.742, 4.0, -4.7464964606477817, 2.5123015242487497e-02,
       -1.5441232219936144e-03},
      {"symmetric", 0.929, 0.929, -4.3129704243874567, -4.9460519246303410e-02,
       -4.9460519246303410e-02},
      {"mid", 1.0, 1.5, -3.9805605278847978, 3.8438372331858921,
       1.1042963807760611e-01},
      {"product", 4.0, 0.742, -4.7464964606477826, -1.5441232219936193e-03,
       2.5123015242507481e-02},
  }};
  expectRows(pot, rows);
}

TEST_CASE("historical collinear LEPS matches regression values of this implementation") {
  const rgpot::LepsPot preset(rgpot::LepsCollinearPreset::Historical);
  const auto params = rgpot::LepsCollinearParams::preset(
      rgpot::LepsCollinearPreset::Historical);
  const rgpot::LepsPot built(params);
  REQUIRE(preset.getType() == rgpot::PotType::LepsCollinear);
  REQUIRE(preset.dimensions() == 9);
  REQUIRE(preset.paramsKey() != 0);
  REQUIRE(preset.paramsKey() == built.paramsKey());
  auto shifted = params;
  shifted.bc.s = 0.05;
  REQUIRE(rgpot::LepsPot(shifted).paramsKey() != preset.paramsKey());
  const std::array<RegressionRow, 4> rows{{
      {"reactant", 0.742, 4.0, -4.5180180009691506, -6.8558416227707257e-04,
       -3.8562518645195798e-03},
      {"symmetric", 0.929, 0.929, -3.3221044464798140, 6.1820916016646010e-01,
       -1.7295589224995147e+00},
      {"mid", 1.0, 1.5, -3.5929939067135575, 3.7887760673683091,
       -3.9411457694272101e-01},
      {"product", 4.0, 0.742, -3.6484014387650938, -4.6003892275522235e-03,
       -6.9487887740189041e-04},
  }};
  expectRows(preset, rows);
  // (0.929, 0.929) is the symmetric geometry. The bond gradients there
  // are not zero, so it is not a stationary point.
  const auto symmetric = preset.evaluateCollinear(0.929, 0.929);
  REQUIRE(symmetric.dEdrAB != symmetric.dEdrBC);
  REQUIRE(std::hypot(symmetric.dEdrAB, symmetric.dEdrBC) > 1.0);
}

TEST_CASE("historical collinear LEPS has one negative curvature at its saddle") {
  const rgpot::LepsPot pot(rgpot::LepsCollinearPreset::Historical);
  constexpr double kStep = 1e-6;
  constexpr double kGradTol = 1e-8;
  double rAB = 1.15;
  double rBC = 0.86;
  double norm = 0.0;
  for (int it = 0; it < 40; ++it) {
    const auto g = pot.evaluateCollinear(rAB, rBC);
    norm = std::hypot(g.dEdrAB, g.dEdrBC);
    if (norm < kGradTol)
      break;
    const auto abPlus = pot.evaluateCollinear(rAB + kStep, rBC);
    const auto abMinus = pot.evaluateCollinear(rAB - kStep, rBC);
    const auto bcPlus = pot.evaluateCollinear(rAB, rBC + kStep);
    const auto bcMinus = pot.evaluateCollinear(rAB, rBC - kStep);
    const double h11 = (abPlus.dEdrAB - abMinus.dEdrAB) / (2.0 * kStep);
    const double h12 = (bcPlus.dEdrAB - bcMinus.dEdrAB) / (2.0 * kStep);
    const double h21 = (abPlus.dEdrBC - abMinus.dEdrBC) / (2.0 * kStep);
    const double h22 = (bcPlus.dEdrBC - bcMinus.dEdrBC) / (2.0 * kStep);
    const double det = h11 * h22 - h12 * h21;
    REQUIRE(std::abs(det) > 0.0);
    rAB -= (h22 * g.dEdrAB - h12 * g.dEdrBC) / det;
    rBC -= (h11 * g.dEdrBC - h21 * g.dEdrAB) / det;
  }
  const auto got = pot.evaluateCollinear(rAB, rBC);
  norm = std::hypot(got.dEdrAB, got.dEdrBC);
  REQUIRE(norm < kGradTol);
  REQUIRE(std::abs(rAB - rBC) > 0.1);
  const auto abPlus = pot.evaluateCollinear(rAB + kStep, rBC);
  const auto abMinus = pot.evaluateCollinear(rAB - kStep, rBC);
  const auto bcPlus = pot.evaluateCollinear(rAB, rBC + kStep);
  const auto bcMinus = pot.evaluateCollinear(rAB, rBC - kStep);
  const double h11 = (abPlus.dEdrAB - abMinus.dEdrAB) / (2.0 * kStep);
  const double h12 = (bcPlus.dEdrAB - bcMinus.dEdrAB) / (2.0 * kStep);
  const double h21 = (abPlus.dEdrBC - abMinus.dEdrBC) / (2.0 * kStep);
  const double h22 = (bcPlus.dEdrBC - bcMinus.dEdrBC) / (2.0 * kStep);
  const double tr = h11 + h22;
  const double det = h11 * h22 - h12 * h21;
  const double disc = tr * tr / 4.0 - det;
  REQUIRE(disc > 0.0);
  const double half = std::sqrt(disc);
  REQUIRE(tr / 2.0 - half < 0.0);
  REQUIRE(tr / 2.0 + half > 0.0);
}

TEST_CASE("historical collinear gradient matches a central difference") {
  constexpr double kStep = 1e-6;
  constexpr double kTolerance = 2e-7;
  const rgpot::LepsPot pot(rgpot::LepsCollinearPreset::Historical);
  const auto base = pot.evaluateCollinear(1.0, 1.5);
  const auto abPlus = pot.evaluateCollinear(1.0 + kStep, 1.5);
  const auto abMinus = pot.evaluateCollinear(1.0 - kStep, 1.5);
  const auto bcPlus = pot.evaluateCollinear(1.0, 1.5 + kStep);
  const auto bcMinus = pot.evaluateCollinear(1.0, 1.5 - kStep);
  const double dAB = (abPlus.energy - abMinus.energy) / (2.0 * kStep);
  const double dBC = (bcPlus.energy - bcMinus.energy) / (2.0 * kStep);
  REQUIRE(std::abs(base.dEdrAB - dAB) <= kTolerance * (1.0 + std::abs(dAB)));
  REQUIRE(std::abs(base.dEdrBC - dBC) <= kTolerance * (1.0 + std::abs(dBC)));

  const std::array<double, 9> x{0.2, -0.1, 0.3, 1.4, 0.2, -0.4, 2.1, 0.5, 0.1};
  const std::array<double, 9> direction{0.2, -0.1, 0.05, -0.3, 0.1,
                                         0.2, 0.15, -0.05, 0.1};
  const std::array<double, 9> zero{};
  const auto gradient = pot.evaluateCoordinates(x, zero).gradient;
  for (std::size_t i = 0; i < x.size(); ++i) {
    auto plus = x;
    auto minus = x;
    plus[i] += kStep;
    minus[i] -= kStep;
    const double central = (pot.evaluateCoordinates(plus, zero).energy -
                            pot.evaluateCoordinates(minus, zero).energy) /
                           (2.0 * kStep);
    REQUIRE(std::abs(gradient[i] - central) <=
            kTolerance * (1.0 + std::abs(central)));
  }
  auto plus = x;
  auto minus = x;
  for (std::size_t i = 0; i < x.size(); ++i) {
    plus[i] += kStep * direction[i];
    minus[i] -= kStep * direction[i];
  }
  const auto gp = pot.evaluateCoordinates(plus, zero).gradient;
  const auto gm = pot.evaluateCoordinates(minus, zero).gradient;
  const auto product = pot.evaluateCoordinates(x, direction).product;
  for (std::size_t i = 0; i < x.size(); ++i) {
    const double central = (gp[i] - gm[i]) / (2.0 * kStep);
    REQUIRE(std::abs(product[i] - central) <=
            5e-5 * (1.0 + std::abs(central)));
  }
}

TEST_CASE("symmetric collinear LEPS swaps the bond gradients") {
  const rgpot::LepsCollinearParams symmetric{
      {4.0, 1.5, 0.8, 0.1},
      {4.0, 1.5, 0.8, 0.1},
      {3.0, 1.2, 0.9, 0.2},
  };
  const rgpot::LepsPot pot(symmetric);
  const auto forward = pot.evaluateCollinear(1.1, 1.7);
  const auto swapped = pot.evaluateCollinear(1.7, 1.1);
  // Swapping the distances swaps two rounded sums, so the values agree
  // to a few ulps rather than bit for bit.
  close(forward.energy, swapped.energy, 4.0);
  close(forward.dEdrAB, swapped.dEdrBC, 4.0);
  close(forward.dEdrBC, swapped.dEdrAB, 4.0);
  const std::array<double, 9> x{0.1, 0.2, -0.1, 1.5, -0.2, 0.3, 2.4, 0.4, -0.2};
  const std::array<double, 9> a{0.2, -0.1, 0.3, -0.4, 0.2, 0.1, 0.3, -0.2, -0.1};
  const std::array<double, 9> b{-0.1, 0.3, 0.2, 0.2, -0.3, 0.1, -0.2, 0.15, 0.05};
  const auto ha = pot.evaluateCoordinates(x, a).product;
  const auto hb = pot.evaluateCoordinates(x, b).product;
  double left = 0.0, right = 0.0, scale = 1.0;
  for (std::size_t i = 0; i < 9; ++i) {
    left += a[i] * hb[i];
    right += b[i] * ha[i];
    scale += std::abs(ha[i]) + std::abs(hb[i]);
  }
  close(left, right, scale);
  for (std::size_t axis = 0; axis < 3; ++axis)
    close(ha[axis] + ha[3 + axis] + ha[6 + axis], 0.0, scale);
}

void requireMessage(const rgpot::LepsCollinearParams &params,
                    const char *fragment) {
  try {
    rgpot::LepsPot pot(params);
    FAIL("expected LEPS parameter rejection");
  } catch (const std::invalid_argument &error) {
    REQUIRE(std::string(error.what()).find(fragment) != std::string::npos);
  }
}

TEST_CASE("collinear LEPS rejects a non-finite parameter") {
  const auto base = rgpot::LepsCollinearParams::preset(
      rgpot::LepsCollinearPreset::Historical);
  const double bad = std::numeric_limits<double>::infinity();
  for (const auto assign : {&rgpot::LepsCollinearParams::ab,
                            &rgpot::LepsCollinearParams::bc,
                            &rgpot::LepsCollinearParams::ac}) {
    auto params = base;
    (params.*assign).alpha = bad;
    requireMessage(params, "parameters must be finite");
    params = base;
    (params.*assign).d = bad;
    requireMessage(params, "parameters must be finite");
  }
  auto nan = base;
  nan.ac.re = std::numeric_limits<double>::quiet_NaN();
  requireMessage(nan, "parameters must be finite");
}

TEST_CASE("collinear LEPS rejects a non-positive alpha") {
  auto params = rgpot::LepsCollinearParams::preset(
      rgpot::LepsCollinearPreset::Historical);
  params.ab.alpha = 0.0;
  requireMessage(params, "alpha must be positive");
  params.ab.alpha = -1.0;
  requireMessage(params, "alpha must be positive");
  params = rgpot::LepsCollinearParams::preset(
      rgpot::LepsCollinearPreset::Historical);
  params.bc.alpha = 0.0;
  requireMessage(params, "alpha must be positive");
}

TEST_CASE("collinear LEPS rejects a non-positive equilibrium distance") {
  auto params = rgpot::LepsCollinearParams::preset(
      rgpot::LepsCollinearPreset::Historical);
  params.ac.re = 0.0;
  requireMessage(params, "equilibrium distance must be positive");
  params.ac.re = -0.2;
  requireMessage(params, "equilibrium distance must be positive");
  params = rgpot::LepsCollinearParams::preset(
      rgpot::LepsCollinearPreset::Historical);
  params.ab.re = 0.0;
  requireMessage(params, "equilibrium distance must be positive");
}

TEST_CASE("collinear LEPS rejects a Sato parameter with 1 + S <= 0") {
  auto params = rgpot::LepsCollinearParams::preset(
      rgpot::LepsCollinearPreset::Historical);
  params.bc.s = -1.0;
  requireMessage(params, "1 + S > 0");
  params.bc.s = -1.5;
  requireMessage(params, "1 + S > 0");
  params = rgpot::LepsCollinearParams::preset(
      rgpot::LepsCollinearPreset::Historical);
  params.ac.s = -1.0;
  requireMessage(params, "1 + S > 0");
  REQUIRE_THROWS_AS(
      rgpot::LepsCollinearParams::preset(
          static_cast<rgpot::LepsCollinearPreset>(9)),
      std::invalid_argument);
}

TEST_CASE("collinear LEPS rejects a distance that is not usable") {
  const rgpot::LepsPot pot(rgpot::LepsCollinearPreset::Historical);
  REQUIRE_THROWS_AS(pot.evaluateCollinear(0.0, 1.0), std::domain_error);
  REQUIRE_THROWS_AS(pot.evaluateCollinear(1.0, -0.2), std::domain_error);
  REQUIRE_THROWS_AS(
      pot.evaluateCollinear(std::numeric_limits<double>::quiet_NaN(), 1.0),
      std::invalid_argument);
  const std::array<double, 9> coincident{};
  const std::array<double, 9> direction{};
  REQUIRE_THROWS_AS(pot.evaluateCoordinates(coincident, direction),
                    std::domain_error);
}

TEST_CASE("collinear LEPS C API reports status and errno") {
  errno = 0;
  rgpot_builtin_model *model = rgpot_builtin_leps_collinear_new(nullptr);
  REQUIRE(model != nullptr);
  REQUIRE(errno == 0);
  REQUIRE(rgpot_builtin_model_dimensions(model) == 9);
  double energy = 0.0;
  double gradient[2] = {};
  REQUIRE(rgpot_builtin_leps_collinear_eval(model, 0.742, 4.0, &energy,
                                            gradient) == 0);
  REQUIRE(errno == 0);
  const rgpot::LepsPot direct(rgpot::LepsCollinearPreset::Historical);
  const auto expected = direct.evaluateCollinear(0.742, 4.0);
  REQUIRE(energy == expected.energy);
  REQUIRE(gradient[0] == expected.dEdrAB);
  REQUIRE(gradient[1] == expected.dEdrBC);

  std::array<double, 9> coordinates = collinearCarrier(0.742, 4.0);
  std::array<double, 9> forces{};
  double batchEnergy = 0.0;
  REQUIRE(rgpot_builtin_model_calculate(model, 1, coordinates.data(),
                                        &batchEnergy, forces.data()) == 0);
  REQUIRE(batchEnergy == energy);
  REQUIRE(-(forces[3] + forces[6]) == gradient[0]);
  REQUIRE(-forces[6] == gradient[1]);

  rgpot_leps_collinear_config config{};
  errno = 0;
  rgpot_leps_collinear_config_historical(&config);
  REQUIRE(errno == 0);
  REQUIRE(config.ab.d == 4.746);
  REQUIRE(config.bc.s == 0.30);
  REQUIRE(config.ac.d == 3.445);
  rgpot_builtin_model *fromConfig = rgpot_builtin_leps_collinear_new(&config);
  REQUIRE(fromConfig != nullptr);
  double again = 0.0;
  double againGradient[2] = {};
  REQUIRE(rgpot_builtin_leps_collinear_eval(fromConfig, 1.0, 1.5, &again,
                                            againGradient) == 0);
  const auto mid = direct.evaluateCollinear(1.0, 1.5);
  REQUIRE(again == mid.energy);
  REQUIRE(againGradient[0] == mid.dEdrAB);
  REQUIRE(againGradient[1] == mid.dEdrBC);

  config.ab.alpha = std::numeric_limits<double>::infinity();
  errno = 0;
  REQUIRE(rgpot_builtin_leps_collinear_new(&config) == nullptr);
  REQUIRE(errno == EINVAL);
  REQUIRE(std::string(rgpot_builtin_model_last_error()).find(
              "parameters must be finite") != std::string::npos);

  config.ab.alpha = 0.0;
  errno = 0;
  REQUIRE(rgpot_builtin_leps_collinear_new(&config) == nullptr);
  REQUIRE(errno == EINVAL);
  REQUIRE(std::string(rgpot_builtin_model_last_error()).find(
              "alpha must be positive") != std::string::npos);

  rgpot_leps_collinear_config_historical(&config);
  config.bc.s = -1.0;
  errno = 0;
  REQUIRE(rgpot_builtin_leps_collinear_new(&config) == nullptr);
  REQUIRE(errno == EINVAL);
  REQUIRE(std::string(rgpot_builtin_model_last_error()).find("1 + S > 0") !=
          std::string::npos);

  errno = 0;
  REQUIRE(rgpot_builtin_leps_collinear_eval(model, 0.0, 1.0, &energy,
                                            gradient) == 1);
  REQUIRE(errno == EINVAL);
  REQUIRE(std::string(rgpot_builtin_model_last_error()).find(
              "non-positive") != std::string::npos);

  errno = 0;
  REQUIRE(rgpot_builtin_leps_collinear_eval(nullptr, 1.0, 1.0, &energy,
                                            gradient) == 1);
  REQUIRE(errno == EINVAL);
  errno = 0;
  rgpot_leps_collinear_config_historical(nullptr);
  REQUIRE(errno == EINVAL);

  rgpot_builtin_model *muller = rgpot_builtin_muller_brown_new(nullptr);
  REQUIRE(muller != nullptr);
  errno = 0;
  REQUIRE(rgpot_builtin_leps_collinear_eval(muller, 1.0, 1.0, &energy,
                                            gradient) == 1);
  REQUIRE(errno == EINVAL);
  REQUIRE(std::string(rgpot_builtin_model_last_error()).find(
              "not a LEPS surface") != std::string::npos);

  rgpot_builtin_model *hh2 = rgpot_builtin_model_new(RGPOT_BUILTIN_LEPS_HH2);
  REQUIRE(hh2 != nullptr);
  REQUIRE(rgpot_builtin_leps_collinear_eval(hh2, 0.742, 4.0, &energy,
                                            gradient) == 0);
  const auto hh2Row =
      rgpot::LepsPot(rgpot::LepsSystem::HH2).evaluateCollinear(0.742, 4.0);
  REQUIRE(energy == hh2Row.energy);
  REQUIRE(gradient[0] == hh2Row.dEdrAB);
  REQUIRE(gradient[1] == hh2Row.dEdrBC);

  rgpot_builtin_model_free(hh2);
  rgpot_builtin_model_free(muller);
  rgpot_builtin_model_free(fromConfig);
  rgpot_builtin_model_free(model);
}

TEST_CASE("collinear LEPS C API leaves errno clear at a large separation") {
  errno = 0;
  rgpot_builtin_model *model = rgpot_builtin_leps_collinear_new(nullptr);
  REQUIRE(model != nullptr);
  double energy = 0.0;
  double gradient[2] = {};
  REQUIRE(rgpot_builtin_leps_collinear_eval(model, 200.0, 0.742, &energy,
                                            gradient) == 0);
  REQUIRE(errno == 0);
  const auto historical =
      rgpot::LepsPot(rgpot::LepsCollinearPreset::Historical)
          .evaluateCollinear(200.0, 0.742);
  REQUIRE(energy == historical.energy);
  REQUIRE(gradient[0] == historical.dEdrAB);
  REQUIRE(gradient[1] == historical.dEdrBC);

  rgpot_builtin_model *hh2 = rgpot_builtin_model_new(RGPOT_BUILTIN_LEPS_HH2);
  REQUIRE(hh2 != nullptr);
  errno = 0;
  REQUIRE(rgpot_builtin_leps_collinear_eval(hh2, 400.0, 0.742, &energy,
                                            gradient) == 0);
  REQUIRE(errno == 0);
  const auto hh2Row =
      rgpot::LepsPot(rgpot::LepsSystem::HH2).evaluateCollinear(400.0, 0.742);
  REQUIRE(energy == hh2Row.energy);
  REQUIRE(gradient[0] == hh2Row.dEdrAB);
  REQUIRE(gradient[1] == hh2Row.dEdrBC);

  rgpot_builtin_model_free(hh2);
  rgpot_builtin_model_free(model);
}

TEST_CASE("a negative collinear well depth uses the other isolated diatom") {
  auto params = rgpot::LepsCollinearParams::preset(
      rgpot::LepsCollinearPreset::Historical);
  const double denom = 1.0 + params.ab.s;
  const rgpot::LepsPot positive(params);
  const auto pos = positive.evaluateCollinear(0.742, 200.0);
  close(pos.energy, -params.ab.d / denom, std::abs(params.ab.d));

  params.ab.d = -4.746;
  const rgpot::LepsPot negative(params);
  const auto neg = negative.evaluateCollinear(0.742, 200.0);
  close(neg.energy, 1.5 * params.ab.d / denom, std::abs(params.ab.d));
  close(neg.energy, -6.78, 1.0);
}
