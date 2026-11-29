// MIT License
// Copyright 2023--present rgpot developers
//
// The scalar.dat parser, the equilibration rule, the blocking estimate and
// the deck text of QMCPot, with no process. The statistics are checked
// against a synthetic AR(1) series whose variance and autocorrelation time
// are known in closed form, and against a series QMCPACK wrote
// (CppCore/tests/data/qmcpack/README.md names its source and the reference
// numbers, which were computed independently from the same rows).

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <fstream>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include <catch2/catch_all.hpp>

#include "rgpot/QMCPot/QMCFiles.hpp"
#include "rgpot/units.hpp"

using Catch::Matchers::ContainsSubstring;
using Catch::Matchers::MessageMatches;
using Catch::Matchers::WithinAbs;
using Catch::Matchers::WithinRel;
namespace qmc = rgpot::qmc;

namespace {

constexpr const char *kFixture =
    "CppCore/tests/data/qmcpack/heg_SJ_dmc.s001.scalar.dat";

std::string slurp(const std::string &path) {
  std::ifstream file(path, std::ios::binary);
  REQUIRE(file.good());
  std::ostringstream all;
  all << file.rdbuf();
  return all.str();
}

/// Standard normal deviates by Box-Muller over std::mt19937_64, whose output
/// the standard fixes, so the series is the same on every platform.
class Normal {
public:
  explicit Normal(std::uint64_t seed) : m_rng(seed) {}
  double operator()() {
    constexpr double two_pi = 6.283185307179586476925286766559;
    const double u = uniform();
    const double v = uniform();
    return std::sqrt(-2.0 * std::log(u)) * std::cos(two_pi * v);
  }

private:
  double uniform() {
    // In (0, 1): 53 random bits, offset by half a step.
    return (static_cast<double>(m_rng() >> 11) + 0.5) * 0x1.0p-53;
  }
  std::mt19937_64 m_rng;
};

qmc::ScalarSeries uniformWeights(std::vector<double> energy) {
  qmc::ScalarSeries series;
  series.weight.assign(energy.size(), 1.0);
  series.energy_sq.reserve(energy.size());
  for (const double e : energy) {
    series.energy_sq.push_back(e * e);
  }
  series.energy = std::move(energy);
  return series;
}

/// x[i] = offset + y[i], y[i] = phi * y[i - 1] + e[i] with unit normal e and
/// y[0] drawn from the stationary distribution.
std::vector<double> ar1(std::size_t n, double phi, double offset,
                        std::uint64_t seed) {
  Normal normal(seed);
  std::vector<double> x;
  x.reserve(n);
  double y = normal() / std::sqrt(1.0 - phi * phi);
  for (std::size_t i = 0; i < n; ++i) {
    y = phi * y + normal();
    x.push_back(offset + y);
  }
  return x;
}

} // namespace

TEST_CASE("the blocking estimate recovers the error of an AR(1) mean",
          "[qmc][blocking]") {
  // Stationary variance 1 / (1 - phi^2); the variance of the mean of n
  // values is that times (1 + phi) / (1 - phi) / n for n far above the
  // correlation time, so the effective sample count is
  // n (1 - phi) / (1 + phi).
  constexpr std::size_t n = 65536;
  constexpr double phi = 0.9;
  constexpr double offset = 3.0;
  const double variance = 1.0 / (1.0 - phi * phi);
  const double inflation = (1.0 + phi) / (1.0 - phi);
  const double true_error =
      std::sqrt(variance * inflation / static_cast<double>(n));
  const double true_samples = static_cast<double>(n) / inflation;

  const std::uint64_t seed = GENERATE(1U, 2U, 3U);
  const auto estimate =
      qmc::blockingEstimate(uniformWeights(ar1(n, phi, offset, seed)), 0);

  REQUIRE(estimate.blocks == n);
  REQUIRE(estimate.equilibration == 0);
  REQUIRE(estimate.plateau);
  REQUIRE_THAT(estimate.mean, WithinAbs(offset, 5.0 * true_error));
  // The naive error ignores the correlation and is low by sqrt(inflation).
  REQUIRE_THAT(estimate.naive_standard_error,
               WithinRel(std::sqrt(variance / static_cast<double>(n)), 0.05));
  REQUIRE_THAT(estimate.standard_error, WithinRel(true_error, 0.25));
  REQUIRE_THAT(static_cast<double>(estimate.effective_samples),
               WithinRel(true_samples, 0.5));
  REQUIRE(estimate.plateau_level > 3);
  REQUIRE_THAT(estimate.local_energy_variance, WithinRel(variance, 0.1));
  // Level k holds n / 2^k blocks, down to two.
  REQUIRE(estimate.levels.size() == 16);
  REQUIRE(estimate.levels.front().blocks == n);
  REQUIRE(estimate.levels.back().blocks == 2);
}

TEST_CASE("uncorrelated blocks keep the naive standard error",
          "[qmc][blocking]") {
  constexpr std::size_t n = 4096;
  Normal normal(11);
  std::vector<double> x;
  for (std::size_t i = 0; i < n; ++i) {
    x.push_back(-7.5 + 0.2 * normal());
  }
  const auto estimate = qmc::blockingEstimate(uniformWeights(x), 0);
  const double expected = 0.2 / std::sqrt(static_cast<double>(n));
  REQUIRE(estimate.plateau);
  REQUIRE_THAT(estimate.naive_standard_error, WithinRel(expected, 0.05));
  REQUIRE_THAT(estimate.standard_error, WithinRel(expected, 0.2));
  REQUIRE(estimate.effective_samples > n / 2);
  REQUIRE(estimate.effective_samples <= n);
}

TEST_CASE("block weights enter the mean and the standard error",
          "[qmc][blocking]") {
  // Sixteen copies of the pair (1, weight 1), (3, weight 3). The weighted
  // mean is 2.5 and the weighted scatter is 72 over a total weight of 64:
  // sqrt(72 / 64^2 * 32 / 31). Every merged pair is 2.5, so level 1 has no
  // scatter and level 0 is the plateau.
  qmc::ScalarSeries series;
  for (int i = 0; i < 16; ++i) {
    series.energy.insert(series.energy.end(), {1.0, 3.0});
    series.energy_sq.insert(series.energy_sq.end(), {1.0, 9.0});
    series.weight.insert(series.weight.end(), {1.0, 3.0});
  }
  const auto estimate = qmc::blockingEstimate(series, 0);
  REQUIRE_THAT(estimate.mean, WithinAbs(2.5, 1e-14));
  REQUIRE_THAT(estimate.standard_error,
               WithinRel(std::sqrt(72.0 / 4096.0 * 32.0 / 31.0), 1e-12));
  REQUIRE(estimate.plateau_level == 0);
  REQUIRE(estimate.effective_samples == 32);
  REQUIRE_THAT(estimate.levels[1].standard_error, WithinAbs(0.0, 1e-14));
  // <E^2> - <E>^2 = (1 + 27) / 4 - 6.25.
  REQUIRE_THAT(estimate.local_energy_variance, WithinAbs(0.75, 1e-13));

  // A common factor on the weights changes nothing.
  qmc::ScalarSeries scaled = series;
  for (double &w : scaled.weight) {
    w *= 5120.0;
  }
  const auto same = qmc::blockingEstimate(scaled, 0);
  REQUIRE_THAT(same.mean, WithinRel(estimate.mean, 1e-13));
  REQUIRE_THAT(same.standard_error, WithinRel(estimate.standard_error, 1e-12));
}

TEST_CASE("a series that is still drifting reports no plateau",
          "[qmc][blocking]") {
  // A ramp: every level of blocking raises the estimate by sqrt(2), so the
  // level chosen is one with too few blocks to be trusted.
  std::vector<double> ramp;
  for (int i = 0; i < 64; ++i) {
    ramp.push_back(static_cast<double>(i));
  }
  const auto estimate = qmc::blockingEstimate(uniformWeights(ramp), 0);
  REQUIRE_FALSE(estimate.plateau);
  REQUIRE(estimate.levels[estimate.plateau_level].blocks <
          qmc::kMinPlateauBlocks);
  REQUIRE(estimate.standard_error > 2.0 * estimate.naive_standard_error);
}

TEST_CASE("too few blocks and a constant series are refused",
          "[qmc][blocking]") {
  std::vector<double> few(qmc::kMinBlocks - 1, 0.0);
  few[0] = 1.0;
  REQUIRE_THROWS_MATCHES(
      qmc::blockingEstimate(uniformWeights(few), 0), std::runtime_error,
      MessageMatches(ContainsSubstring("leave fewer than")));
  std::vector<double> enough(qmc::kMinBlocks + 4, 0.0);
  enough[0] = 1.0;
  REQUIRE_THROWS_MATCHES(
      qmc::blockingEstimate(uniformWeights(enough), 5), std::runtime_error,
      MessageMatches(ContainsSubstring("5 discarded")));
  REQUIRE_THROWS_MATCHES(
      qmc::blockingEstimate(uniformWeights(enough), 100), std::runtime_error,
      MessageMatches(ContainsSubstring("leave fewer than")));
  const std::vector<double> flat(32, -1.25);
  REQUIRE_THROWS_MATCHES(
      qmc::blockingEstimate(uniformWeights(flat), 0), std::runtime_error,
      MessageMatches(ContainsSubstring("no standard error")));
}

TEST_CASE("the equilibration rule cuts a decaying transient",
          "[qmc][equilibration]") {
  std::vector<double> transient;
  std::vector<double> stationary;
  for (int i = 0; i < 200; ++i) {
    const double noise = 0.1 * std::sin(1.7 * i);
    transient.push_back(5.0 * std::exp(-i / 5.0) + noise);
    stationary.push_back(noise);
  }
  // The transient is below the noise after about twenty blocks.
  const std::size_t cut = qmc::equilibrationLength(transient);
  REQUIRE(cut >= 15);
  REQUIRE(cut <= 30);
  REQUIRE(qmc::equilibrationLength(stationary) <= 5);
  REQUIRE(qmc::equilibrationLength({}) == 0);
  REQUIRE(qmc::equilibrationLength({1.0}) == 0);

  // An explicit count wins over the rule; zero asks for the rule.
  const auto series = uniformWeights(transient);
  REQUIRE(qmc::estimateEnergy(series, 0).equilibration == cut);
  REQUIRE(qmc::estimateEnergy(series, 50).equilibration == 50);
  REQUIRE(qmc::estimateEnergy(series, 50).blocks == 150);
}

TEST_CASE("a QMCPACK DMC series gives the reference mean and error",
          "[qmc][fixture]") {
  const auto series = qmc::parseScalarDat(slurp(kFixture));
  REQUIRE(series.energy.size() == 32);
  REQUIRE(series.energy_sq.size() == 32);
  REQUIRE(series.weight.size() == 32);
  // First and last rows of the file.
  REQUIRE_THAT(series.energy.front(), WithinRel(-1.1052587586e+00, 1e-12));
  REQUIRE_THAT(series.energy_sq.front(), WithinRel(1.2445414937e+00, 1e-12));
  REQUIRE_THAT(series.weight.front(), WithinRel(8.0048e+04, 1e-12));

  REQUIRE(qmc::equilibrationLength(series.energy) == 1);
  const auto automatic = qmc::estimateEnergy(series, 0);
  REQUIRE(automatic.equilibration == 1);
  REQUIRE(automatic.blocks == 31);
  REQUIRE(automatic.plateau);
  REQUIRE(automatic.plateau_level == 0);
  REQUIRE(automatic.levels.size() == 4);
  REQUIRE_THAT(automatic.mean, WithinRel(-1.1103968078553303, 1e-12));
  REQUIRE_THAT(automatic.standard_error,
               WithinRel(2.3140567996479366e-4, 1e-9));
  REQUIRE(automatic.effective_samples == 31);
  REQUIRE_THAT(automatic.local_energy_variance,
               WithinRel(0.022944857655328388, 1e-6));

  // Every block kept: the estimate grows to the level with eight blocks,
  // too few to call a plateau.
  const auto all = qmc::blockingEstimate(series, 0);
  REQUIRE(all.blocks == 32);
  REQUIRE_THAT(all.mean, WithinRel(-1.110236123186675, 1e-12));
  REQUIRE_THAT(all.naive_standard_error,
               WithinRel(2.7573479477129416e-4, 1e-9));
  REQUIRE(all.plateau_level == 2);
  REQUIRE(all.levels[2].blocks == 8);
  REQUIRE_THAT(all.standard_error, WithinRel(3.590063115613686e-4, 1e-9));
  REQUIRE(all.effective_samples == 19);
  REQUIRE_FALSE(all.plateau);
}

TEST_CASE("the scalar.dat parser reads columns by name", "[qmc][parser]") {
  const std::string text =
      "#   index    BlockWeight   Kinetic   LocalEnergy_sq   LocalEnergy\n"
      "         0   2.0e+00   9.0   4.0e+00   -2.0e+00\n"
      "\n"
      "         1   3.0e+00   9.0   1.0e+00   -1.0e+00\n";
  const auto series = qmc::parseScalarDat(text);
  REQUIRE(series.energy == std::vector<double>{-2.0, -1.0});
  REQUIRE(series.energy_sq == std::vector<double>{4.0, 1.0});
  REQUIRE(series.weight == std::vector<double>{2.0, 3.0});

  const auto refused = [](const std::string &bad, const char *why) {
    REQUIRE_THROWS_MATCHES(qmc::parseScalarDat(bad), std::runtime_error,
                           MessageMatches(ContainsSubstring(why)));
  };
  refused("", "no header line");
  refused("0 1 2 3\n", "data before the header");
  refused("# index LocalEnergy LocalEnergy_sq BlockWeight\n", "no data rows");
  refused("# index LocalEnergy BlockWeight\n0 1 2\n", "no LocalEnergy_sq");
  refused("# index LocalEnergy_sq BlockWeight\n0 1 2\n", "no LocalEnergy ");
  refused("# index LocalEnergy LocalEnergy_sq\n0 1 2\n", "no BlockWeight");
  refused("# index LocalEnergy LocalEnergy_sq BlockWeight\n0 1 2\n",
          "has 3 fields");
  refused("# index LocalEnergy LocalEnergy_sq BlockWeight\n0 1 x 2\n",
          "not a finite number");
  refused("# index LocalEnergy LocalEnergy_sq BlockWeight\n0 nan 1 2\n",
          "not a finite number");
  refused("# index LocalEnergy LocalEnergy_sq BlockWeight\n0 1 1 0\n",
          "not positive");
}

TEST_CASE("the deck carries the geometry in bohr and the run values",
          "[qmc][deck]") {
  const std::string deck_template =
      "<simulation method=\"@RGPOT_METHOD@\" atoms=\"@RGPOT_NATOMS@\">\n"
      "<lattice>\n@RGPOT_LATTICE@\n</lattice>\n"
      "<ionid>@RGPOT_IONIDS@</ionid>\n"
      "<position>\n@RGPOT_POSITIONS@\n</position>\n"
      "<orbitals href=\"@RGPOT_ORBITAL_FILE@\" key=\"@RGPOT_ORBITAL_KEY@\"/>\n"
      "<qmc walkers=\"@RGPOT_WALKERS@\" timestep=\"@RGPOT_TIMESTEP@\" "
      "blocks=\"@RGPOT_BLOCKS@\" target=\"@RGPOT_TARGET_UNCERTAINTY@\"/>\n"
      "</simulation>\n";
  const double bohr = rgpot::units::BOHR_TO_ANGSTROM;
  const double pos[6] = {0.0, 0.0, 0.0, 1.0 * bohr, 2.0 * bohr, -0.5 * bohr};
  const int numbers[2] = {8, 1};
  const double box[9] = {10.0 * bohr, 0, 0, 0, 12.0 * bohr, 0, 0, 0, 14.0 * bohr};
  qmc::DeckValues values;
  values.method = "dmc";
  values.walkers = 512;
  values.time_step = 0.005;
  values.target_uncertainty = 0.0002;
  values.blocks = 400;
  values.orbital_key = 7;
  values.orbital_file_template = "/orbitals/image-@RGPOT_ORBITAL_KEY@.h5";

  const std::string deck =
      qmc::renderDeck(deck_template, values, 2, pos, numbers, box);
  REQUIRE(deck.find("@RGPOT_") == std::string::npos);
  REQUIRE_THAT(deck, ContainsSubstring("method=\"dmc\" atoms=\"2\""));
  REQUIRE_THAT(deck, ContainsSubstring("<ionid>O H</ionid>"));
  REQUIRE_THAT(deck, ContainsSubstring("href=\"/orbitals/image-7.h5\" key=\"7\""));
  REQUIRE_THAT(deck, ContainsSubstring("walkers=\"512\""));
  REQUIRE_THAT(deck, ContainsSubstring("blocks=\"400\""));

  const auto numbersBetween = [&](const char *open, const char *close) {
    const auto from = deck.find(open) + std::string(open).size();
    std::istringstream in(deck.substr(from, deck.find(close) - from));
    std::vector<double> out;
    double v = 0.0;
    while (in >> v) {
      out.push_back(v);
    }
    return out;
  };
  const auto written = numbersBetween("<position>", "</position>");
  REQUIRE(written.size() == 6);
  const double expected[6] = {0.0, 0.0, 0.0, 1.0, 2.0, -0.5};
  for (std::size_t k = 0; k < 6; ++k) {
    REQUIRE_THAT(written[k], WithinAbs(expected[k], 1e-14));
  }
  const auto lattice = numbersBetween("<lattice>", "</lattice>");
  REQUIRE(lattice.size() == 9);
  REQUIRE_THAT(lattice[0], WithinAbs(10.0, 1e-13));
  REQUIRE_THAT(lattice[4], WithinAbs(12.0, 1e-13));
  REQUIRE_THAT(lattice[8], WithinAbs(14.0, 1e-13));
  const auto run = numbersBetween("timestep=\"", "\" blocks");
  REQUIRE(run.size() == 1);
  REQUIRE(run[0] == 0.005);

  const auto refused = [&](const std::string &text, const qmc::DeckValues &v,
                           const char *why) {
    REQUIRE_THROWS_MATCHES(qmc::renderDeck(text, v, 2, pos, numbers, box),
                           std::invalid_argument,
                           MessageMatches(ContainsSubstring(why)));
  };
  refused("<position/>", values, "no @RGPOT_POSITIONS@");
  refused("@RGPOT_POSITIONS@ @RGPOT_WALKER@", values,
          "unknown token @RGPOT_WALKER@");
  qmc::DeckValues bare;
  refused("@RGPOT_POSITIONS@ @RGPOT_WALKERS@", bare, "walkers is not set");
  refused("@RGPOT_POSITIONS@ @RGPOT_TIMESTEP@", bare, "timeStep is not set");
  refused("@RGPOT_POSITIONS@ @RGPOT_BLOCKS@", bare, "maxBlocks is not set");
  refused("@RGPOT_POSITIONS@ @RGPOT_TARGET_UNCERTAINTY@", bare,
          "targetEnergyUncertainty is not set");
  refused("@RGPOT_POSITIONS@ @RGPOT_ORBITAL_KEY@", bare, "orbital key");
  refused("@RGPOT_POSITIONS@ @RGPOT_ORBITAL_FILE@", bare,
          "orbitalFileTemplate is not set");
  qmc::DeckValues keyless = values;
  keyless.orbital_key.reset();
  refused("@RGPOT_POSITIONS@ @RGPOT_ORBITAL_FILE@", keyless,
          "carries no orbital key");
  const int unknown[2] = {8, 0};
  REQUIRE_THROWS_MATCHES(
      qmc::renderDeck("@RGPOT_POSITIONS@", values, 2, pos, unknown, box),
      std::invalid_argument,
      MessageMatches(ContainsSubstring("atomic number 0")));
  REQUIRE_THROWS_MATCHES(
      qmc::renderDeck("@RGPOT_POSITIONS@ @RGPOT_LATTICE@", values, 2, pos,
                      numbers, nullptr),
      std::invalid_argument, MessageMatches(ContainsSubstring("the box")));

  REQUIRE(qmc::renderArgument("--in=@RGPOT_INPUT@", "deck.xml", "/run") ==
          "--in=deck.xml");
  REQUIRE(qmc::renderArgument("@RGPOT_WORKDIR@/log", "deck.xml", "/run") ==
          "/run/log");
  REQUIRE(qmc::renderArgument("-np", "deck.xml", "/run") == "-np");
}
