// MIT License
// Copyright 2023--present rgpot developers

#include "rgpot/D2Pot/D2CpmdPot.hpp"
#include "rgpot/D2Pot/D2Pot.hpp"
#include "rgpot/EAM/EAMPot.hpp"
#include "rgpot/EMT/EMTPot.hpp"
#include "rgpot/LennardJones/LJPot.hpp"
#include "rgpot/MEAM/MEAMPot.hpp"
#include "rgpot/Morse/MorsePot.hpp"
#include "rgpot/StillingerWeber/SWSi.hpp"
#include "rgpot/SumPot/SumPot.hpp"
#include "rgpot/SuttonChen/SuttonChenPot.hpp"
#include "rgpot/Tersoff/TersoffSiC.hpp"
#include "rgpot/ZBL/ZBLPot.hpp"

#include "StressOnRequest.hpp"

#include <memory>

namespace {

const char *kMeamLib = "CppCore/tests/data/meam/library.meam";
const char *kMeamPar = "CppCore/tests/data/meam/Ni.meam";

} // namespace

TEST_CASE("Lennard-Jones stress is the always-on tensor only on request",
          "[stress][lj]") {
  rgpot::LJConfig cfg;
  cfg.cutoff = 4.0;
  rgpot::LJPot pot(cfg);
  const std::array<double, 9> published = {0.012287185234572657, 0, 0, 0, 0,
                                           0,                    0, 0, 0};
  requireStressOnRequest(pot, cubePair(1.2, 6.0, 1, 1), published, 1);
}

TEST_CASE("Morse stress is the always-on tensor only on request",
          "[stress][morse]") {
  rgpot::MorseConfig cfg;
  cfg.cutoff = 6.0;
  rgpot::MorsePot pot(cfg);
  const std::array<double, 9> published = {-0.0018164736948585928, 0, 0, 0, 0,
                                           0,                       0, 0, 0};
  requireStressOnRequest(pot, cubePair(2.7, 12.0, 78, 78), published, 1);
}

TEST_CASE("ZBL stress is the always-on tensor only on request",
          "[stress][zbl]") {
  rgpot::ZBLPot pot;
  StressSys s;
  s.pos = {9.40, 9.35, 9.30, 10.60, 10.65, 10.70};
  s.z = {14, 79};
  s.box = {20, 0, 0, 0, 20, 0, 0, 0, 20};
  const std::array<double, 9> published = {
      -0.00035688881967837246, -0.00038662955465157059, -0.00041637028962476764,
      -0.00038662955465157059, -0.0004188486842058686,  -0.00045106781376016546,
      -0.00041637028962476764, -0.00045106781376016546, -0.00048576533789556204};
  requireStressOnRequest(pot, s, published, 1);
}

TEST_CASE("Stillinger-Weber stress is the always-on tensor only on request",
          "[stress][sw]") {
  rgpot::StillingerWeberSi pot;
  const std::array<double, 9> published = {
      1.75521128098508e-05,     -1.7861774776184424e-17, -1.7861267163894704e-17,
      -1.7861774776184424e-17,  1.7552112809850803e-05,  -1.7861151070126335e-17,
      -1.7861267163894704e-17,  -1.7861151070126335e-17, 1.75521128098508e-05};
  requireStressOnRequest(pot, diamondCell(5.431, 14), published, 1);
}

TEST_CASE("Tersoff silicon-carbon stress is the always-on tensor only on request",
          "[stress][tersoff]") {
  rgpot::TersoffSiC pot;
  const std::array<double, 9> published = {
      -0.00033918599737597091, -7.4590580300405014e-17, -7.3637622828506686e-17,
      -7.4590580300405014e-17, -0.00033918599737597021, -7.3810887823397298e-17,
      -7.3637622828506686e-17, -7.3810887823397298e-17, -0.0003391859973759688};
  requireStressOnRequest(pot, diamondCell(5.431, 14), published, 1);
}

TEST_CASE("Sutton-Chen 10-8 stress is the always-on tensor only on request",
          "[stress][suttonchen]") {
  rgpot::SuttonChenConfig cfg;
  cfg.periodic = true;
  cfg.cutoff = 3.0;
  cfg.stress = false;
  rgpot::SuttonChenPot pot(cfg);
  const std::array<double, 9> published = {0.43359776402648637, 0, 0, 0, 0,
                                           0,                   0, 0, 0};
  requireStressOnRequest(pot, cubePair(1.5, 5.0, 78, 78), published, 1);
}

TEST_CASE("Sutton-Chen 9-6 stress is the always-on tensor only on request",
          "[stress][suttonchen]") {
  rgpot::SuttonChenConfig cfg;
  cfg.n = 9;
  cfg.m = 6;
  cfg.c = 39.432;
  cfg.periodic = true;
  cfg.cutoff = 3.0;
  cfg.stress = false;
  rgpot::SuttonChenPot pot(cfg);
  const std::array<double, 9> published = {0.55893778143575679, 0, 0, 0, 0,
                                           0,                   0, 0, 0};
  requireStressOnRequest(pot, cubePair(1.5, 5.0, 78, 78), published, 1);
}

TEST_CASE("A summed Lennard-Jones term keeps the on-request stress",
          "[stress][sum]") {
  rgpot::LJConfig cfg;
  cfg.cutoff = 4.0;
  rgpot::SumPot pot;
  pot.add(std::make_unique<rgpot::LJPot>(cfg));
  const std::array<double, 9> published = {0.012287185234572657, 0, 0, 0, 0,
                                           0,                    0, 0, 0};
  requireStressOnRequest(pot, cubePair(1.2, 6.0, 1, 1), published, 1);
}

TEST_CASE("DFT-D2 stress is the always-on tensor only on request",
          "[stress][d2]") {
  rgpot::D2Config cfg;
  cfg.cutoff = 8.0;
  rgpot::D2Pot pot(cfg);
  const std::array<double, 9> published = {3.780710845950971e-05, 0, 0, 0, 0,
                                           0,                     0, 0, 0};
  requireStressOnRequest(pot, cubePair(3.5, 12.0, 6, 6), published, 1);
}

TEST_CASE("CPMD DFT-D2 stress is the always-on tensor only on request",
          "[stress][d2]") {
  rgpot::D2CpmdPot pot;
  const std::array<double, 9> published = {3.7795166463589352e-05, 0, 0, 0, 0,
                                           0,                      0, 0, 0};
  requireStressOnRequest(pot, cubePair(3.5, 12.0, 6, 6), published, 1);
}

TEST_CASE("MEAM stress is the always-on tensor only on request",
          "[stress][meam]") {
  rgpot::MEAMConfig cfg;
  cfg.library = kMeamLib;
  cfg.parameters = kMeamPar;
  cfg.elements = {"Ni"};
  cfg.stress = false;
  rgpot::MEAMPot pot(cfg);
  const std::array<double, 9> published = {-0.26126571534041143, 0, 0, 0, 0,
                                           0,                    0, 0, 0};
  requireStressOnRequest(pot, cubePair(2.5, 12.0, 28, 28), published, 1);
}

TEST_CASE("EMT stress is computed only on request", "[stress][emt]") {
  rgpot::EMTPot pot;
  const std::array<double, 9> published = {
      0x1.05d6014a7d858p-11, 0, 0, 0, 0x1.05d6014a7d858p-11, 0, 0, 0,
      0x1.05d6014a7d858p-11};
  requireStressOnRequest(pot, copperCluster(), published, 1, true);
}

TEST_CASE("Cell-list EAM stress is computed only on request", "[stress][eam]") {
  rgpot::EAMPot pot;
  const std::array<double, 9> published = {0x1.27dbb00f91cb3p-15, 0, 0, 0, 0,
                                           0,                    0, 0, 0};
  requireStressOnRequest(pot, cubePair(2.5, 20.0, 13, 13), published, 1, true);
}
