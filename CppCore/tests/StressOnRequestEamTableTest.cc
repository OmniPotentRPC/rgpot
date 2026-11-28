// MIT License
// Copyright 2023--present rgpot developers

#include "rgpot/EAMTable/EAMTablePot.hpp"

#include "StressOnRequest.hpp"

TEST_CASE("Tabulated EAM stress is the always-on tensor only on request",
          "[stress][eamtable]") {
  rgpot::EAMTableConfig cfg;
  cfg.path = "CppCore/tests/data/eam_table/Cu_u3.eam";
  cfg.format = rgpot::EAMTableFormat::Funcfl;
  cfg.periodic = true;
  cfg.stress = false;
  rgpot::EAMTablePot pot(cfg);
  const std::array<double, 9> published = {0.0046272131642813462, 0, 0, 0, 0,
                                           0,                     0, 0, 0};
  requireStressOnRequest(pot, cubePair(2.55, 10.0, 29, 29), published, 1);
}
