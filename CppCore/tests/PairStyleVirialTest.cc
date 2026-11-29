// MIT License
// Copyright 2023--present rgpot developers

#include <catch2/catch_test_macros.hpp>

#include "../../engines/lammps/virial_request.hpp"

TEST_CASE("pair_style rgpot splits the Cauchy request from the per-atom virial",
          "[lammps][stress]") {
  using rgpot::pair_style::virial_request;

  const auto global = virial_request(true, false, false, true);
  CHECK(global.compute_stress);
  CHECK_FALSE(global.per_atom);
  CHECK(global.stage_stress);

  const auto atom_only = virial_request(false, true, false, true);
  CHECK_FALSE(atom_only.compute_stress);
  CHECK(atom_only.per_atom);
  CHECK(atom_only.stage_stress);

  const auto both = virial_request(true, true, false, true);
  CHECK(both.compute_stress);
  CHECK(both.per_atom);
  CHECK(both.stage_stress);

  const auto strain = virial_request(true, true, true, true);
  CHECK_FALSE(strain.compute_stress);
  CHECK(strain.per_atom);
  CHECK_FALSE(strain.stage_stress);

  const auto silent = virial_request(true, true, false, false);
  CHECK_FALSE(silent.compute_stress);
  CHECK(silent.per_atom);
  CHECK_FALSE(silent.stage_stress);

  const auto force_only = virial_request(false, false, false, true);
  CHECK_FALSE(force_only.compute_stress);
  CHECK_FALSE(force_only.per_atom);
  CHECK_FALSE(force_only.stage_stress);
}
