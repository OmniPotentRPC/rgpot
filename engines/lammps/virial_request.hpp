#pragma once
// MIT License
// Copyright 2023--present rgpot developers

// How pair_style rgpot asks for a virial. The style includes the LAMMPS
// headers, so this decision lives here and the unit test can call it
// without those headers.

namespace rgpot::pair_style {

/// compute_stress is the Cauchy-stress request: the global virial, not
/// the strain difference, and only when the potential advertises stress.
/// per_atom is the analytic per-atom split. It does not set
/// compute_stress, and it is filled even when the global virial is the
/// strain difference.
/// stage_stress is StageTally::stress on the domain path. Domain mode is
/// refused for the strain difference and when the potential does not
/// advertise stress, so that path does not set the tally otherwise.
struct VirialRequest {
  bool compute_stress = false;
  bool per_atom = false;
  bool stage_stress = false;
};

inline VirialRequest virial_request(bool global, bool atom,
                                    bool strain_difference,
                                    bool advertises_stress) noexcept {
  VirialRequest request;
  request.compute_stress = global && !strain_difference && advertises_stress;
  request.per_atom = atom;
  request.stage_stress =
      (global || atom) && !strain_difference && advertises_stress;
  return request;
}

} // namespace rgpot::pair_style
