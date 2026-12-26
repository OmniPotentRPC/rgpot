// MIT License
// Copyright 2023--present rgpot developers

#include <algorithm>
#include <array>
#include <cstdint>
#include <mutex>
#include <new>
#include <stdexcept>
#include <string>

#include "rgpot/Tersoff/TersoffSiC.hpp"
#include "rgpot/elements.hpp"
#include "rgpot/fortran/FortranPots.hpp"
#include "rgpot/nlist/ClosedInput.hpp"
#include "rgpot/nlist/Coincident.hpp"
#include "rgpot/stress.hpp"

namespace rgpot {
namespace fortranpots {

namespace {

extern "C" {
void *rgpot_fortran_workspace_new();
void rgpot_fortran_workspace_free(void *workspace);
int rgpot_fortran_workspace_error(void *workspace, char *buffer,
                                  int buffer_len);

/// Kernels needing only geometry.
int rgpot_sw_force_ws(void *ws, int32_t natoms, const double *positions,
                      const double *cell, double *forces, double *energy,
                      double *strain);
int rgpot_edip_force_ws(void *ws, int32_t natoms, const double *positions,
                        const double *cell, double *forces, double *energy);
int rgpot_lenosky_force_ws(void *ws, int32_t natoms, const double *positions,
                           const double *cell, double *forces, double *energy,
                           double *strain);
int rgpot_tersoff_force_ws(void *ws, int32_t natoms, const double *positions,
                           const double *cell, double *forces, double *energy,
                           double *strain);
int rgpot_eam_al_force_ws(void *ws, int32_t natoms, const double *positions,
                          const double *cell, double *forces, double *energy);
int rgpot_eam_al_force_strain_ws(void *ws, int32_t natoms,
                                 const double *positions, const double *cell,
                                 double *forces, double *energy,
                                 double *strain);

/// Kernels dispatching on atomic number.
int rgpot_fehe_force_ws(void *ws, int32_t natoms, const double *positions,
                        const int32_t *atomic_numbers, const double *cell,
                        double *forces, double *energy);
int rgpot_fehe_force_strain_ws(void *ws, int32_t natoms,
                               const double *positions,
                               const int32_t *atomic_numbers,
                               const double *cell, double *forces,
                               double *energy, double *strain);
int rgpot_cuh2_force_ws(void *ws, int32_t natoms, const double *positions,
                        const int32_t *atomic_numbers, const double *cell,
                        double *forces, double *energy);
int rgpot_cuh2_force_strain_ws(void *ws, int32_t natoms,
                               const double *positions,
                               const int32_t *atomic_numbers,
                               const double *cell, double *forces,
                               double *energy, double *strain);
int rgpot_cuh2_hvp_ws(void *ws, int32_t natoms, const double *positions,
                      const int32_t *atomic_numbers, const double *cell,
                      const double *direction, double *product);
int rgpot_water_h_force_ws(void *ws, int32_t natoms, const double *positions,
                           const int32_t *atomic_numbers, const double *cell,
                           double *forces, double *energy);

// F2: the saved parameter block in each *_capi module is written once
// under std::call_once and read-only afterwards. Python binds only the
// _ws entries (one workspace per potential instance).
void rgpot_sw_ensure_params();
void rgpot_edip_ensure_params();
void rgpot_lenosky_ensure_params();
void rgpot_tersoff_ensure_params();
void rgpot_eam_al_ensure_params();
void rgpot_fehe_ensure_params();
void rgpot_cuh2_ensure_params();
void rgpot_water_h_ensure_params();
}

/// F2: one initialisation for every kernel's saved parameter block.
void ensure_fortran_params() {
  static std::once_flag once;
  std::call_once(once, [] {
    rgpot_sw_ensure_params();
    rgpot_edip_ensure_params();
    rgpot_lenosky_ensure_params();
    rgpot_tersoff_ensure_params();
    rgpot_eam_al_ensure_params();
    rgpot_fehe_ensure_params();
    rgpot_cuh2_ensure_params();
    rgpot_water_h_ensure_params();
  });
}

/// Throw carrying the kernel's own message.
[[noreturn]] void raise(const char *pot, int status, void *ws) {
  std::array<char, 512> buffer{};
  const int written = rgpot_fortran_workspace_error(
      ws, buffer.data(), static_cast<int>(buffer.size()));

  std::string message = std::string(pot) + " potential failed (status " +
                        std::to_string(status) + ")";
  if (written > 0) {
    message += ": ";
    message.append(buffer.data(), static_cast<std::size_t>(written));
  }
  throw std::runtime_error(message);
}

/// True when the Fortran silicon gather is the right kernel. A null
/// species pointer is the historical silicon call.
bool siliconOnly(const ForceInput &in) {
  if (in.atmnrs == nullptr) {
    return true;
  }
  for (size_t i = 0; i < in.nAtoms; ++i) {
    if (in.atmnrs[i] != 14) {
      return false;
    }
  }
  return true;
}

void requireSilicon(const char *pot, const ForceInput &in) {
  elements::require(pot, in.atmnrs, 0, in.nAtoms, 14,
                    "its parameters are for silicon only");
}

void requireAluminium(const char *pot, const ForceInput &in) {
  elements::require(pot, in.atmnrs, 0, in.nAtoms, 13,
                    "its parameters are for aluminium only");
}

/// The neighbour layer behind these kernels leaves out a pair at zero
/// separation.
void requireSeparate(const char *pot, const ForceInput &in) {
  const std::string what =
      std::string(pot) + ": the force is undefined for coincident atoms";
  nlist::requireSeparateAtoms(in.pos, in.nAtoms, in.box, what.c_str());
}

} // namespace

FortranWorkspace::FortranWorkspace() : m_handle(rgpot_fortran_workspace_new()) {
  if (m_handle == nullptr) {
    throw std::bad_alloc();
  }
}

FortranWorkspace::~FortranWorkspace() {
  rgpot_fortran_workspace_free(m_handle);
}

FortranWorkspace::FortranWorkspace(const FortranWorkspace &)
    : FortranWorkspace() {}

FortranWorkspace &FortranWorkspace::operator=(const FortranWorkspace &) {
  return *this; // keep this instance's own table
}

#define RGPOT_FORTRAN_POT_IMPL(ClassName, Entry, Label)                        \
  void ClassName::forceImpl(const ForceInput &given, ForceOut *out) const {    \
    ensure_fortran_params();                                                   \
    const nlist::ClosedInput closed(given, kRange);                            \
    const ForceInput &in = closed.get();                                       \
    /* No strain pointer, so a request is not answered. */                     \
    out->has_stress = 0;                                                       \
    std::fill(out->stress, out->stress + 9, 0.0);                              \
    requireSilicon(Label, in);                                                 \
    requireSeparate(Label, in);                                                \
    const int status = Entry(m_ws.get(), static_cast<int32_t>(in.nAtoms),      \
                             in.pos, in.box, out->F, &out->energy);            \
    if (status != 0) {                                                         \
      raise(Label, status, m_ws.get());                                        \
    }                                                                          \
    out->variance = 0.0;                                                       \
  }

RGPOT_FORTRAN_POT_IMPL(EDIPPot, rgpot_edip_force_ws, "EDIP")

#undef RGPOT_FORTRAN_POT_IMPL

void EAMAlPot::forceImpl(const ForceInput &given, ForceOut *out) const {
  const nlist::ClosedInput closed(given, kRange);
  const ForceInput &in = closed.get();
  ensure_fortran_params();
  StressAccumulator stress(in, out);
  requireAluminium("EAM-Al", in);
  requireSeparate("EAM-Al", in);
  const int status = rgpot_eam_al_force_strain_ws(
      m_ws.get(), static_cast<int32_t>(in.nAtoms), in.pos, in.box, out->F,
      &out->energy, stress.data());
  if (status != 0) {
    raise("EAM-Al", status, m_ws.get());
  }
  out->variance = 0.0;
  stress.publish(in.box);
}

void LenoskyPot::forceImpl(const ForceInput &given, ForceOut *out) const {
  const nlist::ClosedInput closed(given, kRange);
  const ForceInput &in = closed.get();
  ensure_fortran_params();
  StressAccumulator stress(in, out);
  requireSilicon("Lenosky", in);
  requireSeparate("Lenosky", in);
  const int status = rgpot_lenosky_force_ws(
      m_ws.get(), static_cast<int32_t>(in.nAtoms), in.pos, in.box, out->F,
      &out->energy, stress.data());
  if (status != 0) {
    raise("Lenosky", status, m_ws.get());
  }
  out->variance = 0.0;
  stress.publish(in.box);
}

void LenoskyPot::forceBatchImpl(const ForceBatch &batch) const {
  ensure_fortran_params();
  for (size_t i = 0; i < batch.nSystems; ++i) {
    const nlist::ClosedInput closed(batch.in[i], kRange);
    const ForceInput &in = closed.get();
    ForceOut &out = batch.out[i];
    StressAccumulator stress(in, &out);
    requireSilicon("Lenosky", in);
    requireSeparate("Lenosky", in);
    const int status = rgpot_lenosky_force_ws(
        m_ws.get(), static_cast<int32_t>(in.nAtoms), in.pos, in.box, out.F,
        &out.energy, stress.data());
    if (status != 0) {
      raise("Lenosky", status, m_ws.get());
    }
    out.variance = 0.0;
    stress.publish(in.box);
  }
}

void SWPot::forceImpl(const ForceInput &given, ForceOut *out) const {
  const nlist::ClosedInput closed(given, kRange);
  const ForceInput &in = closed.get();
  ensure_fortran_params();
  StressAccumulator stress(in, out);
  requireSilicon("SW", in);
  requireSeparate("SW", in);
  const int status =
      rgpot_sw_force_ws(m_ws.get(), static_cast<int32_t>(in.nAtoms), in.pos,
                        in.box, out->F, &out->energy, stress.data());
  if (status != 0) {
    raise("SW", status, m_ws.get());
  }
  out->variance = 0.0;
  stress.publish(in.box);
}

void SWPot::forceBatchImpl(const ForceBatch &batch) const {
  ensure_fortran_params();
  for (size_t i = 0; i < batch.nSystems; ++i) {
    const nlist::ClosedInput closed(batch.in[i], kRange);
    const ForceInput &in = closed.get();
    ForceOut &out = batch.out[i];
    StressAccumulator stress(in, &out);
    requireSilicon("SW", in);
    requireSeparate("SW", in);
    const int status =
        rgpot_sw_force_ws(m_ws.get(), static_cast<int32_t>(in.nAtoms), in.pos,
                          in.box, out.F, &out.energy, stress.data());
    if (status != 0) {
      raise("SW", status, m_ws.get());
    }
    out.variance = 0.0;
    stress.publish(in.box);
  }
}

void TersoffPot::forceImpl(const ForceInput &given, ForceOut *out) const {
  out->has_stress = 0;
  std::fill(out->stress, out->stress + 9, 0.0);
  if (given.nAtoms == 0) {
    out->energy = 0.0;
    out->variance = 0.0;
    return;
  }
  // The C++ kernel searches with its internal skin unless setHeldSkin
  // was given one. On periodic cells of 512 and 4096 atoms a rebuild is
  // slower than the warm Fortran gather, so all-silicon stays
  // there. Any other Z needs the 1989 silicon-carbon parameters, which the
  // gather does not have. A null species pointer is the historical
  // all-silicon call, including when the caller asks for stress.
  if (siliconOnly(given)) {
    ensure_fortran_params();
    const nlist::ClosedInput closed(given, kRange);
    const ForceInput &in = closed.get();
    StressAccumulator stress(in, out);
    requireSeparate("Tersoff", in);
    const int status = rgpot_tersoff_force_ws(
        m_ws.get(), static_cast<int32_t>(in.nAtoms), in.pos, in.box, out->F,
        &out->energy, stress.data());
    if (status != 0) {
      raise("Tersoff", status, m_ws.get());
    }
    out->variance = 0.0;
    stress.publish(in.box);
  } else {
    m_sic.forceImpl(given, out);
  }
}

#define RGPOT_FORTRAN_SPECIES_POT_IMPL(ClassName, Entry, Label)                \
  void ClassName::forceImpl(const ForceInput &given, ForceOut *out) const {    \
    ensure_fortran_params();                                                   \
    const nlist::ClosedInput closed(given, kRange);                            \
    const ForceInput &in = closed.get();                                       \
    /* No strain pointer, so a request is not answered. */                     \
    out->has_stress = 0;                                                       \
    std::fill(out->stress, out->stress + 9, 0.0);                              \
    requireSeparate(Label, in);                                                \
    const int status = Entry(m_ws.get(), static_cast<int32_t>(in.nAtoms),      \
                             in.pos, in.atmnrs, in.box, out->F, &out->energy); \
    if (status != 0) {                                                         \
      raise(Label, status, m_ws.get());                                        \
    }                                                                          \
    out->variance = 0.0;                                                       \
  }

RGPOT_FORTRAN_SPECIES_POT_IMPL(WaterHPot, rgpot_water_h_force_ws, "Water-H")

#undef RGPOT_FORTRAN_SPECIES_POT_IMPL

void FeHePot::forceImpl(const ForceInput &given, ForceOut *out) const {
  const nlist::ClosedInput closed(given, kRange);
  const ForceInput &in = closed.get();
  ensure_fortran_params();
  StressAccumulator stress(in, out);
  requireSeparate("FeHe", in);
  const int status = rgpot_fehe_force_strain_ws(
      m_ws.get(), static_cast<int32_t>(in.nAtoms), in.pos, in.atmnrs, in.box,
      out->F, &out->energy, stress.data());
  if (status != 0) {
    raise("FeHe", status, m_ws.get());
  }
  out->variance = 0.0;
  stress.publish(in.box);
}

void CuH2Pot::forceImpl(const ForceInput &given, ForceOut *out) const {
  const nlist::ClosedInput closed(given, kRange);
  const ForceInput &in = closed.get();
  ensure_fortran_params();
  StressAccumulator stress(in, out);
  requireSeparate("CuH2", in);
  const int status = rgpot_cuh2_force_strain_ws(
      m_ws.get(), static_cast<int32_t>(in.nAtoms), in.pos, in.atmnrs, in.box,
      out->F, &out->energy, stress.data());
  if (status != 0) {
    raise("CuH2", status, m_ws.get());
  }
  out->variance = 0.0;
  stress.publish(in.box);
}

void CuH2Pot::hessianVectorImpl(const ForceInput &given, const double *v,
                                double *hv) const {
  const nlist::ClosedInput closed(given, kRange);
  const ForceInput &in = closed.get();
  ensure_fortran_params();
  requireSeparate("CuH2", in);
  const int status =
      rgpot_cuh2_hvp_ws(m_ws.get(), static_cast<int32_t>(in.nAtoms), in.pos,
                        in.atmnrs, in.box, v, hv);
  if (status != 0) {
    raise("CuH2", status, m_ws.get());
  }
}

} // namespace fortranpots
} // namespace rgpot
