#pragma once
// MIT License
// Copyright 2023--present rgpot developers

/**
 * @file BuiltinParams.hpp
 * @brief Reads the `BuiltinParams` message: a name, an optional library path
 * and the config arm of the named potential.
 */

#include <algorithm>
#include <cctype>
#include <cmath>
#include <optional>
#include <stdexcept>
#include <string>

#include <capnp/message.h>
#include <capnp/serialize.h>
#include <kj/io.h>

#include "rgpot/LennardJones/LJClusterPot.hpp"
#include "rgpot/LennardJones/LJPot.hpp"
#include "rgpot/Models/MullerBrownConfig.hpp"
#include "rgpot/XTBPot/XTBConfig.hpp"
#include "rgpot/rpc/LJConfigure.hpp"
#include "rgpot/rpc/MopacConfigure.hpp"
#include "rgpot/rpc/MorseConfigure.hpp"
#include "rgpot/rpc/PotentialConfigArm.hpp"
#include "rgpot/rpc/Potentials.capnp.h"
#include "rgpot/rpc/ZBLConfigure.hpp"

namespace rgpot::engine {

struct Builtin {
  std::string name;    ///< Lowercased.
  std::string library; ///< Optional explicit engine library path.
  std::optional<rgpot::XTBConfig> xtb; ///< Present for the XTB config arm.
  std::optional<rgpot::LJConfig> lj; ///< Present for the LJ config arm on "lj".
  std::optional<rgpot::LJClusterConfig>
      ljcluster; ///< Present for the LJ config arm on "ljcluster".
  /// Present for the Muller-Brown config arm. Empty lists keep the published
  /// defaults carried by MullerBrownConfig.
  std::optional<rgpot::MullerBrownConfig> mullerBrown;
  /// Both present for the LJ config arm, which LJPot and LJClusterPot share.
  std::optional<rgpot::LJConfig> lj;
  std::optional<rgpot::LJClusterConfig> ljcluster;
  std::optional<rgpot::MorseConfig> morse; ///< Present for the Morse config arm.
  std::optional<rgpot::ZBLConfig> zbl;     ///< Present for the ZBL config arm.
  std::optional<rgpot::MOPACPot::Config> mopac; ///< Present for the MOPAC config arm.
  ::PotentialConfig::Which arm = ::PotentialConfig::NONE;
  std::string armName; ///< Schema name of `arm`.

  /// Throws std::invalid_argument when the message has a config arm other
  /// than @p wanted. NONE takes no arm at all.
  void expectArm(::PotentialConfig::Which wanted, const std::string &potential) const {
    if (arm != ::PotentialConfig::NONE && arm != wanted) {
      throw std::invalid_argument("BuiltinParams.config arm " + armName +
                                  " does not match potential '" + potential + "'");
    }
  }
};

/// Reads only `name` (lowercased) and `library`, leaving the config arm to a
/// backend that interprets it with its own vocabulary.
inline Builtin read_builtin_identity(const void *config,
                                     std::size_t config_len) {
  const kj::ArrayPtr<const capnp::word> words(
      reinterpret_cast<const capnp::word *>(config),
      config_len / sizeof(capnp::word));
  capnp::FlatArrayMessageReader reader(words);
  const auto params = reader.getRoot<::BuiltinParams>();
  Builtin out;
  out.name = params.getName().cStr();
  std::transform(out.name.begin(), out.name.end(), out.name.begin(),
                 [](unsigned char c) { return std::tolower(c); });
  out.library = params.getLibrary().cStr();
  return out;
}

inline Builtin read_builtin(const void *config, std::size_t config_len) {
  const kj::ArrayPtr<const capnp::word> words(
      reinterpret_cast<const capnp::word *>(config),
      config_len / sizeof(capnp::word));
  capnp::FlatArrayMessageReader reader(words);
  const auto params = reader.getRoot<::BuiltinParams>();
  Builtin out = read_builtin_identity(config, config_len);
  const auto native = params.getConfig();
  out.arm = native.which();
  out.armName = rgpot::rpc::potentialConfigArm(native);
  if (native.which() == ::PotentialConfig::XTB) {
    const auto source = native.getXtb();
    rgpot::XTBConfig target;
    std::string method = source.getMethod().cStr();
    std::transform(method.begin(), method.end(), method.begin(),
                   [](unsigned char c) { return std::tolower(c); });
    if (method == "gfnff") {
      target.method = rgpot::GFNMethod::GFNFF;
    } else if (method == "gfn0") {
      target.method = rgpot::GFNMethod::GFN0xTB;
    } else if (method == "gfn1") {
      target.method = rgpot::GFNMethod::GFN1xTB;
    } else if (method == "gfn2") {
      target.method = rgpot::GFNMethod::GFN2xTB;
    } else {
      throw std::invalid_argument("BuiltinParams.config.xtb: unknown method '" +
                                  method + "'");
    }
    target.accuracy = source.getAccuracy();
    target.electronic_temperature = source.getElectronicTemperature();
    target.max_iterations = source.getMaxIterations();
    target.charge = source.getCharge();
    target.uhf = source.getUhf();
    out.xtb = target;
  } else if (native.which() == ::PotentialConfig::LJ) {
    const auto source = native.getLj();
    const double u0 = source.getU0();
    const double psi = source.getPsi();
    const double cutoff = source.getCutoff();
    const bool tail_correction = source.getTailCorrection();
    if (!std::isfinite(u0) || !std::isfinite(psi) || !std::isfinite(cutoff) ||
        !(u0 > 0.0) || !(psi > 0.0) || !(cutoff > 0.0)) {
      throw std::invalid_argument("BuiltinParams.config.lj: u0, psi and cutoff "
                                  "must be finite and positive");
    }
    if (out.name == "ljcluster") {
      if (tail_correction) {
        throw std::invalid_argument(
            "BuiltinParams.config.lj: ljcluster has free boundaries and does "
            "not support tail_correction");
      }
      rgpot::LJClusterConfig target;
      target.u0 = u0;
      target.psi = psi;
      target.cutoff = cutoff;
      out.ljcluster = target;
    } else if (out.name == "lj" || out.name.empty()) {
      rgpot::LJConfig target;
      target.u0 = u0;
      target.psi = psi;
      target.cutoff = cutoff;
      target.tail_correction = tail_correction;
      out.lj = target;
    } else {
      throw std::invalid_argument("BuiltinParams.config.lj: arm lj is only "
                                  "valid for 'lj' or 'ljcluster', not '" +
                                  out.name + "'");
    }
  } else if (native.which() == ::PotentialConfig::MULLER_BROWN) {
    const auto wire = native.getMullerBrown();
    out.mullerBrown = rgpot::mullerBrownConfigFromLists(
        wire.getAmplitude(), wire.getA(), wire.getB(), wire.getC(),
        wire.getX0(), wire.getY0());
  } else if (native.which() == ::PotentialConfig::LJ) {
    out.lj = rgpot::rpc::ljConfigFrom(native.getLj());
    out.ljcluster = rgpot::rpc::ljClusterConfigFrom(native.getLj());
  } else if (native.which() == ::PotentialConfig::MORSE) {
    out.morse = rgpot::rpc::morseConfigFrom(native.getMorse());
  } else if (native.which() == ::PotentialConfig::ZBL) {
    out.zbl = rgpot::rpc::zblConfigFrom(native.getZbl());
  } else if (native.which() == ::PotentialConfig::MOPAC) {
    out.mopac = rgpot::rpc::mopacConfigFrom(native.getMopac());
  } else if (native.which() != ::PotentialConfig::NONE &&
             native.which() != ::PotentialConfig::XTB) {
    throw std::invalid_argument("BuiltinParams.config arm " + out.armName +
                                " does not match a builtin potential");
  }
  return out;
}

} // namespace rgpot::engine
