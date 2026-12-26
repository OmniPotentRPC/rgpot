#pragma once
// MIT License
// Copyright 2023--present rgpot developers

/**
 * @brief One construction entry point: the potential a PotentialConfig
 * names.
 *
 * makePotential dispatches on the union arm of a PotentialConfig and returns
 * the potential that arm configures. The orca arm passes the whole message
 * to liborcac, which lowers common itself. Every other arm reads its own
 * parameters and not the shared fields (common, commonPatch, neighborList,
 * rpcEndpoint, logPotentialCalls, emtRasmussenParameters), matching the
 * setPotentialConfig methods and the rpc/ *Configure helpers.
 *
 * In-process arms: lj, morse, zbl, d2, d2cpmd, mullerBrown, composite (its
 * PotentialSpec terms as rgpot::rpc::potentialFromSpec builds them), cpmd and
 * nwchem (their frontends, which dlopen the split cpmdc and nwchemc engines),
 * mopac (MOPACPot), orca (ORCACPot over the released liborcac session
 * interface; the whole PotentialConfig is the message, and keepFiles is
 * passed through; library from ORCAC_LIBRARY, RGPOT_ORCAC_ENGINE,
 * liborcac.so.1 or liborcac.1.dylib, liborcac.so),
 * qmcpack (QMCPot over libqmcpackc on a POSIX host: the engine runs
 * QMCPACK and the reply is an energy with a standard error and no
 * forces; library from QMCPACKC_LIBRARY, RGPOT_QMCPACKC_ENGINE), lammps (the
 * lammpc profile of LammpsPot), gpr (GPRPot over libgpridge, from the fixed
 * model of GprParams.model; library from GprModelParams.libraryPath, else
 * GPRIDGE_LIBRARY), and, when the build has them, d3 (-Dwith_dftd3), d4
 * (-Dwith_dftd4), xtb (-Dwith_xtb), tblite (-Dwith_tblite), skala
 * (-Dwith_skala), cp2k (-Dwith_cp2k) and expr (-Dwith_expr).
 *
 * Engine-library arms, built as an rgpot::EnginePot over the generic engine
 * C ABI (rgpot/engine_c_abi.h) with the arm's params as the configuration
 * message: metatomic (libmetatomic_engine; MetatomicParams.enginePath,
 * RGPOT_METATOMIC_ENGINE, METATOMIC_ENGINE), uma (libuma_engine;
 * RGPOT_UMA_ENGINE), xtb in a build without -Dwith_xtb (libxtb_engine;
 * RGPOT_XTB_ENGINE, XTB_ENGINE) and plugin
 * (PluginPotentialParams.libraryPath, else lib<pluginName>_engine through
 * RGPOT_<PLUGINNAME>_ENGINE; the message is opaquePayload). Bare library
 * names also search EON_POTENTIALS_PATH and RGPOT_ENGINE_PATH.
 *
 * An arm this build cannot construct, and an arm newer than this build's
 * schema, throw std::invalid_argument naming the arm and, where one exists,
 * the build option that enables it. So does a gpr arm that sets oracle: a
 * surrogate that learns from its calls is an engine that a host drives, not
 * a potential. A backend that is built in but cannot load (a missing engine
 * library, an unavailable runtime) throws std::runtime_error from its own
 * constructor.
 */

#include <cstddef>
#include <memory>

#include "rgpot/Potential.hpp"
#include "rgpot/rpc/Potentials.capnp.h"

namespace rgpot {

/// The potential @p config names. See the file comment for the arms.
[[nodiscard]] std::unique_ptr<PotentialBase>
makePotential(const ::PotentialConfig::Reader &config);

/// The potential a PotentialConfig flat-array message names: @p bytes is
/// what capnp::messageToFlatArray wrote, @p size bytes long (a multiple of
/// eight). Throws std::invalid_argument for bytes that are not such a
/// message.
[[nodiscard]] std::unique_ptr<PotentialBase>
makePotential(const void *bytes, std::size_t size);

} // namespace rgpot
