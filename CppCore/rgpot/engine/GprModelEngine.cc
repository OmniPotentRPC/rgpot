// MIT License
// Copyright 2023--present rgpot developers
//
// Generic rgpot engine table for the fixed Gaussian-process model of the gpr
// arm (libgpridge through GPRPot). The configuration is the GprParams message.

#include "rgpot/GPRPot/GPRPot.hpp"
#include "rgpot/engine/EngineTable.hpp"
#include "rgpot/rpc/GprConfigure.hpp"

#include <capnp/message.h>
#include <capnp/serialize.h>

#include <memory>
#include <utility>

namespace rgpot::engine {

const char *backend_name() { return "gpr_model"; }

Created create(const void *config, std::size_t config_len) {
  Created out;
  try {
    const kj::ArrayPtr<const capnp::word> words(
        reinterpret_cast<const capnp::word *>(config),
        config_len / sizeof(capnp::word));
    capnp::FlatArrayMessageReader reader(words);
    auto pot = std::make_unique<GPRPot>(rgpot::rpc::gprConfigFrom(
        rgpot::rpc::gprModelFrom(reader.getRoot<::GprParams>())));
    auto backend = std::make_unique<Backend>();
    const GPRConfig &model = pot->config();
    backend->model_path =
        model.model_path.empty() ? model.training_path : model.model_path;
    backend->pot = std::move(pot);
    out.backend = std::move(backend);
  } catch (const std::exception &e) {
    out.error = e.what();
  } catch (...) {
    out.error = "rgpot_engine_create(gpr_model): unknown exception";
  }
  return out;
}

} // namespace rgpot::engine
