// MIT License — generic rgpot engine table for MOPAC (libmopacc through the
// dlopen frontend). BuiltinParams carries the name "mopac" and, optionally,
// the path of libmopacc and the mopac config arm. A path in both places is
// taken from `library`.

#include "rgpot/engine/BuiltinParams.hpp"
#include "rgpot/engine/EngineTable.hpp"
#include "rgpot/MOPACPot/MOPACPot.hpp"

namespace rgpot::engine {

const char *backend_name() { return "mopac"; }

Created create(const void *config, std::size_t config_len) {
  Created out;
  try {
    const Builtin builtin = read_builtin(config, config_len);
    if (!builtin.name.empty() && builtin.name != "mopac") {
      out.error = "rgpot_engine_create(mopac): unknown potential '" +
                  builtin.name + "'";
      return out;
    }
    builtin.expectArm(::PotentialConfig::MOPAC, "mopac");
    MOPACPot::Config c = builtin.mopac.value_or(MOPACPot::Config{});
    if (!builtin.library.empty()) {
      c.engine_path = builtin.library;
    }
    auto backend = std::make_unique<Backend>();
    backend->pot = std::make_unique<MOPACPot>(c);
    out.backend = std::move(backend);
  } catch (const std::exception &e) {
    out.error = e.what();
  } catch (...) {
    out.error = "rgpot_engine_create(mopac): unknown exception";
  }
  return out;
}

} // namespace rgpot::engine
