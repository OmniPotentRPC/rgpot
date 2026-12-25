// MIT License — generic rgpot engine table for Skala XC on NWChem. The
// configuration is the NWChemParams message; the engine reads basis, charge,
// multiplicity, enginePath and nwchemRoot from it and keeps Skala's XC. It
// refuses the other fields that would change the calculation.

#include "rgpot/engine/EngineTable.hpp"
#include "rgpot/SkalaPot/SkalaPot.hpp"
#include "rgpot/rpc/UnreadFields.hpp"

#include <capnp/message.h>
#include <capnp/serialize.h>
#include <kj/io.h>

#include <algorithm>
#include <cctype>
#include <string>

namespace rgpot::engine {

namespace {

/// SkalaPot writes its own dft input. The default theory passes, and so do
/// rhf, uhf and rohf in scfType, because libnwchemc's dft takes the open
/// shells from the multiplicity.
void refuse_unread(const ::NWChemParams::Reader &p) {
  const auto lowered = [](std::string s) {
    std::transform(s.begin(), s.end(), s.begin(),
                   [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
    return s;
  };
  const std::string theory = lowered(p.getTheory().cStr());
  const std::string scf = lowered(p.getScfType().cStr());
  rgpot::rpc::UnreadFields unread;
  unread.add(!theory.empty() && theory != "scf" && theory != "dft", "theory");
  unread.add(!scf.empty() && scf != "rhf" && scf != "uhf" && scf != "rohf", "scfType");
  unread.add(p.getMemoryMb() != 0, "memoryMb");
  unread.add(p.getScratchDir().size() != 0, "scratchDir");
  unread.add(p.getPermanentDir().size() != 0, "permanentDir");
  unread.add(p.getInputBlocks().size() != 0, "inputBlocks");
  unread.add(p.getInputStanzas().size() != 0, "inputStanzas");
  unread.refuse("SkalaPot", "NWChemParams");
}

} // namespace

const char *backend_name() { return "skala"; }

Created create(const void *config, std::size_t config_len) {
  Created out;
  try {
    const kj::ArrayPtr<const capnp::word> words(
        reinterpret_cast<const capnp::word *>(config),
        config_len / sizeof(capnp::word));
    capnp::FlatArrayMessageReader reader(words);
    const auto params = reader.getRoot<::NWChemParams>();
    refuse_unread(params);
    SkalaConfig c;
    if (params.getBasis().size() > 0) {
      c.basis = params.getBasis().cStr();
    }
    c.charge = params.getCharge();
    c.multiplicity = params.getMultiplicity();
    c.engine_path = params.getEnginePath().cStr();
    c.nwchem_root = params.getNwchemRoot().cStr();
    auto backend = std::make_unique<Backend>();
    auto pot = std::make_unique<SkalaPot>(c);
    SkalaPot *raw = pot.get();
    backend->pot = std::move(pot);
    backend->set_charge_spin = [raw](int charge, int spin) {
      if (spin < 1) {
        throw Unsupported("skala spin multiplicity must be >= 1; got " +
                          std::to_string(spin));
      }
      raw->setChargeMultiplicity(charge, spin);
    };
    out.backend = std::move(backend);
  } catch (const std::exception &e) {
    out.error = e.what();
  } catch (...) {
    out.error = "rgpot_engine_create(skala): unknown exception";
  }
  return out;
}

} // namespace rgpot::engine
