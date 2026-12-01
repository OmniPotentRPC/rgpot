#pragma once
// MIT License
// Copyright 2023--present rgpot developers

#include <rgpot/plugin.h>

#include <string>

#include "rgpot/Potential.hpp"

namespace rgpot::plugin {

/// Create a PotentialBase-compatible wrapper from a loaded plugin.
/// The returned object owns the plugin instance and handles unit conversion.
///
/// @param desc   Plugin descriptor (must outlive the returned object).
/// @param config JSON config string passed to desc->create().
/// @return A unique_ptr to a PotentialBase.
std::unique_ptr<rgpot::PotentialBase>
create_from_plugin(const rgpot_plugin_descriptor_t *desc,
                   const std::string &config = "{}");

/// Runs forceImpl on a plugin held as PotentialBase.
/// operator() and forceBatch zero ForceOut before the kernel, so they
/// cannot show a tensor the kernel itself clears.
/// Throws std::bad_cast when pot is not a plugin from create_from_plugin.
void evaluate_direct(PotentialBase &pot, const ForceInput &in, ForceOut *out);

} // namespace rgpot::plugin
