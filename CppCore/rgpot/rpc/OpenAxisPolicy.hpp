#pragma once
// MIT License
// Copyright 2023--present rgpot developers

/**
 * @file OpenAxisPolicy.hpp
 * @brief What potserv does with an open axis of a request.
 *
 * @c ForceInput.periodic names the box rows a system repeats along. A kernel
 * of the library takes a box and no flags, so the server gives it a box in
 * which no atom meets an image across an open axis.
 */

#include <algorithm>
#include <array>
#include <cstddef>
#include <exception>

#include <kj/debug.h>

#include "rgpot/Born/BornPot.hpp"
#include "rgpot/Buckingham/BuckinghamPot.hpp"
#include "rgpot/D2Pot/D2CpmdPot.hpp"
#include "rgpot/D2Pot/D2Pot.hpp"
#include "rgpot/LennardJones/LJPot.hpp"
#include "rgpot/Locality.hpp"
#include "rgpot/Mie/MiePot.hpp"
#include "rgpot/Morse/MorsePot.hpp"
#include "rgpot/Potential.hpp"
#include "rgpot/StillingerWeber/SWSi.hpp"
#include "rgpot/SumPot/SumPot.hpp"
#include "rgpot/ZBL/ZBLPot.hpp"
#include "rgpot/engine/OpenAxes.hpp"
#include "rgpot/rpc/Potentials.capnp.h"

namespace rgpot::rpc {

/// How a potential leaves a box row open.
struct OpenAxisPolicy {
  enum class Kind {
    Unknown,     //!< An external program decides. Open axes are refused.
    Unsupported, //!< Open axes are refused.
    Aperiodic,   //!< The potential has no images along any axis.
    Widen,       //!< The open row is replaced by one longer than the range.
    ZeroRow,     //!< The potential takes a zero row as an open axis.
    Box,         //!< The equations are solved in the box, whatever the flags.
  };
  Kind kind = Kind::Unsupported;
  double range = 0.0; //!< Reach of an interaction in Angstrom, for Widen.

  [[nodiscard]] ::Capabilities::OpenAxisSupport support() const noexcept {
    switch (kind) {
    case Kind::Aperiodic:
    case Kind::Widen:
    case Kind::ZeroRow:
      return ::Capabilities::OpenAxisSupport::SUPPORTED;
    case Kind::Box:
      return ::Capabilities::OpenAxisSupport::SIMULATION_BOX;
    case Kind::Unknown:
      return ::Capabilities::OpenAxisSupport::UNKNOWN;
    case Kind::Unsupported:
      break;
    }
    return ::Capabilities::OpenAxisSupport::UNSUPPORTED;
  }
};

namespace detail {

template <class... Pots>
bool localRange(const PotentialBase &pot, double *range) {
  const auto read = [&]<class Pot>(const Pot *typed) {
    if (typed != nullptr) {
      *range = typed->locality().cutoff;
    }
    return typed != nullptr;
  };
  return (read(dynamic_cast<const Pots *>(&pot)) || ...);
}

} // namespace detail

/**
 * @brief The policy of @a pot as it is configured now.
 *
 * A sum widens the box by the longest range among its enabled terms. One
 * that has a term solved in the box evaluates every term in that box, since
 * they share it.
 */
[[nodiscard]] inline OpenAxisPolicy openAxisPolicy(const PotentialBase &pot) {
  using Kind = OpenAxisPolicy::Kind;
  if (const auto *sum = dynamic_cast<const SumPot *>(&pot)) {
    OpenAxisPolicy whole{.kind = Kind::Aperiodic};
    bool refused = false;
    for (std::size_t i = 0; i < sum->size(); ++i) {
      if (!sum->term(i).enabled) {
        continue;
      }
      const OpenAxisPolicy one = openAxisPolicy(*sum->child(i));
      switch (one.kind) {
      case Kind::Box:
        return one;
      case Kind::Aperiodic:
        break;
      case Kind::Widen:
        whole.kind = Kind::Widen;
        whole.range = std::max(whole.range, one.range);
        break;
      default:
        refused = true;
      }
    }
    return refused ? OpenAxisPolicy{} : whole;
  }
  switch (pot.getType()) {
  case PotType::CPMD:
  case PotType::CP2K:
  case PotType::QMC:
    return {.kind = Kind::Box};
  case PotType::IPI:
    return {.kind = Kind::Unknown};
  case PotType::Metatomic:
    return {.kind = Kind::ZeroRow};
  case PotType::CuH2:
    return {.kind = Kind::Widen, .range = 6.1};
  case PotType::EAMAl:
    return {.kind = Kind::Widen, .range = 7.1};
  default:
    break;
  }
  if (!pot.caps().periodic) {
    return {.kind = Kind::Aperiodic};
  }
  if (const auto *d2 = dynamic_cast<const D2Pot *>(&pot)) {
    return {.kind = Kind::Widen, .range = d2->config().cutoff};
  }
  if (dynamic_cast<const D2CpmdPot *>(&pot) != nullptr) {
    // Each pair takes its nearest image and no other.
    return {.kind = Kind::Widen};
  }
  double range = 0.0;
  if (detail::localRange<LJPot, MorsePot, BuckinghamPot, StillingerWeberSi,
                         ZBLPot, MiePot, BornPot>(
          pot, &range) &&
      range > 0.0) {
    return {.kind = Kind::Widen, .range = range};
  }
  return {};
}

/**
 * @brief Applies the flags of a request to its cell, in place.
 *
 * Without flags, or with three true ones, @a cell keeps its value.
 *
 * @param fip       The request.
 * @param pot       The potential that evaluates it.
 * @param n         Number of atoms.
 * @param positions @c 3*n coordinates in Angstrom.
 * @param cell      Row-major cell in Angstrom.
 * @return True when an open row was replaced. The volume of @a cell then
 *         means nothing.
 * @throws kj::Exception for a list that is not empty and has not three flags,
 *         and for an open axis that the potential cannot follow.
 */
inline bool applyPeriodicFlags(const ::ForceInput::Reader &fip,
                               const PotentialBase &pot, std::size_t n,
                               const double *positions, double *cell) {
  const auto flags = fip.getPeriodic();
  KJ_REQUIRE(flags.size() == 0 || flags.size() == 3,
             "periodic: expected no flag or one for each of the 3 box rows",
             flags.size());
  if (flags.size() == 0 || (flags[0] && flags[1] && flags[2])) {
    return false;
  }
  using Kind = OpenAxisPolicy::Kind;
  const OpenAxisPolicy policy = openAxisPolicy(pot);
  switch (policy.kind) {
  case Kind::Aperiodic:
  case Kind::Box:
    return false;
  case Kind::ZeroRow:
    for (unsigned int k = 0; k < 3; ++k) {
      if (!flags[k]) {
        std::fill_n(cell + 3 * k, 3, 0.0);
      }
    }
    return true;
  case Kind::Widen:
    try {
      engine::openAxes(n, positions, {flags[0], flags[1], flags[2]},
                       policy.range, false, cell);
    } catch (const std::exception &error) {
      KJ_FAIL_REQUIRE("periodic", error.what());
    }
    return true;
  default:
    KJ_FAIL_REQUIRE("this potential cannot leave a box row open: send no "
                    "periodic flags, or three true ones");
  }
}

} // namespace rgpot::rpc
