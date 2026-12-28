#pragma once
// MIT License
// Copyright 2023--present rgpot developers

/**
 * @brief ORCA through the released liborcac (orcac 0.1.1 or newer).
 *
 * The frontend dlopens liborcac, checks that the session calls resolve,
 * and keeps one session. The library reads an ORCAParams message, or a
 * PotentialConfig whose union is the orca arm, writes the ORCA input,
 * runs ORCA and reads the `.engrad`. This class converts the Hartree
 * energy to eV and the Hartree/Bohr gradient to eV/Angstrom forces.
 * ORCA itself is neither linked nor loaded here.
 *
 * The released orcac and the older struct ABI both return 1 from
 * orcac_c_abi_version, so a missing orcac_session_create is what refuses
 * the older library. The message names the version that was found and
 * 0.1.1.
 */

#include <cstddef>
#include <string>

#include "rgpot/Potential.hpp"

namespace rgpot {

/// The ORCAParams fields a caller can set without building a message.
/// `blocks` has no field in that struct: a non-empty value is an error,
/// and the text belongs in `keywords`. The library copies `keywords` as it
/// is when it starts with `!` or `%` or has several lines; the words of any
/// other value join the `!` line.
struct ORCACConfig {
  std::string method;      ///< Method text, which may hold several words.
  std::string basis;       ///< Basis keyword; empty for a composite method.
  std::string keywords;    ///< Further keywords, including `%` blocks.
  std::string blocks;      ///< Not expressible; non-empty is a load error.
  std::string executable;  ///< orca to run; empty lets liborcac search.
  std::string scratch_dir; ///< Parent of the run directory; empty for the default.
  int charge = 0;
  int multiplicity = 1;      ///< 2S+1, at least 1.
  int nprocs = 1;            ///< `%pal nprocs`.
  int maxcore_mb = 1024;     ///< `%maxcore` MB per process; 0 omits it.
  double timeout_s = 3600.0; ///< Seconds per ORCA run; 0 waits with no limit.
  bool restart = true;       ///< Start from the last orbitals.
  bool keep_files = false;   ///< Keep the run directory after destroy.
  /// The library to open. Empty searches ORCAC_LIBRARY, RGPOT_ORCAC_ENGINE,
  /// the versioned soname (liborcac.so.1 on Linux,
  /// liborcac.1.dylib on macOS), liborcac.so and the other default names.
  std::string engine_path;
};

class ORCACPot : public Potential<ORCACPot> {
public:
  explicit ORCACPot(ORCACConfig config);

  /// `config_words` is a flat PotentialConfig message of `n_words` words.
  /// liborcac lowers `common` itself. `summary` is the orca arm, kept for
  /// config() and for the fields that are not the message bytes.
  ORCACPot(const void *config_words, std::size_t n_words, ORCACConfig summary);

  ~ORCACPot() override;

  ORCACPot(const ORCACPot &) = delete;
  ORCACPot &operator=(const ORCACPot &) = delete;

  void forceImpl(const ForceInput &in, ForceOut *out) const override;

  [[nodiscard]] PotCaps caps() const noexcept override {
    return {.reentrancy = Reentrancy::PerInstance, .periodic = false};
  }

  /// The library path and the message that was sent.
  [[nodiscard]] uint64_t paramsKey() const noexcept override;

  /// True when liborcac loaded and the session was created.
  [[nodiscard]] bool available() const noexcept;

  /// Why available() is false; empty when it is true.
  [[nodiscard]] const std::string &loadError() const noexcept;

  /// The liborcac file that was opened, with links resolved; empty when none
  /// opened.
  [[nodiscard]] const std::string &libraryPath() const noexcept;

  /// orcac_version() of the loaded library; empty when none loaded.
  [[nodiscard]] std::string engineVersion() const;

  [[nodiscard]] const ORCACConfig &config() const noexcept;

private:
  struct Impl;
  Impl *impl_;
};

} // namespace rgpot
