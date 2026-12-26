# Single place to bump action / pixi / tool pins for all generated workflows.
# Import via steps.ncl (`S.pins`) or `import "pins.ncl"` from modules in ci/gha/lib/.
# Workflow modules should not hardcode action refs; compose builders from steps.ncl.
{
  # --- toolchains / env managers ---
  pixi_version = "v0.70.2",

  # --- GitHub Actions (third-party / first-party) ---
  checkout = "actions/checkout@3d3c42e5aac5ba805825da76410c181273ba90b1", # v7.0.1
  setup_pixi = "prefix-dev/setup-pixi@9936258fee697aff89b3fed6ca1f80a382ef694e", # v0.11.3
  cache = "actions/cache@55cc8345863c7cc4c66a329aec7e433d2d1c52a9", # v6.1.0
  install_action = "taiki-e/install-action@062d82859d20a0f57c83c675991076a8024f2d02", # v2.91.1
  rust_toolchain = "dtolnay/rust-toolchain@89b12181fb390509a0842a86cc55eeb8eb928c1d", # stable
  rust_cache = "Swatinem/rust-cache@d1527c8f67ef9af357290475d4af4b0fab8f12e0", # v2
  upload_artifact = "actions/upload-artifact@cf430e030ddbb5b0abf93d22962f4752f3646cd9", # v7.0.2
  download_artifact = "actions/download-artifact@9000827ccba6bdab643e8b6fd33ac0654aef8333", # v8.0.2
  gh_release = "softprops/action-gh-release@76df9a0d4636bcedaa4271df5a97749b18adabf5", # v3.0.6
  gh_pages = "peaceiris/actions-gh-pages@84c30a85c19949d7eee79c4ff27748b70285e453", # v4
  lychee = "lycheeverse/lychee-action@e7477775783ea5526144ba13e8db5eec57747ce8", # v2
  doc_previewer = "HaoZeke/doc-previewer@c1305a59e9ac4c92adc015f76ebfa67554f83655", # v1.0.0
  # The long-range CUDA job (gpu_sim.ncl) stays on the checkout it was verified with.
  checkout_gpu_sim = "actions/checkout@9c091bb21b7c1c1d1991bb908d89e4e9dddfe3e0", # v7.0.0
  setup_pantheonsim = "pantheongpu/setup-pantheonsim@deff5781e8adfd83dec98dd5242dcbc96a564773", # v0.1.10

  # --- in-repo composite actions (paths, not version pins) ---
  setup_ci_tools = "./.github/actions/setup-ci-tools",
  ensure_potctl = "./.github/actions/ensure-potctl",
  restore_ci_tools = "./.github/actions/restore-ci-tools",

  # --- common runners ---
  ubuntu = "ubuntu-latest",
  macos = "macos-latest",
  # windows-latest ships VS 18, where ilammy/msvc-dev-cmd fails (invalid
  # params on 18, "VS not found" when pinned to 2022). eOn's Windows leg hit
  # the same wall.
  windows = "windows-2022",
  msvc_dev_cmd = "ilammy/msvc-dev-cmd@0b201ec74fa43914dc39ae48a89fd1d8cb592756", # v1
  # MinGW-w64 legs: the cross build needs the 24.04 posix mingw-w64 packages;
  # MSYS2 has no Visual Studio dependency, so it can take windows-latest.
  ubuntu_mingw = "ubuntu-24.04",
  windows_msys2 = "windows-latest",
  setup_msys2 = "msys2/setup-msys2@3c51bf698df1e37b2261f53cb67797b97761185c", # v2.34.0

  # --- meson machine files (repo-relative; also present in `git archive` trees) ---
  no_fortran_native_file = "ci/gha/machines/no-fortran.ini",
  win_flang_msvc_native_file = "ci/gha/machines/win-flang-msvc.ini",
  mingw64_wine_cross_file = "ci/gha/machines/mingw64-wine.ini",
}
