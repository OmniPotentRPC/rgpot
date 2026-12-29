# Generated target: .github/workflows/release-prepare.yml
let S = import "lib/steps.ncl" in
let P = S.pins in
let release_paths = [
  "cog.toml",
  "towncrier.toml",
  "potctl/**",
  "Cargo.toml",
  "Cargo.lock",
  "docs/newsfragments/**",
  "rgpot-core/Cargo.toml",
  "meson.build",
  "CMakeLists.txt",
  "pixi.toml",
  "CHANGELOG.md",
  ".github/workflows/release.yml",
  ".github/workflows/release-prepare.yml",
  ".github/actions/**",
  "ci/gha/**",
]
in
{
  name = "Release prepare (cog dry-run)",
  on = {
    workflow_dispatch = {
      inputs = {
        bump = {
          description = "SemVer component for cog dry-run",
          required = true,
          default = "auto",
          type = "choice",
          options = ["auto", "patch", "minor", "major"],
        },
      },
    },
    pull_request = { types = S.pr_types, paths = release_paths },
  },
  concurrency = S.concurrency_cancel,
  permissions = { contents = "read" },
  env = { CI_TOOLS_ARTIFACT = "ci-tools-${{ github.sha }}-Linux" },
  jobs = {
    tools = S.job_tools_linux "true" "Stage portable potctl + cog (Linux musl + upload)" & { "if" = S.unless_closed },
    prepare = {
      needs = ["tools"],
      "runs-on" = P.ubuntu,
      "timeout-minutes" = 10,
      steps = [
        S.checkout_depth 0,
        {
          name = "Restore potctl + cog from tools job",
          uses = P.restore_ci_tools,
          with = { "artifact-name" = "${{ env.CI_TOOLS_ARTIFACT }}" },
        },
        S.setup_pixi_default "devbld",
        # potctl owns step bodies; nickel owns job/matrix/needs only
        { name = "Assert lockstep surfaces agree", run = "potctl ci release-assert" },
        { name = "Towncrier draft (fragments must build cleanly)", run = "potctl ci towncrier-draft" },
        # rgpot-core uses git deps (dlpk, eindir-core) not on crates.io; publish is
        # off (publish = false). Validate the locked graph builds instead.
        S.run_pixi m%"
          cargo check -p rgpot-core --locked
        "%
        & { name = "Cargo check rgpot-core (locked)" },
        { name = "Cog bump dry-run (PR tip version)", run = "potctl ci cog-bump-dry-run" },
        {
          name = "Cog bump dry-run (workflow_dispatch)",
          "if" = "github.event_name == 'workflow_dispatch'",
          run = "potctl ci cog-bump-dry-run --bump ${{ inputs.bump }}",
        },
        # The merge that has every landed subject with no type separator
        # behind it, both copies of the history before it included. A
        # pull-request base range and a latest-tag range include those
        # subjects, and skipping multi-parent commits does not drop them.
        {
          name = "Cog check (commits after the baseline)",
          run = "potctl ci cog-check --from 5185e13da3a0fa531ed1322ac66b156a8fd122dc",
        },
      ],
    },
  },
}
