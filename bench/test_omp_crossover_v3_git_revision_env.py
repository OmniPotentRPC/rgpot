#!/usr/bin/env python3
"""git_revision_env must keep a peeled revision intact under MSYS.

The MSYS runtime re-globs a process's raw command line, and a
one-alternative brace such as ``HEAD^{tree}`` loses its braces unless
MSYS ends with a ``noglob`` token. These checks exercise the token
filter directly, confirm the harness does not mutate the caller's
environment, and simulate the MSYS bug with a fake ``git`` so the fix
is checked end to end on Linux, where the real git ignores MSYS.
"""

from __future__ import annotations

import importlib.util
import os
import stat
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[1]
HARNESS = ROOT / "bench" / "run_omp_crossover_v3.py"

FAKE_GIT = """#!/usr/bin/env python3
# Simulates the MSYS runtime's command-line re-globbing for `rev-parse`:
# a one-alternative brace is dropped unless MSYS ends with noglob.
import os
import sys


def main() -> int:
    args = sys.argv[1:]
    if args[:1] != ["rev-parse"]:
        sys.stderr.write(f"fake-git: unsupported args {args}\\n")
        return 1
    rev = args[-1]
    glob_on = True
    for token in os.environ.get("MSYS", "").split():
        low = token.lower()
        if low == "glob":
            glob_on = True
        elif low == "noglob":
            glob_on = False
    if glob_on:
        rev = rev.replace("^{tree}", "^tree").replace("^{commit}", "^commit")
    sys.stdout.write(rev + "\\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
"""


def load_harness():
    spec = importlib.util.spec_from_file_location("rgpot_omp_crossover_v3", HARNESS)
    if spec is None or spec.loader is None:
        raise RuntimeError("cannot load benchmark harness")
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


def require_msys(harness, given: str | None, expected: str, context: str) -> None:
    saved = os.environ.get("MSYS")
    try:
        if given is None:
            os.environ.pop("MSYS", None)
        else:
            os.environ["MSYS"] = given
        env = harness.git_revision_env()
    finally:
        if saved is None:
            os.environ.pop("MSYS", None)
        else:
            os.environ["MSYS"] = saved
    if env["MSYS"] != expected:
        raise SystemExit(
            f"{context}: MSYS {given!r} produced {env['MSYS']!r}, expected {expected!r}"
        )


def check_token_filtering(harness) -> None:
    require_msys(harness, None, "noglob", "unset MSYS")
    require_msys(harness, "", "noglob", "empty MSYS")
    require_msys(harness, "glob", "noglob", "bare glob")
    require_msys(harness, "noglob", "noglob", "already noglob")
    require_msys(harness, "glob noglob", "noglob", "glob then noglob")
    require_msys(harness, "noglob glob", "noglob", "noglob then glob")
    require_msys(harness, "GLOB", "noglob", "glob is matched case-insensitively")
    require_msys(harness, "NoGlob", "noglob", "noglob is matched case-insensitively")
    require_msys(harness, "glob:foo", "noglob", "glob: form is dropped")
    require_msys(harness, "glob=foo", "noglob", "glob= form is dropped")
    require_msys(
        harness,
        "winsymlinks:nativestrict glob",
        "winsymlinks:nativestrict noglob",
        "an unrelated token is kept ahead of the appended noglob",
    )
    require_msys(
        harness,
        "glob winsymlinks:nativestrict",
        "winsymlinks:nativestrict noglob",
        "noglob is appended last even when glob led",
    )
    require_msys(
        harness,
        "globsomething",
        "globsomething noglob",
        "a token that only starts with glob, with no separator, is kept",
    )
    require_msys(
        harness,
        "glob glob noglob noglob",
        "noglob",
        "repeated glob and noglob tokens are all dropped",
    )


def check_does_not_mutate_os_environ(harness) -> None:
    saved = os.environ.get("MSYS")
    try:
        os.environ["MSYS"] = "glob"
        harness.git_revision_env()
        if os.environ["MSYS"] != "glob":
            raise SystemExit(
                f"git_revision_env mutated the live MSYS variable: {os.environ['MSYS']!r}"
            )
    finally:
        if saved is None:
            os.environ.pop("MSYS", None)
        else:
            os.environ["MSYS"] = saved


def check_preserves_other_env_vars(harness) -> None:
    saved = os.environ.get("RGPOT_GIT_REVISION_ENV_PROBE")
    try:
        os.environ["RGPOT_GIT_REVISION_ENV_PROBE"] = "kept"
        env = harness.git_revision_env()
    finally:
        if saved is None:
            os.environ.pop("RGPOT_GIT_REVISION_ENV_PROBE", None)
        else:
            os.environ["RGPOT_GIT_REVISION_ENV_PROBE"] = saved
    if env.get("RGPOT_GIT_REVISION_ENV_PROBE") != "kept":
        raise SystemExit("git_revision_env dropped an unrelated environment variable")
    if env.get("PATH") != os.environ.get("PATH"):
        raise SystemExit("git_revision_env did not carry PATH through")


def check_peeled_call_sites_use_the_fix(harness) -> None:
    calls: list[dict[str, Any]] = []
    real_run = subprocess.run

    def spy_run(command, **kwargs):
        calls.append({"command": list(command), "env": kwargs.get("env")})
        return real_run(command, **kwargs)

    # The harness imports the same subprocess module object, so patching it
    # here also redirects the calls run() makes inside commit_provenance.
    subprocess.run = spy_run
    try:
        with tempfile.TemporaryDirectory() as directory:
            repo = Path(directory)
            subprocess.run(["git", "init", "-q"], cwd=repo, check=True)
            header = repo / "CppCore" / "rgpot"
            header.mkdir(parents=True)
            (header / "Slices.hpp").write_text(
                "inline constexpr int kTeamMinAtoms = 8192;\n",
                encoding="utf-8",
            )
            subprocess.run(
                ["git", "add", "--", "CppCore/rgpot/Slices.hpp"], cwd=repo, check=True
            )
            subprocess.run(
                [
                    "git",
                    "-c",
                    "user.name=test",
                    "-c",
                    "user.email=test@example.invalid",
                    "-c",
                    "commit.gpgsign=false",
                    "commit",
                    "-q",
                    "-m",
                    "initial",
                ],
                cwd=repo,
                check=True,
            )
            sha = subprocess.run(
                ["git", "rev-parse", "HEAD"],
                cwd=repo,
                text=True,
                capture_output=True,
                check=True,
            ).stdout.strip()
            harness.commit_provenance(repo, sha)
    finally:
        subprocess.run = real_run

    peel_calls = [call for call in calls if "^{" in call["command"][-1]]
    if not peel_calls:
        raise SystemExit("commit_provenance made no peeled rev-parse call to inspect")
    for call in peel_calls:
        env = call["env"]
        if env is None or "MSYS" not in env or not env["MSYS"].split()[-1] == "noglob":
            raise SystemExit(
                f"peeled call {call['command']} did not carry a trailing-noglob MSYS env: {env}"
            )
    other_calls = [call for call in calls if "^{" not in call["command"][-1]]
    if not other_calls:
        raise SystemExit("commit_provenance made no non-peeled git call to compare against")


def make_fake_git(directory: Path) -> Path:
    git_path = directory / "git"
    git_path.write_text(FAKE_GIT, encoding="utf-8")
    mode = git_path.stat().st_mode
    git_path.chmod(mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)
    return git_path


def check_simulated_msys_bug_and_fix(harness) -> None:
    with tempfile.TemporaryDirectory() as directory:
        fake_dir = Path(directory)
        make_fake_git(fake_dir)
        base_env = dict(os.environ)
        base_env["PATH"] = str(fake_dir) + os.pathsep + base_env.get("PATH", "")
        rev = "deadbeefdeadbeefdeadbeefdeadbeefdeadbeef^{tree}"

        unfixed_env = dict(base_env)
        unfixed_env["MSYS"] = "glob"
        unfixed = harness.output(["git", "rev-parse", rev], env=unfixed_env)
        expected_mangled = "deadbeefdeadbeefdeadbeefdeadbeefdeadbeef^tree"
        if unfixed != expected_mangled:
            raise SystemExit(
                "fake git did not reproduce the MSYS brace-eating bug: "
                f"got {unfixed!r}, expected {expected_mangled!r}"
            )

        saved = os.environ.get("MSYS")
        try:
            os.environ["MSYS"] = "glob"
            fixed_env = harness.git_revision_env()
        finally:
            if saved is None:
                os.environ.pop("MSYS", None)
            else:
                os.environ["MSYS"] = saved
        fixed_env["PATH"] = str(fake_dir) + os.pathsep + fixed_env.get("PATH", "")
        fixed = harness.output(["git", "rev-parse", rev], env=fixed_env)
        if fixed != rev:
            raise SystemExit(
                f"git_revision_env did not survive the simulated MSYS bug: got {fixed!r}"
            )


def main() -> None:
    harness = load_harness()
    check_token_filtering(harness)
    check_does_not_mutate_os_environ(harness)
    check_preserves_other_env_vars(harness)
    check_peeled_call_sites_use_the_fix(harness)
    check_simulated_msys_bug_and_fix(harness)
    print("git_revision_env: all checks passed")


if __name__ == "__main__":
    main()
