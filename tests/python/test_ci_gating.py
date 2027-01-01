"""CI collects and runs the xTB regression tests.

The SCC rescue tests and the store-backed xTB cache cases once sat where
no CI job reached them: the first outside every pytest path, the second
compiled only with the cache, which the xTB job turns off.
"""

from __future__ import annotations

import re

import pytest
from repo_data import source_file, source_root

# Python 3.10 has no tomllib, and the wheel jobs still test on it.
tomllib = pytest.importorskip("tomllib")

ROOT = source_root()
pytestmark = pytest.mark.skipif(ROOT is None, reason="no rgpot checkout")


def _jobs(workflow: str) -> dict[str, str]:
    text = source_file(ROOT, f".github/workflows/{workflow}").read_text(encoding="utf-8")
    body = text.split("\njobs:\n", 1)[1]
    parts = re.split(r"^  ([A-Za-z0-9_-]+):\n", body, flags=re.MULTILINE)
    return dict(zip(parts[1::2], parts[2::2]))


def test_scc_rescue_tests_sit_under_the_pytest_paths():
    options = tomllib.loads((ROOT / "pyproject.toml").read_text(encoding="utf-8"))
    testpaths = options["tool"]["pytest"]["ini_options"]["testpaths"]
    found = [
        path
        for name in testpaths
        for path in (ROOT / name).rglob("test_xtb_scc_rescue.py")
    ]
    assert len(found) == 1
    assert found[0].parent == ROOT / "tests" / "python"


def test_py_ci_runs_the_directory_of_the_scc_rescue_tests():
    job = _jobs("py-ci.yml")["rgpot-pytest"]
    assert re.search(r"-m pytest -q tests/python\b", job)


def test_an_xtb_job_runs_the_cache_cases_with_the_cache_on():
    legs = [
        job
        for job in _jobs("xtb.yml").values()
        if "-Dwith_xtb=true" in job and "-Dwith_cache=true" in job
    ]
    assert len(legs) == 1
    leg = legs[0]
    assert "XTBtest EngineTableTest" in leg
    assert "--test-args '[cache-db]'" in leg
    env = re.search(r"environments: (\S+)", leg).group(1)
    pixi = tomllib.loads((ROOT / "pixi.toml").read_text(encoding="utf-8"))
    assert {"xtb", "cache"} <= set(pixi["environments"][env]["features"])


def test_the_cache_cases_carry_the_tag_the_job_selects():
    tests = ROOT / "CppCore" / "tests"
    xtb = (tests / "XTBPotTest.cc").read_text(encoding="utf-8")
    case = xtb.index('"[xtb][linked][scc][cache][cache-db]"')
    assert xtb.rindex("#ifdef RGPOT_HAS_CACHE", 0, case) > xtb.rindex("#endif", 0, case)
    engine = (tests / "EngineTableTest.cc").read_text(encoding="utf-8")
    assert '"[engine][xtb][scc][cache][cache-db]"' in engine


def test_an_xtb_job_runs_the_scc_rescue_tests_with_an_engine():
    legs = [
        job
        for job in _jobs("xtb.yml").values()
        if "tests/python/test_xtb_scc_rescue.py" in job
    ]
    assert len(legs) == 1
    leg = legs[0]
    assert "-Dwith_xtb=true" in leg
    assert "-Dwith_python=true" in leg
    assert re.search(r"export RGPOT_XTB_ENGINE=\S*libxtb_engine", leg)
    assert "python3 -c 'import rgpot'" in leg


def _needs(job: str) -> set[str]:
    found = re.search(r"^    needs: \[?([^\]\n]+)\]?$", job, flags=re.MULTILINE)
    return set(re.split(r",\s*", found.group(1))) if found else set()


def _all_needs(jobs: dict[str, str], name: str) -> set[str]:
    direct = _needs(jobs[name])
    return direct.union(*(_all_needs(jobs, other) for other in direct))


def test_the_linux_wheels_go_to_pypi_without_a_mac():
    jobs = _jobs("wheels.yml")
    before = _all_needs(jobs, "publish")
    assert {"py-wheels", "kernel-count", "wheel-import-arm", "isa-audit-linux"} <= before
    assert not [name for name in before if "macos" in jobs[name]]
    assert "pattern: py-wheels-ubuntu-*" in jobs["publish"]


def test_the_source_package_goes_to_pypi_with_the_macos_wheels():
    jobs = _jobs("wheels.yml")
    assert _needs(jobs["publish-macos"]) == {"publish", "isa-audit-macos", "sdist"}
    assert "py-wheels-macos" in _all_needs(jobs, "publish-macos")
    assert "sdist" not in _all_needs(jobs, "publish")
    assert "pattern: py-wheels-macos-*" in jobs["publish-macos"]
    assert "name: sdist" in jobs["publish-macos"]


def test_the_macos_wheels_get_the_inputs_of_the_linux_wheels():
    jobs = _jobs("wheels.yml")

    def inputs(name: str) -> list[str]:
        lines = jobs[name].split("    with:\n", 1)[1].splitlines()
        return [line for line in lines if re.match(r"      (?!os:|on-pull-request:)[a-z]", line)]

    assert inputs("py-wheels-macos") == inputs("py-wheels")


def test_a_pull_request_audits_a_linux_wheel():
    text = source_file(ROOT, ".github/workflows/wheels.yml").read_text(encoding="utf-8")
    jobs = _jobs("wheels.yml")
    for name in ("py-wheels", "kernel-count"):
        gate = jobs[name].split("    if: >-\n", 1)[1].split("\n    ru", 1)[0]
        assert "|| github.event_name == 'pull_request'\n" in gate
    assert "      on-pull-request: true\n" in jobs["py-wheels"]
    assert _needs(jobs["isa-audit-linux"]) == {"kernel-count"}
    assert "    if:" not in jobs["isa-audit-linux"]
    # The exponential of the Morse clones comes from this header.
    triggers = text.split("\njobs:\n", 1)[0]
    assert triggers.count('- "third_party/rgsafemath/**"') == 2
