#!/usr/bin/env python3
# Copyright 2023--present rgpot developers
"""Tests for check_test_registry.py.

Lint and cmake mode take options mixed with their positional arguments.
A Catch2 `--list-tests` failure that prints a wine client error is retried.
Any other listing failure is reported on the first try.
Three wine client errors stop the retries.
A sanitizer build multiplies the timeouts that entries state, and no other.
"""
from __future__ import annotations

import json
import os
import stat
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock

ROOT = Path(__file__).resolve().parents[2]
SCRIPT = ROOT / "CppCore" / "tests" / "check_test_registry.py"
REGISTRY = ROOT / "CppCore" / "tests" / "registry.txt"

sys.path.insert(0, str(SCRIPT.parent))
import check_test_registry as ctr  # noqa: E402


class CheckTestRegistryIntermixedArgsTests(unittest.TestCase):
    def test_lint_accepts_options_and_rejects_positional_features(self) -> None:
        proc = subprocess.run(
            [
                sys.executable,
                str(SCRIPT),
                "--ctest",
                "custom-ctest",
                "lint",
            ],
            capture_output=True,
            text=True,
            check=False,
        )
        self.assertEqual(proc.returncode, 0, msg=proc.stderr)
        self.assertIn("entries", proc.stdout)

        bad = subprocess.run(
            [
                sys.executable,
                str(SCRIPT),
                "lint",
                "tests=1",
                "--ctest",
                "custom-ctest",
            ],
            capture_output=True,
            text=True,
            check=False,
        )
        self.assertEqual(bad.returncode, 2)

    def test_cmake_mode_accepts_intermixed_ctest_and_list_flags(self) -> None:
        entries, errors = ctr.parse(REGISTRY)
        self.assertEqual(errors, [])

        all_atoms = sorted(
            {atom for e in entries.values() for clause in e.gate for atom in clause}
            - {ctr.PROBE}
        )
        active = {"tests", "python"}
        features = {atom: (atom in active) for atom in all_atoms}

        expected = [
            e
            for e in entries.values()
            if e.reason is None and e.holds(features, probe=False)
        ]

        with tempfile.TemporaryDirectory() as tmp:
            tmpdir = Path(tmp)
            build_dir = tmpdir / "build"
            build_dir.mkdir()
            list_out = tmpdir / "list.txt"

            ctest_tests = []
            for entry in expected:
                workdir = (
                    str(build_dir)
                    if entry.workdir is None
                    else str(ROOT if entry.workdir == "." else ROOT / entry.workdir)
                )
                props = [
                    {"name": "TIMEOUT", "value": float(entry.timeout)},
                    {"name": "WORKING_DIRECTORY", "value": workdir},
                ]
                if entry.suite:
                    props.append({"name": "LABELS", "value": [entry.suite]})
                if entry.env:
                    props.append(
                        {
                            "name": "ENVIRONMENT",
                            "value": [f"{k}={v}" for k, v in entry.env.items()],
                        }
                    )
                if entry.serial:
                    props.append({"name": "RUN_SERIAL", "value": True})
                if entry.should_fail:
                    props.append({"name": "WILL_FAIL", "value": True})
                test = {"name": entry.name, "backtrace": 0, "properties": props}
                if entry.kind != "custom":
                    exe, tail = ctr.expected_arguments(entry, entries)
                    program = sys.executable if exe is None else str(build_dir / exe)
                    test["command"] = [program, *tail]
                ctest_tests.append(test)

            payload = {
                "backtraceGraph": {
                    "files": [str(ROOT / "CppCore" / "tests" / "tests.cmake")],
                    "nodes": [{"file": 0}],
                },
                "tests": ctest_tests,
            }
            payload_file = tmpdir / "ctest.json"
            payload_file.write_text(json.dumps(payload), encoding="utf-8")

            fake_ctest = tmpdir / "fake_ctest.py"
            fake_ctest.write_text(
                f"#!{sys.executable}\n"
                "import pathlib, sys\n"
                "assert '--show-only=json-v1' in sys.argv\n"
                f"sys.stdout.write(pathlib.Path({str(payload_file)!r}).read_text())\n",
                encoding="utf-8",
            )
            fake_ctest.chmod(fake_ctest.stat().st_mode | stat.S_IXUSR)

            feature_args = [f"{k}={int(v)}" for k, v in sorted(features.items())]
            argv = [
                sys.executable,
                str(SCRIPT),
                "cmake",
                str(build_dir),
                feature_args[0],
                "--ctest",
                str(fake_ctest),
                feature_args[1],
                "--list",
                str(list_out),
                *feature_args[2:],
            ]
            proc = subprocess.run(argv, capture_output=True, text=True, check=False)
            self.assertEqual(proc.returncode, 0, msg=proc.stderr)
            written = list_out.read_text(encoding="utf-8")
            self.assertIn("test test_list_parity\n", written)
            self.assertIn("test check_test_registry_selftest\n", written)


class TimeoutScaleTests(unittest.TestCase):
    def _problems(
        self, options: str, timeout: float, scale: str, reason: str | None = None
    ) -> list[str]:
        entry = ctr.Entry(name="T", line=1, gate=[["tests"]], kind="custom", reason=reason)
        self.assertEqual(ctr.parse_options(entry, options.split(), "line"), [])
        args = ctr.parse_cli(["meson", "/build", "tests=1", "--timeout-scale", scale, "core=1"])
        self.assertEqual(args.features, ["tests=1", "core=1"])
        test = ctr.Test(
            name="T",
            timeout=timeout,
            suites=set(),
            workdir=None,
            env={},
            serial=False,
            should_fail=None,
        )
        return ctr.compare_options(entry, test, args.build, {"T": entry}, False, args.timeout_scale)

    def test_a_stated_timeout_takes_the_factor(self) -> None:
        self.assertEqual(self._problems("timeout=180", 180, "1"), [])
        self.assertEqual(self._problems("timeout=180", 540, "3"), [])
        self.assertEqual(
            self._problems("timeout=180", 180, "3"),
            ["T: timeout 180, the registry says 180 times sanitizer scale 3"],
        )

    def test_a_meson_only_entry_may_leave_the_factor_out(self) -> None:
        for timeout in (60, 180):
            self.assertEqual(self._problems("timeout=60", timeout, "3", "engines"), [])
        for timeout, scale in ((120, "3"), (180, "1")):
            self.assertEqual(
                self._problems("timeout=60", timeout, scale, "engines"),
                [f"T: timeout {timeout}, the registry says 60 times sanitizer scale {scale}"],
            )

    def test_the_default_timeout_does_not(self) -> None:
        self.assertEqual(self._problems("", ctr.DEFAULT_TIMEOUT, "8"), [])
        self.assertEqual(
            self._problems("", 8 * ctr.DEFAULT_TIMEOUT, "8"),
            ["T: timeout 240, the registry says 30 times sanitizer scale 1"],
        )


class _ListProc:
    def __init__(self, returncode: int, stdout: str = "", stderr: str = "") -> None:
        self.returncode = returncode
        self.stdout = stdout
        self.stderr = stderr


class CatchListWineRetryTests(unittest.TestCase):
    def _run(self, responses: list[_ListProc]) -> tuple[list[str], str, list[list[str]], mock.Mock]:
        calls: list[list[str]] = []

        def runner(cmd, **_kwargs):
            calls.append(list(cmd))
            return responses[len(calls) - 1]

        with mock.patch.object(ctr.subprocess, "run", side_effect=runner):
            with mock.patch.object(ctr.time, "sleep") as sleep:
                names, error = ctr.catch_list(
                    "/tmp/thread_team_test.exe",
                    {},
                    "[sutton8]",
                )
        return names, error, calls, sleep

    def test_wine_client_drop_then_success_passes(self) -> None:
        listed = "Matching test cases:\n  Sutton cluster\n    [sutton8]\n"
        names, error, calls, sleep = self._run(
            [
                _ListProc(
                    1,
                    stderr="wine client error:0: recvmsg: Connection reset by peer\n",
                ),
                _ListProc(0, stdout=listed),
            ]
        )
        self.assertEqual(error, "")
        self.assertEqual(names, ["Sutton cluster"])
        self.assertEqual(len(calls), 2)
        self.assertEqual(calls[0], calls[1])
        self.assertIn("--list-tests", calls[0])
        self.assertIn("[sutton8]", calls[0])
        sleep.assert_called_once_with(ctr.LIST_RETRY_SECONDS)

    def test_other_failure_is_reported_on_the_first_try(self) -> None:
        names, error, calls, sleep = self._run(
            [_ListProc(1, stderr="Segmentation fault\n")]
        )
        self.assertEqual(names, [])
        self.assertEqual(
            error,
            "/tmp/thread_team_test.exe --list-tests [sutton8] exited 1: Segmentation fault",
        )
        self.assertEqual(len(calls), 1)
        sleep.assert_not_called()

    def test_wine_client_drop_stops_after_three_attempts(self) -> None:
        wine = _ListProc(1, stderr="wine client error:0: recvmsg: Connection reset by peer\n")
        names, error, calls, sleep = self._run([wine, wine, wine])
        self.assertEqual(names, [])
        self.assertEqual(
            error,
            "/tmp/thread_team_test.exe --list-tests [sutton8] exited 1: "
            "wine client error:0: recvmsg: Connection reset by peer",
        )
        self.assertEqual(len(calls), ctr.LIST_ATTEMPTS)
        self.assertEqual(sleep.call_count, ctr.LIST_ATTEMPTS - 1)

    def test_failure_reports_both_streams_on_separate_lines(self) -> None:
        names, error, calls, sleep = self._run(
            [_ListProc(1, stdout="Filters: [sutton8]\n", stderr="Segmentation fault\n")]
        )
        self.assertEqual(names, [])
        self.assertEqual(
            error,
            "/tmp/thread_team_test.exe --list-tests [sutton8] exited 1: "
            "Filters: [sutton8]\nSegmentation fault",
        )
        self.assertEqual(len(calls), 1)
        sleep.assert_not_called()

    def test_wine_client_error_split_across_streams_is_not_retried(self) -> None:
        names, error, calls, sleep = self._run(
            [_ListProc(1, stdout="wine client", stderr=" error:0: recvmsg\n")]
        )
        self.assertEqual(names, [])
        self.assertTrue(error.endswith("exited 1: wine client\n error:0: recvmsg"))
        self.assertEqual(len(calls), 1)
        sleep.assert_not_called()


if __name__ == "__main__":
    os.chdir(ROOT)
    unittest.main()
