#!/usr/bin/env python3
# MIT License
# Copyright 2023--present rgpot developers
"""Checks of scripts/neighbour_libs.py that need no network and no cargo.

A build asks ``prepare`` whether it can make the two libraries. Its answer
has to be one line that says what is missing, because a build without the
libraries goes on and prints that line as its warning.
"""

from __future__ import annotations

import os
import re
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SCRIPT = ROOT / "scripts" / "neighbour_libs.py"
sys.path.insert(0, str(SCRIPT.parent))

import neighbour_libs  # noqa: E402


class NeighbourLibs(unittest.TestCase):
    def test_pin_names_a_commit_and_its_repository(self) -> None:
        for name in neighbour_libs.NAMES:
            with self.subTest(name=name):
                rev, url = neighbour_libs.read_pin(name)
                self.assertRegex(rev, r"^[0-9a-f]{40}$")
                self.assertTrue(url.startswith("https://"), url)
                self.assertTrue((ROOT / "ci" / "gha" / f"build-{name}.sh").is_file())

    def test_required_rust_is_the_rust_version_of_the_manifest(self) -> None:
        manifest = '[package]\nname = "x"\nrust-version = "1.83"\n'
        self.assertEqual(neighbour_libs.required_rust(manifest), "1.83")
        self.assertIsNone(neighbour_libs.required_rust('[package]\nname = "x"\n'))

    def test_versions_compare_as_numbers(self) -> None:
        self.assertLess(
            neighbour_libs.version_tuple("1.9.0"), neighbour_libs.version_tuple("1.83")
        )
        self.assertEqual(neighbour_libs.version_tuple("1.92.0-nightly"), (1, 92, 0))

    def test_a_machine_without_tools_is_told_which(self) -> None:
        with tempfile.TemporaryDirectory(prefix="rgpot-neighbour-") as holder:
            proc = subprocess.run(
                [sys.executable, str(SCRIPT), "prepare", "linkcell", holder],
                env={**os.environ, "PATH": holder},
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                text=True,
                check=False,
            )
            self.assertEqual(proc.returncode, 1, proc.stderr)
            self.assertEqual(len(proc.stdout.strip().splitlines()), 1, proc.stdout)
            self.assertTrue(re.search(r"not found: .*cargo", proc.stdout), proc.stdout)
            self.assertEqual(os.listdir(holder), [])

    def test_an_unknown_library_is_refused(self) -> None:
        proc = subprocess.run(
            [sys.executable, str(SCRIPT), "prepare", "other", "."],
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
            check=False,
        )
        self.assertEqual(proc.returncode, 2)


if __name__ == "__main__":
    unittest.main()
