"""The documentation checks fail on planted mistakes.

Each test writes a small page with one wrong statement or one broken example
and asserts that doccheck reports it.
"""

from __future__ import annotations

import json
import os
import shutil
import subprocess
import sys
import tempfile
import textwrap
import unittest
from pathlib import Path
from unittest import mock

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "docs"))

import doccheck  # noqa: E402


def _page(text: str, name: str = "page.org") -> Path:
    tmp = Path(tempfile.mkdtemp(prefix="doccheck-"))
    page = tmp / name
    page.write_text(textwrap.dedent(text).lstrip(), encoding="utf-8")
    return page


def _entry(name: str, signature: str, lang: str, extra: str = "") -> str:
    return f"""
    * Page

    *** ={name}=

    #+attr_rgpot: signature
    #+begin_src {lang}
    {signature}
    #+end_src

    {extra}- Inputs :: x.
    - Units :: none.
    - Outputs :: x.
    - Errors :: none.
    """


def _about(errors: list[str], name: str) -> list[str]:
    return [e for e in errors if name in e and not e.startswith("no reference entry")]


class PlantedReferenceMistakes(unittest.TestCase):
    def test_correct_c_entry_passes(self):
        page = _page(_entry("rgpot_abi_stamp", "rgpot_abi_stamp_t rgpot_abi_stamp(void);", "c"))
        self.assertEqual(_about(doccheck.reference_errors(ROOT, [page]), "rgpot_abi_stamp"), [])

    def test_wrong_c_return_type(self):
        page = _page(_entry("rgpot_abi_stamp", "int32_t rgpot_abi_stamp(void);", "c"))
        errors = _about(doccheck.reference_errors(ROOT, [page]), "rgpot_abi_stamp")
        self.assertTrue(any("differs from" in e for e in errors), errors)

    def test_wrong_python_default(self):
        name = next(
            n for n, v in doccheck.py_public_names(ROOT).items()
            if n.endswith(".hvp") and v.params
        )
        params = doccheck.py_public_names(ROOT)[name].params
        wrong = ", ".join(p.name for p in params) + ", bogus=1"
        page = _page(_entry(name, f"hvp({wrong})", "python"))
        errors = _about(doccheck.reference_errors(ROOT, [page]), name)
        self.assertTrue(any("but the source has" in e for e in errors), errors)

    def test_python_overloads_must_all_be_documented(self):
        name = "rgpot.rgpot_lammps_potential"
        info = doccheck.py_public_names(ROOT)[name]
        self.assertEqual(len(info.overloads), 2)
        only_first = "rgpot_lammps_potential" + doccheck._fmt_params(info.overloads[0])
        page = _page(_entry(name, only_first, "python"))
        errors = [
            e
            for e in _about(doccheck.reference_errors(ROOT, [page]), name)
            if "second entry" not in e
        ]
        self.assertTrue(any("undocumented overload" in e for e in errors), errors)
        both = "\n".join(
            "rgpot_lammps_potential" + doccheck._fmt_params(params)
            for params in info.overloads
        )
        page = _page(_entry(name, both, "python"))
        errors = [
            e
            for e in _about(doccheck.reference_errors(ROOT, [page]), name)
            if "second entry" not in e
        ]
        self.assertEqual(errors, [])

    def test_member_claimed_on_a_class_without_it(self):
        names = doccheck.py_public_names(ROOT)
        classes = {n.split(".")[1] for n, v in names.items() if v.kind == "class"}
        lacking = sorted(c for c in classes if f"rgpot.{c}.hvp" not in names)
        self.assertTrue(lacking, "every class has hvp; pick another member")
        page = _page(
            f"""
            * Page

            *** =.hvp=

            - Applies to :: rgpot.{lacking[0]}
            - Inputs :: x.
            - Units :: none.
            - Outputs :: x.
            - Errors :: none.
            """
        )
        errors = doccheck.reference_errors(ROOT, [page])
        self.assertIn(f"rgpot.{lacking[0]} has no member hvp", "\n".join(errors))

    def test_missing_field(self):
        page = _page(
            """
            * Page

            *** =rgpot_abi_stamp_t=

            - Inputs :: none.
            - Outputs :: the stamp.
            - Errors :: TODO.
            """
        )
        errors = _about(doccheck.reference_errors(ROOT, [page]), "rgpot_abi_stamp_t")
        text = "\n".join(errors)
        self.assertIn("missing Units", text)
        self.assertIn("Errors is a placeholder", text)

    def test_name_that_is_not_public(self):
        page = _page(_entry("rgpot_no_such_function", "void rgpot_no_such_function(void);", "c"))
        errors = doccheck.reference_errors(ROOT, [page])
        self.assertIn("rgpot_no_such_function is not a public name", "\n".join(errors))

    def test_wrong_libcp2k_signature(self):
        page = _page(_entry("cp2k_get_natom", "void cp2k_get_natom(force_env_t force_env, long *natom);", "c"))
        errors = _about(doccheck.reference_errors(ROOT, [page]), "cp2k_get_natom")
        self.assertTrue(any("differs from" in e for e in errors), errors)

    def test_config_entry_without_a_field(self):
        header, fields = doccheck.cpp_config_fields(ROOT)["rgpot::XTBConfig"]
        self.assertIn("warm_min_gap", fields, header)
        listed = ", ".join(f"={f}=" for f in fields if f != "warm_min_gap")
        page = _page(
            f"""
            * Page

            *** =rgpot::XTBConfig=

            - Inputs :: {listed}.
            - Units :: none.
            - Outputs :: a plain struct.
            - Errors :: none.
            """
        )
        errors = _about(doccheck.reference_errors(ROOT, [page]), "rgpot::XTBConfig")
        self.assertEqual(
            errors,
            [f"{page}:3: rgpot::XTBConfig: field warm_min_gap of {header} is not described"],
        )

    def test_local_schema_field_that_no_page_names(self):
        members = doccheck.local_schema_fields(ROOT)
        self.assertIn("UmaParams.cacheDir", members)
        named = "\n".join(f"| ={m}= | x |" for m in members if m != "UmaParams.cacheDir")
        errors = doccheck.local_schema_errors(ROOT, [_page(f"* Page\n\n{named}\n")])
        self.assertEqual(len(errors), 1, errors)
        self.assertIn(
            f"{doccheck.SCHEMA_LEDGER}: rgpot added UmaParams.cacheDir, which no reference page names",
            errors[0],
        )


class PlantedFactMistakes(unittest.TestCase):
    def _facts(self, text: str) -> str:
        return "\n".join(doccheck.facts_errors(ROOT, [_page(text)]))

    def test_unknown_meson_option(self):
        self.assertIn("-Dwith_nonsense is not a meson option", self._facts("Pass =-Dwith_nonsense=true=.\n"))

    def test_bad_meson_value(self):
        self.assertIn("-Dwith_rpc=maybe is not a valid value", self._facts("Pass =-Dwith_rpc=maybe=.\n"))

    def test_unknown_cmake_option(self):
        self.assertIn("-DRGPOT_WITH_NONSENSE is not a CMake option", self._facts("Pass =-DRGPOT_WITH_NONSENSE=ON=.\n"))

    def test_missing_path(self):
        self.assertIn("path CppCore/rgpot/NoSuch.hpp does not exist", self._facts("See =CppCore/rgpot/NoSuch.hpp=.\n"))

    def test_unknown_c_struct_field(self):
        self.assertIn(
            "rgpot_force_input_t has no field compute_stress",
            self._facts("Set =rgpot_force_input_t.compute_stress=.\n"),
        )

    def test_known_c_struct_field_passes(self):
        self.assertEqual(self._facts("Read =rgpot_stress_out_t.has_stress=.\n"), "")

    def test_unknown_pixi_task(self):
        self.assertIn("pixi task no-such-task does not exist", self._facts("Run =pixi r no-such-task=.\n"))

    def test_foreign_tokens_are_declared_per_page(self):
        text = "#+rgpot_foreign: -Dwith_rgpot\nIn eOn, pass =-Dwith_rgpot=true=.\n"
        self.assertEqual(self._facts(text), "")

    def test_build_outputs_count_as_paths(self):
        self.assertEqual(self._facts("Open =docs/build/index.html=.\n"), "")

    def test_build_outputs_count_as_paths_without_a_repository(self):
        # A tree from git archive has the .gitignore and no .git.
        with tempfile.TemporaryDirectory(prefix="doccheck-tree-") as tmp:
            shutil.copy(ROOT / ".gitignore", tmp)
            for token in ("docs/build/index.html", "docs/source/crates/rgpot_core",
                          "subprojects/xxHash-0.8.3/xxhash.h"):
                self.assertTrue(doccheck._git_ignored(tmp, token), token)
            for token in ("docs/source/conf.py", "subprojects/packagefiles/xxhash.diff",
                          "CppCore/rgpot/Potential.hpp"):
                self.assertFalse(doccheck._git_ignored(tmp, token), token)

    def test_gitignore_rules_as_git_reads_them(self):
        rules = "build/\n/out\n*.log\n!keep.log\nsub/*\n!sub/kept\ndocs/**/gen\n"
        expected = {
            "build/x": True, "a/build/x": True, "build": False,
            "out": True, "a/out": False,
            "x.log": True, "a/x.log": True, "keep.log": False, "a/keep.log": False,
            "sub/a": True, "sub/kept": False, "sub/kept/y": False,
            "logs.log/y": True, "build/keep.log": True,
            "docs/gen": True, "docs/a/b/gen": True, "a/docs/gen": False,
        }
        with tempfile.TemporaryDirectory(prefix="doccheck-tree-") as tmp:
            (Path(tmp) / ".gitignore").write_text(rules, encoding="utf-8")
            got = {token: doccheck._git_ignored(tmp, token) for token in expected}
        self.assertEqual(got, expected)

    def test_rgpot_keys_against_the_drop_in_parser(self):
        page = (ROOT / doccheck.GROMACS_DROPIN_PAGE).read_text(encoding="utf-8")
        self.assertEqual(doccheck.gromacs_key_errors(ROOT), [])
        planted = "\n".join(
            "| =THREADS= n | threads |" if line.startswith("| =EMBEDDING=") else line
            for line in page.splitlines()
        )
        self.assertNotEqual(page, planted)
        errors = "\n".join(doccheck.gromacs_key_errors(ROOT, _page(planted)))
        self.assertIn("&RGPOT key EMBEDDING is not in the table", errors)
        self.assertIn("THREADS is not a key", errors)

    def test_engine_table_exports_against_the_adapter(self):
        page = (ROOT / doccheck.ENGINE_ABI_PAGE).read_text(encoding="utf-8")
        self.assertEqual(doccheck.engine_table_export_errors(ROOT), [])
        # Snapper may break the export sentence after a comma.
        # Drop the symbol from that sentence, not from a later mention.
        start = page.find("Every library above")
        end = page.find("None of them exports", start)
        self.assertGreater(start, -1)
        self.assertGreater(end, start)
        sentence = page[start:end]
        planted_sentence = sentence.replace("=rgpot_engine_hvp=,", "", 1)
        self.assertNotEqual(sentence, planted_sentence)
        planted = page[:start] + planted_sentence + page[end:]
        errors = "\n".join(doccheck.engine_table_export_errors(ROOT, _page(planted)))
        self.assertIn("export rgpot_engine_hvp is not in the library export list", errors)

    def test_wrong_default_in_build_options_page(self):
        options = doccheck.meson_options(ROOT)
        cmake = doccheck.cmake_options(ROOT)
        page = (ROOT / doccheck.BUILD_OPTIONS_PAGE).read_text(encoding="utf-8")
        planted = page.replace("| =with_rpc= | boolean | =false= |", "| =with_rpc= | boolean | =true= |")
        self.assertNotEqual(page, planted)
        tmp = Path(tempfile.mkdtemp(prefix="doccheck-"))
        target = tmp / doccheck.BUILD_OPTIONS_PAGE
        target.parent.mkdir(parents=True)
        target.write_text(planted, encoding="utf-8")
        errors = doccheck.build_option_table_errors(tmp, options, cmake)
        self.assertIn("with_rpc defaults to false, not true", "\n".join(errors))


class PlantedBrokenExamples(unittest.TestCase):
    def _blocks(self, text: str, name: str = "page.org"):
        page = _page(text, name)
        return doccheck.page_blocks(page)

    def _static(self, text: str, name: str = "page.org") -> str:
        return "\n".join(doccheck.check_blocks_static(ROOT, self._blocks(text, name)))

    def test_unclassified_block(self):
        text = "#+begin_src python\nimport rgpot\n#+end_src\n"
        self.assertIn("missing classification", self._static(text))

    def test_unowned_page_block_still_gets_the_name_check(self):
        page = _page("#+begin_src python\nimport rgpot\nrgpot.NoSuchPot()\n#+end_src\n")
        with mock.patch.object(doccheck, "UNOWNED_PAGES", {doccheck.rel(page)}):
            report = "\n".join(doccheck.check_blocks_static(ROOT, doccheck.page_blocks(page)))
        self.assertNotIn("missing classification", report)
        self.assertIn("rgpot has no public name NoSuchPot", report)

    def test_python_name_that_does_not_exist(self):
        text = "#+attr_rgpot: fragment\n#+begin_src python\nimport rgpot\nrgpot.NoSuchPot()\n#+end_src\n"
        self.assertIn("NoSuchPot", self._static(text))

    def test_c_function_that_does_not_exist(self):
        text = "#+attr_rgpot: fragment\n#+begin_src c\nrgpot_no_such_call(0);\n#+end_src\n"
        self.assertIn("rgpot_no_such_call", self._static(text))

    def test_bash_syntax_error(self):
        text = "#+attr_rgpot: syntax\n#+begin_src bash\nif then fi (\n#+end_src\n"
        self.assertNotEqual(self._static(text), "")

    def test_markdown_classification(self):
        text = "<!-- rgpot-doc: fragment -->\n```python\nimport rgpot\nrgpot.NoSuchPot()\n```\n"
        self.assertIn("NoSuchPot", self._static(text, "page.md"))

    def test_skip_needs_a_reason(self):
        text = "#+attr_rgpot: skip\n#+begin_src text\nx\n#+end_src\n"
        self.assertIn("skip needs a reason", self._static(text))

    def test_cpp_block_skips_without_its_feature(self):
        info = doccheck.BuildInfo(ROOT, ["-DRGPOT_HAS_CACHE=TRUE"], [], [], False, {})
        text = "#+attr_rgpot: run requires=has_expr link=rgpot\n#+begin_src cpp\nint main() { return 1; }\n#+end_src\n"
        [block] = self._blocks(text)
        self.assertEqual(doccheck.run_block(block, info, ROOT), ("skip", "build lacks has_expr"))

    def test_meson_options_supply_features_without_defines(self):
        with tempfile.TemporaryDirectory(prefix="doccheck-build-") as tmp:
            build = Path(tmp)
            info = build / "meson-info"
            info.mkdir()
            options = [
                {"name": "with_rpc", "value": False},
                {"name": "with_rpc_client_only", "value": True},
                {"name": "with_long_range", "value": True},
            ]
            (info / "intro-buildoptions.json").write_text(json.dumps(options), encoding="utf-8")
            features = doccheck._option_features(build)
        self.assertEqual(features, {"has_rpc": True, "has_long_range": True})

    def test_cpp_flags_come_from_a_test(self):
        with tempfile.TemporaryDirectory(prefix="doccheck-build-") as tmp:
            build = Path(tmp)
            commands = [
                {"directory": str(build), "file": "../CppCore/rgpot/CalculatorGroupMpi.cc",
                 "arguments": ["c++", "-DNDEBUG", "-c", "../CppCore/rgpot/CalculatorGroupMpi.cc"]},
                {"directory": str(build), "file": "../CppCore/tests/CxxLayoutTest.cc",
                 "arguments": ["c++", "-DRGPOT_HAS_CACHE=TRUE", "-c", "../CppCore/tests/CxxLayoutTest.cc"]},
            ]
            (build / "compile_commands.json").write_text(json.dumps(commands), encoding="utf-8")
            info = doccheck.build_info(build, ROOT)
        self.assertIn("-DRGPOT_HAS_CACHE=TRUE", info.cpp_flags)

    def test_cpp_flags_reach_a_bundled_dispersion_library(self):
        with tempfile.TemporaryDirectory(prefix="doccheck-build-") as tmp:
            build = Path(tmp).resolve()
            commands = [
                {"directory": str(build), "file": "../CppCore/tests/CxxLayoutTest.cc",
                 "arguments": ["c++", "-DA_TEST", "-c", "../CppCore/tests/CxxLayoutTest.cc"]},
                {"directory": str(build), "file": "../CppCore/rgpot/D3Pot/D3Pot.cc",
                 "arguments": ["c++", "-DA_SOURCE", "-Isub/s-dftd3/include", "-c",
                               "../CppCore/rgpot/D3Pot/D3Pot.cc"]},
            ]
            (build / "compile_commands.json").write_text(json.dumps(commands), encoding="utf-8")
            info = doccheck.build_info(build, ROOT)
        self.assertEqual(info.cpp_flags, ["-DA_TEST", f"-I{build / 'sub/s-dftd3/include'}"])

    def test_link_dirs_from_elf_and_mach_o_libraries(self):
        with tempfile.TemporaryDirectory(prefix="doccheck-build-") as tmp:
            build = Path(tmp).resolve()
            for lib in ("elf/librgpot.so.0", "macho/librgpot.dylib"):
                (build / lib).parent.mkdir()
                (build / lib).touch()
            info = doccheck.build_info(build, ROOT)
        self.assertEqual(info.lib_dirs, [str(build / "elf"), str(build / "macho")])

    def test_link_dirs_leave_out_cargo_intermediates(self):
        with tempfile.TemporaryDirectory(prefix="doccheck-build-") as tmp:
            build = Path(tmp).resolve()
            for lib in (
                "cargo-target/debug/librgpot_core.dylib",
                "cargo-target/debug/deps/librgpot_core.dylib",
                "cargo-target/debug/build/linkcell/1f/out/liblinkcell.dylib",
            ):
                (build / lib).parent.mkdir(parents=True, exist_ok=True)
                (build / lib).touch()
            info = doccheck.build_info(build, ROOT)
        self.assertEqual(info.lib_dirs, [str(build / "cargo-target/debug")])

    def test_link_line_of_the_plainest_program_in_the_block_language(self):
        def exe(name, lang, args):
            return {"name": name, "type": "executable", "filename": [f"/build/{name}"],
                    "target_sources": [{"language": lang}, {"linker": ["c++"], "parameters": args}]}

        targets = [
            {"name": "rgpot", "type": "static library", "filename": ["/build/CppCore/librgpot.a"],
             "target_sources": []},
            exe("capi_threads_tsan", "c", ["-fsanitize=thread", "CppCore/librgpot.a", "-ldl"]),
            exe("capi_threads", "c", ["CppCore/librgpot.a", "-ldl"]),
            exe("rgpot-eval", "cpp", ["CppCore/librgpot.a"]),
            exe("plain_c", "c", ["-ldl"]),
        ]
        info = doccheck.BuildInfo(Path("/build"), [], [], [], False, {}, targets)
        self.assertEqual(doccheck._meson_link(info, ["rgpot"], "c"), (["c++"], ["CppCore/librgpot.a", "-ldl"]))
        self.assertEqual(doccheck._meson_link(info, ["rgpot"], "cpp"), (["c++"], ["CppCore/librgpot.a"]))
        # pthread is not a built library. The recorded line stays, so a static
        # librgpot keeps the dependencies meson put on it, and -pthread is added.
        self.assertEqual(
            doccheck._snippet_link(info, ["rgpot", "pthread"], "c", "cc"),
            (["c++"], ["CppCore/librgpot.a", "-ldl", "-pthread"]),
        )
        self.assertEqual(
            doccheck._snippet_link(info, ["rgpot", "pthread"], "cpp", "c++"),
            (["c++"], ["CppCore/librgpot.a", "-pthread"]),
        )
        self.assertIsNone(doccheck._meson_link(info, ["m"], "c"))
        self.assertIsNone(doccheck._meson_link(info, [], "c"))

    def test_short_static_link_gains_rocksdb_from_a_sibling(self):
        def exe(name, lang, args):
            return {"name": name, "type": "executable", "filename": [f"/build/{name}"],
                    "target_sources": [{"language": lang}, {"linker": ["c++"], "parameters": args}]}

        targets = [
            {"name": "rgpot", "type": "static library", "filename": ["/build/CppCore/librgpot.a"],
             "target_sources": []},
            exe("short", "cpp", ["CppCore/librgpot.a"]),
            exe("cache", "cpp", ["CppCore/librgpot.a", "-L/opt/lib", "/opt/lib/librocksdb.dylib"]),
        ]
        info = doccheck.BuildInfo(Path("/build"), [], [], [], False, {}, targets)
        self.assertEqual(
            doccheck._meson_link(info, ["rgpot"], "cpp"),
            (["c++"], ["CppCore/librgpot.a", "-L/opt/lib", "/opt/lib/librocksdb.dylib"]),
        )

    def test_darwin_static_rocksdb_follows_librgpot(self):
        # -lrocksdb is already on the short line, ahead of the archive.
        # On Darwin that selects the dylib. The static archive has to be
        # named again after librgpot.a, with the archive's own libraries.
        def exe(name, lang, args):
            return {"name": name, "type": "executable", "filename": [f"/build/{name}"],
                    "target_sources": [{"language": lang}, {"linker": ["c++"], "parameters": args}]}

        with tempfile.TemporaryDirectory(prefix="doccheck-rocksdb-") as tmp:
            libdir = Path(tmp)
            archive = libdir / "librocksdb.a"
            archive.write_bytes(b"!")
            targets = [
                {"name": "rgpot", "type": "static library",
                 "filename": ["/build/CppCore/librgpot.a"], "target_sources": []},
                exe("short", "cpp", ["-L" + str(libdir), "-lrocksdb", "CppCore/librgpot.a"]),
            ]
            info = doccheck.BuildInfo(Path("/build"), [], [], [], False, {}, targets)
            with mock.patch.object(doccheck.sys, "platform", "darwin"):
                linked = doccheck._meson_link(info, ["rgpot"], "cpp")
                # link=rgpot,pthread is the composite snippet. pthread is
                # not a library target, so it must not discard this line.
                darwin = doccheck._snippet_link(info, ["rgpot", "pthread"], "cpp", "c++")
            with mock.patch.object(doccheck.sys, "platform", "linux"):
                linux = doccheck._snippet_link(info, ["rgpot", "pthread"], "cpp", "c++")
                linux_m = doccheck._snippet_link(info, ["rgpot", "m"], "cpp", "c++")
                linux_rgpot = doccheck._meson_link(info, ["rgpot"], "cpp")
            recorded = [
                "CppCore/librgpot.a",
                "-pthread",
                "-L" + str(libdir),
                "-lrocksdb",
            ]
            info_recorded = doccheck.BuildInfo(
                Path("/build"), [], [], [], False, {},
                [
                    {"name": "rgpot", "type": "static library",
                     "filename": ["/build/CppCore/librgpot.a"], "target_sources": []},
                    exe("short", "cpp", recorded),
                ],
            )
            with mock.patch.object(doccheck.sys, "platform", "darwin"):
                kept = doccheck._snippet_link(info_recorded, ["rgpot", "pthread"], "cpp", "c++")
        args = linked[1]
        self.assertLess(args.index("CppCore/librgpot.a"), args.index(str(archive)))
        self.assertLess(args.index(str(archive)), args.index("-lsnappy"))
        self.assertIn("-lgflags", args)
        self.assertEqual(darwin[0], ["c++"])
        self.assertEqual(
            darwin[1],
            [
                "-L" + str(libdir),
                "-lrocksdb",
                "CppCore/librgpot.a",
                str(archive),
                "-lsnappy",
                "-llz4",
                "-lzstd",
                "-lz",
                "-lgflags",
                "-pthread",
            ],
        )
        self.assertEqual(
            linux[1],
            ["-L" + str(libdir), "-lrocksdb", "CppCore/librgpot.a", "-pthread"],
        )
        self.assertEqual(
            linux_rgpot[1],
            ["-L" + str(libdir), "-lrocksdb", "CppCore/librgpot.a"],
        )
        self.assertEqual(
            linux_m[1],
            ["-L" + str(libdir), "-lrocksdb", "CppCore/librgpot.a", "-lm"],
        )
        self.assertNotIn(str(archive), linux[1])
        self.assertEqual(kept[1].count("-pthread"), 1)
        self.assertLess(kept[1].index("CppCore/librgpot.a"), kept[1].index(str(archive)))
        self.assertLess(kept[1].index(str(archive)), kept[1].index("-lsnappy"))
        self.assertNotIn("-lrgpot", kept[1])
        self.assertIn("-lgflags", kept[1])

    @unittest.skipUnless(
        all(shutil.which(os.environ.get(var, tool)) for var, tool in (("CC", "cc"), ("CXX", "c++"), ("AR", "ar"))),
        "needs cc, c++ and ar",
    )
    def test_c_block_links_a_static_cxx_library_as_meson_does(self):
        cxx = shutil.which(os.environ.get("CXX", "c++"))
        ar = shutil.which(os.environ.get("AR", "ar"))
        text = (
            "#+attr_rgpot: run link=cxxlib\n#+begin_src c\nint cxxlib_answer(void);\n"
            "int main(void) { return cxxlib_answer() == 42 ? 0 : 1; }\n#+end_src\n"
        )
        pthread = (
            "#+attr_rgpot: run link=cxxlib,pthread\n#+begin_src c\nint cxxlib_answer(void);\n"
            "int main(void) { return cxxlib_answer() == 42 ? 0 : 1; }\n#+end_src\n"
        )
        [block] = self._blocks(text)
        [extra] = self._blocks(pthread)
        with tempfile.TemporaryDirectory(prefix="doccheck-build-") as tmp:
            build = Path(tmp).resolve()
            # libdep.a stands in for rocksdb, and new and throw for the C++
            # runtime: the block names neither, so only meson's line links them.
            (build / "dep.cc").write_text('extern "C" int dep_base() { return 40; }\n', encoding="utf-8")
            (build / "cxxlib.cc").write_text(textwrap.dedent("""\
                extern "C" int dep_base();
                extern "C" int cxxlib_answer() {
                    int *base = new int(dep_base());
                    try {
                        throw *base + 2;
                    } catch (int answer) {
                        delete base;
                        return answer;
                    }
                }
            """), encoding="utf-8")
            for name in ("dep", "cxxlib"):
                subprocess.run([cxx, "-c", f"{name}.cc", "-o", f"{name}.o"], cwd=build, check=True)
                subprocess.run([ar, "rcs", f"lib{name}.a", f"{name}.o"], cwd=build, check=True)
            targets = [
                {"name": "cxxlib", "type": "static library", "filename": [str(build / "libcxxlib.a")],
                 "target_sources": [{"language": "cpp"}]},
                {"name": "consumer", "type": "executable", "filename": [str(build / "consumer")],
                 "target_sources": [{"language": "c"},
                                    {"linker": [cxx], "parameters": ["libcxxlib.a", "libdep.a"]}]},
            ]
            (build / "meson-info").mkdir()
            (build / "meson-info" / "intro-targets.json").write_text(json.dumps(targets), encoding="utf-8")
            info = doccheck.build_info(build, ROOT)
            self.assertEqual(doccheck.run_block(block, info, ROOT), ("ok", ""))
            # An extra system library must not drop libdep.a from meson's line.
            self.assertEqual(doccheck.run_block(extra, info, ROOT), ("ok", ""))

    @unittest.skipUnless(shutil.which(os.environ.get("CXX", "c++")), "needs c++")
    def test_client_only_build_skips_blocks_that_link_librgpot(self):
        text = "#+attr_rgpot: run link=rgpot\n#+begin_src cpp\nint main() { return 0; }\n#+end_src\n"
        [block] = self._blocks(text)
        targets = [{"name": "pot_client_bridge", "type": "shared library", "filename": ["/build/libbridge.so"],
                    "target_sources": []}]
        with tempfile.TemporaryDirectory(prefix="doccheck-build-") as tmp:
            build = Path(tmp).resolve()
            (build / "meson-info").mkdir()
            options = build / "meson-info" / "intro-buildoptions.json"
            info = doccheck.BuildInfo(build, [], [], [], False, {}, targets)
            for client_only in (True, False):
                with self.subTest(with_rpc_client_only=client_only):
                    options.write_text(
                        json.dumps([{"name": "with_rpc_client_only", "value": client_only}]), encoding="utf-8"
                    )
                    status, detail = doccheck.run_block(block, info, ROOT)
                    if client_only:
                        self.assertEqual((status, detail), ("skip", "client-only build has no librgpot"))
                    else:
                        self.assertEqual(status, "fail")
                        self.assertIn("rgpot", detail)

    def test_cpp_block_needs_an_rpc_build(self):
        text = "#+attr_rgpot: compile requires=has_rpc\n#+begin_src cpp\nint main() { return 1; }\n#+end_src\n"
        [block] = self._blocks(text)
        with tempfile.TemporaryDirectory(prefix="doccheck-build-") as tmp:
            build = Path(tmp)
            (build / "meson-info").mkdir()
            options = build / "meson-info" / "intro-buildoptions.json"
            info = doccheck.BuildInfo(build, [], [], [], False, {})
            for rpc, client_only, lacks in ((False, False, True), (False, True, False), (True, False, False)):
                with self.subTest(with_rpc=rpc, with_rpc_client_only=client_only):
                    options.write_text(json.dumps([
                        {"name": "with_rpc", "value": rpc},
                        {"name": "with_rpc_client_only", "value": client_only},
                    ]), encoding="utf-8")
                    result = doccheck.run_block(block, info, ROOT)
                    if lacks:
                        self.assertEqual(result, ("skip", "build lacks has_rpc"))
                    else:
                        self.assertIn(result, [("ok", ""), ("skip", "no compiler")])

    @unittest.skipUnless(
        os.environ.get("RGPOT_DOC_BUILD_DIR"), "RGPOT_DOC_BUILD_DIR is not set"
    )
    def test_failing_run_block(self):
        build = Path(os.environ["RGPOT_DOC_BUILD_DIR"])
        text = "#+attr_rgpot: run\n#+begin_src python\nimport rgpot\nassert rgpot.LJPot is None\n#+end_src\n"
        results = list(doccheck.execute_blocks(build, ROOT, self._blocks(text)))
        self.assertEqual([status for _, status, _ in results], ["fail"])


class Coverage(unittest.TestCase):
    def test_tree_is_covered(self):
        self.assertEqual(doccheck.coverage_errors(ROOT), [])

    def test_missing_marker_is_reported(self):
        planted = list(doccheck.COVERAGE_MARKERS) + [
            ("docs/orgmode/reference/gupta.org", "not-a-real-marker")
        ]
        with mock.patch.object(doccheck, "COVERAGE_MARKERS", planted):
            errors = "\n".join(doccheck.coverage_errors(ROOT))
        self.assertIn("not-a-real-marker", errors)


def _load(name: str, relpath: str):
    return doccheck._load_module(name, relpath, ROOT)


class Inventory(unittest.TestCase):
    def test_every_public_item_is_documented(self):
        self.assertEqual(doccheck.inventory_errors(ROOT), [])

    def test_module_doc_is_read_from_the_parent_directory(self):
        inventory = _load("rgpot_inventory_test", "docs/inventory.py")
        tmp = Path(tempfile.mkdtemp(prefix="doccheck-mods-"))
        src = tmp / "crate" / "src"
        (src / "outer").mkdir(parents=True)
        (src / "lib.rs").write_text("pub mod outer;\npub mod bare;\n", encoding="utf-8")
        (src / "bare.rs").write_text("pub mod stray;\n", encoding="utf-8")
        (src / "outer.rs").write_text("pub mod inner;\n", encoding="utf-8")
        (src / "outer" / "inner.rs").write_text("//! Documented.\n", encoding="utf-8")
        (src / "stray.rs").write_text("//! Not the child of bare.rs.\n", encoding="utf-8")
        found = {name: documented for _, kind, name, documented in inventory.rust_items(tmp, "crate")}
        self.assertEqual(found, {"outer": False, "bare": False, "inner": True, "stray": False})

    def test_potential_without_a_how_to_is_reported(self):
        inventory = _load("rgpot_inventory_test", "docs/inventory.py")
        planted = "docs/orgmode/howto/potentials-silicon.org"
        with mock.patch.object(inventory, "POTENTIAL_PAGES", planted):
            errors = "\n".join(inventory.errors(ROOT))
        self.assertIn("potential LJ ", errors)
        self.assertNotIn("potential EDIP ", errors)

    def test_program_without_a_heading_is_reported(self):
        inventory = _load("rgpot_inventory_test", "docs/inventory.py")
        planted = {"potserv": "docs/orgmode/reference/mpi.org"}
        with mock.patch.object(inventory, "TOOLS", planted):
            errors = "\n".join(inventory.errors(ROOT))
        self.assertIn("tool potserv ", errors)


class GeneratedFiles(unittest.TestCase):
    def _tree(self) -> Path:
        tmp = Path(tempfile.mkdtemp(prefix="doccheck-gen-"))
        org = tmp / "docs" / "orgmode"
        org.mkdir(parents=True)
        (org / "index.org").write_text(
            textwrap.dedent(
                """\
                #+TITLE: Index

                * Overview
                A summary line.

                #+begin_export rst
                .. toctree::
                   :caption: Guides

                   guide
                #+end_export
                """
            ),
            encoding="utf-8",
        )
        (org / "guide.org").write_text(
            "#+TITLE: Guide\n\n* Guide\nUse =rgpot= like this.\n", encoding="utf-8"
        )
        return tmp

    def test_the_tree_is_current(self):
        self.assertEqual(doccheck.generated_errors(ROOT), [])

    def test_schema_page_leaves_annotations_out_and_names_whole(self):
        gen = _load("rgpot_gen_capnp_test", "docs/gen_capnp_reference.py")
        field = ['  title @8 :Text = "a;b $c" $Common.meta(', '    aliases = [(key = "title")]', "  );"]
        self.assertEqual(gen._default(field, 1), '"a;b $c"')
        self.assertEqual(gen._default(["  scale @1 :Float64 = 1e-3 $Common.unit(ev);"], 1), "1e-3")
        self.assertEqual(gen._default(["  oracle @0 :PotentialSpec $Common.meta(a = 1);"], 1), "")
        self.assertEqual(
            gen._sentences("S. Grimme, J. Comput. Chem. 27, 1787 (2006). The defaults are BLYP."),
            ["S. Grimme, J. Comput. Chem. 27, 1787 (2006).", "The defaults are BLYP."],
        )

    def test_llms_files_follow_the_pages(self):
        gen = _load("rgpot_gen_llms_test", "scripts/gen_llms.py")
        tree = self._tree()
        self.assertEqual(len(gen.stale(tree)), 2)
        for name, text in gen.generate(tree).items():
            (tree / name).write_text(text, encoding="utf-8")
        self.assertEqual(gen.stale(tree), [])
        self.assertIn("[Guide](https://rgpot.rgoswami.me/guide.html)", (tree / "llms.txt").read_text())
        self.assertIn("Use `rgpot` like this.", (tree / "llms-full.txt").read_text())
        page = tree / "docs" / "orgmode" / "guide.org"
        page.write_text(page.read_text() + "More text.\n", encoding="utf-8")
        self.assertEqual(len(gen.stale(tree)), 1)

    def test_unreleased_notes_are_copied(self):
        gen = _load("rgpot_gen_llms_notes", "scripts/gen_llms.py")
        tree = self._tree()
        org = tree / "docs" / "orgmode"
        index = org / "index.org"
        index.write_text(
            index.read_text(encoding="utf-8")
            + "\n".join(
                [
                    "",
                    "#+begin_export rst",
                    ".. toctree::",
                    "   :caption: Notes",
                    "",
                    "   changelog",
                    "#+end_export",
                    "",
                ]
            ),
            encoding="utf-8",
        )
        (org / "changelog.org").write_text(
            "#+TITLE: Changelog\n\nThe notes live with the fragments.\n",
            encoding="utf-8",
        )
        fragments = tree / "docs" / "newsfragments"
        fragments.mkdir()
        (fragments / "+note.fixed.md").write_text(
            "The metatomic potential is the caller.\n",
            encoding="utf-8",
        )
        (fragments / "README.md").write_text(
            "Towncrier news fragments\n",
            encoding="utf-8",
        )
        full = gen.generate(tree)["llms-full.txt"]
        self.assertIn("The metatomic potential is the caller.", full)
        self.assertNotIn("Towncrier news fragments", full)

    def test_verbatim_keeps_math_and_follows_org_rules(self):
        gen = _load("rgpot_gen_llms_markup", "scripts/gen_llms.py")
        exact = r"\(\epsilon_{rf}=1\). =grompp= warns that \(\epsilon_{rf}=\epsilon_r\);"
        self.assertEqual(
            gen._inline(exact, "howto/engine-nblib"),
            r"\(\epsilon_{rf}=1\). `grompp` warns that \(\epsilon_{rf}=\epsilon_r\);",
        )
        self.assertEqual(gen._inline(r"\(=x=\)", "k"), r"\(=x=\)")
        self.assertEqual(gen._inline(r"$$=x=$$", "k"), r"$$=x=$$")
        self.assertEqual(gen._inline("a=b in prose", "k"), "a=b in prose")
        self.assertEqual(gen._inline("(=rgpot=)", "k"), "(`rgpot`)")
        self.assertEqual(gen._inline("(~code~)", "k"), "(`code`)")
        spanned = "See \\(a =x= b\n+ c\\) and =grompp=.\n"
        rendered = gen.org_to_markdown(spanned, "k")
        self.assertIn(r"\(a =x= b", rendered)
        self.assertIn("`grompp`", rendered)
        self.assertNotIn("`x`", rendered)

    def test_delimiters_inside_code_stay_in_the_span(self):
        gen = _load("rgpot_gen_llms_code_span", "scripts/gen_llms.py")
        self.assertEqual(
            gen._inline("=rgpot_engine_abi_version() == ENGINE_ABI_VERSION=", "k"),
            "`rgpot_engine_abi_version() == ENGINE_ABI_VERSION`",
        )
        self.assertEqual(gen._inline("and =err=/=err_len=.", "k"), "and `err`/`err_len`.")
        self.assertEqual(
            gen._inline("*Kinds from ~rgpot_kinds~* (~wp~, ~ip~, ~lp~).", "k"),
            "*Kinds from `rgpot_kinds`* (`wp`, `ip`, `lp`).",
        )
        self.assertEqual(gen._inline("=potctl=+=cog=", "k"), "`potctl`+`cog`")
        self.assertEqual(gen._inline("a name containing =/=.", "k"), "a name containing `/`.")
        self.assertEqual(gen._inline("writes =*energy= here", "k"), "writes `*energy` here")
        self.assertEqual(gen._inline("=+INFINITY=", "k"), "`+INFINITY`")
        self.assertEqual(
            gen._inline("`a == b` and =c= and ``fmt>=12``", "k"),
            "`a == b` and `c` and ``fmt>=12``",
        )
        self.assertEqual(
            gen._inline("=Commit type `merge` not allowed=", "k"),
            "`Commit type `merge` not allowed`",
        )
        self.assertEqual(gen._inline("=De=, =a=, =re=", "k"), "`De`, `a`, `re`")
        kept = '=RgpotCalculator("morse", switch_width=(c2-c1)*r0)='
        self.assertEqual(
            gen._inline(kept, "k"),
            '`RgpotCalculator("morse", switch_width=(c2-c1)*r0)`',
        )

    def test_inline_code_round_trip(self):
        gen = _load("rgpot_gen_llms_round_trip", "scripts/gen_llms.py")
        tree = self._tree()
        page = tree / "docs" / "orgmode" / "guide.org"
        page.write_text(
            "\n".join(
                [
                    "#+TITLE: Guide",
                    "",
                    "* Guide",
                    "Use `a == b` and =rgpot_engine_abi_version() == ENGINE_ABI_VERSION=.",
                    "",
                ]
            ),
            encoding="utf-8",
        )
        full = gen.generate(tree)["llms-full.txt"]
        self.assertIn("`a == b`", full)
        self.assertIn("`rgpot_engine_abi_version() == ENGINE_ABI_VERSION`", full)
        self.assertEqual(gen.inline_code_errors(tree, full), [])
        broken = full.replace("`a == b`", "a == b")
        errors = gen.inline_code_errors(tree, broken)
        self.assertTrue(any("`a == b`" in error for error in errors), errors)
        self.assertEqual(gen.inline_code_errors(ROOT), [])

    def test_full_text_backticks_are_balanced_outside_math(self):
        gen = _load("rgpot_gen_llms_markup_lint", "scripts/gen_llms.py")
        broken = r"\(\epsilon_{rf}`1\). =grompp`"
        errors = gen.markup_errors(broken)
        self.assertTrue(any("inline math" in error for error in errors), errors)
        self.assertTrue(gen.markup_errors("a lone ` backtick"))
        self.assertEqual(gen.markup_errors(r"\(\epsilon_{rf}=1\). `grompp`"), [])
        self.assertEqual(gen.markup_errors("```\nodd ` inside\n```\n"), [])
        tree = self._tree()
        for name, text in gen.generate(tree).items():
            (tree / name).write_text(text, encoding="utf-8")
        full = tree / "llms-full.txt"
        full.write_text(
            full.read_text(encoding="utf-8").replace("Use `rgpot`", broken),
            encoding="utf-8",
        )
        stale = gen.stale(tree)
        self.assertTrue(any("inline math" in error for error in stale), stale)
        self.assertEqual(gen.markup_errors((ROOT / "llms-full.txt").read_text(encoding="utf-8")), [])

    def test_doi_missing_from_the_manifest_is_reported(self):
        dois = _load("rgpot_verify_dois_test", "scripts/verify_dois.py")
        tree = self._tree()
        page = tree / "docs" / "orgmode" / "guide.org"
        page.write_text(page.read_text() + "See doi:10.1000/182.\n", encoding="utf-8")
        self.assertEqual(dois.cited_dois(tree), {"10.1000/182": ["docs/orgmode/guide.org"]})
        self.assertIn("10.1000/182 is not in docs/dois.json", "\n".join(dois.check(tree)))
        (tree / "docs" / "dois.json").write_text("{}", encoding="utf-8")
        self.assertIn("10.1000/182", "\n".join(dois.check(tree)))
        (tree / "docs" / "dois.json").write_text(json.dumps({"10.1000/182": {}}), encoding="utf-8")
        self.assertEqual(dois.check(tree), [])
        (tree / "docs" / "dois.json").write_text(json.dumps({"10.1000/999": {}}), encoding="utf-8")
        self.assertEqual(len(dois.check(tree)), 2)

    def test_doi_extraction_separates_org_link_labels(self):
        dois = _load("rgpot_verify_dois_org", "scripts/verify_dois.py")
        text = "[[https://doi.org/10.1063/5.0304911][Metatensor and Metatomic paper]]"
        self.assertEqual(dois.dois_in(text), {"10.1063/5.0304911"})

    def test_doi_extraction_drops_sentence_punctuation(self):
        dois = _load("rgpot_verify_dois_test", "scripts/verify_dois.py")
        text = "(doi:10.1016/0010-4655(90)90007-N). Also doi:10.1063/1.2841941: and 10.1000/182."
        self.assertEqual(
            dois.dois_in(text),
            {"10.1016/0010-4655(90)90007-N", "10.1063/1.2841941", "10.1000/182"},
        )


if __name__ == "__main__":
    unittest.main()
